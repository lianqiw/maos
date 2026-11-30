#!/usr/bin/env python3
"""
Moffat models of PSFs and the quantities derived from them.

- EllipticalMoffat2D, EllipticalGaussianMoffat: astropy models in addition to
  the circular astropy Moffat2D.
- moffat_fit(): fit one of the models to a PSF image.
- moffat_fwhm(), moffat_flux(), moffat_square_width(), moffat_slit_width():
  FWHM, total flux and ensquared/slit energy widths of a fitted model, in
  pixels.

Used by maos_psfsize.proc_psf_fit(). Requires numpy, scipy and astropy.
"""
import numpy as np
from astropy.modeling.models import Moffat2D
from astropy.modeling.fitting import TRFLSQFitter #handles bounded optim better than LevMarLSQFitter
from astropy.modeling import Fittable2DModel, Parameter
from scipy.special import betainc, erf
from scipy.integrate import dblquad
from scipy.optimize import brentq
from maos_psfmean import auto_crop_roi

class EllipticalMoffat2D(Fittable2DModel):
    """
    Elliptical Moffat with major axis and axis ratio parameterization:

        I(x, y) = amplitude * (1 + (x'/gamma)^2 + (y'/(q*gamma))^2)^(-alpha)

    where (x', y') are the coordinates relative to (x_0, y_0) rotated by theta
    so that x' is along the major axis.

    Parameters
    ----------
    amplitude : peak value
    x_0, y_0 : center (pixel)
    gamma : Moffat core width along the major axis (pixel)
    q : minor/major axis ratio, in (0, 1]
    alpha : Moffat power index. The total flux is finite only for alpha>1.
    theta : rotation of the major axis from the x axis (radian), in [-pi/2, pi/2]
    """
    amplitude = Parameter(default=1.0)
    x_0 = Parameter(default=0.0)
    y_0 = Parameter(default=0.0)

    # Moffat scale along the major axis
    gamma = Parameter(default=1.0, bounds=(1e-6, None))

    # Minor / major axis ratio
    q = Parameter(default=1.0, bounds=(1e-3, 1.0))

    alpha = Parameter(default=2.5, bounds=(1e-6, None))

    # Rotation of major axis, radians
    theta = Parameter(default=0.0,
                      bounds=(-np.pi / 2, np.pi / 2))

    @staticmethod
    def evaluate(x, y, amplitude, x_0, y_0,
                 gamma, q, alpha, theta):

        dx = x - x_0
        dy = y - y_0

        cos_t = np.cos(theta)
        sin_t = np.sin(theta)

        # Rotate into the ellipse coordinate system
        xp = dx * cos_t + dy * sin_t
        yp = -dx * sin_t + dy * cos_t

        r2 = (xp / gamma)**2 + (yp / (q * gamma))**2

        return amplitude * (1.0 + r2)**(-alpha)
class EllipticalGaussianMoffat(Fittable2DModel):
    """
    Sum of an elliptical Gaussian (core), an elliptical Moffat (halo) and a
    constant background. Both components share the center, axis ratio and
    rotation:

        I(x, y) = background
                + amplitude_g * exp(-0.5*((x'/sigma)^2 + (y'/(q*sigma))^2))
                + amplitude_m * (1 + (x'/gamma)^2 + (y'/(q*gamma))^2)^(-alpha)

    where (x', y') are the coordinates relative to (x_0, y_0) rotated by theta
    so that x' is along the major axis.

    Parameters
    ----------
    x_0, y_0 : center (pixel)
    amplitude_g, sigma : Gaussian peak and standard deviation along the major
        axis (pixel)
    amplitude_m, gamma, alpha : Moffat peak, core width along the major axis
        (pixel) and power index
    q : minor/major axis ratio
    theta : rotation of the major axis from the x axis (radian)
    background : constant background
    """
    x_0 = Parameter()
    y_0 = Parameter()

    amplitude_g = Parameter()
    sigma = Parameter()

    amplitude_m = Parameter()
    gamma = Parameter()
    alpha = Parameter()

    q = Parameter()

    theta = Parameter()
    background = Parameter()

    @staticmethod
    def evaluate(
        x, y,
        x_0, y_0,
        amplitude_g, sigma,
        amplitude_m, gamma, alpha,
        q, theta, background
    ):#the parameters are passed in the order they are declared above
        dx = x - x_0
        dy = y - y_0

        cos_theta = np.cos(theta)
        sin_theta = np.sin(theta)

        # Major/minor-axis coordinates
        xp =  dx * cos_theta + dy * sin_theta
        yp = -dx * sin_theta + dy * cos_theta

        # Elliptical Gaussian
        gaussian = amplitude_g * np.exp(
            -0.5 * (
                (xp / sigma)**2 +
                (yp / (q * sigma))**2
            )
        )

        # Elliptical Moffat
        moffat = amplitude_m * (
            1
            + (xp / gamma)**2
            + (yp / (q * gamma))**2
        )**(-alpha)

        return background + gaussian + moffat

def moffat_fwhm(model):
    """
    Calculate the circularized FWHM of a PSF model.

    The half maximum radius along the major axis is found numerically from the
    radial profile (the peak is the sum of the component amplitudes). For
    elliptical models:

        FWHM = sqrt(FWHM_major * FWHM_minor) = FWHM_major * sqrt(q)

    Supported models (identified by their parameter names):
        Circular Moffat (astropy Moffat2D):
            amplitude, gamma, alpha
        Elliptical Moffat (EllipticalMoffat2D):
            amplitude, gamma, alpha, q
        Elliptical Gaussian + Moffat (EllipticalGaussianMoffat):
            amplitude_g, sigma, amplitude_m, gamma, alpha, q

    The background, center and rotation do not affect the result.

    Parameters
    ----------
    model : astropy model
        A fitted model, e.g., from moffat_fit().

    Returns
    -------
    float
        The FWHM in pixels.

    Raises
    ------
    TypeError
        For an unsupported model.
    """

    names = model.param_names

    # ---------------------------------------------------------
    # Gaussian + Moffat
    # ---------------------------------------------------------
    if all(name in names for name in (
        "amplitude_g",
        "sigma",
        "amplitude_m",
        "gamma",
        "alpha",
    )):

        A_g = model.amplitude_g.value
        sigma = model.sigma.value

        A_m = model.amplitude_m.value
        gamma = model.gamma.value
        alpha = model.alpha.value

        q = model.q.value if "q" in names else 1.0

        peak = A_g + A_m

        def profile(r):
            gaussian = A_g * np.exp(
                -0.5 * (r / sigma)**2
            )

            moffat = A_m * (
                1 + (r / gamma)**2
            )**(-alpha)

            return gaussian + moffat

    # ---------------------------------------------------------
    # Moffat
    # ---------------------------------------------------------
    elif all(name in names for name in (
        "amplitude",
        "gamma",
        "alpha",
    )):

        A = model.amplitude.value
        gamma = model.gamma.value
        alpha = model.alpha.value

        q = model.q.value if "q" in names else 1.0

        peak = A

        def profile(r):
            return A * (
                1 + (r / gamma)**2
            )**(-alpha)

    else:
        raise TypeError(
            "Unsupported model. Expected a circular/elliptical "
            "Moffat or Gaussian + Moffat model."
        )

    # ---------------------------------------------------------
    # Find half-maximum radius along major axis
    # ---------------------------------------------------------

    half = peak / 2

    # Automatically find an upper bracket
    r_hi = 1.0

    while profile(r_hi) > half:
        r_hi *= 2

        if r_hi > 1e10:
            raise RuntimeError(
                "Could not bracket the half-maximum."
            )

    r_half = brentq(
        lambda r: profile(r) - half,
        0,
        r_hi,
    )

    fwhm_major = 2 * r_half

    # Circularized FWHM
    return fwhm_major * np.sqrt(q)
      
def moffat_slit_width(model, fraction=0.8):
    """
    Return the width of an infinitely long slit, centered on the PSF, that
    encloses `fraction` of the total PSF energy.

    The slit is aligned with the PSF major axis, so the width is along the
    minor axis. It is solved from the analytic slit enclosed energy of each
    component (a regularized incomplete beta function for the Moffat, erf for
    the Gaussian, weighted by their flux), in log(width) for robustness.

    Supported models are the same as for moffat_fwhm(). The background is not
    included.

    Parameters
    ----------
    model : astropy model
        A fitted model, e.g., from moffat_fit().
    fraction : float
        Enclosed energy fraction, in (0, 1).

    Returns
    -------
    float
        The slit width in pixels.

    Raises
    ------
    ValueError
        If fraction is outside (0, 1), alpha<=1 (infinite flux), or the total
        flux is not positive.
    TypeError
        For an unsupported model.
    RuntimeError
        If the width cannot be bracketed.
    """

    if not 0 < fraction < 1:
        raise ValueError("fraction must be between 0 and 1")

    names = model.param_names

    # ---------------------------------------------------------
    # Moffat EEF for an infinitely long slit
    # ---------------------------------------------------------

    def moffat_eef(log_t, alpha):
        """
        t = W / (2 q gamma)

        EEF = 1 - I_s(alpha-1, 1/2)

        where
            s = 1 / (1 + t^2)

        This form is numerically more stable as alpha -> 1.
        """
        log_s = -np.logaddexp(0.0, 2.0 * log_t)
        s = np.exp(log_s)

        return 1.0 - betainc(
            alpha - 1.0,
            0.5,
            s,
        )

    # ---------------------------------------------------------
    # Circular / elliptical Moffat
    # ---------------------------------------------------------

    if all(p in names for p in (
        "amplitude",
        "gamma",
        "alpha",
    )):

        gamma_m = model.gamma.value
        alpha = model.alpha.value

        q = model.q.value if "q" in names else 1.0

        if alpha <= 1:
            raise ValueError(
                f"alpha={alpha} <= 1. "
                "Moffat total flux is infinite."
            )

        def eef_log_width(log_w):

            log_t = (
                log_w
                - np.log(2.0 * q * gamma_m)
            )

            return moffat_eef(
                log_t,
                alpha,
            )

        scale = 2.0 * q * gamma_m

    # ---------------------------------------------------------
    # Gaussian + Moffat
    # ---------------------------------------------------------

    elif all(p in names for p in (
        "amplitude_g",
        "sigma",
        "amplitude_m",
        "gamma",
        "alpha",
    )):

        A_g = model.amplitude_g.value
        sigma = model.sigma.value

        A_m = model.amplitude_m.value
        gamma_m = model.gamma.value
        alpha = model.alpha.value

        q = model.q.value if "q" in names else 1.0

        if alpha <= 1:
            raise ValueError(
                f"alpha={alpha} <= 1. "
                "Moffat total flux is infinite."
            )

        # Integrated 2-D flux of each component
        flux_g = (
            2.0 * np.pi
            * A_g
            * sigma**2
            * q
        )

        flux_m = (
            np.pi
            * A_m
            * gamma_m**2
            * q
            / (alpha - 1.0)
        )

        flux_total = flux_g + flux_m

        if flux_total <= 0:
            raise ValueError(
                "Total PSF flux must be positive."
            )

        weight_g = flux_g / flux_total
        weight_m = flux_m / flux_total

        def eef_log_width(log_w):

            width = np.exp(log_w)

            # Gaussian slit EEF
            eef_g = erf(
                width
                / (
                    2.0
                    * np.sqrt(2.0)
                    * q
                    * sigma
                )
            )

            # Moffat slit EEF
            log_t = (
                log_w
                - np.log(2.0 * q * gamma_m)
            )

            eef_m = moffat_eef(
                log_t,
                alpha,
            )

            return (
                weight_g * eef_g
                + weight_m * eef_m
            )

        scale = 2.0 * q * max(
            sigma,
            gamma_m,
        )

    else:
        raise TypeError(
            "Unsupported model."
        )

    # ---------------------------------------------------------
    # Solve EEF(W) = fraction in log(W)
    # ---------------------------------------------------------

    log_w_lo = np.log(scale) - 10.0
    log_w_hi = np.log(scale)

    for _ in range(1000):

        if eef_log_width(log_w_hi) >= fraction:
            break

        log_w_hi += np.log(2.0)

    else:
        raise RuntimeError(
            f"Could not bracket fraction={fraction}."
        )

    log_w = brentq(
        lambda log_w:
            eef_log_width(log_w) - fraction,
        log_w_lo,
        log_w_hi,
    )

    return np.exp(log_w)
def moffat_flux(model):
    """
    Total flux of a fitted PSF model, integrated analytically to infinity.

    Moffat: pi*amplitude*gamma^2*q/(alpha-1). Gaussian: 2*pi*amplitude_g*sigma^2*q.
    Supported models are the same as for moffat_fwhm(). The background is not
    included.

    Parameters
    ----------
    model : astropy model
        A fitted model, e.g., from moffat_fit().

    Returns
    -------
    float
        The total flux in the units of the image times pixel^2.

    Raises
    ------
    ValueError
        If alpha<=1 (infinite flux).
    """
    names = model.param_names
    q = model.q.value if "q" in names else 1.0
    alpha = model.alpha.value
    if alpha <= 1:
        raise ValueError(f"alpha={alpha} <= 1. Moffat total flux is infinite.")
    if "amplitude_g" in names:
        return (2.0 * np.pi * model.amplitude_g.value * model.sigma.value**2 * q
            + np.pi * model.amplitude_m.value * model.gamma.value**2 * q / (alpha - 1.0))
    else:
        return np.pi * model.amplitude.value * model.gamma.value**2 * q / (alpha - 1.0)
def moffat_square_width(model, fraction=0.8):
    """
    Return the width of the square, aligned with the image axes and centered
    on the PSF, that encloses `fraction` of the total PSF energy.

    The enclosed energy is integrated numerically (dblquad) with the
    background set to 0 and normalized by moffat_flux(). The width is solved
    with brentq to a tolerance of 1e-4 times the larger of gamma and sigma.

    Supported models are the same as for moffat_flux().

    Parameters
    ----------
    model : astropy model
        A fitted model, e.g., from moffat_fit().
    fraction : float
        Enclosed energy fraction, in (0, 1).

    Returns
    -------
    float
        The square width in pixels.

    Raises
    ------
    ValueError
        If fraction is outside (0, 1) or alpha<=1.
    RuntimeError
        If the width cannot be bracketed.
    """
    if not 0 < fraction < 1:
        raise ValueError("fraction must be between 0 and 1")
    names = model.param_names
    params = [getattr(model, name).value for name in names]
    if "background" in names:
        params[names.index("background")] = 0
    x_0 = model.x_0.value
    y_0 = model.y_0.value
    total = moffat_flux(model)
    scale = model.gamma.value
    if "sigma" in names:
        scale = max(scale, model.sigma.value)

    def ee(width):
        half = width / 2
        num, _ = dblquad(
            lambda y, x: model.evaluate(x + x_0, y + y_0, *params),
            -half, half, -half, half,
        )
        return num / total

    w_hi = 2 * scale
    for _ in range(100):
        if ee(w_hi) >= fraction:
            break
        w_hi *= 2
    else:
        raise RuntimeError(f"Could not bracket fraction={fraction}.")
    return brentq(lambda w: ee(w) - fraction, 0, w_hi, xtol=1e-4 * scale)
def moffat_fit(img, alpha=None, name=None, shape=1):
    """
    Fit a Moffat model to a PSF image.

    The image is first cropped with auto_crop_roi() to speed up the fit. The
    model is fitted with bounded least squares (TRFLSQFitter), with alpha
    bounded to [1.5, 20]. A message is printed if the fit did not converge,
    the relative residual sum((img-model)^2)/sum(img^2) exceeds 0.05, or
    alpha approaches 1.

    Parameters
    ----------
    img : 2-D array
        The PSF image, indexed as img[y, x].
    alpha : float, optional
        Initial alpha for shape 0 and 1, and the fixed alpha for shape 2.
        Defaults to 3, 2.5 and 2 for shape 0, 1 and 2 respectively.
    name : str, optional
        Name, e.g. the file name, printed when the fit is not good.
    shape : int
        The model:
        0: circular Moffat (astropy Moffat2D),
        1: elliptical Moffat (EllipticalMoffat2D),
        2: elliptical Gaussian + Moffat (EllipticalGaussianMoffat) with alpha
           fixed.

    Returns
    -------
    astropy model
        The fitted model, with x_0 and y_0 in the pixel coordinates of img.
    """
    if True: #speed up
        sub, (xoff, yoff) = auto_crop_roi(img)
    else:
        sub=img
        xoff=0
        yoff=0
    ny, nx = sub.shape
    y, x = np.mgrid[:ny, :nx]

    # background
    #B0 = np.percentile(sub, 10)
    #B0=0
    # center (local)
    iy, ix = np.unravel_index(np.argmax(sub), sub.shape)
    if alpha is None:
        alpha=(3, 2.5, 2)[shape]
    if shape==0: #axial symmetric
        model = Moffat2D(
            amplitude=sub.max() ,#- B0,
            x_0=ix,
            y_0=iy,
            gamma=min(nx, ny) / 4,
            alpha=alpha
        ) #+ Const2D(amplitude=B0)
    elif shape==1: #elliptical
        model = EllipticalMoffat2D(
        amplitude=np.max(sub),
        x_0=ix,
        y_0=iy,
        gamma=3.0,
        q=0.8,
        alpha=alpha,
        theta=0.0,
    )
    elif shape==2: #Elliptical moffat + ellitical Gaussian
        model = EllipticalGaussianMoffat(
            x_0=ix,
            y_0=iy,
            #for Gaussian
            amplitude_g=np.max(sub)/2,
            sigma=2,
            #for Moffat
            amplitude_m=np.max(sub)/2,
            gamma=5,
            alpha=alpha,
            #Shared ellipticity. q is minor/major ratio
            q=0.8,
            theta=0,
            background=0,
        )
        model.alpha.fixed = True
    # bounded optimization
    model.alpha.bounds = (1.5, 20) #below 1 not integratable, >>10 degenerate with gamma
    fitter = TRFLSQFitter()
    #weights=(sub/np.max(sub))
    #weights[weights<.01]=0
    fit = fitter(model, x, y, sub)#, weights=weights)
    ierr= fitter.fit_info["status"]<1 #least_squares status: -1 or 0 is failure
    #Sanity check results
    model_img=fit(x,y)
    diff=np.sum((sub-model_img)**2)/np.sum(sub**2)
    if ierr or diff>0.05 or fit.alpha.value<=1+2e-7:
        print(f"Fitting is not good: {name}, diff={diff:.4g}, alpha={fit.alpha.value:.4g}, gamma={fit.gamma.value:.4g}")
        if ierr:
            print("nfev:", fitter.fit_info["nfev"])
            print("message:", fitter.fit_info["message"])
    
    # shift back to global coords
    fit.x_0.value += xoff
    fit.y_0.value += yoff
    
    return fit
