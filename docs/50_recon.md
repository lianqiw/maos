Reconstruction {#reconstruction}
======

# Tomography {#sect-tomography}

## The minimum variance estimate

Tomography estimates the turbulence OPD \f$x=(x_1,\dots,x_n)\f$ on the grids
of the reconstruction layers (`recon->xloc`) from the gradients \f$g\f$ of the
wavefront sensors. With \f$G\f$ the ray tracing from the layers to the
subapertures followed by the gradient operator (`recon->GX`), \f$C_n\f$ the
noise covariance of the gradients (the NEA, `recon->saneai` is
\f$C_n^{-1}\f$), and \f$C_x\f$ the covariance of the turbulence, the minimum
variance estimate minimizes

\f[
	(g-Gx)^T C_n^{-1}(g-Gx)+x^T C_x^{-1} x,
\f]

which gives the normal equation solved by CG, Cholesky, or the MVM
(`recon->RL` on the left, `recon->RR` on the right):

\f[
	\left(G^T C_n^{-1} G + s\,R\right)\hat{x}=G^T C_n^{-1} g,
\f]

where \f$R\approx C_x^{-1}\f$ is the *regularization* and
\f$s=\f$ `tomo.cxxscale` (1 by default; both terms are also scaled by
`TOMOSCALE`, a constant that keeps the numbers in the range of single
precision). The layers are independent, so \f$R\f$ is block diagonal, one
block \f$R_i\f$ per layer. The regularization matters most for what the
measurements do not determine, or determine with a lot of noise: the
turbulence outside of the beams of the guide stars, the layer heights between
which the guide stars do not separate, and the tip/tilt and other low order
modes, to which the laser guide stars are blind.

The turbulence of layer \f$i\f$ has the Fried parameter
\f$r_{0,i}=r_0 w_i^{-3/5}\f$ at 0.5 µm, where \f$w_i\f$ is its weight in the
profile of the reconstruction (`atmr.wt`, clipped to at least `tomo.minwt` and
normalized, or the estimate of the Cn² estimation with `cn2.tomo`). The phase
structure function is \f$D(r)=6.88\,(r/r_{0,i})^{5/3}\f$ and the PSD of the
OPD (in m² m²) for the von Karman spectrum with the outer scale \f$L_0\f$ is

\f[
	\Phi_i(f)=0.0229\,r_{0,i}^{-5/3}\left(\frac{\lambda}{2\pi}\right)^2
	\left(f^2+L_0^{-2}\right)^{-11/6},\quad \lambda=0.5\,\mu m.
\f]

`tomo.cxxalg` selects one of three regularizations.

## Biharmonic (`tomo.cxxalg=biharmonic`, the default)

The Laplacian of Kolmogorov turbulence has the PSD
\f$\propto f^4 f^{-11/3}=f^{1/3}\f$, which is nearly white. So the turbulence
is approximately whitened by a scaled Laplacian \f$L_i\f$, and

\f[
	R_i=L_i^T L_i,\qquad (L_i x)_j = c_i\left(\frac{1}{4}\sum_{k\in
	\mathrm{nbr}(j)}x_k-x_j\right),
\f]

with the 4 nearest neighbors on the grid. The coefficient \f$c_i\f$ makes
\f$L_i x\f$ of unit variance: for the coefficients \f$a\f$ of the stencil,
which add up to zero, the variance is
\f$-\frac{1}{2}\sum_{jk}a_ja_kD(r_{jk})=D(\Delta)-\frac{1}{4}D(\sqrt{2}\Delta)-\frac{1}{8}D(2\Delta)\f$
for the grid spacing \f$\Delta\f$, so

\f[
	c_i^{-2}=\left(\frac{\lambda}{2\pi}\right)^2 3.44
	\left(\frac{\Delta}{r_{0,i}}\right)^{5/3}\left(2-2^{-1/3}-2^{-1/6}\right)
\f]

(`laplacian_coef()` in `aos/laplacian.c`). At the edge of the grid, where a
neighbor is missing, the opposite neighbor gets the weight 1/2 and the
coefficient is computed in the same way for that stencil. \f$R_i\f$ is a sparse
matrix, which can be assembled (`tomo.assemble=1`), and is the only
regularization implemented in GPU.

The Laplacian of a plane is zero, so the piston, tip, and tilt of a layer are
not regularized in the interior of the grid; at the edge, the one sided stencil
gives a small penalty, the slope times half the grid spacing. Piston is not
determined at all; CG handles it, and `tomo.piston_cr` adds a small penalty
(`recon->ZZT`) at the center of each layer.

## Inverse PSD (`tomo.cxxalg=invpsd`)

The OPD of a layer is embedded (operator \f$E\f$, zero outside of the points of
the layer, `cembed_locstat()`; the identity with `tomo.square=1`) in its map of
\f$N_x\times N_y\f$ points, and the inverse covariance of a field that is
periodic on the map is applied in the Fourier domain. The grid samples the
turbulence, so the frequencies beyond the Nyquist frequency \f$1/(2\Delta)\f$
are aliased: the PSD of the samples is the sum over the aliases,

\f[
	\tilde\Phi_i(\mathbf{f})=\sum_{\mathbf{m}}\Phi_i\left(\mathbf{f}+\frac{\mathbf{m}}{\Delta}\right),
\f]

about twice \f$\Phi_i\f$ near the Nyquist frequency (summed for
\f$|m_x|,|m_y|\le 6\f$, `TURBREG_NALIAS`). The DFT coefficients \f$X_k\f$
of the samples are uncorrelated, with
\f$E|X_k|^2=N_xN_y\tilde\Phi_i(f_k)/\Delta^2\f$, so

\f[
	R_i x=E^T \mathcal{F}^{-1}\left[W_i\cdot\mathcal{F}[Ex]\right],\qquad
	W_i(f_k)=\frac{\Delta^2}{N_xN_y\,\tilde\Phi_i(f_k)},
\f]

with the unnormalized DFT pair \f$\mathcal{F}\f$ and \f$\mathcal{F}^{-1}\f$
(`cfft2()` forward and backward, without the \f$1/(N_xN_y)\f$), and
\f$W_i(0)=0\f$ (`invpsd_layers()`, `invpsd_apply()` in `aos/turbreg.c`). The
weight grows as \f$f^{11/3}\f$, slightly slower than the \f$f^4\f$ of the
biharmonic, and follows the outer scale at low frequencies. Without the
aliases, the weight is up to twice too large at the high frequencies, which
regularizes too strongly (5 nm worse at D=30 m, below). The fractal uses the
covariance of the points directly (`turbcov()`), which includes the aliasing,
and the biharmonic the variance of its stencil of points.

## Fractal (`tomo.cxxalg=fractal`)

The fractal method makes a turbulence screen from white noise \f$w\f$ of unit
variance, \f$\phi=Fw\f$, on a square of \f$(n_0-1)2^m+1\f$ points
(\f$n_0=\f$ `tomo.ninit`): the \f$n_0\times n_0\f$ coarse points from the
factor \f$K\f$ of their von Karman covariance (\f$KK^T\f$), then, level by
level, each new point at the center of a square, a diamond, or at the edge
(triangle) of the coarser points as the weighted sum of these points plus
noise, with the weights and the noise from the covariance. \f$F\f$ is
triangular and applied in place in \f$O(N)\f$ operations, and so is its
inverse. The covariance is \f$C\approx FF^T\f$, so

\f[
	R_i x=E^T F_i^{-T}F_i^{-1} E x
\f]

(`fractal_inv()` and `fractal_inv_trans()` in `aos/fractal_do.c`,
`fractal_apply()` in `aos/turbreg.c`), with the OPD embedded in the square
(zero outside of the points of the layer). The interpolated points are not
computed from all of their neighbors, so the fractal screens have less high
frequency power than the von Karman spectrum.

## Piston, tip, and tilt of the inverse PSD and the fractal

Both the inverse PSD and the fractal regularize the OPD embedded in a larger
grid that is zero outside of the points of the layer (or, with
`tomo.square=1`, periodic for the inverse PSD). A tilted layer
\f$x_i=a\mathbf{1}+b\mathbf{x}+c\mathbf{y}\f$ then has a jump at the edge of its points (or where the grid
wraps) as large as the tilt across the layer, which the high pass weight
(\f$f^{11/3}\f$) penalizes heavily. The turbulence statistics do not call for
that penalty: a layer that is a part of a larger turbulence screen has the jump
only because of the embedding. The laser guide stars do not measure tip/tilt,
and only a few, often faint, natural guide stars do, so this penalty dominates
the estimate of the tip/tilt of each layer and pulls it to zero. No choice of
`tomo.cxxscale` helps: in the MCAO test below, the tip/tilt error at D=5 m is
about 87 nm even with `tomo.cxxscale=0.1`, against 44 nm for the biharmonic.

The piston, tip, and tilt of each layer are therefore removed from the input
and the output of both:

\f[
	R_i \leftarrow Q_i R_i Q_i,\qquad Q_i=I-Z_i\left(Z_i^TZ_i\right)^{-1}Z_i^T,
	\qquad Z_i=\left[\mathbf{1},\ \mathbf{x},\ \mathbf{y}\right],
\f]

where \f$\mathbf{x}\f$ and \f$\mathbf{y}\f$ are the coordinates of the points
of the layer (`turbreg_apply_ptt()` in `aos/turbreg.c`, with the inverse of
\f$Z_i^TZ_i\f$ computed once by `loc_mcc_ptt()`). \f$Q_i\f$ is a symmetric
projection, so \f$R_i\f$ stays symmetric and positive semidefinite, as the
biharmonic, which also leaves the piston, tip, and tilt of the layers to the
measurements.

## The edge of the grid

The remaining difference to the biharmonic is of the same origin, for all the
modes near the edge. What is applied is the inverse covariance of the larger
field, restricted to the points of the layer, \f$E^TC^{-1}E\f$, while the
minimum variance estimate needs the inverse of the covariance of the points,
\f$(E^TCE)^{-1}\f$, which is smaller near the edges: the larger field is
taken as zero outside of the points, instead of unknown. Points of the grid
outside of the beams of the guide stars are unknowns without measurements, so
the edge moves away from the beams when the grid is larger than the beams:
with a wider guard band (`tomo.guard`, 1 by default) or the full square grid
(`tomo.square=1`). The biharmonic hardly depends on it, so the default guard
band is kept narrow. With the inverse PSD or the fractal, use `tomo.square=1`
or `tomo.guard=4`, which costs more points in the tomography.

The wavefront error (total, tip/tilt, and with piston/tip/tilt removed, in nm)
of an MCAO system with 6 LGS and 3 NGS (`mcao_lgs.conf`
`powfs.astscale=[1 0.5 0.5] recon.split=0 tomo.assemble=1 powfs.dtrat=[2 2 2]`,
500 steps, the last 400 averaged, CPU):

D    | Regularization | `cxxscale` | Before                | With \f$Q_i\f$
-----|----------------|------------|-----------------------|---------------------
5 m  | biharmonic     | 1          | 144.2 / 43.65 / 137.4 |
5 m  | inverse PSD    | 1          | 189.3 / 91.72 / 165.6 | 151.7 / 55.91 / 141.0
5 m  | inverse PSD    | 0.1        | 184.7 / 86.65 / 163.2 |
5 m  | fractal        | 1          | 180.2 / 84.15 / 159.4 | 151.6 / 56.37 / 140.7
10 m | biharmonic     | 1          | 145.7 / 21.47 / 144.1 |
10 m | inverse PSD    | 1          | 150.2 / 26.76 / 147.8 | 151.1 / 26.04 / 148.9
10 m | fractal        | 1          | 149.4 / 27.66 / 146.8 | 150.7 / 26.96 / 148.3

With the biharmonic, the result does not change between `tomo.cxxscale=0.5`
and 1.5, and the inverse PSD and the fractal are best near 1 as well, which
confirms the scaling of the three. (The inverse PSD in this table is without
the aliases; with them, 151.3 / 55.64 / 140.7 at D=5 m and 150.6 / 26.26 /
148.3 at D=10 m.)

At D=30 m (`tmt.conf`, the `LGS MCAO (CG)` case of `maos_check.sh`, 200 steps,
the last 150 averaged, CPU), both the aliases and the edge matter, by about
5 nm each:

Grid              | Biharmonic            | Inverse PSD, no aliases | Inverse PSD           | Fractal
------------------|-----------------------|-------------------------|-----------------------|----------------------
`tomo.guard=1`    | 158.3 / 20.07 / 157.0 | 168.8 / 24.64 / 167.0   | 165.1 / 25.14 / 163.2 | 170.6 / 30.16 / 167.9
`tomo.guard=4`    | 158.6 / 20.38 / 157.3 | 164.7 / 23.59 / 163.0   | 159.9 / 20.85 / 158.5 |
`tomo.square=1`   | 159.8 / 21.87 / 158.3 | 164.0 / 23.48 / 162.3   | 158.8 / 19.03 / 157.7 | 163.7 / 23.16 / 162.1

The fractal remains about 4 nm worse; its screens have less high frequency power
than the turbulence, so its inverse regularizes the high frequencies too
strongly.
