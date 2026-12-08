#!/usr/bin/env python3
"""Shack-Hartmann and pyramid wavefront sensors, science evaluation, and reconstruction on CPU or GPU from Python.

The classes build the WFS from a few parameters with the MAOS lib routines in
aolib.so (through libaos.py) and compute the subaperture images and gradients
with the CPU routines (gpu=None) or the GPU handles of lib/wfs_gpu.h (gpu=index
of the CUDA device; aolib.so must be compiled with CUDA). Evl evaluates the
wavefront error and PSF of OPDs on an aperture in the same way (lib/evl_gpu.h),
and Atm makes the OPD of moving turbulence layers (lib/atm_gpu.h). Tomo estimates
the turbulence layers from the gradients of several WFS (minimum variance
tomography) and Fit the DM commands that fit the layers, Moao those of a MOAO DM in
each direction (lib/recon_gpu.h); Tomo.mvm() assembles the control matrix.
The GPU keeps the data, work arrays, and FFT plans between calls; pass several
frames at once to reduce the overhead of copying. The GPU computes in single
precision.

Example:
    from maos_wfs import SHWFS, PWFS
    wfs=SHWFS(order=20, D=10, pixtheta=1, pixpsa=8, wvl=[0.7e-6], siglev=1000, gpu=0)
    opd=...                       #(nframe, wfs.nopd), OPD (m) on wfs.loc
    ints=wfs.ints(opd)            #(nframe, nsa, pixpsa, pixpsa)
    grad=wfs.grad(ints, algo='mf')#(nframe, 2*nsa), x then y (radian)
    py=PWFS(order=30, D=8, wvl=[0.8e-6], siglev=1000, gpu=0)
    grad=py.grad(py.ints(opd))    #opd: (nframe, py.nopd) on py.loc
    atm=Atm(r0=0.15, ht=[0, 5e3], wt=[0.7, 0.3], ws=[10, 20], wdir=[0, 1], gpu=0)
    evl=Evl(D=10, wvl=[1.65e-6], psfsize=[64], gpu=0)
    opd=atm.opd(evl.loc, nframe=100, dt=1e-3)  #(100, evl.nopd)
    rms, ptt=evl.wfe(opd)         #opd: (nframe, evl.nopd) on evl.loc; PR, TT, PTTR variance (m^2)
    psf=evl.psf(opd)              #list of the PSF of each wavelength, summed over frames
    tomo=Tomo(D=4, dsa=0.5, ht=[0, 6e3], wt=[0.7, 0.3], r0=0.2, thetax=[0], thetay=[0], hs=[np.inf], nea=[1e-12])
    layers=tomo.reconstruct(grad) #grad: list of the gradients of each WFS on tomo.saloc
    fit=Fit(tomo.xloc, aloc=[aloc], aht=[0], D=4)
    cmd=fit.solve(layers)         #list of the commands of each DM on aloc

Requires numpy and libaos (MAOS_AOLIB set to the full path of aolib.so).
"""
import ctypes
import numpy as np
import libaos as aos

AS2RAD=np.pi/180/3600

def _is_dev(x):
    '''Whether x is a GPU array (__cuda_array_interface__, e.g., CuPy or PyTorch on CUDA).'''
    return hasattr(x, '__cuda_array_interface__')

def _dev_check(x, shape, name):
    '''Check that GPU array x is C contiguous with the shape and the floating point type of the GPU code.'''
    cai=x.__cuda_array_interface__
    itemsize=aos.lib.gpu_real_size()
    if tuple(cai['shape'])!=tuple(shape):
        raise ValueError(f'{name} should have shape {tuple(shape)}, but has {tuple(cai["shape"])}')
    if cai['typestr'][1:]!=f'f{itemsize}':
        raise ValueError(f'{name} should be float{8*itemsize} (the GPU type), but is {cai["typestr"]}')
    strides=cai.get('strides')
    if strides is not None and tuple(strides)!=tuple(itemsize*int(np.prod(shape[i+1:])) for i in range(len(shape))):
        raise ValueError(f'{name} should be C contiguous')

def _dev_zeros(like, shape):
    '''GPU array of zeros of the GPU floating point type, from the library of like (CuPy or PyTorch).'''
    itemsize=aos.lib.gpu_real_size()
    mod=type(like).__module__.split('.')[0]
    if mod=='cupy':
        import cupy
        return cupy.zeros(shape, dtype=np.float32 if itemsize==4 else np.float64)
    if mod=='torch':
        import torch
        return torch.zeros(shape, dtype=torch.float32 if itemsize==4 else torch.float64, device=like.device)
    raise TypeError('Pass out= for GPU arrays that are not from CuPy or PyTorch')

def _cell(arrs):
    '''1-d object array (C cell) of the arrays. np.array(list, dtype=object) would
    make a multi-dimensional array of numbers when the arrays have the same shape.'''
    out=np.empty(len(arrs), dtype=object)
    for i, a in enumerate(arrs):
        out[i]=a
    return out

def _frames(opd, nopd):
    '''OPD as a C contiguous (nframe, nopd) array and whether a single frame was given.'''
    opd=np.ascontiguousarray(opd, dtype=np.double)
    single=opd.ndim==1
    opd=opd.reshape(-1, nopd) if opd.size%nopd==0 else None
    if opd is None:
        raise ValueError(f'opd should have {nopd} points per frame')
    return opd, single

class SHWFS:
    '''Shack-Hartmann WFS with order x order square subapertures, for a natural guide star or, with llt, a laser
    guide star (LGS) elongated by the sodium layer.

    Args:
        order: number of subapertures across the aperture.
        D: aperture diameter (m). The amplitude is 1 inside it (and outside Din).
        pixtheta: pixel size (arcsec).
        pixpsa: number of pixels per subaperture along each side (along y, azimuthal, with radpix).
        wvl: wavelengths (m).
        wvlwts: fraction of the photons in each wavelength (default: equal).
        siglev: photons per frame of a fully illuminated subaperture.
        nx: OPD points per subaperture along each side.
        Din: diameter of the central obscuration (m).
        saat: subapertures with relative area below it are dropped.
        pixblur: pixel blur (fraction of the pixel size).
        notf: OTF size (0: from the field of view).
        llt: None for a natural guide star, or a dict for a laser guide star with
            ox, oy: launch location (m) of the laser launch telescope (LLT) relative to the aperture center;
            sodium: sodium profile, (1+ncol, nh) array of the range (m) and the density of each column, which
                should sum to 1 (the signal level is scaled otherwise; default: a Gaussian layer of 10 km FWHM at
                hs); col: column to use (fractional to interpolate);
            hs: range (m) of the sodium layer for the focus (default 90e3); htel: telescope altitude (m); za: zenith
            angle (radian); d: LLT diameter (m, default 0.4); widthp: Gaussian beam diameter as a fraction of d
            (default 0.6); focus: LLT focus error (nm rms); uplink: include the diffraction of the uplink beam (True).
        radpix: number of radial pixels (0: x/y pixels). Radial pixels are aligned with the elongation (needs llt).
        rne: read out noise (electron) per pixel per frame.
        bkgrnd: background (photon) per pixel per frame; it is removed from the images after the noise.
        seed: seed of the noise. None: the images are noise free.
        r0, L0: Fried parameter (m, at 0.5 micron) and outer scale (m) of the turbulence that blurs the model images
            of the matched filter and correlation. None: no turbulence.
        opdbias: OPD (m) on loc included in the model images, e.g., the non-common path aberration (NCPA) of the WFS,
            as maos does with powfs.ncpa_method=2. Include it also in the OPD given to ints().
        pixoffx, pixoffy: offset (pixel) of the image of each subaperture along x and y (radial and azimuthal with
            radpix), e.g., from the lenslet or detector misregistration.
        qe: quantum efficiency of each pixel, (pixpsa, pixpsax) array.
        bkgrndc: background per pixel per frame removed (default: bkgrnd).
        bkgrnd2, bkgrnd2c: background image of each subaperture, and the one removed, (nsa, pixpsa, pixpsax) arrays.
        gpu: CUDA device index, or None for CPU.
    '''
    def __init__(self, order, D, pixtheta, pixpsa, wvl, wvlwts=None, siglev=1000, nx=16, Din=0, saat=0.3,
                 pixblur=0.3, notf=0, llt=None, radpix=0, rne=0, bkgrnd=0, seed=None, r0=None, L0=30, opdbias=None,
                 pixoffx=None, pixoffy=None, qe=None, bkgrndc=None, bkgrnd2=None, bkgrnd2c=None, gpu=None):
        dsa=D/order
        self.siglev=float(siglev)
        self.r0=float(r0) if r0 is not None else np.inf
        self.L0=float(L0)
        self._radpix=radpix
        self.wvl=np.atleast_1d(np.asarray(wvl, dtype=np.double))
        self.wvlwts=np.full(self.wvl.size, 1/self.wvl.size) if wvlwts is None else np.asarray(wvlwts, dtype=np.double)
        self._lgs=None
        self._etf=None       #ETF of the simulation
        self._etf_model=None #ETF of the model images (the same as _etf unless set_sodium(model=False) changed it)
        self._lenslet=None
        self._det=None
        self._work=None
        self._model=None
        self._rand=None
        self._cu=None
        #subapertures, amplitude, and area, dropping those below saat (lib/shwfs.c)
        lenslet, saloc, loc, amp, saa=aos.shwfs_lenslet_new({'order':order, 'D':D, 'din':Din, 'dx':dsa/nx,
            'saat':saat, 'reduce':1})
        self._lenslet=lenslet
        self.saloc=np.array(saloc)  #(2, nsa): lower left corner of the subapertures (m)
        self.loc=np.array(loc)      #(2, nopd): x, y of the OPD points (m)
        self.amp=np.array(amp[0]).ravel()
        self.saa=np.array(saa[0]).ravel()
        self.nsa=self.saa.size
        self.nopd=self.amp.size
        self.opdbias=None if opdbias is None else np.ascontiguousarray(opdbias, dtype=np.double).reshape(self.nopd)
        self.pixpsax=radpix if radpix else pixpsa
        self.pixpsay=pixpsa
        self.pixpsa=pixpsa
        pts=ctypes.c_void_p(lenslet.contents.pts) #a C pointer field reads as int: keep it a pointer
        uplink=None
        self._uplink_opd=None
        self.illt=0
        if llt is not None:
            llt=dict(llt)
            self.hs=float(llt.get('hs', 90e3))
            ox=np.atleast_1d(np.asarray(llt.get('ox', 0.), dtype=np.double))
            oy=np.atleast_1d(np.asarray(llt.get('oy', 0.), dtype=np.double))
            self._lgs=aos.shwfs_lgs_new({'saloc':self.saloc, 'dsa':dsa, 'dx':dsa/nx, 'ox':ox, 'oy':oy,
                'd':float(llt.get('d', 0.4)), 'widthp':float(llt.get('widthp', 0.6)), 'wvl':float(self.wvl[0]),
                'focus':float(llt.get('focus', 0.))})
            if llt.get('uplink', True):
                uplink=ctypes.c_void_p(self._lgs.contents.llt)
                self._uplink_opd=np.zeros(ctypes.cast(uplink, ctypes.POINTER(aos.beam_t)).contents.loc.contents.nloc)
        elif radpix:
            raise ValueError('radpix needs llt')
        def sa_images(a, name): #(nsa, pixpsa, pixpsax) array as a cell of the image of each subaperture
            if a is None:
                return None
            a=np.asarray(a, dtype=np.double)
            if a.shape!=(self.nsa, self.pixpsay, self.pixpsax):
                raise ValueError(f'{name} should be ({self.nsa}, {self.pixpsay}, {self.pixpsax})')
            return _cell(list(a))
        def sa_values(a): #a value for each subaperture
            return None if a is None else np.ascontiguousarray(np.broadcast_to(np.asarray(a, dtype=np.double), (self.nsa,)))
        self._detin=dict(pixoffx=sa_values(pixoffx), pixoffy=sa_values(pixoffy),
            qe=None if qe is None else np.ascontiguousarray(qe, dtype=np.double).reshape(self.pixpsay, self.pixpsax),
            bkgrnd2=sa_images(bkgrnd2, 'bkgrnd2'), bkgrnd2c=sa_images(bkgrnd2c, 'bkgrnd2c')) #kept for the C detector
        self._det=aos.shwfs_det_new(dict({'pts':pts, 'wvl':self.wvl, 'pixpsax':self.pixpsax, 'pixpsay':self.pixpsay,
            'pixthetax':pixtheta*AS2RAD, 'pixthetay':pixtheta*AS2RAD, 'pixblur':pixblur, 'notf':notf,
            'rne':float(rne), 'bkgrnd':float(bkgrnd), 'bkgrndc':float(bkgrnd if bkgrndc is None else bkgrndc),
            'srot':self._lgs.contents.srot if (radpix and self._lgs) else None}, **self._detin))
        if llt is not None:
            self._llt=llt
            self.set_sodium(llt.get('sodium'), llt.get('col', 0), model=True, sim=True, gpu=False)
        if gpu is not None:
            self._cu=aos.gpu_shwfs_new(lenslet, self._det, uplink, self.amp, self.illt, gpu)
            if not self._cu:
                raise RuntimeError('gpu_shwfs_new failed (aolib.so without CUDA or invalid gpu)')
            if self._etf:
                aos.gpu_shwfs_set_etf(self._cu, self._etf, None, self.illt)
            if seed is not None:
                aos.gpu_shwfs_noise(self._cu, int(seed))
        elif seed is not None: #noise on CPU as maos adds it (shwfs_det_noise())
            self._rand=aos.rand_new(int(seed))

    def set_sodium(self, sodium=None, col=0, model=False, sim=True, gpu=True):
        '''Set the sodium profile of the laser guide star (the ETF), e.g., as it evolves or as fitted.

        Args:
            sodium: (1+ncol, nh) array of the range (m) and the density of each column (default: a Gaussian layer
                of 10 km FWHM at hs).
            col: column to use; fractional to interpolate between two.
            model: use it for the model images of the matched filter and correlation, which are then remade at
                their next use (as maos updates them from the sodium profile).
            sim: use it for the images of ints() (the actual profile). The attributes sodium and sodium_col hold it.
        '''
        if self._lgs is None:
            raise ValueError('set_sodium needs llt')
        if not (sim or model):
            return
        llt=self._llt
        if sodium is None: #Gaussian layer of 10 km FWHM at hs
            h=np.linspace(self.hs-15e3, self.hs+15e3, 301)
            prof=np.exp(-4*np.log(2)*((h-self.hs)/10e3)**2)
            sodium=np.stack([h, prof/prof.sum()])
        sodium=np.ascontiguousarray(sodium, dtype=np.double)
        etf=aos.shwfs_lgs_etf(self._lgs, ctypes.c_void_p(self._det.contents.dtf), _cell([sodium]), float(col),
            self.hs, float(llt.get('htel', 0)), float(llt.get('za', 0)), 0)
        old=(self._etf, self._etf_model)
        if sim:
            self._etf=etf
            self.sodium=sodium #the profile in use, and its column
            self.sodium_col=float(col)
            self._sodium=_cell([sodium])
        if model or self._etf_model is None:
            self._etf_model=etf
            if self._model is not None:
                aos.shwfs_model_free(self._model)
                self._model=None
        for e in old[0], old[1] if old[1] is not old[0] else None: #free those no longer used
            if e is not None and e is not self._etf and e is not self._etf_model:
                aos.etf_free_do(e)
        if sim and gpu and self._cu:
            aos.gpu_shwfs_set_etf(self._cu, self._etf, None, self.illt)

    def ints(self, opd, out=None):
        '''Subaperture images of OPD opd (m) on self.loc, (nopd,) or (nframe, nopd).
        Returns (nframe, nsa, pixpsa, pixpsa), or (nsa, pixpsa, pixpsa) for one frame.
        With gpu, opd may be a GPU array (CuPy, PyTorch); the images are then a GPU array
        (accumulated into out if given) and the data stay in the GPU.'''
        if _is_dev(opd):
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            shape=tuple(opd.__cuda_array_interface__['shape'])
            nframe=shape[0] if len(shape)==2 else 1
            _dev_check(opd, (nframe, self.nopd) if len(shape)==2 else (self.nopd,), 'opd')
            oshape=(nframe, self.nsa, self.pixpsay, self.pixpsax) if len(shape)==2 else (self.nsa, self.pixpsay, self.pixpsax)
            if out is None:
                out=_dev_zeros(opd, oshape)
            _dev_check(out, oshape, 'out')
            #the uplink with a flat OPD (made in C when the pointer is NULL and the size is set)
            nuplink=self._uplink_opd.size if self._uplink_opd is not None else 0
            aos.gpu_shwfs_ints_dev(out, self._cu, opd, None, nuplink, nframe, 0, self.siglev, self.wvlwts)
            return out
        opd, single=_frames(opd, self.nopd)
        nframe=opd.shape[0]
        if self._cu:
            res=aos.gpu_shwfs_ints(self._cu, opd, self._uplink_opd, 0, self.siglev, self.wvlwts)
        else: #all frames at once, with the subapertures and frames shared by the threads
            if self._work is None:
                self._work=aos.shwfs_ints_work_new()
            cfg={'lenslet':self._lenslet, 'amp':self.amp, 'det':self._det, 'etf':self._etf, 'illt':self.illt,
                 'uplink':ctypes.c_void_p(self._lgs.contents.llt) if self._uplink_opd is not None else None,
                 'uplink_opd':self._uplink_opd, 'siglev':self.siglev, 'wvlwts':self.wvlwts}
            res=aos.shwfs_ints_frames(cfg, opd, self._rand, self.illt, self._work)
        res=np.asarray(res).reshape(nframe, self.nsa, self.pixpsay, self.pixpsax)
        return res[0] if single else res

    def _make_model(self):
        '''The model of the images for pixel processing, made by the lib functions that maos uses: the short
        exposure PSFs with the turbulence blur of r0 and L0 (and of the uplink for an LGS, shwfs_model_new()), the
        model images i0 and their derivatives (shwfs_model_i0(), with the ETF), and the matched filter
        (shwfs_model_mtch()), with the defaults of maos (powfs_common.conf).'''
        if self._model is not None:
            return
        det=self._det.contents
        saa=_cell([self.saa])
        uplink=ctypes.c_void_p(self._lgs.contents.llt) if (self._lgs and self._uplink_opd is not None) else None
        self._model=aos.shwfs_model_new({'lenslet':self._lenslet, 'amp':_cell([self.amp]), 'saa':saa,
            'opdbias':None if self.opdbias is None else _cell([self.opdbias]), 'wvl':self.wvl,
            'r0':self.r0, 'L0':self.L0, 'notfx':det.notfx, 'notfy':det.notfy, 'uplink':uplink})
        radgx=1 if self._radpix else 0 #derivatives along radial/azimuthal; the matched filter gives x/y gradients
        aos.shwfs_model_i0(self._model, {'det':self._det, 'etf':self._etf_model, 'saa':saa,
            'srot':self._lgs.contents.srot if radgx else None, 'siglev':np.array([self.siglev]), 'wvlwts':self.wvlwts,
            'i0scale':0, 'shift2center':0 if self._lgs else 1}) #powfs.mtchstc of maos
        self._mtch(radgx)

    def _mtch(self, radgx=0, i0=None, gx=None, gy=None):
        '''Make the matched filter (shwfs_model_mtch()), after replacing the model images with i0, gx, gy (along
        x/y) if given (shwfs_model_set_i0()), e.g., as fitted or measured with dithering.'''
        if i0 is not None:
            self._make_model()
            aos.shwfs_model_set_i0(self._model, i0, gx, gy)
        aos.shwfs_model_mtch(self._model, {'det':self._det, 'siglev':self.siglev, 'sigrecon':0, 'radgx':radgx,
            'mtchcr':0, 'mtchfft':0})

    def fit_sodium(self, i0, niter=1, r0=None, L0=None, dh=500., hmin=80e3, hmax=105e3, svdthres=1e-3,
                   update_model=False):
        '''Fit the sodium profile and the gradients of the subapertures to average images of the laser guide star
        (sodium_fit(), as maos does with powfs.dither=-1).

        Args:
            i0: average images, (nsa, pixpsa, pixpsax), e.g., of many frames, whose blur is that of r0 and L0.
            niter: iterations of fitting the profile and then the gradients (maos uses 1 for the matched filter
                and 3 for CoG).
            r0, L0: turbulence (m) that blurs the model images (default: those given to the class).
            dh, hmin, hmax: sampling and range (m) of the profile.
            svdthres: relative SVD threshold of the least squares fit.
            update_model: replace the model images of the matched filter and correlation with those of the fit
                (the fitted profile at zero gradients), as maos does (phytype_sim2=1).
        Returns:
            sodium: (2, nh) array of the range (m) and the normalized density of the fitted profile, which
                set_sodium() takes.
            grad: (2*nsa,) the fitted gradients (radian, x then y; focus is removed).
        '''
        if self._lgs is None:
            raise ValueError('fit_sodium needs llt')
        r0=self.r0 if r0 is None else float(r0)
        L0=self.L0 if L0 is None else float(L0)
        det=self._det.contents
        saa=_cell([self.saa])
        if getattr(self, '_na_key', None)!=(r0, L0): #short exposure PSFs of the model, kept for the next call
            uplink=ctypes.c_void_p(self._lgs.contents.llt) if self._uplink_opd is not None else None
            self._na_sepsf, _=aos.shwfs_sepsf({'lenslet':self._lenslet, 'amp':_cell([self.amp]), 'saa':saa,
                'opdbias':None if self.opdbias is None else _cell([self.opdbias]), 'wvl':self.wvl, 'r0':r0, 'L0':L0,
                'notfx':det.notfx, 'notfy':det.notfy, 'uplink':uplink})
            self._na_key=(r0, L0)
            if getattr(self, '_na_cache', None):
                aos.sodium_fit_cache_free(self._na_cache)
            self._na_cache=aos.sodium_fit_cache_new()
        i0=np.asarray(i0, dtype=np.double).reshape(self.nsa, self.pixpsay, self.pixpsax)
        llt=self._llt
        cfg={'sepsf':self._na_sepsf, 'dtf':ctypes.c_void_p(det.dtf), 'saloc':self.saloc,
             'srot':self._lgs.contents.srot, 'srsa':self._lgs.contents.srsa, 'saa':saa,
             'siglev':np.array([self.siglev]), 'wvlwts':self.wvlwts, 'hs':self.hs, 'htel':float(llt.get('htel', 0)),
             'za':float(llt.get('za', 0)), 'dh':float(dh), 'hmin':float(hmin), 'hmax':float(hmax),
             'svdthres':float(svdthres), 'niter':int(niter), 'gradoff':_cell([np.zeros(2*self.nsa)])}
        sodium, grad, mi0, mgx, mgy=aos.sodium_fit(_cell(list(i0)), cfg, self._na_cache)
        if update_model:
            self._mtch(0, mi0, mgx, mgy)
        return np.array(sodium), np.array(grad[0]).ravel()

    def grad(self, ints, algo='cog', sigmatch=1, cogthres=0, cogoff=0, out=None):
        '''Gradients (radian, x then y) from images (nsa, pixpsa, pixpsa) or (nframe, nsa, pixpsa, pixpsa)
        with algo='cog', 'mf' (matched filter), or 'corr' (correlation with the model image i0, peak first).
        Returns (nframe, 2*nsa), or (2*nsa,) for one frame.
        With gpu, ints may be a GPU array; the gradients are then a GPU array (out if given).'''
        dev=_is_dev(ints)
        if not dev:
            ints=np.asarray(ints, dtype=np.double)
        if not dev:
            single=ints.ndim==3
            ints=ints.reshape(-1, self.nsa, self.pixpsay, self.pixpsax)
        types={'cog':aos.PTYPE_COG, 'mf':aos.PTYPE_MF, 'corr':aos.PTYPE_CORR}
        if algo not in types:
            raise ValueError("algo should be 'cog', 'mf', or 'corr'")
        if algo in ('mf', 'corr'):
            self._make_model()
        cfg={'type':types[algo], 'icol':self.illt, 'saa':self.saa, 'det':self._det, 'model':self._model,
             'sigmatch':sigmatch, 'siglev':self.siglev, 'cogthres':cogthres, 'cogoff':cogoff}
        if dev:
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            shape=tuple(ints.__cuda_array_interface__['shape'])
            nframe=shape[0] if len(shape)==4 else 1
            _dev_check(ints, (nframe,)*(len(shape)==4)+(self.nsa, self.pixpsay, self.pixpsax), 'ints')
            oshape=(nframe, 2*self.nsa) if len(shape)==4 else (2*self.nsa,)
            if out is None:
                out=_dev_zeros(ints, oshape)
            _dev_check(out, oshape, 'out')
            aos.gpu_shwfs_grad_dev(out, self._cu, ints, nframe, cfg)
            return out
        nframe=ints.shape[0]
        ints=ints.reshape(nframe, -1) #the images of each frame in a C column
        if self._cu:
            res=aos.gpu_shwfs_grad(self._cu, ints, cfg)
        else: #the frames shared by the threads
            res=aos.shwfs_grad_frames(ints, cfg)
        res=np.asarray(res).reshape(nframe, 2*self.nsa)
        return res[0] if single else res

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.gpu_shwfs_free(self._cu)
            self._cu=None
        if getattr(self, '_work', None):
            aos.shwfs_ints_work_free(self._work)
            self._work=None
        if getattr(self, '_det', None):
            aos.shwfs_det_free(self._det)
            self._det=None
        if getattr(self, '_etf_model', None) and self._etf_model is not getattr(self, '_etf', None):
            aos.etf_free_do(self._etf_model)
        self._etf_model=None
        if getattr(self, '_etf', None):
            aos.etf_free_do(self._etf)
            self._etf=None
        if getattr(self, '_lgs', None):
            aos.shwfs_lgs_free(self._lgs)
            self._lgs=None
        if getattr(self, '_model', None):
            aos.shwfs_model_free(self._model)
            self._model=None
        if getattr(self, '_rand', None):
            aos.rand_free(self._rand)
            self._rand=None
        if getattr(self, '_na_cache', None):
            aos.sodium_fit_cache_free(self._na_cache)
            self._na_cache=None
        if getattr(self, '_lenslet', None):
            aos.shwfs_lenslet_free(self._lenslet)
            self._lenslet=None
    def __del__(self):
        self.close()

class Dither:
    '''Tip/tilt dithering of a Shack-Hartmann WFS, as maos does with powfs.dither=1, to update during the
    simulation the model images of the matched filter (from the images) or the optical gain of CoG (from the
    gradients), e.g., of an LGS whose sodium profile and spot size change.

    Each frame, add the tip/tilt of command() (radian) to the spots, e.g., with the uplink steering mirror of an
    LGS or the tip/tilt mirror (tt[0]*x+tt[1]*y added to the OPD given to SHWFS.ints()), and give the images and
    gradients to update(), which returns the gradients with the dithering removed. commands(n) gives those of the
    next n frames, so that update() can take several frames at once. The phase of the measured dithering is
    locked to the command (phase locked loop) and its amplitude estimated every pllrat frames; the images (or
    gradients) are accumulated (dither_acc_add(), dither_acc_cycle() of lib/dither.h, as in maos), and every
    ograt of these cycles, after ogskip of them, the matched filter of wfs is remade from the average images and
    their derivatives measured with the dithering (mode='mf'), or the gain of each gradient, gradscale, is updated
    (mode='cog'; multiply the gradients by it).

    Args:
        wfs: the SHWFS.
        amp: dithering amplitude (arcsec).
        npoint: frames per dithering cycle.
        pllrat: frames per estimate of the phase and amplitude.
        ograt, ogskip: number of estimates per update, and to skip at first.
        gpll: gain of the phase locked loop.
        gog: gain of the CoG gain update.
        delay: frames between the command and the images (the loop locks the phase anyway).
        mode: 'mf' or 'cog'.
    '''
    def __init__(self, wfs, amp, npoint=4, pllrat=160, ograt=30, ogskip=6, gpll=1., gog=0.5, delay=0, mode='mf'):
        if mode not in ('mf', 'cog'):
            raise ValueError("mode should be 'mf' or 'cog'")
        self.wfs=wfs
        self.amp=float(amp)*AS2RAD
        self.npoint, self.pllrat, self.ograt, self.ogskip=int(npoint), int(pllrat), int(ograt), int(ogskip)
        self.gpll, self.gog, self.delay, self.mode=float(gpll), float(gog), int(delay), mode
        self.iframe=0     #frames so far
        self.ncycle=0     #estimates so far
        self.nupdate=0    #updates so far
        self.delta=0.     #phase offset of the measured dithering (radian), from the phase locked loop
        self.deltam=0.    #delta at the last estimate, used for the detection
        self.a2m=0.       #amplitude of the command (radian), estimated over the last cycle
        self.a2me=0.      #amplitude of the measured dithering (radian)
        self.gradscale=np.ones(2*wfs.nsa)
        self._hist=[]     #command and measured tip/tilt of the frames of the cycle
        self._acc=ctypes.pointer(aos.dither_acc_t()) #the arrays are allocated by C

    def command(self):
        '''Tip/tilt (radian, x and y) of the next frame.'''
        return self.commands(1)[0]

    def commands(self, nframe):
        '''Tip/tilt (radian) of the next nframe frames, (nframe, 2).'''
        th=np.pi/2+2*np.pi/self.npoint*(self.iframe+np.arange(nframe)) #the reference of dither_position()
        return self.amp*np.stack([np.cos(th), np.sin(th)], axis=1)

    def update(self, ints, grad):
        '''Take the images (nsa, pixpsa, pixpsax) and gradients (2*nsa) of a frame, or of several frames
        ((nframe, ...)) given the commands() of the frames; ints may be None for mode='cog'. Returns the gradients
        with the estimated dithering removed.'''
        nsa=self.wfs.nsa
        grad=np.array(grad, dtype=np.double)
        single=grad.ndim==1
        grad=grad.reshape(-1, 2*nsa)
        if ints is not None:
            ints=np.asarray(ints, dtype=np.double).reshape(grad.shape[0], nsa, self.wfs.pixpsay, self.wfs.pixpsax)
        cmd=self.commands(grad.shape[0])
        for k in range(grad.shape[0]):
            cs, ss=aos.dither_position(self.delay, 1, self.npoint, self.iframe, self.deltam)
            meas=(grad[k, :nsa].mean(), grad[k, nsa:].mean())
            self.delta=aos.dither_pll_add(self.delta, meas[0], meas[1], cs, ss, self.amp, self.gpll, self.pllrat)
            self._hist.append((cmd[k, 0], cmd[k, 1], meas[0], meas[1]))
            if self.ncycle>=self.ogskip: #accumulate
                if self.mode=='mf':
                    aos.dither_acc_add(self._acc, _cell(list(ints[k])), None, 1, cs, ss)
                else:
                    aos.dither_acc_add(self._acc, None, grad[k], 1, cs, ss)
            grad[k, :nsa]-=self.a2me*cs #remove the dithering
            grad[k, nsa:]-=self.a2me*ss
            self.iframe+=1
            if self.iframe%self.pllrat==0:
                self._cycle()
        return grad[0] if single else grad

    def _cycle(self):
        '''End of a cycle: estimate the phase and the amplitudes, and accumulate.'''
        hist=np.array(self._hist)
        self._hist=[]
        self.deltam=self.delta
        self.a2m=aos.dither_amp_calc(np.ascontiguousarray(hist[:, :2]), 1, self.npoint, 0, 1)[0]
        self.a2me=aos.dither_amp_calc(np.ascontiguousarray(hist[:, 2:]), 1, self.npoint, 0, 1)[0]
        if self.ncycle>=self.ogskip and self.a2m>0:
            n=self.pllrat*self.ograt #averaged over the cycles of an update
            aos.dither_acc_cycle(self._acc, 1./n, 2./(self.a2m*n))
        self.ncycle+=1
        if self.ncycle>self.ogskip and (self.ncycle-self.ogskip)%self.ograt==0:
            self._update()

    def _update(self):
        '''Update the matched filter or the CoG gain from the accumulation.'''
        acc=self._acc.contents
        if self.mode=='mf':
            self.wfs._mtch(0, acc.i0, acc.gx, acc.gy)
        elif acc.gg0: #the gain of each gradient, as maos
            mgold=self.gradscale.mean()
            self.a2me*=aos.dither_gain_update(self.gradscale, acc.gg0, self.a2m, self.a2me, self.gog)/mgold
        aos.dither_acc_reset(self._acc)
        self.nupdate+=1

    def close(self):
        '''Free the C data.'''
        if getattr(self, '_acc', None):
            aos.dither_acc_free(self._acc)
            self._acc=None
    def __del__(self):
        self.close()

class PWFS:
    '''Pyramid WFS.

    Args:
        order: number of pixels across the pupil.
        D: aperture diameter (m).
        wvl: wavelengths (m).
        siglev: photons per frame of a subaperture.
        modulate: modulation radius (radian; 0: 5 lambda/D).
        nside: number of faces (4: pyramid, 3: three-sided).
        dx: OPD sampling (m; 0: 1/64).
        rne: read out noise (electron) per pixel per frame.
        bkgrnd: background (photon) per pixel per frame; it is removed from the intensities after the noise.
        seed: seed of the noise. None: the intensities are noise free.
        gpu: CUDA device index, or None for CPU.
    '''
    def __init__(self, order, D, wvl, siglev=1000, modulate=0, nside=0, dx=0, rne=0, bkgrnd=0, seed=None, gpu=None):
        self.siglev=float(siglev)
        self._cfg=aos.dict_to_struct({'order':order, 'siglev':self.siglev, 'D':D, 'dx':dx, 'modulate':modulate,
            'nside':nside, 'wvl':np.atleast_1d(np.asarray(wvl, dtype=np.double))}, struct=aos.pywfs_cfg_t)
        self._py=aos.pywfs_new(ctypes.pointer(self._cfg), None, None, None)
        if not self._py:
            raise RuntimeError('pywfs_new failed')
        loc=self._py.contents.loc.contents #owned by pywfs: copy the coordinates (x then y)
        self.loc=np.ctypeslib.as_array((ctypes.c_double*(2*loc.nloc)).from_address(loc.locx)).reshape(2, loc.nloc).copy()
        self.nopd=self.loc.shape[-1]
        self._cu=None
        self._rand=None
        if gpu is not None:
            self._cu=aos.gpu_pywfs_new(self._py, gpu)
            if not self._cu:
                raise RuntimeError('gpu_pywfs_new failed (aolib.so without CUDA or invalid gpu)')
            if seed is not None:
                aos.gpu_pywfs_noise(self._cu, int(seed), float(rne), float(bkgrnd))
        elif seed is not None: #noise on CPU (addnoise()), the background removed as on GPU
            self._rand=aos.rand_new(int(seed))
        self.rne=float(rne)
        self.bkgrnd=float(bkgrnd)

    def ints(self, opd, out=None):
        '''Sub-pupil intensities of OPD opd (m) on self.loc, (nopd,) or (nframe, nopd).
        Returns (nframe, nside, nsa), or (nside, nsa) for one frame. With gpu, opd may be a
        GPU array; the intensities are then a GPU array (accumulated into out if given).'''
        if _is_dev(opd):
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            shape=tuple(opd.__cuda_array_interface__['shape'])
            nframe=shape[0] if len(shape)==2 else 1
            _dev_check(opd, (nframe, self.nopd) if len(shape)==2 else (self.nopd,), 'opd')
            oshape=(nframe, self._nside(), self._nsa_of()) if len(shape)==2 else (self._nside(), self._nsa_of())
            if out is None:
                out=_dev_zeros(opd, oshape)
            _dev_check(out, oshape, 'out')
            aos.gpu_pywfs_ints_dev(out, self._cu, opd, nframe, self.siglev)
            return out
        opd, single=_frames(opd, self.nopd)
        nframe=opd.shape[0]
        if self._cu:
            res=np.asarray(aos.gpu_pywfs_ints(self._cu, opd, self.siglev)).reshape(nframe, -1, self._nsa_of())
        else:
            res=np.stack([np.asarray(aos.pywfs_ints(self._py, opd[i], self.siglev)) for i in range(nframe)])
            if self._rand:
                for i in range(nframe):
                    aos.addnoise(res[i], self._rand, self.bkgrnd, self.bkgrnd, None, None, None, self.rne, 1)
        return res[0] if single else res

    def _nsa_of(self):
        return self._py.contents.saloc.contents.nloc

    def _nside(self):
        return self._cfg.nside

    def _ng(self):
        return aos.pywfs_ng(ctypes.pointer(self._cfg))

    def grad(self, ints, out=None):
        '''Gradients from intensities (nside, nsa) or (nframe, nside, nsa). Returns (nframe, ng*nsa) or (ng*nsa,).
        With gpu, ints may be a GPU array; the gradients are then a GPU array (out if given).'''
        if _is_dev(ints):
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            shape=tuple(ints.__cuda_array_interface__['shape'])
            nframe=shape[0] if len(shape)==3 else 1
            _dev_check(ints, (nframe,)*(len(shape)==3)+(self._nside(), self._nsa_of()), 'ints')
            ng=self._ng()*self._nsa_of()
            oshape=(nframe, ng) if len(shape)==3 else (ng,)
            if out is None:
                out=_dev_zeros(ints, oshape)
            _dev_check(out, oshape, 'out')
            aos.gpu_pywfs_grad_dev(out, self._cu, ints, nframe)
            return out
        ints=np.asarray(ints, dtype=np.double)
        single=ints.ndim==2
        ints=ints.reshape(-1, *ints.shape[-2:])
        if self._cu:
            res=np.asarray(aos.gpu_pywfs_grad(self._cu, ints.reshape(-1, ints.shape[-1])))
            res=res.reshape(ints.shape[0], -1)
        else:
            res=np.stack([np.asarray(aos.pywfs_grad(self._py, ints[i])).ravel() for i in range(ints.shape[0])])
        return res[0] if single else res

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.gpu_pywfs_free(self._cu)
            self._cu=None
        if getattr(self, '_py', None):
            aos.pywfs_free(self._py)
            self._py=None
        if getattr(self, '_rand', None):
            aos.rand_free(self._rand)
            self._rand=None
    def __del__(self):
        self.close()

class Evl:
    '''Science evaluation of OPDs on an annular aperture: wavefront error, piston/tip/tilt, and PSF.

    Args:
        D: aperture diameter (m).
        wvl: wavelengths (m) of the PSF.
        dx: OPD sampling (m).
        Din: diameter (m) of the central obscuration.
        psfsize: size of the PSF of each wavelength (1: Strehl only; None: the FFT grid).
        oversize: size of the FFT grid relative to the aperture (2: Nyquist sampled PSF).
        gpu: CUDA device index, or None for CPU.

    The amplitude is uniform and normalized to sum to 1, so the variances are averages
    over the aperture and the PSF peak is the Strehl.
    '''
    def __init__(self, D, wvl, dx=1/64, Din=0, psfsize=None, oversize=2, gpu=None):
        self.wvl=np.atleast_1d(np.asarray(wvl, dtype=np.double))
        self.loc=aos.mkannloc(D, Din, dx, 0.5) #(2, nopd): x then y
        if self.loc is None:
            raise RuntimeError('mkannloc failed')
        self.nopd=self.loc.shape[-1]
        self.amp=np.full(self.nopd, 1./self.nopd)
        self.psfsize=None if psfsize is None else np.atleast_1d(np.asarray(psfsize, dtype=np.int64))
        self._locfft=aos.locfft_new(self.loc, self.amp, self.wvl, None, oversize, 0)
        self._cu=None
        if gpu is not None:
            self._cu=aos.gpu_evl_new(self.loc, self.amp, self._locfft, self.psfsize, gpu)
            if not self._cu:
                raise RuntimeError('gpu_evl_new failed (aolib.so without CUDA or invalid gpu)')

    def wfe(self, opd):
        '''Wavefront error of OPD opd (m) on self.loc, (nopd,) or (nframe, nopd). Returns the PR,
        TT, and PTTR variance (m^2) and the piston, tip, and tilt coefficients (m, radian), each
        (nframe, 3) or (3,). With gpu, opd may be a GPU array.'''
        if _is_dev(opd):
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            shape=tuple(opd.__cuda_array_interface__['shape'])
            nframe=shape[0] if len(shape)==2 else 1
            _dev_check(opd, (nframe, self.nopd) if len(shape)==2 else (self.nopd,), 'opd')
            rms, coeff=aos.gpu_evl_ptt_dev(self._cu, opd, nframe)
            rms=np.asarray(rms).reshape(nframe, 3); coeff=np.asarray(coeff).reshape(nframe, 3)
            return (rms, coeff) if len(shape)==2 else (rms[0], coeff[0])
        opd, single=_frames(opd, self.nopd)
        if self._cu:
            rms, coeff=aos.gpu_evl_ptt(self._cu, opd)
            rms=np.asarray(rms).reshape(-1, 3); coeff=np.asarray(coeff).reshape(-1, 3)
        else:
            res=[aos.loc_calc_ptt(self.loc, 0, None, self.amp, o) for o in opd]
            rms=np.array([r[0] for r in res]); coeff=np.array([r[1] for r in res])
        return (rms[0], coeff[0]) if single else (rms, coeff)

    def psf(self, opd, out=None):
        '''PSF of OPD opd (m) on self.loc, (nopd,) or (nframe, nopd), summed over the frames: a list
        with the PSF of each wavelength (peak normalized to the Strehl). With gpu, opd may be a GPU
        array; the PSFs are then GPU arrays (accumulated into out, a list, if given).'''
        if _is_dev(opd):
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            shape=tuple(opd.__cuda_array_interface__['shape'])
            nframe=shape[0] if len(shape)==2 else 1
            _dev_check(opd, (nframe, self.nopd) if len(shape)==2 else (self.nopd,), 'opd')
            sizes=self._psfsizes()
            if out is None:
                out=[_dev_zeros(opd, (n, n)) for n in sizes]
            for iwvl, n in enumerate(sizes):
                _dev_check(out[iwvl], (n, n), 'out')
                aos.gpu_evl_psf_dev(out[iwvl], self._cu, opd, nframe, iwvl)
            return out
        opd, _=_frames(opd, self.nopd)
        if self._cu:
            return [np.asarray(p) for p in aos.gpu_evl_psf(self._cu, opd)]
        res=None
        for o in opd:
            psf=[np.abs(np.asarray(p))**2 for p in aos.locfft_psf(self._locfft, o, self.psfsize, 0)]
            res=psf if res is None else [a+b for a, b in zip(res, psf)]
        return res

    def _psfsizes(self):
        nembed=np.asarray(aos.ct2py(self._locfft.contents.nembed.contents)).ravel() #copied
        if self.psfsize is None:
            return [int(n) for n in nembed]
        return [int(n) if p<1 or p>n else int(p) for p, n in zip(self.psfsize, nembed)]

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.gpu_evl_free(self._cu)
            self._cu=None
        if getattr(self, '_locfft', None):
            aos.locfft_free(self._locfft)
            self._locfft=None
    def __del__(self):
        self.close()

class Atm:
    '''Moving turbulence layers with von Karman statistics, made with genatm_simple().

    Args:
        r0: Fried parameter (m) at 0.5 micron of all layers together.
        L0: outer scale (m).
        ht: height (m) of each layer.
        wt: weight of each layer (normalized to sum to 1).
        ws: wind speed (m/s) of each layer.
        wdir: wind direction (radian) of each layer.
        dx: sampling (m) of the screens.
        nx: size of the (periodic, square) screens.
        seed: seed of the first layer (the others use seed+1, ...).
        gpu: CUDA device index, or None for CPU.
    '''
    def __init__(self, r0, L0=30, ht=(0,), wt=(1,), ws=(10,), wdir=(0,), dx=1/64, nx=2048, seed=1, gpu=None):
        ht=np.atleast_1d(np.asarray(ht, dtype=np.double))
        wt=np.atleast_1d(np.asarray(wt, dtype=np.double))
        wt=wt/wt.sum()
        ws=np.broadcast_to(np.asarray(ws, dtype=np.double), ht.shape)
        wdir=np.broadcast_to(np.asarray(wdir, dtype=np.double), ht.shape)
        self.screen=[np.asarray(aos.genatm_simple(r0*w**(-3/5), L0, -11/3, dx, nx, seed+i)) for i, w in enumerate(wt)]
        self.ht=ht
        self.vx=ws*np.cos(wdir)
        self.vy=ws*np.sin(wdir)
        self._cfg=aos.dict_to_struct({'screen':_cell(self.screen), 'ht':self.ht, 'vx':self.vx, 'vy':self.vy, 'dx':float(dx)},
            struct=aos.atm_screen_cfg_t)
        self._cu=None
        if gpu is not None:
            self._cu=aos.gpu_atm_new(ctypes.pointer(self._cfg), gpu)
            if not self._cu:
                raise RuntimeError('gpu_atm_new failed (aolib.so without CUDA or invalid gpu)')

    def opd(self, loc, nframe=1, dt=1e-3, isim0=0, thetax=0, thetay=0, hs=np.inf, out=None):
        '''OPD (m) on the points loc ((2, nloc), x then y, in the pupil) seen in direction (thetax,
        thetay) (radian) from a source at height hs, for nframe time steps of dt from step isim0.
        Returns (nframe, nloc). With gpu and out a GPU array of (nframe, nloc), the OPD is added to
        out in the GPU.'''
        loc=np.ascontiguousarray(loc, dtype=np.double)
        if out is not None and _is_dev(out):
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            _dev_check(out, (nframe, loc.shape[-1]), 'out')
            aos.gpu_atm_opd_dev(out, self._cu, loc, hs, thetax, thetay, dt, isim0, nframe)
            return out
        if self._cu:
            res=aos.gpu_atm_opd(self._cu, loc, hs, thetax, thetay, dt, isim0, nframe)
        else:
            res=aos.atm_opd(ctypes.pointer(self._cfg), loc, hs, thetax, thetay, dt, isim0, nframe)
        res=np.asarray(res).reshape(nframe, -1)
        if out is not None:
            out+=res
            return out
        return res

    def close(self):
        '''Free the GPU data.'''
        if getattr(self, '_cu', None):
            aos.gpu_atm_free(self._cu)
            self._cu=None
    def __del__(self):
        self.close()

def _grid(loc, ht):
    '''A grid (2, n) as an aoarray with its height (m) in the header, for the C loc_t (ht).'''
    loc=np.ascontiguousarray(loc, dtype=np.double)
    keys=dict(getattr(loc, 'keys', {}) or {})
    keys['ht']=ht
    return aos.aoarray(loc, header=';'.join(f'{k}={v}' for k, v in keys.items()))

class Tomo:
    '''Minimum variance tomography of turbulence layers from Shack-Hartmann WFS gradients
    (tomo_geom_new() of lib/tomo.h): the subapertures (dsa) whose centers are within the
    aperture D, the WFS OPD grid and the layers at dsa/pos, the biharmonic regularization
    of the layers for Fried parameter r0, a diagonal NEA, and the global tip/tilt removed
    from the gradients of the WFS with ttr (e.g., laser guide stars).

    Args:
        D: aperture diameter (m).
        dsa: subaperture size (m).
        ht, wt: height (m) and weight (fraction of the turbulence) of each layer.
        r0: Fried parameter (m) at 0.5 micron.
        thetax, thetay, hs: direction (radian) and range (m, inf for a natural star) of each WFS.
        nea: noise variance (radian^2) of each gradient of each WFS.
        ttr: remove the tip/tilt from the gradients of each WFS (bool), or None.
        pos: points of the OPD grid and of the layers per subaperture.
        maxit: maximum CG iterations of solve().
        saloc: subaperture lower left corners, (2, nsa), the same for all WFS, e.g., SHWFS.saloc
            (None: those whose centers are within D/2).
        precond: use the Fourier domain preconditioner in CG (as maos with tomo.precond=1).
        gpu: CUDA device index, or None for CPU.

    The gradients of each WFS are (2*nsa,), x then y, on self.saloc (lower left corners);
    the layers are on self.xloc (with the height in the header, for Fit).
    '''
    def __init__(self, D, dsa, ht, wt, r0, thetax, thetay, hs, nea, ttr=None, pos=2, maxit=30, saloc=None,
                 precond=False, gpu=None):
        f=lambda a: np.atleast_1d(np.asarray(a, dtype=np.double))
        self.thetax, self.thetay, self.hs, self.nea=f(thetax), f(thetay), f(hs), f(nea)
        cfg={'D':float(D), 'dsa':float(dsa), 'pos':int(pos), 'ht':f(ht), 'wt':f(wt), 'r0':float(r0),
            'thetax':self.thetax, 'thetay':self.thetay, 'hs':self.hs, 'nea':self.nea, 'precond':int(precond), 'scale':1e-12}
        if ttr is not None:
            cfg['ttr']=np.atleast_1d(np.asarray(ttr, dtype=np.int64))
        if saloc is not None:
            cfg['saloc']=np.ascontiguousarray(saloc, dtype=np.double)
        self.maxit=int(maxit)
        self._fdpcg=None
        self._geom=aos.tomo_geom_new(cfg)
        if not self._geom:
            raise RuntimeError('tomo_geom_new failed')
        self._op=aos.tomo_geom_op(self._geom) #owned by _geom
        self.saloc=list(aos.tomo_geom_saloc(self._geom)) #of each WFS
        self.xloc=list(aos.tomo_geom_xloc(self._geom)) #of each layer
        self.ngrad=[2*s.shape[-1] for s in self.saloc]
        if precond: #with half for the GPU; it also works in CPU
            self._fdpcg=aos.tomo_geom_fdpcg(self._geom, gpu is not None)
        self._cu=None
        if gpu is not None:
            self._cu=aos.gpu_tomo_new(self._op, self.saloc, self._fdpcg, self.maxit, 0, gpu)
            if not self._cu:
                raise RuntimeError('gpu_tomo_new failed (aolib.so without CUDA or invalid gpu)')

    def _layers(self, x):
        return _cell([np.ascontiguousarray(a, dtype=np.double).ravel() for a in x])
    def R(self, grad, alpha=1):
        '''The right hand side: the layers (list of (nx*ny,)) from the gradients of each WFS (list).'''
        g=_cell([np.ascontiguousarray(a, dtype=np.double).ravel() for a in grad])
        res=aos.gpu_tomo_R(self._cu, g, alpha) if self._cu else aos.tomo_R(self._op, g, alpha)
        return [np.asarray(a).ravel() for a in res]
    def Rt(self, x, alpha=1):
        '''The transpose of R: the gradients of each WFS from the layers.'''
        res=aos.gpu_tomo_Rt(self._cu, self._layers(x), alpha) if self._cu else aos.tomo_Rt(self._op, self._layers(x), alpha)
        return [np.asarray(a).ravel() for a in res]
    def L(self, x, alpha=1):
        '''The left hand side applied to the layers.'''
        res=aos.gpu_tomo_L(self._cu, self._layers(x), alpha) if self._cu else aos.tomo_L(self._op, self._layers(x), alpha)
        return [np.asarray(a).ravel() for a in res]
    def solve(self, b):
        '''Solve L x=b with CG (maxit iterations). Returns the layers and the relative residual.'''
        if self._cu:
            res, x=aos.gpu_tomo_solve(self._cu, self._layers(b))
        else:
            res, x=aos.tomo_cg(self._op, self._fdpcg, self._layers(b), self.maxit)
        return [np.asarray(a).ravel() for a in x], float(res)
    def reconstruct(self, grad):
        '''The layers estimated from the gradients of each WFS: solve(R(grad)).'''
        return self.solve(self.R(grad))[0]
    def mvm(self, fit):
        '''The control matrix of the minimum variance reconstructor with the DM fitting fit (a Fit made with
        assemble=True): the DM
        commands (all DMs concatenated) are mvm@g, with g the gradients of all WFS concatenated. Computed
        in CPU, one actuator per thread, with maxit CG iterations of the tomography.'''
        return np.asarray(aos.mvm_tomo_fit(fit._fit, self._op, self._fdpcg, self.maxit)).T #C is column major

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.gpu_tomo_free(self._cu)
            self._cu=None
        if getattr(self, '_fdpcg', None):
            aos.fdpcg_free(self._fdpcg)
            self._fdpcg=None
        if getattr(self, '_geom', None):
            aos.tomo_geom_free(self._geom)
            self._geom=None
    def __del__(self):
        self.close()

class Fit:
    '''Fitting of deformable mirrors to the turbulence layers (dmfit_new() of lib/dmfit.h):
    the actuator commands that minimize the residual OPD over a circular aperture in a set of
    directions, with CG.

    Args:
        xloc: grid of each layer ((2, n), e.g., Tomo.xloc, with its height in the header ht,
            or given by xht).
        aloc: actuator grid of each DM ((2, n), square grid).
        aht: height (m) of each DM.
        D: aperture diameter (m).
        thetax, thetay: fitting directions (radian).
        wt: weight of each direction (None: equal), hs: range of each (None: inf).
        dx: sampling (m) of the fitting grid (None: that of xloc).
        xht: height (m) of each layer if xloc has no header.
        tikcr, maxit: Tikhonov regularization and maximum CG iterations.
        assemble: assemble the matrices (needed by Tomo.mvm()).
        gpu: CUDA device index, or None for CPU.

    The layers and DM commands are lists of vectors on xloc and aloc.
    '''
    def __init__(self, xloc, aloc, aht, D, thetax=(0,), thetay=(0,), wt=None, hs=None, dx=None, xht=None,
                 tikcr=1e-6, maxit=30, assemble=False, gpu=None):
        f=lambda a: np.atleast_1d(np.asarray(a, dtype=np.double))
        xht=[None]*len(xloc) if xht is None else list(f(xht))
        self.xloc=[_grid(x, h if h is not None else float((getattr(x, 'keys', {}) or {}).get('ht', 0))) for x, h in zip(xloc, xht)]
        self.aloc=[_grid(a, float(h)) for a, h in zip(aloc, f(aht))]
        if dx is None:
            dx=float(np.min(np.diff(np.unique(np.asarray(self.xloc[0])[0]))))
        m=int(np.ceil(D/2/dx))+1 #symmetric about the center, a point beyond the aperture
        self.floc=aos.mksqloc(2*m+1, 2*m+1, dx, dx, -m*dx, -m*dx)
        self.W0, self.W1=aos.mkw_circular(self.floc, 0, 0, D/2)
        thetax, thetay=f(thetax), f(thetay)
        self.wt=np.ones(thetax.size) if wt is None else f(wt)
        self.hs=np.full(thetax.size, np.inf) if hs is None else f(hs)
        cfg={'xloc':self.xloc, 'floc':self.floc, 'aloc':self.aloc, 'W0':self.W0, 'W1':self.W1,
            'thetax':thetax, 'thetay':thetay, 'wt':self.wt, 'hs':self.hs, 'alg':1, 'maxit':int(maxit),
            'tikcr':float(tikcr), 'lrt_piston':1, 'assemble':int(assemble)}
        self._fit=aos.dmfit_new(cfg)
        if not self._fit:
            raise RuntimeError('dmfit_new failed')
        self._cu=None
        if gpu is not None:
            self._cu=aos.gpu_dmfit_new(self._fit, None, None, int(maxit), 0, gpu)
            if not self._cu:
                raise RuntimeError('gpu_dmfit_new failed (aolib.so without CUDA or invalid gpu)')

    @staticmethod
    def _vecs(v):
        return _cell([np.ascontiguousarray(a, dtype=np.double).ravel() for a in v])
    def rhs(self, x, alpha=1):
        '''The right hand side: the DM commands (list) from the layers (list).'''
        res=aos.gpu_dmfit_rhs(self._cu, self._vecs(x), alpha) if self._cu else aos.dmfit_rhs(self._fit, self._vecs(x), alpha)
        return [np.asarray(a).ravel() for a in res]
    def lhs(self, a, alpha=1):
        '''The left hand side applied to the DM commands.'''
        res=aos.gpu_dmfit_lhs(self._cu, self._vecs(a), alpha) if self._cu else aos.dmfit_lhs(self._fit, self._vecs(a), alpha)
        return [np.asarray(v).ravel() for v in res]
    def solve(self, x):
        '''The DM commands (list of vectors on aloc) that best fit the layers x.'''
        if self._cu:
            _, a=aos.gpu_dmfit_solve(self._cu, self._vecs(x))
        else:
            a=aos.dmfit_solve(self._fit, self._vecs(x))
        return [np.asarray(v).ravel() for v in a]

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.gpu_dmfit_free(self._cu)
            self._cu=None
        if getattr(self, '_fit', None):
            aos.dmfit_free(self._fit)
            self._fit=None
    def __del__(self):
        self.close()

class Moao:
    '''Fitting of a multi-object adaptive optics (MOAO) DM in each direction (moaofit_new() of lib/moaofit.h):
    the commands that minimize the residual OPD over a circular aperture of the layers minus the common DMs
    in that direction, with CG.

    Args:
        aloc: actuator grid of the MOAO DM ((2, n), square grid), the same in all directions.
        D: aperture diameter (m).
        xloc: grid of each layer ((2, n), e.g., Tomo.xloc, with its height in the header ht).
        thetax, thetay, hs: direction (radian) and range (m, None: inf) of each MOAO DM.
        dmloc, dmht: actuator grid and height (m) of each common DM (e.g., of a Fit), or None.
        dx: sampling (m) of the fitting grid (None: that of xloc).
        lrt_ptt: constrain the piston/tip/tilt of the DM.
        maxit: maximum CG iterations.
        gpu: CUDA device index, or None for CPU.
    '''
    def __init__(self, aloc, D, xloc, thetax=(0,), thetay=(0,), hs=None, dmloc=None, dmht=None, dx=None,
                 lrt_ptt=True, maxit=30, gpu=None):
        f=lambda a: np.atleast_1d(np.asarray(a, dtype=np.double))
        self.xloc=[_grid(x, float((getattr(x, 'keys', {}) or {}).get('ht', 0))) for x in xloc]
        self.aloc=[_grid(aloc, 0.)]
        self.dmloc=None if dmloc is None else [_grid(a, float(h)) for a, h in zip(dmloc, f(dmht))]
        if dx is None:
            dx=float(np.min(np.diff(np.unique(np.asarray(self.xloc[0])[0]))))
        m=int(np.ceil(D/2/dx))+1 #symmetric about the center, a point beyond the aperture
        self.floc=aos.mksqloc(2*m+1, 2*m+1, dx, dx, -m*dx, -m*dx)
        self.W0, self.W1=aos.mkw_circular(self.floc, 0, 0, D/2)
        self.thetax, self.thetay=f(thetax), f(thetay)
        self.hs=np.full(self.thetax.size, np.inf) if hs is None else f(hs)
        cfg={'aloc':self.aloc, 'floc':self.floc, 'W0':self.W0, 'W1':self.W1, 'D':float(D),
            'lrt_ptt':int(lrt_ptt), 'maxit':int(maxit)}
        self._fit=aos.moaofit_new(cfg)
        if not self._fit:
            raise RuntimeError('moaofit_new failed')
        self._cu=None
        if gpu is not None:
            self._cu=aos.gpu_moaofit_new(self._fit, self.xloc, self.dmloc, self.thetax, self.thetay, self.hs, gpu)
            if not self._cu:
                raise RuntimeError('gpu_moaofit_new failed (aolib.so without CUDA or invalid gpu)')

    @staticmethod
    def _vecs(v):
        return None if v is None else _cell([np.ascontiguousarray(a, dtype=np.double).ravel() for a in v])
    def solve(self, x, ac=None):
        '''The commands of the MOAO DM in each direction (list of vectors on aloc) from the layers x and
        the commands ac of the common DMs (lists).'''
        if ac is not None and self.dmloc is None:
            raise ValueError('ac needs dmloc')
        if self._cu:
            a=aos.gpu_moaofit_solve(self._cu, self._vecs(x), self._vecs(ac))
        else:
            a=aos.moaofit_solve_dirs(self._fit, self.xloc, self._vecs(x), self.dmloc, self._vecs(ac),
                self.thetax, self.thetay, self.hs)
        return [np.asarray(v).ravel() for v in a]

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.gpu_moaofit_free(self._cu)
            self._cu=None
        if getattr(self, '_fit', None):
            aos.moaofit_free(self._fit)
            self._fit=None
    def __del__(self):
        self.close()

