#!/usr/bin/env python3
"""Shack-Hartmann and pyramid wavefront sensors on CPU or GPU from Python.

The classes build the WFS from a few parameters with the MAOS lib routines in
aolib.so (through libaos.py) and compute the subaperture images and gradients
with the CPU routines (gpu=None) or the GPU handles of lib/wfs_gpu.h (gpu=index
of the CUDA device; aolib.so must be compiled with CUDA). The GPU keeps the WFS
data, work arrays, and FFT plans between calls; pass several frames at once to
reduce the overhead of copying. The GPU computes in single precision.

Example:
    from maos_wfs import SHWFS, PWFS
    wfs=SHWFS(order=20, D=10, pixtheta=1, pixpsa=8, wvl=[0.7e-6], siglev=1000, gpu=0)
    opd=...                       #(nframe, wfs.nopd), OPD (m) on wfs.loc
    ints=wfs.ints(opd)            #(nframe, nsa, pixpsa, pixpsa)
    grad=wfs.grad(ints, algo='mf')#(nframe, 2*nsa), x then y (radian)
    py=PWFS(order=30, D=8, wvl=[0.8e-6], siglev=1000, gpu=0)
    grad=py.grad(py.ints(opd))    #opd: (nframe, py.nopd) on py.loc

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
    itemsize=aos.lib.cuwfs_real_size()
    if tuple(cai['shape'])!=tuple(shape):
        raise ValueError(f'{name} should have shape {tuple(shape)}, but has {tuple(cai["shape"])}')
    if cai['typestr'][1:]!=f'f{itemsize}':
        raise ValueError(f'{name} should be float{8*itemsize} (the GPU type), but is {cai["typestr"]}')
    strides=cai.get('strides')
    if strides is not None and tuple(strides)!=tuple(itemsize*int(np.prod(shape[i+1:])) for i in range(len(shape))):
        raise ValueError(f'{name} should be C contiguous')

def _dev_zeros(like, shape):
    '''GPU array of zeros of the GPU floating point type, from the library of like (CuPy or PyTorch).'''
    itemsize=aos.lib.cuwfs_real_size()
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
            self.set_sodium(llt.get('sodium'), llt.get('col', 0), model=True, gpu=False)
        if gpu is not None:
            self._cu=aos.cushwfs_new(lenslet, self._det, uplink, self.amp, self.illt, gpu)
            if not self._cu:
                raise RuntimeError('cushwfs_new failed (aolib.so without CUDA or invalid gpu)')
            if self._etf:
                aos.cushwfs_set_etf(self._cu, self._etf, None, self.illt)
            if seed is not None:
                aos.cushwfs_noise(self._cu, int(seed))
        elif seed is not None: #noise on CPU as maos adds it (shwfs_det_noise())
            self._rand=aos.rand_new(int(seed))

    def set_sodium(self, sodium=None, col=0, model=False, gpu=True):
        '''Set the sodium profile of the laser guide star (the ETF), e.g., as it evolves.

        Args:
            sodium: (1+ncol, nh) array of the range (m) and the density of each column (default: a Gaussian layer
                of 10 km FWHM at hs).
            col: column to use; fractional to interpolate between two.
            model: also use it for the model images of the matched filter and correlation, which are then remade
                at their next use (as maos updates them from the sodium profile); otherwise only for ints().
        '''
        if self._lgs is None:
            raise ValueError('set_sodium needs llt')
        llt=self._llt
        if sodium is None: #Gaussian layer of 10 km FWHM at hs
            h=np.linspace(self.hs-15e3, self.hs+15e3, 301)
            prof=np.exp(-4*np.log(2)*((h-self.hs)/10e3)**2)
            sodium=np.stack([h, prof/prof.sum()])
        self.sodium=np.ascontiguousarray(sodium, dtype=np.double) #the profile in use, and its column
        self.sodium_col=float(col)
        self._sodium=_cell([self.sodium])
        etf=aos.shwfs_lgs_etf(self._lgs, ctypes.c_void_p(self._det.contents.dtf), self._sodium, self.sodium_col,
            self.hs, float(llt.get('htel', 0)), float(llt.get('za', 0)), 0)
        old=self._etf
        self._etf=etf
        if model or self._etf_model is None:
            if self._etf_model is not None and self._etf_model is not old:
                aos.etf_free_do(self._etf_model)
            self._etf_model=etf
            if self._model is not None:
                aos.shwfs_model_free(self._model)
                self._model=None
        if old is not None and old is not self._etf_model:
            aos.etf_free_do(old)
        if gpu and self._cu:
            aos.cushwfs_set_etf(self._cu, self._etf, None, self.illt)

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
            aos.cushwfs_ints_dev(out, self._cu, opd, None, nuplink, nframe, 0, self.siglev, self.wvlwts)
            return out
        opd, single=_frames(opd, self.nopd)
        nframe=opd.shape[0]
        if self._cu:
            res=aos.cushwfs_ints(self._cu, opd, self._uplink_opd, 0, self.siglev, self.wvlwts)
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
        aos.shwfs_model_mtch(self._model, {'det':self._det, 'siglev':self.siglev, 'sigrecon':0, 'radgx':radgx,
            'mtchcr':0, 'mtchfft':0})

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
            aos.cushwfs_grad_dev(out, self._cu, ints, nframe, cfg)
            return out
        nframe=ints.shape[0]
        ints=ints.reshape(nframe, -1) #the images of each frame in a C column
        if self._cu:
            res=aos.cushwfs_grad(self._cu, ints, cfg)
        else: #the frames shared by the threads
            res=aos.shwfs_grad_frames(ints, cfg)
        res=np.asarray(res).reshape(nframe, 2*self.nsa)
        return res[0] if single else res

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.cushwfs_free(self._cu)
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
        if getattr(self, '_lenslet', None):
            aos.shwfs_lenslet_free(self._lenslet)
            self._lenslet=None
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
            self._cu=aos.cupywfs_new(self._py, gpu)
            if not self._cu:
                raise RuntimeError('cupywfs_new failed (aolib.so without CUDA or invalid gpu)')
            if seed is not None:
                aos.cupywfs_noise(self._cu, int(seed), float(rne), float(bkgrnd))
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
            aos.cupywfs_ints_dev(out, self._cu, opd, nframe, self.siglev)
            return out
        opd, single=_frames(opd, self.nopd)
        nframe=opd.shape[0]
        if self._cu:
            res=np.asarray(aos.cupywfs_ints(self._cu, opd, self.siglev)).reshape(nframe, -1, self._nsa_of())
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
            aos.cupywfs_grad_dev(out, self._cu, ints, nframe)
            return out
        ints=np.asarray(ints, dtype=np.double)
        single=ints.ndim==2
        ints=ints.reshape(-1, *ints.shape[-2:])
        if self._cu:
            res=np.asarray(aos.cupywfs_grad(self._cu, ints.reshape(-1, ints.shape[-1])))
            res=res.reshape(ints.shape[0], -1)
        else:
            res=np.stack([np.asarray(aos.pywfs_grad(self._py, ints[i])).ravel() for i in range(ints.shape[0])])
        return res[0] if single else res

    def close(self):
        '''Free the C and GPU data.'''
        if getattr(self, '_cu', None):
            aos.cupywfs_free(self._cu)
            self._cu=None
        if getattr(self, '_py', None):
            aos.pywfs_free(self._py)
            self._py=None
        if getattr(self, '_rand', None):
            aos.rand_free(self._rand)
            self._rand=None
    def __del__(self):
        self.close()
