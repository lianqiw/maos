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
    '''Shack-Hartmann WFS with order x order square subapertures.

    Args:
        order: number of subapertures across the aperture.
        D: aperture diameter (m). The amplitude is 1 inside it (and outside Din).
        pixtheta: pixel size (arcsec).
        pixpsa: number of pixels per subaperture along each side.
        wvl: wavelengths (m).
        wvlwts: fraction of the photons in each wavelength (default: equal).
        siglev: photons per frame of a fully illuminated subaperture.
        nx: OPD points per subaperture along each side.
        Din: diameter of the central obscuration (m).
        saat: subapertures with relative area below it are dropped.
        pixblur: pixel blur (fraction of the pixel size).
        notf: OTF size (0: from the field of view).
        gpu: CUDA device index, or None for CPU.
    '''
    def __init__(self, order, D, pixtheta, pixpsa, wvl, wvlwts=None, siglev=1000, nx=16, Din=0, saat=0.3,
                 pixblur=0.3, notf=0, gpu=None):
        dsa=D/order
        self.siglev=float(siglev)
        self.wvl=np.atleast_1d(np.asarray(wvl, dtype=np.double))
        self.wvlwts=np.full(self.wvl.size, 1/self.wvl.size) if wvlwts is None else np.asarray(wvlwts, dtype=np.double)
        saloc=aos.shwfs_saloc(order, dsa, Din, 0, 0)
        self._pts=aos.shwfs_pts(saloc, dsa, dsa/nx)
        loc=np.asarray(aos.pts2loc(self._pts))
        r=np.hypot(loc[0], loc[1])
        amp=((r<=D/2)&(r>=Din/2)).astype(np.double)
        npsa=nx*nx
        saa=np.asarray(aos.shwfs_saa(amp, npsa)).ravel()
        keep=saa>=saat
        if not keep.all(): #rebuild the subapertures with enough area
            saloc=np.asarray(saloc)[:, keep]
            aos.lib.cellfree_do(self._pts)
            self._pts=aos.shwfs_pts(saloc, dsa, dsa/nx)
            loc=np.asarray(aos.pts2loc(self._pts))
            r=np.hypot(loc[0], loc[1])
            amp=((r<=D/2)&(r>=Din/2)).astype(np.double)
            saa=saa[keep]
        self.saloc=np.asarray(saloc)
        self.loc=loc         #(2, nopd): x, y of the OPD points (m)
        self.amp=amp
        self.saa=saa
        self.nsa=saa.size
        self.nopd=amp.size
        self.pixpsa=pixpsa
        self._lenslet=aos.dict_to_struct({'pts':self._pts, 'areascale':1.}, struct=aos.shwfs_lenslet_t)
        self._det=aos.shwfs_det_new({'pts':self._pts, 'wvl':self.wvl, 'pixpsax':pixpsa, 'pixpsay':pixpsa,
            'pixthetax':pixtheta*AS2RAD, 'pixthetay':pixtheta*AS2RAD, 'pixblur':pixblur, 'notf':notf})
        self._work=None
        self._model=None
        self._cu=None
        if gpu is not None:
            self._cu=aos.cushwfs_new(ctypes.pointer(self._lenslet), self._det, None, amp, 0, gpu)
            if not self._cu:
                raise RuntimeError('cushwfs_new failed (aolib.so without CUDA or invalid gpu)')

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
            oshape=(nframe, self.nsa, self.pixpsa, self.pixpsa) if len(shape)==2 else (self.nsa, self.pixpsa, self.pixpsa)
            if out is None:
                out=_dev_zeros(opd, oshape)
            _dev_check(out, oshape, 'out')
            aos.cushwfs_ints_dev(out, self._cu, opd, None, 0, nframe, 0, self.siglev, self.wvlwts)
            return out
        opd, single=_frames(opd, self.nopd)
        nframe=opd.shape[0]
        if self._cu:
            out=aos.cushwfs_ints(self._cu, opd, None, 0, self.siglev, self.wvlwts)
            res=np.stack([np.stack(list(out[iframe])) for iframe in range(nframe)])
        else:
            if self._work is None:
                self._work=aos.shwfs_ints_work_new()
            res=np.zeros((nframe, self.nsa, self.pixpsa, self.pixpsa))
            for iframe in range(nframe):
                ints=_cell([np.zeros((self.pixpsa, self.pixpsa)) for isa in range(self.nsa)])
                cfg={'lenslet':ctypes.pointer(self._lenslet), 'amp':self.amp, 'det':self._det,
                     'opd':opd[iframe], 'siglev':self.siglev, 'wvlwts':self.wvlwts}
                aos.shwfs_ints(ints, None, None, cfg, 0, self.nsa, self._work)
                res[iframe]=np.stack(list(ints))
        return res[0] if single else res

    def _make_model(self):
        '''Matched filter from the images of a flat wavefront and their derivatives.'''
        if self._model is not None:
            return
        dtt=self._det.contents.pixthetax*0.1
        opd=np.zeros((3, self.nopd))
        opd[1]=dtt*self.loc[0]
        opd[2]=dtt*self.loc[1]
        cpu=self._cu
        self._cu=None #build the model on CPU in double precision
        try:
            i0, ix, iy=self.ints(opd)
        finally:
            self._cu=cpu
        mtche, _, i0sum, i0sumsum=aos.mtch_cell(_cell(i0), _cell((ix-i0)/dtt), _cell((iy-i0)/dtt),
                                                self._det, 1, 0, 1)
        self._model_arrays=(mtche, i0sum, i0sumsum)
        self._model=aos.dict_to_struct({'mtche':mtche, 'i0sum':i0sum, 'i0sumsum':i0sumsum}, struct=aos.shwfs_model_t)

    def grad(self, ints, algo='cog', sigmatch=1, cogthres=0, cogoff=0, out=None):
        '''Gradients (radian, x then y) from images (nsa, pixpsa, pixpsa) or (nframe, nsa, pixpsa, pixpsa)
        with algo='cog' or 'mf' (matched filter). Returns (nframe, 2*nsa), or (2*nsa,) for one frame.
        With gpu, ints may be a GPU array; the gradients are then a GPU array (out if given).'''
        dev=_is_dev(ints)
        if not dev:
            ints=np.asarray(ints, dtype=np.double)
        if not dev:
            single=ints.ndim==3
            ints=ints.reshape(-1, self.nsa, self.pixpsa, self.pixpsa)
        types={'cog':aos.PTYPE_COG if hasattr(aos, 'PTYPE_COG') else 2, 'mf':aos.PTYPE_MF if hasattr(aos, 'PTYPE_MF') else 1}
        if algo not in types:
            raise ValueError("algo should be 'cog' or 'mf'")
        if algo=='mf':
            self._make_model()
        cfg={'type':types[algo], 'saa':self.saa, 'det':self._det, 'model':ctypes.pointer(self._model) if self._model else None,
             'sigmatch':sigmatch, 'siglev':self.siglev, 'cogthres':cogthres, 'cogoff':cogoff}
        if dev:
            if not self._cu:
                raise ValueError('GPU arrays need gpu')
            shape=tuple(ints.__cuda_array_interface__['shape'])
            nframe=shape[0] if len(shape)==4 else 1
            _dev_check(ints, (nframe,)*(len(shape)==4)+(self.nsa, self.pixpsa, self.pixpsa), 'ints')
            oshape=(nframe, 2*self.nsa) if len(shape)==4 else (2*self.nsa,)
            if out is None:
                out=_dev_zeros(ints, oshape)
            _dev_check(out, oshape, 'out')
            aos.cushwfs_grad_dev(out, self._cu, ints, nframe, cfg)
            return out
        nframe=ints.shape[0]
        if self._cu:
            cells=np.empty((nframe, self.nsa), dtype=object) #C nsa x nframe
            for iframe in range(nframe):
                for isa in range(self.nsa):
                    cells[iframe, isa]=ints[iframe, isa]
            res=np.asarray(aos.cushwfs_grad(self._cu, cells, cfg)).reshape(nframe, 2*self.nsa)
        else:
            res=np.zeros((nframe, 2*self.nsa))
            for iframe in range(nframe):
                res[iframe]=np.asarray(aos.shwfs_grad(_cell(ints[iframe]), cfg)).ravel()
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
        if getattr(self, '_pts', None):
            aos.lib.cellfree_do(self._pts)
            self._pts=None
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
        gpu: CUDA device index, or None for CPU.
    '''
    def __init__(self, order, D, wvl, siglev=1000, modulate=0, nside=0, dx=0, gpu=None):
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
        if gpu is not None:
            self._cu=aos.cupywfs_new(self._py, gpu)
            if not self._cu:
                raise RuntimeError('cupywfs_new failed (aolib.so without CUDA or invalid gpu)')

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
        return res[0] if single else res

    def _nsa_of(self):
        return self._py.contents.saloc.contents.nloc

    def _nside(self):
        return self._cfg.nside

    def _ng(self):
        return 2 if self._cfg.nside>=3 and not self._cfg.raw else self._cfg.nside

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
    def __del__(self):
        self.close()
