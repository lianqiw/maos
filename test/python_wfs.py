#!/usr/bin/env python3
"""Tests of the Python interface to the WFS, science evaluation, and turbulence (scripts/maos_wfs.py) and of the
bindings it uses (scripts/libaos.py, scripts/interface.py), on CPU and, when
aolib.so has CUDA and a GPU is available, on GPU, also with CuPy and PyTorch
arrays when they are installed. Run by test/python_wfs from make check. The
output follows cmocka ([ RUN ], [ OK ], [ FAILED ], [ SKIPPED ]) for the unit
test status report. No files are read or written.
"""
import os, sys, gc, ctypes, unittest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import numpy as np
import libaos as aos
from maos_wfs import SHWFS, PWFS, Dither, Evl, Atm, Tomo, Fit, Moao
#the library computes in single precision with --disable-double: looser tolerances
SINGLE=aos.real_size==4
PLACES=6 if SINGLE else 12 #decimal places of assertAlmostEqual for values about 1
RTOL=1e-5 if SINGLE else 1e-10 #relative tolerance of a CPU result

AS2RAD=np.pi/180/3600
NGS=dict(order=6, D=3, pixtheta=0.5, pixpsa=6, wvl=[0.7e-6], siglev=1000)
LGS=dict(order=6, D=4, pixtheta=1.0, pixpsa=8, wvl=[0.589e-6], siglev=1000, llt=dict(ox=2.3, oy=0))
LGS_RADPIX=dict(LGS, radpix=6)
PYR=dict(order=8, D=2, wvl=[0.8e-6])
PYR_SMALL=dict(PYR, order=4) #pyramid WFS images on CPU take long

def rel(a, b):
    '''Largest difference relative to the largest value of a.'''
    a=np.asarray(a); b=np.asarray(b)
    return float(np.abs(a-b).max()/np.abs(a).max())

def tilt_opd(w, kw, frac=0.2):
    '''OPD of x and y tilts of frac pixel (2 frames) and the tilt (radian).'''
    x, y=w.loc
    th=frac*kw['pixtheta']*AS2RAD
    return np.stack([th*x, th*y]), th

_gpu=None
def has_gpu():
    '''Whether aolib.so can make a GPU WFS (CUDA and a GPU).'''
    global _gpu
    if _gpu is None:
        try:
            SHWFS(gpu=0, **NGS).close()
            _gpu=True
        except Exception:
            _gpu=False
    return _gpu

def need_gpu(test):
    def wrapper(self):
        if not has_gpu():
            self.skipTest('no GPU in aolib.so')
        test(self)
    wrapper.__name__=test.__name__
    return wrapper

class Bindings(unittest.TestCase):
    def test_enum_constants(self):
        self.assertEqual((aos.PTYPE_MF, aos.PTYPE_COG, aos.PTYPE_CORR), (1, 2, 3))
    def test_scalar_outputs(self):
        #leading real* arguments are returned
        cs, ss=aos.dither_position(0, 1, 4, 1, 0.)
        self.assertAlmostEqual(cs, -1, PLACES); self.assertAlmostEqual(ss, 0, PLACES)
    def test_rand_addnoise(self):
        a=np.full((6, 5), 100.)
        r=aos.rand_new(5); b=a.copy(); aos.addnoise(b, r, 0, 0, None, None, None, 0, 1); aos.rand_free(r)
        r=aos.rand_new(5); c=a.copy(); aos.addnoise(c, r, 0, 0, None, None, None, 0, 1); aos.rand_free(r)
        self.assertTrue(np.array_equal(b, c)) #the same seed reproduces
        self.assertFalse(np.array_equal(a, b))
    def test_struct_field_release(self):
        #struct** argument: field_ref() to release an ETF shared by etfprep and etfsim once
        w=SHWFS(**LGS)
        lgs=w._lgs
        etf=aos.shwfs_lgs_etf(lgs, ctypes.c_void_p(w._det.contents.dtf), w._sodium, 0., w.hs, 0., 0., 0)
        lgs.contents.etfprep=lgs.contents.etfsim=ctypes.cast(etf, ctypes.c_void_p).value
        aos.shwfs_lgs_etf_release(lgs, aos.field_ref(lgs, 'etfprep'))
        self.assertFalse(lgs.contents.etfprep)
        self.assertTrue(lgs.contents.etfsim)
        aos.shwfs_lgs_etf_release(lgs, aos.field_ref(lgs, 'etfsim'))
        self.assertFalse(lgs.contents.etfsim)
        self.assertFalse(aos.shwfs_lgs_etf_release(lgs, None))
        w.close()
    def test_generic_names(self):
        #a math routine of several types is called by its generic name only
        with self.assertRaises(AttributeError):
            aos.dshift2center
        self.assertNotIn('dshift2center', dir(aos))
        self.assertIn('shift2center', aos.__all__)
    def test_inplace_converted(self):
        #an in place routine changes the caller's array also when it is converted (dtype or memory order)
        for dt in (np.float64, np.float32, np.int64):
            for order in 'CF':
                a=np.zeros((16, 16), dtype=dt, order=order); a[2, 5]=1
                if dt==np.int64: #no integer routine: converted to double and back
                    a[2, 5]=4
                aos.shift2center(a, 0.5, 0.5)
                self.assertEqual(a.dtype, dt)
                self.assertEqual(np.unravel_index(np.argmax(a), a.shape), (8, 8), f'{np.dtype(dt).name} {order}')
    def test_inplace_cell(self):
        #the elements of a cell are written back
        A=np.empty(1, dtype=object)
        A[0]=np.asfortranarray(np.eye(3)*2) #copied to C order
        aos.cellsvd_pow(A, -1)
        self.assertTrue(np.allclose(A[0], np.eye(3)*0.5))
    def test_strict_const(self):
        #AOLIB_STRICT=1 (set by make check): C functions with const array arguments check them
        import interface
        if os.environ.get('AOLIB_STRICT', '0') in ('', '0'):
            self.skipTest('AOLIB_STRICT is not set')
        self.assertIsInstance(interface.lib.muv_direct_solve_mat, interface._StrictFunc)
        #a change of the data, or of an element of a cell, is seen
        a=np.zeros((4, 3)); c=interface.cell(a)
        s0=interface._array_snapshot(ctypes.addressof(c))
        a[1, 2]=1
        self.assertNotEqual(interface._array_snapshot(ctypes.addressof(c)), s0)
        b=np.empty(2, dtype=object); b[0]=np.zeros(3); b[1]=np.ones((2, 2))
        cb=interface.cell(b)
        s0=interface._array_snapshot(ctypes.addressof(cb))
        b[1][0, 1]=5
        self.assertNotEqual(interface._array_snapshot(ctypes.addressof(cb)), s0)
        #a const input is unchanged by a correct routine
        loc=np.array(np.meshgrid(np.arange(4.), np.arange(4.))).reshape(2, -1)*0.5
        aos.loc_mcc_ptt(loc, np.ones(16)) #does not raise
        self.assertIsInstance(interface.lib.loc_mcc_ptt, interface._StrictFunc)
    def test_const_inputs(self):
        #routines with const array arguments: AOLIB_STRICT (set by make check) checks that they do not change them
        x, y=np.meshgrid(np.arange(17.), np.arange(17.))
        loc=np.vstack((x.ravel(), y.ravel()))*0.25-2
        amp=(np.hypot(loc[0], loc[1])<2.1)*1.
        sx, sy=np.meshgrid(np.arange(4.), np.arange(4.))
        saloc=np.vstack((sx.ravel(), sy.ravel()))-2
        saa=np.ones(16)
        self.assertEqual(aos.mkg(loc, loc, amp, saloc, saa, 0.3, 1., 0., 0., 1).shape, (289, 32)) #Python shape: transposed
        aos.mkz(loc, np.ones(289), saloc, 0, 1., 0., 0.) #every subaperture illuminated
        aos.mkw_amp(loc, amp/amp.sum())
        aos.mkw_annular(loc, 0., 0., 0., 2.)
        imcc=np.linalg.inv(aos.loc_mcc_ptt(loc, amp))
        opd=loc[0]*0.1+1
        aos.loc_remove_ptt(opd, loc, amp, imcc, 0)
        self.assertLess(np.abs(opd*amp).max(), 1e-10)
        aos.loc_circle_add(opd, loc, 0., 0., 1., 0., 1.)
        aos.laplacian_loc(loc, 0.2, 1.)
        aos.loc2mat(loc, 1)
        aos.stfun_kolmogorov(loc, 0.2)
        aos.zernike(loc, 4., 0, 3, 0)
        aos.zernike_remove([loc[0].copy()], loc, 4., amp, 3)
        actcpl=[np.ones(289)]; actcpl[0][:3]=0
        aos.slaving([loc], actcpl, None, None, 0.5, 1., 1)
        aos.act_extrap([loc], actcpl, 0.5, 0)
        isfloat=np.zeros(289, dtype=np.int64); isfloat[5]=1
        aos.act_float_interp([loc], [isfloat])
        aos.invpsd_layers([loc], 0.2, 30., np.ones(1))
        aos.kl_vonkarman(loc, 0, 30.)
        aos.turbcov(np.arange(10.), 10., 0.2, 30.)
        aos.psd1d(np.random.default_rng(1).standard_normal(256), 4)
    def test_struct_writeback(self):
        #a dict for a struct that C may change: its converted arrays are written back
        import interface
        x, y=np.meshgrid(np.arange(8.), np.arange(8.))
        loc=np.vstack((x.ravel(), y.ravel()))*0.5
        other=np.float32 if np.dtype(interface.np_real)==np.float64 else np.float64
        phiout=np.zeros(64, dtype=other) #converted for the real* field
        aos.prop({'locin':loc, 'phiin':loc[0].copy(), 'locout':loc, 'phiout':phiout, 'alpha':1.})
        self.assertTrue(np.allclose(phiout, loc[0], atol=1e-5))
    def test_sparse_inout(self):
        #a sparse matrix that C may change in place cannot be passed back to scipy
        import scipy.sparse as sps
        x, y=np.meshgrid(np.arange(4.), np.arange(4.))
        loc=np.vstack((x.ravel(), y.ravel()))
        with self.assertRaises(TypeError):
            aos.loc_reduce_sp(loc, sps.csr_array(np.eye(16)), 1, 0)
    def test_inplace_readonly(self):
        #C may not change an array that is not writable: an error instead of a lost change
        a=np.zeros((16, 16)); a[2, 5]=1; a.flags.writeable=False
        with self.assertRaises(ValueError):
            aos.shift2center(a, 0.5, 0.5)
        self.assertEqual(a[2, 5], 1)
        b=np.zeros((16, 16)); b.flags.writeable=False
        aos.shift2center(b, 0.5, 0.5) #not changed: no error
    def test_fixed_arrays(self):
        #outputs of fixed size (real grad[2]) are returned as arrays, also by the float routines
        for dt in (np.float64, np.float32):
            a=np.zeros((8, 8), dtype=dt); a[3, 5]=1
            sum_, grad=aos.cog(a, 0, 0, 0, 0, 0, None)
            self.assertEqual(len(grad), 2)
            self.assertAlmostEqual(float(grad[0]), 5-3.5, 5); self.assertAlmostEqual(float(grad[1]), 3-3.5, 5) #from the center (n-1)/2
        #a const input of fixed size is checked
        with self.assertRaises(ValueError):
            aos.loc_add_ptt(np.zeros(4), [1, 2], np.zeros((2, 4)))
    def test_inout_no_copy(self):
        #an argument that C may change cannot be a copy: coordinates, numbers, lists of numbers
        rdt=np.float32 if SINGLE else np.float64 #the type of the library
        loc=np.array([[0., 1, 0, 1], [0, 0, 1, 1]], dtype=rdt)
        aos.loc_shift(loc, 1, 2)
        self.assertTrue(np.allclose(loc[0], [1, 2, 1, 2])); self.assertTrue(np.allclose(loc[1], [2, 2, 3, 3]))
        with self.assertRaises(TypeError):
            aos.loc_shift(loc.astype(np.float64 if SINGLE else np.float32), 1, 2)
        with self.assertRaises(TypeError):
            aos.shift2center([[0., 1], [0, 0]], 0.5, 0.5)
        A=[np.asfortranarray(np.eye(3)*2)] #a list of arrays is a cell: the elements are written back
        aos.cellsvd_pow(A, -1)
        self.assertTrue(np.allclose(A[0], np.eye(3)*0.5))

class ShwfsCpu(unittest.TestCase):
    def check_tilt(self, kw, algos, tol):
        w=SHWFS(**kw)
        opd, th=tilt_opd(w, kw)
        ints=w.ints(opd)
        self.assertEqual(ints.shape, (2, w.nsa, w.pixpsay, w.pixpsax))
        for algo in algos:
            g=w.grad(ints, algo)
            self.assertEqual(g.shape, (2, 2*w.nsa))
            gx=g[0, :w.nsa].mean()/th; gy=g[1, w.nsa:].mean()/th
            self.assertLess(abs(gx-1), tol, f'{algo} x tilt {gx}')
            self.assertLess(abs(gy-1), tol, f'{algo} y tilt {gy}')
            self.assertLess(abs(g[0, w.nsa:].mean()/th), tol, f'{algo} y of x tilt') #no cross talk
        w.close()
    def test_ngs(self):
        self.check_tilt(NGS, ('cog', 'mf', 'corr'), 0.1)
    def test_ngs_r0(self):
        self.check_tilt(dict(NGS, r0=0.2), ('mf', 'corr'), 0.2)
    def test_lgs(self):
        self.check_tilt(LGS, ('mf',), 0.1)
    def test_lgs_radpix(self):
        self.check_tilt(LGS_RADPIX, ('mf',), 0.1)
    def test_single_frame(self):
        w=SHWFS(**NGS)
        opd, _=tilt_opd(w, NGS)
        i2=w.ints(opd); i1=w.ints(opd[0])
        self.assertEqual(i1.shape, i2.shape[1:])
        self.assertTrue(np.allclose(i1, i2[0]))
        self.assertEqual(w.grad(i1, 'cog').shape, (2*w.nsa,))
        w.close()

class ShwfsOptions(unittest.TestCase):
    '''NCPA in the model, detector options, and the sodium profile.'''
    def test_opdbias(self):
        #focus of 300 nm in each subaperture blurs the images: the matched filter needs it in the model
        w=SHWFS(**NGS); x, y=w.loc; sx, sy=w.saloc; dsa=NGS['D']/NGS['order']
        isa=np.repeat(np.arange(w.nsa), w.nopd//w.nsa)
        ncpa=300e-9*(((x-sx[isa]-dsa/2)**2+(y-sy[isa]-dsa/2)**2)/(dsa/2)**2-0.5)
        w.close()
        tilt={}
        for ob in (None, ncpa):
            w=SHWFS(opdbias=ob, **NGS); opd, th=tilt_opd(w, NGS)
            g=w.grad(w.ints(opd+ncpa), 'mf'); tilt[ob is not None]=g[0, :w.nsa].mean()/th; w.close()
        self.assertLess(abs(tilt[True]-1), 0.06)
        self.assertGreater(abs(tilt[False]-1), 0.2)
    def check_pixoff(self, gpu):
        w0=SHWFS(gpu=gpu, **NGS); w1=SHWFS(gpu=gpu, pixoffx=0.5, **NGS); gc.collect()
        z=np.zeros(w0.nopd); th=NGS['pixtheta']*AS2RAD
        d=w1.grad(w1.ints(z), 'cog')-w0.grad(w0.ints(z), 'cog')
        self.assertLess(abs(d[:w0.nsa].mean()/th-0.5), 0.05)
        self.assertLess(abs(d[w0.nsa:].mean()/th), 0.01)
        w0.close(); w1.close()
    def test_pixoff_cpu(self):
        self.check_pixoff(None)
    @need_gpu
    def test_pixoff_gpu(self):
        self.check_pixoff(0)
    def check_bkgrnd2(self, gpu):
        r=SHWFS(gpu=gpu, **NGS); b2=np.full((r.nsa, r.pixpsay, r.pixpsax), 7.)
        w=SHWFS(gpu=gpu, seed=2, bkgrnd2=b2, bkgrnd2c=np.zeros_like(b2), **NGS); gc.collect()
        z=np.zeros((200, w.nopd))
        self.assertLess(abs((w.ints(z)-r.ints(z[:1])[0]).mean()-7), 0.1) #not removed
        w.close(); r.close()
    def test_bkgrnd2_cpu(self):
        self.check_bkgrnd2(None)
    @need_gpu
    def test_bkgrnd2_gpu(self):
        self.check_bkgrnd2(0)
    def test_frames(self):
        #images of several frames equal those of each frame
        w=SHWFS(**LGS); opd, _=tilt_opd(w, LGS)
        i2=w.ints(opd)
        self.assertTrue(np.array_equal(i2[1], w.ints(opd[1])))
        g2=w.grad(i2, 'mf')
        self.assertTrue(np.array_equal(g2[1], w.grad(i2[1], 'mf')))
        w.close()
    def test_set_sodium(self):
        h=np.linspace(75e3, 105e3, 301)
        thin=np.exp(-((h-90e3)/2e3)**2); thick=np.exp(-((h-92e3)/8e3)**2)
        sodium=np.stack([h, thin/thin.sum(), thick/thick.sum()])
        res={}
        for gpu in (None, 0) if has_gpu() else (None,):
            w=SHWFS(gpu=gpu, **dict(LGS, llt=dict(LGS['llt'], sodium=sodium, col=0)))
            opd, _=tilt_opd(w, LGS)
            i0=w.ints(opd); w.grad(i0, 'mf'); model=w._model
            w.set_sodium(sodium, 1) #the simulation only
            i1=w.ints(opd)
            self.assertIs(w._model, model) #the model is kept
            w.set_sodium(sodium, 0.5, model=True)
            self.assertIsNone(w._model) #remade at the next use
            ih=w.ints(opd); w.grad(ih, 'mf')
            res[gpu]=(i0, i1, ih); w.close()
        i0, i1, ih=res[None]
        self.assertGreater(rel(i0, i1), 0.05) #thicker and lower layer
        self.assertGreater(rel(ih, i0), 0.01); self.assertGreater(rel(ih, i1), 0.01) #half way
        if 0 in res:
            for a, b in zip(res[None], res[0]):
                self.assertLess(rel(a, b), 1e-4)

class SodiumFit(unittest.TestCase):
    def test_fit_sodium(self):
        #an elongated LGS whose actual profile has two layers, with the model of a single Gaussian layer at first
        h=np.linspace(80e3, 105e3, 251)
        two=np.exp(-((h-88e3)/1.5e3)**2)+0.6*np.exp(-((h-95e3)/2e3)**2); two/=two.sum()
        kw=dict(order=10, D=8, pixtheta=1.0, pixpsa=12, wvl=[0.589e-6], siglev=1000)
        w=SHWFS(**dict(kw, llt=dict(ox=4.5, oy=0)))
        w.set_sodium(np.stack([h, two]), sim=True, model=False) #the actual profile
        x, y=w.loc; th=0.2*AS2RAD
        i0=w.ints(np.zeros(w.nopd)) #centered, as averaged in closed loop
        itilt=w.ints(th*x)
        def offset_gain(): #rms of the gradients of i0 (where the loop holds the spots), and the gain of a tilt
            g0=w.grad(i0, 'mf'); g1=w.grad(itilt, 'mf')
            return np.sqrt(np.mean(g0**2)), (g1-g0)[:w.nsa].mean()/th
        off0, _=offset_gain()
        sodium, grad=w.fit_sodium(i0, update_model=True)
        self.assertEqual(sodium.shape[0], 2)
        self.assertAlmostEqual(sodium[1].sum(), 1, 6)
        peaks=sodium[0][1:-1][(sodium[1][1:-1]>sodium[1][:-2])&(sodium[1][1:-1]>sodium[1][2:])&(sodium[1][1:-1]>0.2*sodium[1].max())]
        self.assertEqual(len(peaks), 2) #the two layers (their altitude is degenerate with focus)
        self.assertLess(abs(peaks[1]-peaks[0]-7e3), 2e3)
        off1, gain1=offset_gain()
        self.assertGreater(off0, 0.08*AS2RAD) #the wrong profile (0.11 arcsec rms; 0.001 with the actual one)
        self.assertLess(off1, 0.02*AS2RAD) #0.014 arcsec
        self.assertLess(abs(gain1-1), 0.08) #0.95 (0.96 with the actual profile)
        w.close()

class Dithering(unittest.TestCase):
    def test_mf(self):
        #the matched filter of an LGS with the wrong sodium profile is remade from the dithered images
        h=np.linspace(80e3, 105e3, 251)
        two=np.exp(-((h-88e3)/1.5e3)**2)+0.6*np.exp(-((h-95e3)/2e3)**2); two/=two.sum()
        w=SHWFS(**dict(order=10, D=8, pixtheta=1.0, pixpsa=12, wvl=[0.589e-6], siglev=1000, llt=dict(ox=4.5, oy=0)))
        w.set_sodium(np.stack([h, two]), sim=True, model=False)
        x, y=w.loc; th=0.2*AS2RAD; itilt=w.ints(th*x)
        self.assertGreater(abs(w.grad(itilt, 'mf')[:w.nsa].mean()/th-1), 0.3)
        d=Dither(w, amp=0.1, npoint=4, pllrat=40, ograt=2, ogskip=1, mode='mf')
        tt=d.commands(120)
        ints=w.ints(tt[:, 0:1]*x+tt[:, 1:2]*y)
        g=d.update(ints, w.grad(ints, 'mf'))
        self.assertEqual(d.nupdate, 1)
        self.assertLess(abs(d.deltam), 0.05) #phase locked
        self.assertLess(abs(d.a2m/(0.1*AS2RAD)-1), 0.01)
        self.assertLess(abs(d.a2me/(0.1*AS2RAD)-1), 0.05)
        self.assertLess(g[-40:, :w.nsa].mean(axis=1).std(), 0.1*0.1*AS2RAD) #the dithering is removed (its std was 1.2 amp)
        gm=w.grad(itilt, 'mf')
        self.assertLess(abs(gm[:w.nsa].mean()/th-1), 0.03)
        self.assertLess(abs(gm[w.nsa:].mean()/th), 0.02)
        d.close(); w.close()
    def test_cog(self):
        w=SHWFS(**dict(order=10, D=8, pixtheta=1.0, pixpsa=6, wvl=[0.589e-6], siglev=1000, llt=dict(ox=4.5, oy=0)))
        x, y=w.loc; th=0.05*AS2RAD
        base=w.grad(w.ints(np.zeros(w.nopd)), 'cog')
        gain=lambda s: ((w.grad(w.ints(th*x), 'cog')-base)*s)[:w.nsa].mean()/th
        d=Dither(w, amp=0.1, npoint=4, pllrat=40, ograt=2, ogskip=1, gog=1, mode='cog')
        for rep in range(3):
            tt=d.commands(80)
            d.update(None, w.grad(w.ints(tt[:, 0:1]*x+tt[:, 1:2]*y), 'cog'))
        self.assertEqual(d.nupdate, 2)
        self.assertLess(abs(gain(d.gradscale)-1), abs(gain(1)-1)) #closer to unity gain
        self.assertLess(abs(gain(d.gradscale)-1), 0.03)
        d.close(); w.close()

def noise_stats(cls, kw, gpu, nf=200, rne=3., bkgrnd=20.):
    '''Mean and variance of the noise relative to the expected values, and whether a seed reproduces it.'''
    ref=cls(gpu=gpu, **kw); w=cls(gpu=gpu, rne=rne, bkgrnd=bkgrnd, seed=1, **kw)
    opd=np.zeros((nf, w.nopd))
    i0=ref.ints(opd[:1])[0]; d=w.ints(opd)-i0
    expv=np.maximum(i0, 0)+bkgrnd+rne**2
    z=np.sqrt(((d.mean(0)/np.sqrt(expv/nf))**2).mean())
    ratio=d.var(0).mean()/expv.mean()
    w2=cls(gpu=gpu, rne=rne, bkgrnd=bkgrnd, seed=1, **kw)
    same=np.array_equal(w2.ints(opd[:3]), cls(gpu=gpu, rne=rne, bkgrnd=bkgrnd, seed=1, **kw).ints(opd[:3]))
    for o in (ref, w, w2): o.close()
    return z, ratio, same

class Noise(unittest.TestCase):
    def check(self, cls, kw, gpu, nf=200):
        z, ratio, same=noise_stats(cls, kw, gpu, nf)
        self.assertLess(abs(z-1), 0.3, f'rms of the mean of the noise in sigma {z}')
        self.assertLess(abs(ratio-1), 0.1, f'variance ratio {ratio}')
        self.assertTrue(same)
    def test_shwfs_cpu(self):
        self.check(SHWFS, NGS, None)
    def test_pwfs_cpu(self):
        self.check(PWFS, PYR_SMALL, None, 60)
    @need_gpu
    def test_shwfs_gpu(self):
        self.check(SHWFS, NGS, 0)
    @need_gpu
    def test_pwfs_gpu(self):
        self.check(PWFS, PYR, 0)

class Pwfs(unittest.TestCase):
    def test_cpu(self):
        p=PWFS(**PYR)
        x, y=p.loc
        g=p.grad(p.ints(np.stack([20e-9*x, -20e-9*x])))
        self.assertEqual(g.shape, (2, p._ng()*p._nsa_of()))
        self.assertTrue(np.allclose(g[0], -g[1], atol=1e-3*np.abs(g).max())) #opposite tilts
        p.close()
    @need_gpu
    def test_cpu_gpu(self):
        res=[]
        for gpu in (None, 0):
            p=PWFS(gpu=gpu, **PYR); x, y=p.loc
            i=p.ints(np.stack([20e-9*x, 15e-9*(x*x-y*y)])); res.append((i, p.grad(i))); p.close()
        self.assertLess(rel(res[0][0], res[1][0]), 1e-4)
        self.assertLess(rel(res[0][1], res[1][1]), 1e-4)
    @need_gpu
    def test_mkg_gpu(self):
        '''GPU interaction matrix of points only in the pupil, edge ones included:
        the OPD of a poke is interpolated with the weights normalized by those of
        the points present, as prop_nongrid() does on CPU.'''
        p=PWFS(gpu=0, **PYR); x, y=p.loc
        dx=PYR['D']/PYR['order']
        g1=np.arange(-PYR['order']//2-1, PYR['order']//2+2)*dx
        xx, yy=np.meshgrid(g1, g1); m=np.hypot(xx, yy)<=PYR['D']/2+0.5*dx
        loc=np.vstack((xx[m], yy[m]))
        hat=lambda j: np.clip(1-np.abs(x-loc[0,j])/dx, 0, None)*np.clip(1-np.abs(y-loc[1,j])/dx, 0, None)
        wt=sum(hat(j) for j in range(loc.shape[1]))
        ipoke=[np.argmin(np.hypot(loc[0]-a, loc[1]-b)) for a, b in ((1, 0), (0, 1), (0.25, 0.25))]
        mod=np.zeros((len(ipoke), loc.shape[1])); mod[np.arange(len(ipoke)), ipoke]=1
        gg=np.asarray(aos.gpu_pywfs_mkg(p._cu, loc, None, mod, 0., 0.))
        poke=1e-7
        opd=np.stack([np.zeros_like(x)]+[poke*np.where(wt>1e-6, hat(j)/np.maximum(wt, 1e-6), 0) for j in ipoke])
        g=p.grad(p.ints(opd))
        self.assertLess(rel(gg, (g[1:]-g[0])/poke), 1e-2)
        p.close()

class ShwfsGpu(unittest.TestCase):
    def check(self, kw):
        res=[]
        for gpu in (None, 0):
            w=SHWFS(gpu=gpu, **kw)
            opd, _=tilt_opd(w, kw)
            i=w.ints(opd); res.append([i]+[w.grad(i, a) for a in ('cog', 'mf', 'corr')]); w.close()
        for k, name in enumerate(('ints', 'cog', 'mf', 'corr')):
            self.assertLess(rel(res[0][k], res[1][k]), 1e-4, name)
    @need_gpu
    def test_ngs(self):
        self.check(NGS)
    @need_gpu
    def test_lgs(self):
        self.check(LGS)
    @need_gpu
    def test_lgs_radpix(self):
        self.check(LGS_RADPIX)

EVL=dict(D=4, wvl=[0.8e-6, 1.6e-6], psfsize=[32, 1])
def evl_opd(e):
    '''OPD of 2 frames: piston and tip/tilt, and a smooth aberration.'''
    x, y=e.loc
    return np.stack([1e-7*x+2e-7*y+3e-8, 5e-8*np.sin(3*x)*np.cos(2*y)+1e-8*x])

class Evaluation(unittest.TestCase):
    def test_cpu(self):
        e=Evl(**EVL)
        x, y=e.loc
        rms, coeff=e.wfe(1e-7*x+2e-7*y+3e-8)
        np.testing.assert_allclose(coeff, [3e-8, 1e-7, 2e-7], rtol=RTOL)
        self.assertLess(abs(rms[2]), 1e-17 if SINGLE else 1e-25) #PTTR of a tilt (the tilt variance is about 1e-14)
        psf=e.psf(np.zeros(e.nopd)) #diffraction limited: peak and Strehl are 1
        self.assertEqual(psf[0].shape, (32, 32))
        self.assertAlmostEqual(psf[0].max(), 1, PLACES-2)
        self.assertAlmostEqual(float(psf[1][0]), 1, PLACES-2)
        e.close()
    @need_gpu
    def test_cpu_gpu(self):
        e=Evl(**EVL)
        g=Evl(gpu=0, **EVL)
        opd=evl_opd(e)
        r1, c1=e.wfe(opd)
        r2, c2=g.wfe(opd)
        tol=1e-4 if SINGLE else 1e-5 #the GPU computes in single precision; with --disable-double also the CPU
        self.assertLess(rel(r1[:, :2], r2[:, :2]), tol)
        self.assertLess(rel(c1, c2), tol)
        for p1, p2 in zip(e.psf(opd), g.psf(opd)):
            self.assertLess(rel(p1, p2), tol)
        e.close(); g.close()

ATM=dict(r0=0.15, ht=[0, 5e3], wt=[0.7, 0.3], ws=[10, 20], wdir=[0, 1], nx=256, dx=1/32)
ATM_ARGS=dict(nframe=3, dt=0.01, isim0=1000, thetax=1e-5, thetay=-2e-5, hs=90e3)

class Turbulence(unittest.TestCase):
    def test_cpu(self):
        a=Atm(**ATM)
        e=Evl(D=2, wvl=[1e-6], dx=1/32)
        o=a.opd(e.loc, nframe=2, dt=0.01)
        self.assertEqual(o.shape, (2, e.nopd))
        #frozen flow: the ground layer alone moves by its wind
        a1=Atm(**dict(ATM, ht=[0], wt=[1], ws=[16], wdir=[0]))
        o1=a1.opd(e.loc, nframe=3, dt=1/32/16) #one sample per step
        x, y=e.loc
        o2=a1.opd(np.stack([x-1/32, y])) #the screen moves along +x
        self.assertLess(rel(o1[1], o2), 1e-12)
        a.close(); a1.close(); e.close()
    @need_gpu
    def test_cpu_gpu(self):
        a=Atm(**ATM)
        g=Atm(gpu=0, **ATM)
        e=Evl(D=2, wvl=[1e-6], dx=1/32)
        self.assertLess(rel(a.opd(e.loc, **ATM_ARGS), g.opd(e.loc, **ATM_ARGS)), 1e-4)
        a.close(); g.close(); e.close()

TOMO=dict(D=4, dsa=0.5, ht=[0, 6000], wt=[0.7, 0.3], r0=0.2, thetax=[5e-5, -5e-5, 0], thetay=[0, 5e-5, 0],
    hs=[90e3, 90e3, np.inf], nea=[1e-12, 2e-12, 4e-12], ttr=[1, 1, 0])
def relcell(a, b):
    '''Maximum difference of two lists of arrays relative to the maximum of the first.'''
    return max(np.abs(x-y).max() for x, y in zip(a, b))/max(np.abs(x).max() for x in a)
def dm_grid(n, dact):
    '''Actuator grid of n*n actuators at spacing dact, centered.'''
    g=(np.arange(n)-(n-1)/2)*dact
    return np.vstack([a.ravel() for a in np.meshgrid(g, g)])

class Reconstruction(unittest.TestCase):
    '''Tomography, DM fitting, MOAO, and the MVM (Tomo, Fit, Moao) on CPU and GPU.'''
    def test_tomo_cpu(self):
        t=Tomo(**TOMO)
        self.assertEqual(len(t.saloc), 3)
        self.assertEqual([float(x.keys['ht']) for x in t.xloc], [0., 6000.])
        rng=np.random.default_rng(1)
        x=[rng.standard_normal(l.shape[-1]) for l in t.xloc]
        y=[rng.standard_normal(l.shape[-1]) for l in t.xloc]
        a=sum(np.dot(u, v) for u, v in zip(x, t.L(y))); b=sum(np.dot(u, v) for u, v in zip(t.L(x), y))
        self.assertLess(abs(a-b)/abs(a), RTOL*1e3) #L is symmetric
        g=[rng.standard_normal(n)*1e-6 for n in t.ngrad]
        _, r1=t.solve(t.R(g))
        t.maxit=100
        _, r2=t.solve(t.R(g))
        self.assertLess(r2, r1) #CG converges
        t.close()
    @need_gpu
    def test_tomo_cpu_gpu(self):
        tc=Tomo(**TOMO); tg=Tomo(gpu=0, **TOMO)
        rng=np.random.default_rng(2)
        g=[rng.standard_normal(n)*1e-6 for n in tc.ngrad]
        x=[rng.standard_normal(l.shape[-1])*1e-7 for l in tc.xloc]
        self.assertLess(relcell(tc.R(g), tg.R(g)), 1e-4)
        self.assertLess(relcell(tc.Rt(x), tg.Rt(x)), 1e-4)
        self.assertLess(relcell(tc.L(x), tg.L(x)), 1e-4)
        b=tc.R(g)
        self.assertLess(relcell(tc.solve(b)[0], tg.solve(b)[0]), 1e-3)
        tc.close(); tg.close()
    def test_fit_tilt(self):
        '''A DM at the ground fits a tilted ground layer: the commands are the tilt at the actuators.'''
        t=Tomo(**TOMO)
        xl=t.xloc[0]
        a=dm_grid(13, 0.5)
        f=Fit([xl], [a], [0], D=4)
        cmd=f.solve([1e-7*xl[0]+2e-7*xl[1]])[0]
        inside=np.hypot(a[0], a[1])<1.5
        np.testing.assert_allclose(cmd[inside], (1e-7*a[0]+2e-7*a[1])[inside], atol=0.02*4e-7)
        f.close(); t.close()
    @need_gpu
    def test_fit_cpu_gpu(self):
        t=Tomo(**TOMO)
        a=[dm_grid(13, 0.5), dm_grid(15, 0.5)]
        kw=dict(D=4, thetax=[0, 5e-5], thetay=[0, -5e-5])
        fc=Fit(t.xloc, a, [0, 6000], **kw); fg=Fit(t.xloc, a, [0, 6000], gpu=0, **kw)
        rng=np.random.default_rng(3)
        x=[rng.standard_normal(l.shape[-1])*1e-7 for l in t.xloc]
        c=[rng.standard_normal(v.shape[-1])*1e-7 for v in a]
        self.assertLess(relcell(fc.rhs(x), fg.rhs(x)), 1e-4)
        self.assertLess(relcell(fc.lhs(c), fg.lhs(c)), 1e-4)
        fc.close(); fg.close(); t.close()

    def test_tomo_precond(self):
        '''The Fourier domain preconditioner converges in few iterations, the same on CPU and GPU.'''
        tp=Tomo(precond=True, maxit=10, **TOMO)
        rng=np.random.default_rng(4)
        g=[rng.standard_normal(n)*1e-6 for n in tp.ngrad]
        b=tp.R(g)
        xp, rp=tp.solve(b)
        tc=Tomo(maxit=10, **TOMO)
        _, rc=tc.solve(tc.R(g))
        self.assertLess(rp, 0.01)
        self.assertLess(rp, rc/10)
        if has_gpu():
            tg=Tomo(precond=True, maxit=10, gpu=0, **TOMO)
            xg, rg=tg.solve(b)
            self.assertLess(relcell(xp, xg), 1e-2)
            tg.close()
        tp.close(); tc.close()
    def test_mvm(self):
        '''The MVM applied to gradients solves the DM fitting of the reconstructed layers, as the
        iterative reconstruction does.'''
        t=Tomo(precond=True, maxit=100, **TOMO)
        f=Fit(t.xloc, [dm_grid(13, 0.5)], [0], D=4, maxit=100, assemble=True)
        rng=np.random.default_rng(5)
        g=[rng.standard_normal(n)*1e-6 for n in t.ngrad]
        mvm=t.mvm(f)
        self.assertEqual(mvm.shape, (13*13, sum(t.ngrad)))
        am=mvm@np.concatenate(g)
        b=f.rhs(t.reconstruct(g))[0]
        #CG stops at a residual of sqrt(epsilon); the fitting is ill conditioned, so in single precision
        #the commands differ in the modes it hardly constrains, while both solve the normal equation
        self.assertLess(np.linalg.norm(f.lhs([am])[0]-b)/np.linalg.norm(b), 1e-2 if SINGLE else 1e-6)
        if not SINGLE:
            a=f.solve(t.reconstruct(g))[0]
            self.assertLess(np.abs(am-a).max()/np.abs(a).max(), 1e-4)
        f.close(); t.close()
    def test_moao(self):
        '''MOAO of a ground layer tilt without common DMs reproduces the tilt, the same on GPU.'''
        t=Tomo(**TOMO)
        a=dm_grid(13, 0.5)
        x=[1e-7*t.xloc[0][0]+2e-7*t.xloc[0][1], np.zeros(t.xloc[1].shape[-1])]
        kw=dict(thetax=[0, 5e-5], thetay=[0, -5e-5], lrt_ptt=False)
        m=Moao(a, 4, t.xloc, **kw)
        c=m.solve(x)
        inside=np.hypot(a[0], a[1])<1.5
        for ci in c:
            np.testing.assert_allclose(ci[inside], (1e-7*a[0]+2e-7*a[1])[inside], atol=0.02*4e-7)
        if has_gpu():
            ac=Fit(t.xloc, [a], [0], D=4).solve(x)
            mg=Moao(a, 4, t.xloc, dmloc=[a], dmht=[0], gpu=0, **kw)
            mc=Moao(a, 4, t.xloc, dmloc=[a], dmht=[0], **kw)
            self.assertLess(relcell(mc.solve(x, ac), mg.solve(x, ac)), 1e-2)
            mg.close(); mc.close()
        m.close(); t.close()

class Loop(unittest.TestCase):
    '''Open loop correction: turbulence, Shack-Hartmann WFS, tomography, DM fitting, and science evaluation.'''
    def run_loop(self, gpu):
        D, order=4, 8
        dsa=D/order
        tx=np.array([30, -15, -15])*AS2RAD; ty=np.array([0, 26, -26])*AS2RAD
        atm=Atm(r0=0.2, ht=[0, 6e3], wt=[0.7, 0.3], ws=[10, 15], wdir=[0, 1], nx=512, gpu=gpu)
        wfs=SHWFS(order=order, D=D, pixtheta=0.5, pixpsa=6, wvl=[0.7e-6], siglev=1e4, r0=0.2, gpu=gpu)
        evl=Evl(D=D, wvl=[1.65e-6], dx=1/16, gpu=gpu)
        tomo=Tomo(D=D, dsa=dsa, ht=[0, 6e3], wt=[0.7, 0.3], r0=0.2, thetax=tx, thetay=ty, hs=[np.inf]*3,
                  nea=[(0.02*AS2RAD)**2]*3, saloc=wfs.saloc, precond=True, gpu=gpu)
        aloc=dm_grid(order+3, dsa) #a ring of actuators outside the aperture
        fit=Fit(tomo.xloc, [aloc], [0], D=D, gpu=gpu)
        H=aos.mkh({'locin':aloc, 'locout':evl.loc, 'alpha':1.}).T #DM to the science OPD
        grad=[wfs.grad(wfs.ints(atm.opd(wfs.loc, thetax=x, thetay=y)[0]), algo='mf') for x, y in zip(tx, ty)]
        cmd,=fit.solve(tomo.reconstruct(grad))
        opd=atm.opd(evl.loc)[0]
        res=np.sqrt(evl.wfe(opd-H@cmd)[0].ravel()[0]), np.sqrt(evl.wfe(opd)[0].ravel()[0]) #PR WFE
        for o in fit, tomo, evl, wfs, atm:
            o.close()
        return res
    def test_open_loop(self):
        res, ol=self.run_loop(None)
        self.assertLess(res, 0.4*ol)
    @need_gpu
    def test_open_loop_gpu(self):
        res, ol=self.run_loop(None)
        resg, olg=self.run_loop(0)
        self.assertAlmostEqual(olg/ol, 1, delta=1e-3)
        self.assertAlmostEqual(resg/res, 1, delta=2e-2)

class DeviceArrays(unittest.TestCase):
    '''GPU arrays (__cuda_array_interface__) give the same results as host arrays.'''
    def check(self, lib, to_dev, to_host):
        w=SHWFS(gpu=0, **LGS)
        opd, _=tilt_opd(w, LGS)
        ih=w.ints(opd)
        idev=w.ints(to_dev(opd))
        self.assertEqual(rel(ih, to_host(idev)), 0)
        for algo in ('cog', 'mf', 'corr'):
            self.assertEqual(rel(w.grad(ih, algo), to_host(w.grad(idev, algo))), 0, algo)
        with self.assertRaises(ValueError): #float64 is not the GPU type
            w.ints(to_dev(opd).astype(lib.float64) if lib.__name__=='cupy' else to_dev(opd).double())
        w.close()
        e=Evl(gpu=0, **EVL)
        opd=evl_opd(e)
        rh, ch=e.wfe(opd)
        rd, cd=e.wfe(to_dev(opd))
        self.assertEqual(rel(ch, cd), 0)
        for ph, pd in zip(e.psf(opd), e.psf(to_dev(opd))):
            self.assertLess(rel(ph, to_host(pd).reshape(ph.shape)), 1e-6)
        a=Atm(gpu=0, **ATM)
        oh=a.opd(e.loc, **ATM_ARGS)
        od=to_dev(np.zeros_like(oh))
        a.opd(e.loc, out=od, **ATM_ARGS)
        self.assertEqual(rel(oh, to_host(od)), 0)
        a.close()
        e.close()
    @need_gpu
    def test_cupy(self):
        try:
            import cupy as cp
        except Exception:
            self.skipTest('no CuPy')
        self.check(cp, lambda a: cp.asarray(a, dtype=cp.float32), cp.asnumpy)
    @need_gpu
    def test_torch(self):
        try:
            import torch
        except Exception:
            self.skipTest('no PyTorch')
        self.check(torch, lambda a: torch.tensor(a, dtype=torch.float32, device='cuda'), lambda a: a.cpu().numpy())

def main():
    '''Run the tests with output in the format of cmocka. Returns the number of failures.'''
    suite=unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__])
    nfail=0
    def tests(s):
        for t in s:
            if isinstance(t, unittest.TestSuite):
                yield from tests(t)
            else:
                yield t
    for t in tests(suite):
        name=t.id().split('.', 1)[1]
        print(f'[ RUN      ] {name}', flush=True)
        r=unittest.TestResult()
        t.run(r)
        if r.errors or r.failures:
            nfail+=1
            for _, tb in r.errors+r.failures:
                print(tb)
            print(f'[  FAILED  ] {name}', flush=True)
        elif r.skipped:
            print(f'[  SKIPPED ] {name}: {r.skipped[0][1]}', flush=True)
        else:
            print(f'[       OK ] {name}', flush=True)
    return nfail

if __name__=='__main__':
    sys.exit(1 if main() else 0)
