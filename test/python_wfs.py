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
from maos_wfs import SHWFS, PWFS, Dither, Evl, Atm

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
        self.assertAlmostEqual(cs, -1, 12); self.assertAlmostEqual(ss, 0, 12)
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
        np.testing.assert_allclose(coeff, [3e-8, 1e-7, 2e-7], rtol=1e-10)
        self.assertLess(abs(rms[2]), 1e-25) #PTTR of a tilt
        psf=e.psf(np.zeros(e.nopd)) #diffraction limited: peak and Strehl are 1
        self.assertEqual(psf[0].shape, (32, 32))
        self.assertAlmostEqual(psf[0].max(), 1, 10)
        self.assertAlmostEqual(float(psf[1][0]), 1, 10)
        e.close()
    @need_gpu
    def test_cpu_gpu(self):
        e=Evl(**EVL)
        g=Evl(gpu=0, **EVL)
        opd=evl_opd(e)
        r1, c1=e.wfe(opd)
        r2, c2=g.wfe(opd)
        self.assertLess(rel(r1[:, :2], r2[:, :2]), 1e-5)
        self.assertLess(rel(c1, c2), 1e-5)
        for p1, p2 in zip(e.psf(opd), g.psf(opd)):
            self.assertLess(rel(p1, p2), 1e-5)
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
