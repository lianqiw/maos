#!/usr/bin/env python3
"""Tests of the Python interface to the WFS (scripts/maos_wfs.py) and of the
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
from maos_wfs import SHWFS, PWFS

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
