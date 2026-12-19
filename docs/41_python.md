\page page41_python Python Interface

\tableofcontents

MAOS comes with Python modules in the `scripts` folder to read the results,
call the C routines of `aos` and `math`, and simulate wavefront sensors on CPU
or GPU. This page starts with the common tasks; the reference follows.

# Quick start {#python-quick}

## Setup {#python-setup}

1. Build MAOS (see \ref page20_compile). The build makes `bin/aolib.so` in the
   build folder and generates `scripts/libaos.py` in the source folder (with
   `python3`; or run `python3 scripts/lib2py.py`).
2. Install `numpy` and `scipy` (and `matplotlib` for plotting) in your Python
   environment, e.g., `pip install numpy scipy matplotlib`, or the same with
   `pipenv install` in a pipenv.
3. Tell Python where the modules and the library are:
   ```
   export PYTHONPATH=~/work/maos/src/scripts:$PYTHONPATH
   export MAOS_AOLIB=~/work/maos/optim/bin/aolib.so
   ```
   Without `MAOS_AOLIB`, `aolib.so` is taken from the folder of the `maos`
   executable found in `PATH` (a build's `bin` folder, or the installed one).
4. Check:
   ```
   python3 -c "import libaos"     # prints "aolib loaded"
   ```

Only `readbin.py` and `maos_result.py` work without `aolib.so`. If it cannot be
loaded, `import libaos` (and `maos_wfs`) still succeeds with a warning, and
`libaos.lib_loaded` is `False`; calling a routine then raises `OSError` with the
reason. The GPU
features need a MAOS build with CUDA (see \ref compile-gpu); `aolib.so` then
includes the GPU routines.

## Read results {#python-read}

```
from readbin import readbin            # pure Python, no aolib.so needed
res=readbin('Res_1')                   # tries Res_1.bin, .bin.gz, .fits, .fits.gz
print(res.shape, res.header)

from maos_result import maos_res
wfe, fds=maos_res('result_folder')     # mean wavefront variance (nm^2), see the page on results

import libaos as aos                   # the C reader (also zstd), and the writer
psf=aos.read('evlpsfcl_1_x0_y0.fits')
aos.write(psf, 'copy.bin')
```

Arrays carry the header of the file in `.header`, and its `key=value` entries
in `.keys` and as attributes (e.g., `psf.wvl`). A header set on an array is
written with it:
```
a.header='wvl=1e-6;dx=0.03125'
aos.write(a, 'a.bin')
aos.read('a.bin').wvl                  # 1e-06
```
See \ref page40_results for the files that `maos` writes.

## Simulate a wavefront sensor {#python-wfs-quick}

`maos_wfs.py` builds a Shack-Hartmann or pyramid WFS from a few parameters and
computes its images and gradients:
```
import numpy as np
from maos_wfs import SHWFS

wfs=SHWFS(order=10, D=5, pixtheta=0.5, pixpsa=8, wvl=[0.7e-6], siglev=1000)
x, y=wfs.loc                           # coordinates (m) of the OPD points
opd=1e-6*x                             # OPD (m): a tilt of 1 microradian
ints=wfs.ints(opd)                     # (nsa, 8, 8) subaperture images
grad=wfs.grad(ints, algo='cog')        # (2*nsa,) gradients (radian), x then y
print(grad[:wfs.nsa].mean())           # about 1e-6
wfs.close()
```
Add `gpu=0` to run on the first GPU. Pass several frames at once as a 2-d
array, one frame per row:
```
wfs=SHWFS(order=10, D=5, pixtheta=0.5, pixpsa=8, wvl=[0.7e-6], gpu=0)
opds=np.stack([k*1e-7*wfs.loc[0] for k in range(100)])   # (100, nopd)
grads=wfs.grad(wfs.ints(opds), algo='mf')                # (100, 2*nsa)
```

# Calling the C routines {#python-libaos}

`libaos.py` exposes the functions of `aos/*.h` and the math routines of
`math/*.h` that numpy and scipy do not provide (e.g., `pinv` with weights,
`svd_pow`, `embed`, `cog`, `gauss_fit`, `enc`). `help(aos.name)` shows the C
declaration. A wrapper is compiled when it is first used, so the import is
fast.

```
import numpy as np
import libaos as aos

loc=aos.mkannloc(8, 1.2, 1/32, 0)      # annular grid: D=8 m, Din=1.2 m, dx=1/32 m; (2, nloc)
z=aos.zernike(loc, 8, 1, 3, 0)         # Zernike modes of radial order 1 to 3: (9, nloc)
Ai=aos.pinv(np.random.rand(40, 30), None)   # pseudo inverse, (30, 40)
```

## Conventions {#python-conventions}

- **Array layout.** MAOS arrays are column major and numpy arrays row major,
  so an `nx*ny` array in C is a numpy array of shape `(ny, nx)` with the same
  memory: a C vector of `n` is `(n,)`, a C matrix `nloc*nmod` (one mode per
  column) is `(nmod, nloc)` (one mode per row). Sparse matrices are
  transposed the same way: the C product `H*x` is `H.T@x` (or `x@H`) in
  numpy.
- **Cell arrays** (`dcell`, ...) are numpy object arrays of arrays. Make them
  with `np.empty(n, dtype=object)` and assign the elements:
  `np.array([a, b], dtype=object)` gives a 3-d array of numbers when `a` and
  `b` have the same shape. For an argument of a typed cell (`dcell*`,
  `lcell*`, ...), a list of arrays is a cell of them (even of the same shape)
  and a single array of at most 2 dimensions a cell of one element.
- **Coordinates** (`loc_t`) are `(2, n)` arrays (x, then y, in meter). A list of
  them is a `loccell`.
- **Type selection.** A math routine that exists for several types (`dpinv`,
  `spinv`, `cpinv`, `zpinv` in C) is called without the prefix (`pinv`), which
  selects it by the dtype of the data (float64, float32, complex128, complex64,
  int64, int32), so the data is not converted; float32 data uses the double
  routine (converted) only when there is no float one. The typed names are not
  available in Python (`aos.dpinv` raises `AttributeError`).
- **NULL.** Pass `None` for an optional pointer argument (arrays, `loc_t*`,
  structs, strings: `const char*` takes a `str`).
- **Outputs.** A C output argument (`dmat **out`) is returned instead; several
  outputs are returned as a tuple in the order of the declaration. Arrays
  returned by C share the C memory, which is freed when no Python array uses
  it.
- **In place.** A non-const array argument that is modified by C is copied
  back if it had to be converted (dtype or memory order), so in place routines
  work on any array (and the elements of a list of arrays, a cell). Where the
  change cannot be copied back, the call fails instead of losing it: an array
  that is not writable and that C changed (`ValueError`), a number or a list of
  numbers (`TypeError`), and, for a non-const `real*`, `void*`, or `loc_t*`
  (coordinates that C may change), an array that is not C contiguous,
  writable, and of the type of the library (`TypeError`), and a sparse matrix
  (`TypeError`: its structure cannot be passed back to scipy). The arrays of a
  `dict` given for a struct that is not `const` are written back the same way.
  The docstring of each function (`help(aos.loc_add_ptt)`) shows its C
  declaration, which arguments C may change in place, and what it returns.
- **Checking `const`.** With the environment variable `AOLIB_STRICT=1` (set by
  `make check` for the Python tests), every call checks that C did not change
  the arrays it takes as `const`, including the elements of a `const` cell,
  which the C compiler does not protect (`ValueError` otherwise). It copies the
  inputs at each call, so it is for testing.
- **Fixed size arrays.** A C argument `real x[n]` is an output returned as an
  array of `n` numbers (e.g., `sum, grad=aos.cog(img, ...)`), or an input of
  `n` numbers if it is `const`.
- **Structs.** A struct of numbers, pointers, and embedded structs (e.g., the
  `*_cfg_t` configuration structs) can be given as a `dict` with its field
  names; the missing fields are zero (or NULL):
  ```
  H=aos.mkh({'locin':loc1, 'locout':loc2, 'alpha':1})   # ray tracing loc1 -> loc2, sparse (nloc1, nloc2)
  opd2=H.T@opd1
  ```
  A struct returned by C (e.g., the `dither_t` of `dither_new()`) is a ctypes
  pointer whose fields are read with `.contents` (`d.contents.a2m`).
- **Handles.** A type that is only declared in the header
  (`typedef struct X X;`) is an opaque handle, made and freed by C functions:
  ```
  sf=aos.stfun_new(64, 64, np.ones((64, 64)))  # structure function accumulator
  for opd in screens: aos.stfun_push(sf, opd)
  res=aos.stfun_result(sf)
  ```
  A C object returned as a pointer (e.g., `pywfs_t*`) keeps the converted
  arguments alive; free it with its `*_free` function:
  ```
  py=aos.pywfs_new({'order':16, 'siglev':1000, 'D':2, 'wvl':np.array([0.8e-6])}, None, None, None)
  nloc=py.contents.loc.contents.nloc
  grad=aos.pywfs_grad(py, aos.pywfs_ints(py, np.zeros(nloc), 1000))
  aos.pywfs_free(py)
  ```
  A `struct**` argument that C may set, such as a struct field
  (`&lgs->etfprep` in C), is given as `aos.field_ref(lgs, 'etfprep')`; with
  `None`, the pointer that C sets is returned.
  A random stream (`rand_t*`) for the functions that add noise is made by
  `aos.rand_new(seed)` and freed by `aos.rand_free()`.
- **Constants.** The values of the enums of the headers are module
  attributes, e.g., `aos.PTYPE_MF` for the gradient type of `shwfs_grad()`.
- **Precision.** `real` is double, or float with `--disable-double` (see
  \ref compile-single); `libaos` adapts to the library.

\ref devel-bindings explains how the bindings are generated from the headers.

# Wavefront sensors on CPU and GPU {#python-wfs}

`maos_wfs.py` has classes for the WFS (`SHWFS`, `PWFS`, and `Dither`), for
science evaluation (`Evl`), for turbulence (`Atm`), and for tomography, DM
fitting, and MOAO (`Tomo`, `Fit`, `Moao`). They compute on CPU with `gpu=None` (default) or on
the CUDA device `gpu`. The GPU keeps the WFS data, work arrays, and FFT
plans between calls and computes in single precision (relative differences
from the CPU of about 1e-6 for images and 1e-4 for gradients). Call `close()`
(or delete the object) to free the C and GPU data.

## Shack-Hartmann WFS {#python-shwfs}

`SHWFS(order, D, pixtheta, pixpsa, wvl, ...)`: square subapertures in an
annular aperture with uniform amplitude, for a natural guide star or, with
`llt`, a laser guide star elongated by the sodium layer. The subapertures, the
detector, and the laser guide star are made by the same aos routines as in
`maos` (`shwfs_lenslet_new()`, `shwfs_det_new()`, `shwfs_lgs_new()`,
`shwfs_lgs_etf()`).

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `order`   |         | Number of subapertures across the aperture |
| `D`       |         | Aperture diameter (m) |
| `pixtheta`|         | Pixel size (arcsec) |
| `pixpsa`  |         | Pixels per subaperture along each side |
| `wvl`     |         | Wavelengths (m), a list |
| `wvlwts`  | equal   | Fraction of the photons in each wavelength |
| `siglev`  | 1000    | Photons per frame of a fully illuminated subaperture |
| `nx`      | 16      | OPD points per subaperture along each side |
| `Din`     | 0       | Diameter of the central obscuration (m) |
| `saat`    | 0.3     | Subapertures with a smaller relative area are dropped |
| `pixblur` | 0.3     | Pixel blur (charge diffusion) as a fraction of the pixel |
| `notf`    | 0       | OTF size; 0: from the field of view |
| `llt`     | None    | Laser guide star: a dict, see below |
| `radpix`  | 0       | Number of radial pixels (with `llt`); 0: x/y pixels |
| `rne`     | 0       | Read out noise (electron) per pixel per frame |
| `bkgrnd`  | 0       | Background (photon) per pixel per frame, removed after the noise |
| `seed`    | None    | Seed of the noise; None: noise free images |
| `r0`, `L0`| None, 30| Turbulence (m, r0 at 0.5 micron) that blurs the model images of the matched filter and correlation; None: none |
| `opdbias` | None    | OPD (m) on `loc` included in the model images, e.g., the NCPA of the WFS (as `maos` with `powfs.ncpa_method=2`); include it also in the OPD given to `ints()` |
| `pixoffx`, `pixoffy` | None | Offset (pixel) of the image of each subaperture (a value or one per subaperture) along x and y (radial and azimuthal with `radpix`) |
| `qe`      | None    | Quantum efficiency of each pixel, `(pixpsa, pixpsa)` (it scales the photon noise) |
| `bkgrndc` | `bkgrnd`| Background per pixel per frame removed after the noise |
| `bkgrnd2`, `bkgrnd2c` | None | Background image of each subaperture, `(nsa, pixpsa, pixpsa)`, and the one removed |
| `gpu`     | None    | CUDA device index, or None for CPU |

The `llt` dict sets the laser launch telescope (LLT) and the sodium layer:

| Key       | Default | Meaning |
|-----------|---------|---------|
| `ox`, `oy`| 0       | Launch location (m) relative to the aperture center |
| `sodium`  | Gaussian| Sodium profile: `(1+ncol, nh)` array of the range (m) and the density of each column, which should sum to 1. Default: a layer of 10 km FWHM at `hs` |
| `col`     | 0       | Column of the profile; fractional to interpolate between two |
| `hs`      | 90e3    | Range (m) of the sodium layer where the WFS is focused |
| `htel`    | 0       | Altitude (m) of the telescope |
| `za`      | 0       | Zenith angle (radian) |
| `d`       | 0.4     | LLT diameter (m) |
| `widthp`  | 0.6     | Gaussian beam diameter as a fraction of `d` |
| `focus`   | 0       | LLT focus error (nm rms) |
| `uplink`  | True    | Include the diffraction of the uplink beam |

With `radpix`, the pixels are aligned with the elongation: `pixpsa` pixels
along the azimuthal direction and `radpix` along the radial direction, so the
images are `(nsa, pixpsa, radpix)`; the gradients are along x and y.

```python
lgs=SHWFS(order=10, D=8, pixtheta=1, pixpsa=12, wvl=[0.589e-6], llt=dict(ox=4.5, oy=0), gpu=0)
grad=lgs.grad(lgs.ints(opd), algo='mf')
```

Attributes: `loc` (`(2, nopd)` OPD coordinates), `nopd`, `nsa`, `saloc`
(subaperture corners), `saa` (relative area), `amp`.

- `ints(opd)`: images of OPD (m) on `loc`. `opd` is `(nopd,)` or
  `(nframe, nopd)`; returns `(nsa, pixpsa, pixpsa)` or
  `(nframe, nsa, pixpsa, pixpsa)` (photons; the last dimension is `radpix`
  with radial pixels). Pass many frames at once: on CPU, the subapertures and
  frames are shared by the threads (`shwfs_ints_frames()`; the number of
  threads is set by `OMP_NUM_THREADS` when `aolib.so` is loaded), and on GPU
  they are computed in one call.
- `grad(ints, algo='cog', sigmatch=1, cogthres=0, cogoff=0, bkgrnd=None)`: gradients
  (radian), `(2*nsa,)` or `(nframe, 2*nsa)`, x of all subapertures then y.
  `algo='cog'` is the center of gravity; `algo='mf'` the matched filter;
  `algo='corr'` the correlation with the model image (peak first). The
  model is made at the first use by the functions that `maos` uses, with
  its defaults: the short exposure PSFs with the turbulence blur of `r0` and
  `L0` and the uplink (`shwfs_model_new()`), the model images and their
  derivatives with the ETF (`shwfs_model_i0()`; for an LGS not shifted to
  center, as `powfs.mtchstc=0`), and the matched filter
  (`shwfs_model_mtch()`). `sigmatch`
  normalizes by: 0: the model, 1: each subaperture (for the matched filter,
  its noise weighted estimate of the intensity), 2: all the subapertures. The
  matched filter models the images without the residual background
  (`bkgrnd-bkgrndc` and `bkgrnd2-bkgrnd2c`), which it removes from images that
  contain it: `bkgrnd`, by default those of `ints()` with noise (`seed`). All
  three run on GPU with `gpu`; on CPU, the frames are shared by the threads
  (`shwfs_grad_frames()`).
- `set_sodium(sodium=None, col=0, model=False)` (with `llt`): sets the sodium
  profile (as the `llt` keys `sodium` and `col`), e.g., as it evolves, for
  `ints()`, and with `model=True` also for the model images, which are remade
  at their next use. Attributes `sodium` and `sodium_col` hold the profile in
  use.

- `fit_sodium(i0, niter=1, r0=None, L0=None, dh=500, hmin=80e3, hmax=105e3, svdthres=1e-3, update_model=False)`
  (with `llt`): fits the sodium profile and the gradients to average images
  `(nsa, pixpsa, pixpsa)` (`sodium_fit()`, as `maos` does with
  `powfs.dither=-1`). Fit images averaged in closed loop, where the spots are
  centered: a tilt along the elongation is partly taken by the profile.
  Returns the profile `(2, nh)` (range and density, which `set_sodium()`
  takes) and the gradients `(2*nsa,)`. With `update_model=True`, the model
  images and their derivatives are replaced by those of the fit (the fitted
  profile at zero gradients, as made by `sodium_fit()`), and the matched
  filter remade, as `maos` does. They match the measured images better than
  images remade from the fitted profile with `set_sodium(model=True)`, which
  interpolates the profile while the fit takes each altitude bin as a thin
  layer.

Tip/tilt dithering, as `maos` does with `powfs.dither=1`, updates during the
simulation the matched filter (from the images) or the optical gain of CoG
(from the gradients) of an `SHWFS`:

```python
from maos_wfs import SHWFS, Dither
lgs=SHWFS(order=10, D=8, pixtheta=1, pixpsa=12, wvl=[0.589e-6], llt=dict(ox=4.5, oy=0))
d=Dither(lgs, amp=0.1, npoint=4, pllrat=160, ograt=30, ogskip=6, mode='mf')   # amp in arcsec
for i in range(nstep):
    tt=d.command()                                  # dithering tip/tilt (radian) of this frame
    ints=lgs.ints(opd+tt[0]*lgs.loc[0]+tt[1]*lgs.loc[1])
    grad=d.update(ints, lgs.grad(ints, 'mf'))       # the dithering is removed from the gradients
```

`commands(n)` gives the tip/tilt of the next `n` frames, so that `ints()` and
`update()` can take several frames at once. `Dither` is a thin wrapper of the
dithering loop of `maos`, `dither_t` of `aos/dither.h` (`dither_new()`): every
frame, `dither_acc_ints()` adds the images and `dither_step()` takes the
command and the measured tip/tilt (the average gradients) and the gradients;
the phase locked loop locks the phase of the measured dithering to the command,
and every `pllrat` frames its estimate (`deltam`) and the amplitudes (`a2m`,
`a2me`) are updated, and the images or gradients are accumulated; every `ograt`
of these cycles (after `ogskip`) the matched filter of the WFS is remade from
the average images and their derivatives measured with the dithering
(`dither_i0()`; `mode='mf'`), or `gradscale`, the gain of each gradient, is
updated (`dither_gain()`; `mode='cog'`; multiply the gradients by it).
`dither_est()` is the dithering removed from the gradients. The commands are on
the x and y axes, at the positions of `dither_position()`, so `deltam` locks to
0 (`maos` applies those of `dither_cmd()`, half a frame later). Let the phase
lock first (`ogskip` of a few cycles): an update with the phase still off
rotates the measured derivatives, which the next updates make worse.

With `seed` set, `ints()` adds noise: photon (Poisson) noise of the signal
plus background and Gaussian read out noise, then removes the background, as
`maos` does. On GPU it uses the same generators as `maos` (curand); on CPU,
the same function as `maos` (`shwfs_det_noise()`, `addnoise()` for the
pyramid WFS) with a random stream of `rand_new(seed)`. The two give the same
statistics, not the same values.

## Pyramid WFS {#python-pwfs}

`PWFS(order, D, wvl, ...)`:

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `order`   |         | Number of pixels across the pupil |
| `D`       |         | Aperture diameter (m) |
| `wvl`     |         | Wavelengths (m), a list |
| `siglev`  | 1000    | Photons per frame of a subaperture |
| `modulate`| 0       | Modulation radius (radian); 0: 5 lambda/D |
| `nside`   | 0       | Number of faces: 4 (default) or 3 |
| `dx`      | 0       | OPD sampling (m); 0: 1/64 |
| `rne`     | 0       | Read out noise (electron) per pixel per frame |
| `bkgrnd`  | 0       | Background (photon) per pixel per frame, removed after the noise |
| `seed`    | None    | Seed of the noise; None: noise free intensities |
| `gpu`     | None    | CUDA device index, or None for CPU |

Attributes: `loc` (`(2, nopd)` OPD coordinates), `nopd`.

- `ints(opd)`: intensities, `(nside, nsa)` or `(nframe, nside, nsa)`.
- `grad(ints)`: gradients, `(2*nsa,)` or `(nframe, 2*nsa)`.

```
from maos_wfs import PWFS
py=PWFS(order=16, D=2, wvl=[0.8e-6], gpu=0)
x, y=py.loc
grads=py.grad(py.ints(np.stack([20e-9*x, 15e-9*(x*x-y*y)])))    # (2, 512)
py.close()
```

## Science evaluation {#python-evl}

`Evl(D, wvl, ...)`: wavefront error and PSF of OPDs on an annular aperture
with uniform amplitude (normalized to sum to 1), as `maos` evaluates the
science field (`loc_calc_ptt()` and `locfft_psf()`).

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `D`       |         | Aperture diameter (m) |
| `wvl`     |         | Wavelengths (m) of the PSF, a list |
| `dx`      | 1/64    | OPD sampling (m) |
| `Din`     | 0       | Diameter (m) of the central obscuration |
| `psfsize` | None    | Size of the PSF of each wavelength; 1: Strehl only; None: the FFT grid |
| `oversize`| 2       | Size of the FFT grid relative to the aperture (2: Nyquist sampled) |
| `gpu`     | None    | CUDA device index, or None for CPU |

Attributes: `loc` (`(2, nopd)` OPD coordinates), `nopd`, `amp`.

- `wfe(opd)`: the piston removed, tip/tilt, and piston/tip/tilt removed
  variance (m^2) and the piston, tip, and tilt coefficients, each `(3,)` or
  `(nframe, 3)`.
- `psf(opd)`: list of the PSF of each wavelength, summed over the frames,
  with the peak normalized to the Strehl.

```
from maos_wfs import Evl
evl=Evl(D=10, wvl=[1.25e-6, 1.65e-6], psfsize=[128, 1], gpu=0)
rms, ptt=evl.wfe(opds)          # opds: (nframe, evl.nopd)
psf, strehl=evl.psf(opds)       # (128, 128) and (1,): sums over the frames
evl.close()
```

## Turbulence {#python-atm}

`Atm(r0, ...)`: moving (frozen flow) turbulence layers with von Karman
statistics, made with `genatm_simple()`, and their OPD seen from a source in
a given direction, as `maos` ray traces them (`atm_opd()` in
`aos/turbulence.c`).

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `r0`      |         | Fried parameter (m) at 0.5 micron of all layers together |
| `L0`      | 30      | Outer scale (m) |
| `ht`      | (0,)    | Height (m) of each layer |
| `wt`      | (1,)    | Weight of each layer (normalized) |
| `ws`      | (10,)   | Wind speed (m/s) of each layer |
| `wdir`    | (0,)    | Wind direction (radian) of each layer |
| `dx`      | 1/64    | Sampling (m) of the screens |
| `nx`      | 2048    | Size of the periodic square screens |
| `seed`    | 1       | Seed of the first layer (seed+1, ... for the others) |
| `gpu`     | None    | CUDA device index, or None for CPU |

Attributes: `screen` (list of the screens), `ht`, `vx`, `vy`.

- `opd(loc, nframe=1, dt=1e-3, isim0=0, thetax=0, thetay=0, hs=inf)`: the
  OPD on the points `loc` (`(2, nloc)`, e.g., `wfs.loc` or `evl.loc`) at time
  steps `isim0` to `isim0+nframe-1`, `(nframe, nloc)`. With `gpu`, `out=` a
  GPU array adds the OPD to it in the GPU.

```
from maos_wfs import Atm, Evl
atm=Atm(r0=0.15, ht=[0, 5e3], wt=[0.7, 0.3], ws=[10, 20], wdir=[0, 1], gpu=0)
evl=Evl(D=10, wvl=[1.65e-6], psfsize=[128], gpu=0)
opd=atm.opd(evl.loc, nframe=100, dt=1e-3)       # (100, evl.nopd)
psf,=evl.psf(opd)                               # open loop PSF of 0.1 s
```

## Tomography, DM fitting, and MOAO {#python-recon}

`Tomo(D, dsa, ht, wt, r0, thetax, thetay, hs, nea, ...)`: minimum variance
tomography of turbulence layers from the gradients of Shack-Hartmann WFS, made
by `tomo_geom_new()` of `aos/tomo.h` (the subapertures of size `dsa` whose
centers are inside the aperture, the WFS OPD grid and the layers sampled at
`dsa/pos`, the biharmonic regularization for `r0`, a diagonal NEA, and the
global tip/tilt removed from the gradients of the WFS with `ttr`, e.g., laser
guide stars). The operators are applied without assembling the matrices, as
`tomo_R()`, `tomo_Rt()`, `tomo_L()` (CPU) or `gpu_tomo_R()`, ... (GPU) do in
`maos`.

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `D`, `dsa`| | Aperture diameter and subaperture size (m) |
| `ht`, `wt`| | Height (m) and weight of each layer |
| `r0`      | | Fried parameter (m) at 0.5 micron |
| `thetax`, `thetay`, `hs` | | Direction (radian) and range (m, `inf` for a natural star) of each WFS |
| `nea`     | | Noise variance (radian^2) of the gradients of each WFS |
| `ttr`     | None | Whether to remove the tip/tilt from the gradients of each WFS |
| `pos`     | 2 | Points of the OPD grid and of the layers per subaperture |
| `maxit`   | 30 | CG iterations of `solve()` |
| `saloc`   | None | Subaperture lower left corners, `(2, nsa)`, the same for all WFS, e.g., `SHWFS.saloc` (None: those whose centers are inside the aperture) |
| `precond` | False | Use the Fourier domain preconditioner in CG (as `tomo.precond=1` in `maos`); the layers are then larger square grids |
| `gpu`     | None | CUDA device index, or None for CPU |

Attributes: `saloc` (the subaperture lower left corners of each WFS), `xloc`
(the grid of each layer, with its height in the header), `ngrad` (the number of
gradients of each WFS, x then y).

- `R(grad)`, `Rt(x)`, `L(x)`: the right hand side (lists of the gradients of
  each WFS to lists of the layers), its transpose, and the left hand side.
- `solve(b)`: the layers solving `L x=b` with CG and the relative residual.
- `reconstruct(grad)`: `solve(R(grad))`.
- `mvm(fit)`: the control matrix of the minimum variance reconstructor with
  the DM fitting `fit` (a `Fit` made with `assemble=True`), computed in CPU
  one actuator per thread (`mvm_tomo_fit()` of `aos/mvm.h`): the commands of
  all DMs are `mvm@np.concatenate(grad)`.

`Fit(xloc, aloc, aht, D, ...)`: the commands of DMs (actuator grids `aloc` at
heights `aht`) that minimize the residual OPD of the layers on `xloc` over the
aperture in the directions `thetax`, `thetay` (default on axis), weighted by
`wt`, with Tikhonov regularization `tikcr` (`dmfit_new()` of `aos/dmfit.h`;
`gpu_dmfit_new()` with `gpu`). `rhs(x)`, `lhs(a)`, and `solve(x)` take and
return lists of vectors.

`Moao(aloc, D, xloc, thetax, thetay, hs, dmloc=None, dmht=None, ...)`: the
commands of a multi-object adaptive optics (MOAO) DM (actuator grid `aloc`) in
each direction, fitting the OPD of the layers minus that of the common DMs
(grids `dmloc` at heights `dmht`) in that direction (`moaofit_new()` and
`moaofit_solve_dirs()` of `aos/moaofit.h`; `gpu_moaofit_new()` with `gpu`).
`solve(x, ac=None)` takes the layers and the commands of the common DMs and
returns the commands in each direction.

```
import numpy as np
from maos_wfs import Tomo, Fit
tomo=Tomo(D=4, dsa=0.5, ht=[0, 6e3], wt=[0.7, 0.3], r0=0.2, thetax=[5e-5, -5e-5, 0],
          thetay=[0, 5e-5, 0], hs=[90e3, 90e3, np.inf], nea=[1e-12, 1e-12, 4e-12], ttr=[1, 1, 0], gpu=0)
grad=[...]                                     # gradients of each WFS, (tomo.ngrad[i],)
layers=tomo.reconstruct(grad)
g=(np.arange(13)-6)*0.5
aloc=np.vstack([a.ravel() for a in np.meshgrid(g, g)])
fit=Fit(tomo.xloc, [aloc], [0], D=4, gpu=0)
cmd,=fit.solve(layers)                         # commands of the ground DM
```

The classes make a complete open loop correction: the OPD of the turbulence in
the direction of each natural guide star, its Shack-Hartmann gradients, the
tomography from the subapertures of the WFS, the fitting, and the residual on
the science aperture, with the DM ray traced by `aos.mkh()` (as for the other C
routines, the sparse matrices from C are transposed):

```
import numpy as np, libaos as aos
from maos_wfs import SHWFS, Tomo, Fit, Atm, Evl, AS2RAD
D, order=4, 8
tx=np.array([30, -15, -15])*AS2RAD; ty=np.array([0, 26, -26])*AS2RAD
atm=Atm(r0=0.2, ht=[0, 6e3], wt=[0.7, 0.3], ws=[10, 15], wdir=[0, 1], gpu=0)
wfs=SHWFS(order=order, D=D, pixtheta=0.5, pixpsa=6, wvl=[0.7e-6], siglev=1e4, r0=0.2, gpu=0)
evl=Evl(D=D, wvl=[1.65e-6], gpu=0)
tomo=Tomo(D=D, dsa=D/order, ht=[0, 6e3], wt=[0.7, 0.3], r0=0.2, thetax=tx, thetay=ty, hs=[np.inf]*3,
          nea=[(0.02*AS2RAD)**2]*3, saloc=wfs.saloc, precond=True, gpu=0)
g=(np.arange(order+3)-(order+2)/2)*D/order     # a ring of actuators outside the aperture
aloc=np.vstack([a.ravel() for a in np.meshgrid(g, g)])
fit=Fit(tomo.xloc, [aloc], [0], D=D, gpu=0)
H=aos.mkh({'locin':aloc, 'locout':evl.loc, 'alpha':1.}).T
for isim in range(10):
    grad=[wfs.grad(wfs.ints(atm.opd(wfs.loc, isim0=isim, thetax=x, thetay=y)[0]), algo='mf')
          for x, y in zip(tx, ty)]
    cmd,=fit.solve(tomo.reconstruct(grad))
    opd=atm.opd(evl.loc, isim0=isim)[0]
    print(np.sqrt(evl.wfe(opd)[0]), np.sqrt(evl.wfe(opd-H@cmd)[0]))  # PR, TT, PTTR (m): 580, 160 nm
```

## Keep the data in the GPU {#python-gpu-arrays}

With `gpu` set, `ints()`, `grad()`, `wfe()`, and `psf()` also take GPU arrays from CuPy, PyTorch,
or any library with `__cuda_array_interface__`, and return GPU arrays from the
same library. Nothing is copied through the host, so a simulation loop in
CuPy or PyTorch can call the WFS directly:
```
import cupy as cp
wfs=SHWFS(order=20, D=10, pixtheta=1, pixpsa=8, wvl=[0.7e-6], gpu=0)
opd=cp.asarray(opds, dtype=cp.float32)          # (nframe, nopd) on GPU 0
grad=wfs.grad(wfs.ints(opd), algo='mf')         # cupy array (nframe, 2*nsa)

import torch
opd=torch.zeros((8, wfs.nopd), dtype=torch.float32, device='cuda:0')
ints=wfs.ints(opd)                              # torch tensor
```
The arrays must be C contiguous, on the GPU of the WFS, and of the GPU
floating point type: `float32`, or `float64` if MAOS is configured with
`--enable-cuda-double` (`aos.lib.gpu_real_size()` gives the size in bytes). Pass `out=` to reuse an output array; `ints()` and `psf()` (a
list of arrays) add to it, `grad()` replaces it. `wfe()` returns numpy
arrays.

## Performance {#python-performance}

- Pass many frames per call: each call copies its inputs and outputs, and the
  GPU is only efficient with many subapertures or frames at once. For a
  pyramid WFS of order 30, 50 frames take 5 ms per frame on GPU versus 300 ms
  on CPU.
- Keep the data on the GPU with GPU arrays when the OPD comes from GPU code.
- Reuse the objects: making a WFS computes its geometry and detector transfer
  functions, and the matched filter is made once at its first use.

# Lower level GPU interface {#python-gpu-c}

The classes call the C functions of `aos/wfs_gpu.h`, which can also be used
directly from Python (or C) for WFS made with the aos routines, e.g., a
pyramid WFS from `pywfs_new()` with a custom amplitude or pupil:

- Pyramid WFS: `cu=aos.gpu_pywfs_new(py, igpu)`, `aos.gpu_pywfs_ints(cu, opd, siglev)`,
  `aos.gpu_pywfs_grad(cu, ints)`, `aos.gpu_pywfs_mkg(cu, locin, locfft, mod, dispx, dispy)`
  (interaction matrix; locfft None for the pupil of the WFS), `aos.gpu_pywfs_free(cu)` (before `pywfs_free(py)`).
  Setting `py.gpu` to the handle makes `pywfs_mkg()` compute in GPU, as maos does.
- Shack-Hartmann WFS: `cu=aos.gpu_shwfs_new(lenslet, det, uplink, amp, icol, igpu)`
  (the lenslet array from `shwfs_lenslet_new()`, the detector from
  `shwfs_det_new()`, the uplink beam of `shwfs_lgs_new()`), `aos.gpu_shwfs_set_etf(cu, etf, etf2, illt)`
  (laser guide star elongation), `aos.gpu_shwfs_ints(cu, opd, uplink_opd, etf2wt, siglev, wvlwts)`
  (the images of each frame in a row, `(nframe, nsa*pixpsa*pixpsa)`),
  `aos.gpu_shwfs_grad(cu, ints, cfg)` (with the `shwfs_grad_cfg_t` of
  `shwfs_grad()`; the matched filter, CoG, and correlation), `aos.gpu_shwfs_noise(cu, seed)` (noise with the levels of the
  detector), `aos.gpu_shwfs_free(cu)`. The pyramid WFS has
  `aos.gpu_pywfs_noise(cu, seed, rne, bkgrnd)`.
- Science evaluation (`aos/evl_gpu.h`): `cu=aos.gpu_evl_new(loc, amp, locfft, psfsize, igpu)`
  (`locfft` from `locfft_new()` on the same `loc` and `amp`, or None without PSF),
  `aos.gpu_evl_ptt(cu, opd)` (as `loc_calc_ptt()` for each frame, `(nframe, 3)`
  variances and coefficients), `aos.gpu_evl_psf(cu, opd)` (as the squared
  magnitude of `locfft_psf()`, summed over the frames), `aos.gpu_evl_free(cu)`.
- Turbulence (`aos/atm_gpu.h`): `cu=aos.gpu_atm_new(cfg, igpu)` (the screens,
  heights, wind velocities, and sampling in an `atm_screen_cfg_t`, copied to
  the GPU), `aos.gpu_atm_opd(cu, loc, hs, thetax, thetay, dt, isim0, nframe)`
  (as `atm_opd()`), `aos.gpu_atm_free(cu)`.
- Reconstruction (`aos/recon_gpu.h`), the equivalents of the CPU routines
  with the layers, DMs, and fitting pupil on square grids:
  `cu=aos.gpu_dmfit_new(fit, acmap, xcmap, maxit, cgwarm, igpu)` (from `dmfit_new()`;
  `acmap`/`xcmap` the optional cache grids of the DMs and layers, or None; without `xloc`,
  the turbulence of `aos.gpu_dmfit_set_atm(cu, atm, dt, isim)` with `atm` from `gpu_atm_new()`),
  `aos.gpu_dmfit_rhs(cu, x, alpha)`, `aos.gpu_dmfit_lhs(cu, a, alpha)`, `aos.gpu_dmfit_solve(cu, x)`;
  `aos.gpu_moaofit_new(fit, xloc, aloc, thetax, thetay, hs, igpu)` and
  `aos.gpu_moaofit_solve(cu, x, ac)` (the MOAO DM of each direction from the
  layers and the common DMs); `aos.gpu_fdpcg_new(fdpcg, igpu)` (from
  `fdpcg_new()` with `half=1`) and `aos.gpu_fdpcg_apply(cu, x)`;
  `aos.gpu_muv_new(L, R, maxit, igpu)` and `aos.gpu_muv_solve(cu, b)` (as
  `muv_solve()`: Cholesky, the inverse, or CG); and the `*_free()` of each.
  The tomography: `cu=aos.gpu_tomo_new(op, saloc, fdpcg, maxit, cgwarm, igpu)` (`op` a
  `tomo_op_t` as a dict, with `xmap`, the `L2` of `laplacian_map()`, or `invpsd`/`fractal`
  for the CPU operators), `aos.gpu_tomo_R(cu, g, alpha)`, `aos.gpu_tomo_Rt(cu, x, alpha)`,
  `aos.gpu_tomo_L(cu, x, alpha)`, `aos.gpu_tomo_solve(cu, b)`. `aos.lib.gpu_count()`
  gives the number of GPUs (0 without CUDA).
- The `*_dev` variants (`gpu_pywfs_ints_dev`, `gpu_shwfs_grad_dev`, `gpu_evl_psf_dev`, `gpu_atm_opd_dev`, ...) take GPU
  arrays (device pointers) for the inputs and outputs; `libaos` passes a GPU
  array given for a `void*` argument by its device pointer.

The OPD is one frame per row. The CPU functions of the same names without
the `cu` prefix (`pywfs_ints()`, `shwfs_ints()`, ...) compute one frame per
call; `shwfs_ints_frames(cfg, opds, rstat, icol, work)` and
`shwfs_grad_frames(ints, cfg)` compute many frames with the threads, in the
layout of `gpu_shwfs_ints()` and `gpu_shwfs_grad()`. Without CUDA, the GPU
functions print a warning and return nothing.

# Other scripts {#python-other}

- `draw.py`: `draw(loc, opd)` plots an OPD on coordinates `loc`; `draw(map)`
  a 2-d array.
- `maos_result.py`: `maos_res()`, `maos_res_tot()`, `maos_res_hi()`,
  `maos_res_each()`, and `maos_cumu()` average the wavefront error of result
  folders (see \ref page40_results).
- `maos_psfmean.py` and `maos_psfsize.py`: average the PSFs and measure their
  size (see \ref sect-python).
- `maos_client.py`: read the variables of a running `maos` and pause it (see
  \ref compile-maos-client).
- `readbin.m`/`writebin.m` (MATLAB, see also \ref compile-mex), `readbin.pro`
  (IDL), and `readbin.jl`/`writebin.jl` (Julia) read and write the `.bin` files
  in other languages.

# Troubleshooting {#python-trouble}

- `OSError: Load aolib.so failed`: set `MAOS_AOLIB` to the full path of
  `bin/aolib.so` in the build folder.
- `ModuleNotFoundError: No module named 'numpy'` (or `libaos`): install numpy
  and scipy in the Python environment that runs the script, and add the
  `scripts` folder to `PYTHONPATH`.
- `libaos` has no attribute ...: `scripts/libaos.py` is older than the
  headers; rebuild or run `python3 scripts/lib2py.py`.
- `RuntimeError: gpu_shwfs_new failed` or a warning "Not compiled with CUDA":
  `aolib.so` was built without CUDA, or no GPU with that index is visible
  (check `CUDA_VISIBLE_DEVICES`).
- `ValueError: opd should have shape ...` or `... should be float32`: GPU
  arrays must have the shape, dtype, and memory order described above.
- A C error message (in red) followed by `Signal caught`: the arguments do not
  match what the C function expects; check the declaration with
  `help(aos.name)` and the layout conventions above.
