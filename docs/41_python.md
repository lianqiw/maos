\page page41_python Python Interface

\tableofcontents

MAOS comes with Python modules in the `scripts` folder to read the results,
call the C routines of `lib` and `math`, and simulate wavefront sensors on CPU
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
4. Check:
   ```
   python3 -c "import libaos"     # prints "aolib loaded"
   ```

Only `readbin.py` and `maos_result.py` work without `aolib.so`. The GPU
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

`libaos.py` exposes the functions of `lib/*.h` and the math routines of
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
  `b` have the same shape.
- **Coordinates** (`loc_t`) are `(2, n)` arrays (x, then y, in meter). A list of
  them is a `loccell`.
- **Type selection.** A math routine exists for each type (`dpinv`, `spinv`,
  `cpinv`, `zpinv`) and without the prefix (`pinv`), which selects it by the
  dtype of the data (float64, float32, complex128, complex64, int64, int32).
- **NULL.** Pass `None` for an optional pointer argument (arrays, `loc_t*`,
  structs).
- **Outputs.** A C output argument (`dmat **out`) is returned instead; several
  outputs are returned as a tuple in the order of the declaration. Arrays
  returned by C share the C memory, which is freed when no Python array uses
  it.
- **In place.** A non-const array argument that is modified by C is copied
  back if it had to be converted (dtype or memory order), so in place routines
  work on any array.
- **Structs.** A struct of numbers and pointers (e.g., the `*_cfg_t`
  configuration structs) can be given as a `dict` with its field names; the
  missing fields are zero (or NULL):
  ```
  H=aos.mkh({'locin':loc1, 'locout':loc2, 'alpha':1})   # ray tracing loc1 -> loc2, sparse (nloc1, nloc2)
  opd2=H.T@opd1
  ```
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
- **Precision.** `real` is double, or float with `--disable-double` (see
  \ref compile-single); `libaos` adapts to the library.

\ref devel-bindings explains how the bindings are generated from the headers.

# Wavefront sensors on CPU and GPU {#python-wfs}

`maos_wfs.py` has two classes. Both compute on CPU with `gpu=None` (default)
or on the CUDA device `gpu`. The GPU keeps the WFS data, work arrays, and FFT
plans between calls and computes in single precision (relative differences
from the CPU of about 1e-6 for images and 1e-4 for gradients). Call `close()`
(or delete the object) to free the C and GPU data.

## Shack-Hartmann WFS {#python-shwfs}

`SHWFS(order, D, pixtheta, pixpsa, wvl, ...)`: square subapertures in an
annular aperture with uniform amplitude.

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
| `gpu`     | None    | CUDA device index, or None for CPU |

Attributes: `loc` (`(2, nopd)` OPD coordinates), `nopd`, `nsa`, `saloc`
(subaperture corners), `saa` (relative area), `amp`.

- `ints(opd)`: images of OPD (m) on `loc`. `opd` is `(nopd,)` or
  `(nframe, nopd)`; returns `(nsa, pixpsa, pixpsa)` or
  `(nframe, nsa, pixpsa, pixpsa)` (photons, noise free).
- `grad(ints, algo='cog', sigmatch=1, cogthres=0, cogoff=0)`: gradients
  (radian), `(2*nsa,)` or `(nframe, 2*nsa)`, x of all subapertures then y.
  `algo='cog'` is the center of gravity; `algo='mf'` the matched filter,
  made at the first use from the images of a flat wavefront and their
  numerical derivatives. `sigmatch` normalizes by: 0: the model, 1: each
  subaperture, 2: all the subapertures.

Noise is not added; add it to the images with numpy if needed (e.g.,
`np.random.poisson(ints)` plus read out noise).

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

## Keep the data in the GPU {#python-gpu-arrays}

With `gpu` set, `ints()` and `grad()` also take GPU arrays from CuPy, PyTorch,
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
`--enable-cuda-double` (`aos.lib.cuwfs_real_size()` gives the size in bytes). Pass `out=` to reuse an output array; `ints()` adds to it,
`grad()` replaces it.

## Performance {#python-performance}

- Pass many frames per call: each call copies its inputs and outputs, and the
  GPU is only efficient with many subapertures or frames at once. For a
  pyramid WFS of order 30, 50 frames take 5 ms per frame on GPU versus 300 ms
  on CPU.
- Keep the data on the GPU with GPU arrays when the OPD comes from GPU code.
- Reuse the objects: making a WFS computes its geometry and detector transfer
  functions, and the matched filter is made once at its first use.

# Lower level GPU interface {#python-gpu-c}

The classes call the C functions of `lib/wfs_gpu.h`, which can also be used
directly from Python (or C) for WFS made with the lib routines, e.g., a
pyramid WFS from `pywfs_new()` with a custom amplitude or pupil:

- Pyramid WFS: `cu=aos.cupywfs_new(py, igpu)`, `aos.cupywfs_ints(cu, opd, siglev)`,
  `aos.cupywfs_grad(cu, ints)`, `aos.cupywfs_mkg(cu, locin, mod, dispx, dispy)`
  (interaction matrix), `aos.cupywfs_free(cu)` (before `pywfs_free(py)`).
- Shack-Hartmann WFS: `cu=aos.cushwfs_new(lenslet, det, uplink, amp, icol, igpu)`
  (the detector from `shwfs_det_new()`), `aos.cushwfs_set_etf(cu, etf, etf2, illt)`
  (laser guide star elongation), `aos.cushwfs_ints(cu, opd, uplink_opd, etf2wt, siglev, wvlwts)`,
  `aos.cushwfs_grad(cu, ints, cfg)` (with the `shwfs_grad_cfg_t` of
  `shwfs_grad()`), `aos.cushwfs_free(cu)`.
- The `*_dev` variants (`cupywfs_ints_dev`, `cushwfs_grad_dev`, ...) take GPU
  arrays (device pointers) for the inputs and outputs; `libaos` passes a GPU
  array given for a `void*` argument by its device pointer.

The OPD is one frame per row. The CPU functions of the same names without
the `cu` prefix (`pywfs_ints()`, `shwfs_ints()`, ...) compute one frame per
call. Without CUDA, the functions print a
warning and return nothing.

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
- `readbin.m` (MATLAB, see also \ref compile-mex), `readbin.pro` (IDL), and
  `readbin.jl` (Julia) read the `.bin` files in other languages.

# Troubleshooting {#python-trouble}

- `OSError: Load aolib.so failed`: set `MAOS_AOLIB` to the full path of
  `bin/aolib.so` in the build folder.
- `ModuleNotFoundError: No module named 'numpy'` (or `libaos`): install numpy
  and scipy in the Python environment that runs the script, and add the
  `scripts` folder to `PYTHONPATH`.
- `libaos` has no attribute ...: `scripts/libaos.py` is older than the
  headers; rebuild or run `python3 scripts/lib2py.py`.
- `RuntimeError: cushwfs_new failed` or a warning "Not compiled with CUDA":
  `aolib.so` was built without CUDA, or no GPU with that index is visible
  (check `CUDA_VISIBLE_DEVICES`).
- `ValueError: opd should have shape ...` or `... should be float32`: GPU
  arrays must have the shape, dtype, and memory order described above.
- A C error message (in red) followed by `Signal caught`: the arguments do not
  match what the C function expects; check the declaration with
  `help(aos.name)` and the layout conventions above.
