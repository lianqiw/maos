# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

MAOS (Multithreaded Adaptive Optics Simulator) is an end-to-end adaptive optics simulator written in C11 (optional CUDA for GPUs). Manual: https://lianqiw.github.io/maos (sources in `docs/*.md`, built with doxygen).

## Build

Autotools, always built **out of tree**. This checkout (`~/work/maos/src`) already has configured build dirs as siblings: `../optim` (default optimized), `../debug` (`--enable-debug`), `../release` (`--enable-release`), `../cpp` (`CC=clang++`, compiles the C as C++; note it is currently configured against `../src_master`, not this tree).

```
./autogen.sh                         # only needed after editing configure.ac / Makefile.am (or fresh clone)
mkdir ../optim && cd ../optim && ../src/configure [--enable-debug|--enable-release|--disable-double|--with-cuda=DIR]
make -j8                             # executables land in <builddir>/bin (maos, skyc, drawdaemon, monitor, aolib.so, ...)
```

Useful configure switches: `--enable-debug`, `--enable-release` (portable build, disables scheduler), `--disable-double` (single precision CPU+GPU), `--disable-scheduler` (the default when `m4/my_check_cluster.m4` detects Slurm/PBS/LSF/SGE/HTCondor/Flux/OAR; `--enable-scheduler` overrides), `--enable-gcov`, `--with-matlab=DIR` (falls back to Octave's `mkoctfile` when MATLAB is absent; `--with-matlab=octave` forces it), `--disable-gtk-3/4`. Missing deps (FFTW, BLAS/LAPACK, CHOLMOD, libwebsockets) are auto-downloaded by configure unless `--disable-download`; they are compiled from source (`cmake` needed for CMocka and libwebsockets), except MKL, BLIS, doxygen, and libomp (macOS), which are downloaded pre-compiled; `--enable-download=force` compiles them even when the system has them.

## Tests

- Unit tests (`test/cmocka_*.c`, CMocka; include `test/unittest.h`): `make check` in the build dir. Tests must not read or write temporary files; generate inputs in memory. Each run updates the status report `docs/unittest_status.md` in the build dir; `make doc` reruns the tests and puts it (with gcov line coverage of `sys`/`math`/`lib` when configured with `--enable-gcov`) in the manual in place of the placeholder `docs/96_unittest.md`.
- Single test: `make -C test check TESTS=cmocka_mat` (from the build dir), or run `test/cmocka_mat` directly.
- End-to-end regression: from `<builddir>/bin`, run `../../src/scripts/maos_check.sh 5` (D=5 m; also `10`, `30`). It runs many configurations and compares wavefront error against hard-coded `REF_GPU`/`REF_CPU` arrays in the script; update those arrays when a change intentionally alters results. Add `-g-1` to force CPU.
- CI (`.github/workflows/`) runs on pushes to `master`/`dev` and on pull requests: `linux.yml` has parallel jobs `cuda` (release build in the newest `nvidia/cuda` image, `maos_check.sh 5` on CPU), `docs` (`--enable-gcov` build, `make doc` with the unit tests and coverage report, published to gh-pages from `master`/`dev`), and `ubsan` (clang with undefined behavior sanitizer, `make check`, scheduler tests); `macos.yml` builds with `CC=clang++` and runs `make check` — code must also compile as C++.

## Running

`maos [-c base.conf] [key=value ...] [extra.conf ...] -o outdir`. Defaults come from `config/maos/default.conf` (found via `MAOS_CONFIG_PATH`, `~/.aos/`, or the source tree). `-g-1` disables GPU, `-n N` threads, `-d` detaches. Env vars like `MAOS_LOG_LEVEL`, `MAOS_MEM_DEBUG=1` (leak accounting) are documented in `docs/30_run.md`. Sky coverage post-processing is the separate `skyc` program (`config/skyc`).

## Architecture

Layered libraries, each depending only on the ones above it (`SUBDIRS` order in `Makefile.am`):

1. `sys/` – OS layer: memory accounting (`mem.c`), threads/thread pool, sockets, the `.bin` file format and zstd/gzip IO (`bin.c`, `zstdio.c`), scheduler client, per-OS process info.
2. `math/` – numeric containers (`dmat`, `cmat`, `smat`, `zmat`, `lmat` (long), `imat` (int), sparse `dsp`/`csp`, `cell` arrays) with BLAS/FFT/CHOLMOD wrappers. **Type-generic via macros**: `defs.h` defines `X(name)` → `d`/`s`/`c`/`z`/`l`/`i` prefixes (`XR`/`XC` for the real/complex type of the same precision); `dmath.c`, `smath.c`, `cmath.c`, `zmath.c`, `lmath.c`, `imath.c` each set `COMP_*` flags and `#include` the template sources, grouped by topic (`mat.c` containers, `matreduce.c`, `matarith.c`, `linalg.c`, `matinterp.c`, `matimage.c`, `matfft.c`, `cellmath.c`, `sp.c`/`spmm.c`, `matbin.c`/`spbin.c`; integer types use only `mat.c`, `matreduce.c`, and I/O). Each has a header (e.g. `matinterp.h`) whose `AOS_*_DEF` macro declares the functions for all types, and `AOS_R*_DEF`/`AOS_C*_DEF` the real-only/complex-only ones. Edit the template files, not the per-type wrappers; write new functions as `X(foo)` with `T`/`R` types. Generic file I/O (`readbin`/`writebin`, type conversion in `readvec`) is in `cellbin.c`. With `--disable-double`, `d*`-prefixed functions operate on `float` (`real` typedef). Index with `P(a,i,j)`; free with the matching `dfree`/`cellfree`.
3. `lib/` → `libaos`: physics/AO building blocks reusable outside maos (`loc_t`/`pts_t`/`map_t` in `loc.c`/`map.c`, derived from `dmat` and declared in `math/type.h` so generic math routines accept them; turbulence, ray tracing `accphi`, `mkg/mkh/mkz/mkw` operators, PCG, servo, PSD, pyramid WFS, Shack-Hartmann WFS geometry, physical optics images and gradients (`shwfs`, `shwfs_ints`), launched beam such as the laser launch telescope (`beam`), sodium profile fitting (`sodium_fit`), DM fitting (`dmfit`), DM command limits (`dmclip`), turbulence regularization of tomography (`turbreg`), NEA (`nea`), dithering (`dither`), Fourier domain preconditioner (`fdpcg`), `readcfg` config parser, `draw` plotting client). Functions here take basic types, not maos structs, and are generic enough to reuse outside maos (maos-only conventions, such as encodings of parameters, stay in `maos/`); functions with many inputs take a `*_cfg_t` struct set with designated initializers (in declaration order, for C++) and check it. The maos side is a thin `*_wrap` (e.g., `sodium_fit_wrap`, `shwfs_grad_wrap`) that fills the struct from `parms`/`powfs`. `lib/aolib.c` builds `bin/aolib.so` for Python/Matlab.
4. `cuda/` (`math`, `recon`, `sim`) – GPU versions of simulation and reconstruction, mirroring the CPU code paths; selected at runtime (`parms->gpu.*`).
5. `maos/` – the simulator. Flow (see `docs/93_maos.md`): `maos.c:main` → `setup_parms()` (`parms.c`, reads every key into `parms_t`) → `maos_setup()` (`setup.c`: `aper`, `powfs`, `recon_setup*`, `surf`, GPU init) → `maos_sim()` (`sim.c`) which per step runs `perfevl`, `wfsgrad`, `reconstruct`, `filter_dm`, in parallel in closed loop (serial in open loop or with `evl.tomo`). Runtime state lives in `sim_t` (`types.h`); static setup in `parms_t` (`parms.h`), `powfs_t`, `recon_t`, `aper_t`.
6. `skyc/` – sky coverage (separate executable, own `parms`).
7. `tools/` – `scheduler` (job queue + websocket server), `monitor` (GTK and `monitor.html/js` browser UI), `drawdaemon` (GTK plotting), `drawres`, `bin2fits`.
8. `mex/`, `scripts/` – Matlab/Python bindings. `scripts/lib2mex.py` and `scripts/lib2py.py` parse headers (`lib/*.h`, where `aolib_X` in `lib/aolib.h` is exported as `X`, and the declaration macros of `math/*.h`, expanded per type by `maos_parse.parse_math`; `MATH_SKIP` lists math routines not exported because numpy/scipy provide them; in Python each math routine is also available without the type prefix, selected by the dtype) to generate `mex/aolib.c` (during the build) and `scripts/libaos.py` (not tracked by git; `lib/Makefile.am` regenerates it in the source tree when the headers change, or run `python3 scripts/lib2py.py`); struct/doc-comment formatting in those headers matters to the parser, which also cannot parse function bodies (put no `static inline` functions with bodies in `lib/*.h`). For Python, a struct of only pointers and numbers can be passed as a dict; a type declared but defined only in the `.c` (`typedef struct X X;`), and `pts_t`, is an opaque handle (`c_void_p`) made and freed by C functions (e.g., `sodium_fit_cache_new()`); a `loccell*` is given as a list of 2xn arrays; a returned C object keeps the converted arguments alive (it may borrow them). Arrays are returned as `aoarray`/`aosparse` (`scripts/aoarray.py`, numpy ndarray and scipy csr_array subclasses) that carry the header string in `.header` and its key=value entries in `.keys` and as attributes, the same from `libaos.read` and the pure Python `readbin.py`. Arrays returned by C borrow the C memory (no copy), which is freed when no Python array uses it; an array argument that is not `const` and had to be converted (dtype or memory order) is copied back after the call, so in-place C functions work on any array (keep `const` on lib input arguments accurate). `scripts/readbin.py`, `maos_result.py` read outputs.

### Configuration parameters

Every runtime option is a `key=value` in `config/maos/*.conf`, mapped 1:1 onto `parms_t` fields (`wfs.thetax` → `parms->wfs.thetax`) via `READ_INT/READ_DBL/READ_DMAT/...` macros in `maos/parms.c`. A key given on the command line or in a user `.conf` that maos does not read is an error (a warning for `dbg.*`, or with `MAOS_PERMISSIVE=1`); a key read but never set only warns and is taken as 0 (`lib/readcfg.c`). So a new parameter needs both a `READ_*` in `parms.c` (plus any derived values/validation in the `setup_parms_postproc_*` functions) and a documented default in the appropriate `.conf` (e.g. `sim.conf`, `recon.conf`, `powfs_common.conf`). After changing a struct in `maos/parms.h`, run `scripts/parms2yaml.py` and commit the regenerated `maos/parms_yaml_gen.h` (writes `maos_done.yaml`, the parameters after `setup_parms()` and `setup_parms_gpu()`; CI checks it is current). Conf files `include=` each other; later values override, `key+=value` appends; command-line `key=value` beats `.conf` files on the command line, which beat the main `-c` conf, regardless of order.

## Conventions (from `docs/91_basics.md`)

- Allocate structs zeroed (`mycalloc`/`calloc`); free everything (memory accounting reports leaks).
- In/out arguments first, except when there is a main object; prefer a single return.
- `lib/` utilities take basic types; `maos/` functions may take `sim_t`/`parms_t`.
- No non-const static variables; no hard-coded tunable values (make them parameters); no function-pointer casting.
- Mark temporary debugging changes with a `warning(...)` so they are not left in silently.
- Logging uses `dbg`, `info`, `warning`, `error` macros (from `sys/`), filtered by `MAOS_LOG_LEVEL`.
- Each source file carries the GPL copyright header (`scripts/addcopy.sh`).
