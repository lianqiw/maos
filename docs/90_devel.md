\page page90_devel Development

This section is for developers who want to understand, modify, or extend the
code.

- \subpage page91_basics -- C fundamentals, MAOS data types, the \c bin file
  format, and coding guidelines.
- \subpage page93_maos -- library layering, the simulation flow, key data
  structures, threading, and how to add a parameter.
- \subpage page94_scheduler -- how maos, monitor, drawdaemon, and the browser
  talk to the scheduler.
- \subpage page95_profiling -- debugging, memory checking, code coverage, and
  profiling.
- \subpage page96_unittest -- results of the unit tests and code coverage.

The physics and numerical algorithms are described in \ref algorithm.

This page has two parts. \ref devel-basic covers the everyday cycle of
changing the code, building, and testing. \ref devel-advanced covers common
kinds of changes (parameters, math routines, the Python and MATLAB
bindings, the build system) and continuous integration.

\section devel-basic Basic

\subsection devel-build Build Directories

The code uses autotools and is always built out of the source tree. Several
build directories configured with different options can coexist next to the
source directory, for example:

```
cd maos            #the source directory
./autogen.sh       #needed for a fresh clone
mkdir ../optim && cd ../optim && ../maos/configure                  #optimized build
mkdir ../debug && cd ../debug && ../maos/configure --enable-debug   #debug build
make -j8           #executables are placed in bin/ of the build directory
```

Useful \c configure options for development are \c --enable-debug,
\c --enable-gcov (code coverage, implies \c --enable-debug),
\c --disable-double (single precision), \c --enable-release (portable build
without the scheduler), \c --enable-werror (warnings are errors, as in
continuous integration), and \c CC=clang++ (compile the C code as C++). See
\ref page20_compile for all the options.

\subsection devel-cycle Edit, Build, and Test

A typical change goes through the following steps:

1. Work on the \c dev branch, or a branch made from it.
2. Edit the source. Run \c make in a build directory (or in its \c bin
   folder). \c make rebuilds what changed, and reruns the autotools and
   \c configure when \c configure.ac, a \c Makefile.am, or an \c m4 file
   changed.
3. Run the unit tests with \c make \c check, or a single one, see
   \ref devel-unittest.
4. Run a short simulation that exercises the change, for example
   <code>bin/maos -c scao_ngs.conf sim.end=100 -o test</code> (add \c -g-1
   to test the CPU code when a GPU is present), and compare the result with
   that of the code before the change.
5. For changes that can affect the simulation results, run the end-to-end
   regression test, see \ref devel-regression.
6. Build in the debug directory too: \c P() then checks array bounds, and
   memory accounting reports leaks at exit (see \ref page95_profiling).

Temporary debugging code must be marked with a \c warning() call so that it
is not left in by mistake (see \ref sect-guide).

\subsection devel-unittest Unit Tests

The unit tests are in \c test/cmocka_*.c and use the
<a href="https://cmocka.org">CMocka</a> framework. Each test includes
\c test/unittest.h, which provides helpers such as a double precision
\c assert_float_equal(). Tests must not read or write temporary files:
generate the input data in memory and check the results with assertions. To
add a test program, add it to \c bin_PROGRAMS in \c test/Makefile.am.

Run the tests from the build directory:

```
make check                                  #all tests (requires cmocka)
make -C test check TESTS=cmocka_mat         #a single test
test/cmocka_mat                             #run a test program directly
make -C test check-scheduler                #scheduler protocol tests
make -C test check TESTS=python_wfs PYTHON=~/venv/bin/python  #Python WFS classes and bindings
```

\c test/python_wfs.py tests the Python interface (\c scripts/maos_wfs.py and
the bindings) with \c unittest and prints the results as cmocka does, so they
appear in the status report. Like the cmocka tests, it reads and writes no
files.

The scheduler tests start a scheduler and use the network, so they are not
part of \c make \c check (see \ref sched-test).

Each run updates the status report \c docs/unittest_status.md in the build
directory. \c make \c doc runs the unit tests, generates the report (with the
line coverage of \c sys, \c math, and \c aos when configured with
\c --enable-gcov), and builds the manual with doxygen, where the report
replaces the placeholder \ref page96_unittest.

\subsection devel-regression End-to-end Regression

\c scripts/maos_check.sh runs \c maos for 200 steps (500 for the pyramid WFS) in many configurations
(NGS and LGS SCAO, GLAO, LTAO, MOAO, MCAO with various tomography algorithms,
pyramid WFS, NCPA calibration, and others, with less common options added
to some of them) and compares the mean wavefront error and the mean tip/tilt
error with reference values. Run it from the \c bin folder of a
build directory:

```
cd ../optim/bin
../../maos/scripts/maos_check.sh 5        #5 m telescope
../../maos/scripts/maos_check.sh 5 -g-1   #force CPU
```

The first argument is the telescope diameter (default 10): 30 uses \c tmt.conf,
10 uses \c keck.conf, and other values set \c aper.d. The segmented apertures
(10 and 30) also test petal and segment control (\c test_petal_noatm.conf and
\c test_segment_noatm.conf, LTAO without turbulence). The remaining arguments are
passed to \c maos. \c scripts/maos_check_all.sh runs it for 5, 10, and 30 m,
on GPU and CPU (with \c maos_check.sh in \c PATH). A configuration fails
(flag \c F) if maos fails or either result differs from the reference by more
than about 10%, and is marked \c ? if it differs by more than 3%. The script
runs maos with \c MAOS_MEM_DEBUG=2 (address only accounting; set
\c MAOS_MEM_DEBUG=1 to also print where leaked memory was allocated): a
configuration also fails if more than 64 kB is not freed (\c L), while smaller
leaks are only reported (\c l). The
number of warnings is shown as well. The script exits with the number of
failures. The reference values are the \c REF_GPU and \c REF_CPU arrays (wavefront
error) and \c REF_GPU_TT and \c REF_CPU_TT (tip/tilt) in the script, one set per
diameter; the tip/tilt is not compared when its reference is missing. When a
change intentionally alters the results, update these arrays: each run
appends lines with the new arrays to \c maos_check.ref in the current
directory, which can be copied into the script. The results and logs are
saved to \c maos_check_*.* files.

\subsection devel-workflow Contribution Checklist

- Follow the guidelines in \ref sect-guide.
- Add or update unit tests for changes in \c sys, \c math, and \c aos, and
  run \c make \c check.
- Run \c scripts/maos_check.sh for changes that affect the simulation, and
  update its reference values if the change is intended to alter the results.
- Make sure the code also compiles as C++ (\ref compile-cpp) and in single
  precision (\c --disable-double) if it touches the math or GPU code.
- Document new parameters in the \c .conf files (see \ref arch-param) and
  new functions with doxygen comments. \c make \c doc builds the manual.
- Regenerate the Python bindings if \c aos headers changed (see
  \ref devel-bindings).

\section devel-advanced Advanced

\subsection devel-changes Common Changes

- A new configuration parameter: see \ref arch-param. A misspelled or unused
  key in a user \c .conf file is an error, so a parameter must be both read
  in \c maos/parms.c and given a default in a \c .conf file.
- A new math routine: write it once in the type generic template sources
  (see \ref sect-type-generic) so that it is available for all array types.
- A new physics routine: put reusable code that only takes basic types in
  \c aos, and the code that uses the maos structs in \c maos (see
  \ref arch-layers).
- GPU code: the \c cuda folder mirrors the CPU code paths (see
  \ref arch-gpu). Keep both in agreement, and compare the results with
  \c -g-1.
- A new output: save it with the \c save.* keys and document it in
  \ref page40_results.

\subsection devel-bindings Python and MATLAB Bindings

The routines in \c aos and the type generic math routines in \c math are
exported to Python and MATLAB from their declarations, so the format of the doc
comments and struct definitions in the parsed headers matters. \ref page41_python describes their use from Python.

- \c aos/*.h: each function is exported under its name, except that functions
  named \c aolib_X in \c aos/aolib.h (wrappers in \c aos/aolib.c of
  functions whose arguments the bindings cannot pass, such as printf style
  formats) are exported as \c X (e.g., \c read, \c write).
- \c math/*.h: \c scripts/maos_parse.py expands the declaration macros
  (\c AOS_*_DEF) for each type as \c math/dmath.h ... \c imath.h do, giving
  \c dpinv, \c cpinv, and so on. Routines that numpy, numpy.linalg, or scipy
  provide (sums, element-wise arithmetic, products, inverses, SVD, FFT,
  sparse arithmetic, \c polyfit, ...) and those that manage memory or files
  are not exported (\c MATH_SKIP in \c scripts/maos_parse.py). In Python,
  each routine is also available without the type prefix (e.g., \c pinv),
  which calls the routine for the dtype of its data argument (float64,
  float32, complex128, complex64, int64, int32).
- Functions with an argument or return type that a binding cannot convert
  are skipped by it (for example complex scalars, function pointers, and
  most structs in MATLAB).
- The values of the enums in the parsed headers are Python module attributes
  (e.g., \c PTYPE_MF). A function-like macro is not exported: write a
  function if Python needs it (e.g., \c pywfs_ng()).


- \c scripts/libaos.py, the \c ctypes Python bindings of \c bin/aolib.so, is
  generated by \c scripts/lib2py.py from \c aos/*.h and a few other headers
  (\c maos/parms.h, \c maos/types.h, ...). It is not part of the
  repository (git ignores it). The build (\c aos/Makefile.am) generates it in
  the source folder when the headers change, as it does not depend on the
  configuration. It needs \c python3; without it, or if the source folder is
  not writable, the build only warns, and
  <code>python3 scripts/lib2py.py</code> generates it by hand.
- \c mex/aolib.c, the MATLAB \c aolib() gateway, is generated during the
  build by \c scripts/lib2mex.py from the same declarations.
- \c libaos.py compiles the wrapper of a function when it is first used, so
  importing it stays fast. It takes the precision of \c real (double, or
  float with \c --disable-double) from \c aolib_real_size() of the library.
- In Python, arrays from C are \c aoarray or \c aosparse
  (\c scripts/aoarray.py; numpy \c ndarray and scipy \c csr_array
  subclasses) that carry the header in \c .header and its key=value entries
  in \c .keys and as attributes. They borrow the C memory, which is freed
  when no Python array uses it. An array argument that is not \c const and
  is converted for C (data type or memory order) is copied back after the
  call, so keep \c const accurate on input arguments in \c aos.

To test the Python bindings with a build, point \c MAOS_AOLIB to its
\c aolib.so:

```
export PYTHONPATH=$src_dir/scripts
MAOS_AOLIB=~/work/maos/optim/bin/aolib.so python3 -c "import libaos; print(libaos.zernike)"
```

\subsection devel-buildsys Build System

The build system consists of \c configure.ac, the \c Makefile.am in each
folder, and the macros in \c m4:

- \c m4/my_check_*.m4 check for each dependency (\c MY_CHECK_FFT,
  \c MY_CHECK_CHOLMOD, \c MY_CHECK_LAPACK, \c MY_CHECK_CUDA, ...). They try
  the system library first, and then download and compile it.
- \c MY_DOWNLOAD (\c m4/my_download.m4) downloads and extracts an archive. It
  takes a list of candidates (URLs, or file names in
  https://github.com/lianqiw/files), tried in turn, and keeps the downloads
  in \c external/downloads of the build directory.
- \c MY_COMPILE (\c m4/my_compile.m4) compiles a downloaded library with its
  \c configure script, or with \c cmake when the options contain \c -D, and
  installs it in the prefix (\c ~/.aos).
- The library versions are fixed so that the build is reproducible. When
  updating one, also put a trimmed copy (without documentation, examples, and
  tests) in https://github.com/lianqiw/files and update the fall back name.

After changing these files, \c make regenerates and reruns \c configure in
each build directory. Test the change in a new, empty build directory with
\c --enable-download=force, which compiles every library from source instead
of using the system ones.

\subsection devel-ci Continuous Integration

The GitHub workflows in \c .github/workflows run on pushes to \c master and
\c dev, on pull requests (check other branches through a pull request), and
on demand. Their jobs run in parallel on separate runners, and a newer push to
the same branch cancels them (except publishing the manual):

- \c linux.yml, job \c cuda: builds with gcc, \c --enable-release, and CUDA
  in the newest \c nvidia/cuda development image (found by the \c cuda-tag
  job), and runs \c scripts/maos_check.sh \c 5 on the CPU, as the runners
  have no GPU.
- \c linux.yml, job \c docs: builds with \c --enable-gcov and runs
  \c make \c doc, which runs the unit tests and includes the code coverage
  report. Pushes to \c master and \c dev publish the manual to the
  \c gh-pages branch.
- \c linux.yml, job \c ubsan: builds with clang and the address and undefined
  behavior sanitizers, and runs \c make \c check and the scheduler tests.
- \c macos.yml, job \c cpp: builds on macOS with \c CC=clang++ and runs
  \c make \c check. The code must therefore also compile as C++.
