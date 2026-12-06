Overview {#mainpage}
===

The Multithreaded Adaptive Optics Simulator (MAOS) is an end-to-end adaptive
optics (AO) simulator. It can simulate many kinds of astronomical AO systems,
including single conjugate AO (SCAO), multi-conjugate AO (MCAO), laser
tomography AO (LTAO), multi-object AO (MOAO), and ground layer AO (GLAO). It is
written in C, runs on multi-core CPUs, and can optionally use Nvidia GPUs.

# User guide

- \ref page10_intro &ndash; what MAOS models and how it is organized.
- \ref page20_compile &ndash; basic: prerequisites, download, build, update, the
  job monitor, plotting, and the Python setup; advanced: configure options,
  external libraries and offline builds, GPU and MATLAB support, and
  monitoring several machines.
- \ref page30_run &ndash; basic: the first simulation, command line, sample
  configurations, output, configuration files, and results; advanced: batch
  runs, GPU selection, environment variables, checking a configuration, error
  budget, and detailed modeling options.
- \ref page33_example &ndash; walk-through of the TMT NFIRAOS MCAO and SCAO example
  configurations.
- \ref page34_conf &ndash; the complete list of configuration files.
- \ref page40_results &ndash; the output files and how to read and plot them.
- \ref page41_python &ndash; reading results, calling the MAOS C routines, and
  simulating wavefront sensors on CPU or GPU from Python.
- \ref page43_nfiraos &ndash; performance of the TMT NFIRAOS baseline.
- \ref algorithm &ndash; notes on DM influence functions, DM hysteresis, and physical
  optics beam propagation.
- \ref skycoverage &ndash; the sky coverage post-processor `skyc`.

# Developer guide

- \ref page90_devel &ndash; basic: build directories, the edit, build, and test
  cycle, unit tests, the end-to-end regression test, and the contribution
  checklist; advanced: common changes, the Python and MATLAB bindings, the
  build system, and continuous integration.
- \ref page91_basics &ndash; coding conventions and the basic data types.
- \ref page93_maos &ndash; the structure of the `maos` simulator.
- \ref page94_scheduler &ndash; the scheduler protocol.
- \ref page95_profiling &ndash; debugging and profiling.
- \ref page96_unittest &ndash; the latest unit test results.

# Publications

- <a href="https://github.com/lianqiw/files/blob/master/Wang_AO4ELT2_MAOS.pdf">AO4ELT2 paper on MAOS</a>
- <a href="https://github.com/lianqiw/files/blob/master/Wang_SPIE2012_GPU.pdf">SPIE 2012 paper on MAOS and a GPU based RTC</a>
- More references are on <a href="https://www.researchgate.net/profile/Lianqi-Wang">ResearchGate</a>.

# Historical benchmarks

Time per simulation step for the TMT NFIRAOS baseline (30 m aperture, 6 LGS,
dual order 60x60 DMs), measured on hardware of the time:

- Dual Intel Xeon W5590 at 3.33 GHz: 1.3 s with 8 threads.
- Intel Core i7-2600 at 3.4 GHz: 1.9 s with 4 threads.
- Intel Core i7-2600 at 3.4 GHz: 1.67 s with 8 hyper-threads (4 physical cores).
- One Nvidia GTX 580 GPU: 0.2 s.
- Eight Nvidia GTX 580 GPUs: 0.03 s.

# Source code and author

The source code is on GitHub: <a href="https://github.com/lianqiw/maos">lianqiw/maos</a>.
This manual is at <a href="https://lianqiw.github.io/maos">lianqiw.github.io/maos</a>.

\author Lianqi Wang <a href="https://www.linkedin.com/in/lianqiw/">(LinkedIn)</a> at <a href="https://www.tmt.org">TMT International Observatory</a>.
