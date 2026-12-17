\page page30_run Run simulations
\tableofcontents

This page has two parts. \ref sect-run-basic covers what is needed for
everyday simulations: the first run, the command line, the sample
configurations, the output folder, the configuration files, and looking at
the results. \ref sect-run-advanced covers the scheduler and batch runs, GPU
selection, the configuration search path and main parameters, environment
variables, checking a new configuration, error budget studies, detailed
modeling options, and sky coverage.

\section sect-run-basic Basic usage

\subsection sect-run-first First simulation

Build maos (see \ref page20_compile) and add the `bin` folder of the build to
`PATH`. Run simulations in a folder of their own, not in the source or build
folder:

```
mkdir -p ~/work/maos/sim && cd ~/work/maos/sim
maos sim.end=100 -o first   # 100 time steps of the default configuration (TMT NFIRAOS LGS MCAO)
```

maos prints the configuration in use, sets up the simulation (which may take
a while for large telescopes the first time; some setup results are cached in
`~/.aos/cache`), and then reports the progress every few steps, for example
(the numbers depend on the configuration):

```
Step     #  Open Loop  PR TT  On Axis PR    TT Field  PR     TT Split High     TT    Low     Timing
Step    90: OL  826.1  536.7  OA  110.4   12.3 CL  128.5   15.2 ST   120.3   15.2   45.0 nm  0.150s 0h01m
```

The columns are the RMS wavefront error in nm: `OL` of the uncorrected (open
loop) turbulence, `OA` on axis, and `CL` averaged over the science field, each
with piston removed (`PR`) and the tip/tilt part (`TT`). With
`evl.split=1` (the default), the `ST` group shows the high order, tip/tilt,
and low order residual. The last columns are the time per step and the
estimated remaining time. The first steps of a closed loop simulation are not
representative, as the loop is still converging. At the end, maos prints the
`Mean:` of the field averaged wavefront error (piston removed, tip/tilt, and
piston/tip/tilt removed, in nm, to 4 significant digits) from `evl.isim` steps after `sim.start` to
the end (a value below 1 is a fraction of the steps simulated; the default 0.2 skips the convergence
of the loop). With `evl.psfmean`, it also prints, in
columns for each wavelength in `evl.wvl` (the `Wavelength (um):` row), the
Strehl ratio of the time averaged PSF (from `evl.psfisim` steps after `sim.start`): `PSF Strehl OL:` of
the open loop PSF and `PSF Strehl CL:` of the closed loop PSF of the first
direction with `evl.psf`. It is the value at the center of the PSF, which is 1
for the diffraction limited PSF.

The progress can also be followed, and the job managed, in the browser or
`monitor` (see \ref compile-tools). The results are saved in the folder given
by `-o`, here `first` (see \ref sect-run-output and \ref sect-run-results).

\subsection sect-run Command line

We assume that `maos` is already in the PATH so we can type `maos` to launch it.

Use the following command to get the help message:
```
maos -h  #will print the help message and exit.
```

The general form of the command line is

```
maos [OPTION...] [-c base.conf] [override.conf ...] [key=value ...] [-o DIR]
```

Options, `.conf` files, and `key=value` entries can appear in any order. A
value that contains spaces, such as an array `[1 2 3]`, does not need to be
quoted: maos joins all the arguments and keeps text inside `[]` or quotes
together. Quote it anyway if your shell would otherwise expand it.

Examples:
```
maos -o result    # Run the default configuration and save results to folder result.

maos -c scao_ngs.conf sim.seeds=[1 10] -d -o scao_ngs override.conf
                  # Run a single conjugate natural guide star case, with seed 1 and 10,
                  # detach from the terminal, output results to folder scao_ngs,
                  # and read overriding parameters from override.conf.
```

\subsection sect-run-options Command line options

| Option | Description |
|--------|-------------|
| `-h`, `--help` | Print the help message and exit. |
| `-c FILE.conf`, `--conf=FILE.conf` | Use `FILE.conf` as the baseline (main) configuration instead of `default.conf`. A complete configuration given first on the command line is used so without `-c`. |
| `-o DIR`, `--output=DIR` | Save results to `DIR` (created if needed). maos changes into `DIR` before running. Without `-o`, nothing is saved, and options that require saving (`save.setup`, `save.all`, `sim.skysim`, `evl.psfmean`, `evl.psfhist`) cause an error. |
| `-n N`, `--nthread=N` | Use `N` threads. The default is the number of physical CPU cores (hyperthreads are not counted), or `OMP_NUM_THREADS` if it is set and smaller than the number of online processors. The best value depends on the configuration: more threads than needed add synchronization overhead. |
| `-g i`, `--gpu=i` | Use GPU `i` (in `nvidia-smi` order). Repeat to use several GPUs, e.g. `-g0 -g2`. `-g-1` disables the GPU. Default: automatic. |
| `-G N`, `--ngpu=N` | Use `N` GPUs, chosen automatically. When both `-g` and `-G` are given, `-g` takes priority. With `-g` (not `-g-1`) or `-G`, it is an error if the GPUs cannot be used. |
| `-d`, `--detach` | Detach from the terminal and run in the background. Requires `-o`. |
| `-f`, `--force` | Start immediately without waiting for the scheduler to allocate CPUs. Jobs running in the foreground always start immediately. |
| `-O`, `--override` | Rerun seeds that are already finished (have a `Res_<seed>.done` file). See \ref sect-run-seeds. |
| `-r host`, `--run=host` | Run the job on another host. Requires the scheduler (`scheduler`) on that host. |
| `-p DIR`, `--path=DIR` | Add `DIR` to the search path for `.conf` and data files. |

The help message printed by `maos -h` also lists a few environment variables.
See \ref sect-run-env for the complete list.

\subsection sect-exe Sample runs

To run predefined AO modes:

```
maos -o mcao                # default is LGS MCAO with 2 DMs. Save results to folder mcao.
maos -c mcao_ngs.conf       # NGS MCAO
maos -c scao_ngs.conf       # NGS SCAO
maos -c scao_pywfs.conf     # NGS SCAO using a pyramid WFS
maos -c scao_lgs.conf       # LGS SCAO
maos -c ltao.conf           # LGS LTAO
maos -c glao.conf           # GLAO
maos -c mcao_lgs.conf dm_single.conf evl.moao=0 moao.dx=[1/2] # LGS LTAO with MOAO for each science field.
maos -c mcao_lgs.conf dm_triple.conf # LGS MCAO with 3 DMs
```

To run simulation for sample AO systems (in `config/maos/systems`):

```
maos -c keck_ngs.conf          # Keck NGS AO
maos -c keck_kapa.conf         # Keck KAPA LGS LTAO
maos -c nfiraos_lgs.conf       # TMT NFIRAOS LGS MCAO
maos -c nfiraos_lgs_pyttf.conf # TMT NFIRAOS LGS MCAO with a pyramid WFS as the TTF sensor
maos -c nfiraos_ngs.conf       # TMT NFIRAOS NGS AO with a pyramid WFS
```

The default case starts with `default.conf`, which includes \ref mcao_lgs. Put
your own `~/.aos/default.conf` to change the default (see \ref sect-config-path).
`-c` is optional for a complete configuration given first on the command line:
`maos scao_ngs.conf` is the same as `maos -c scao_ngs.conf` (see `include=once`
in \ref sect-config).

To customize the number of components

```
maos dm_single.conf wfs_lgs_only.conf recon.glao=1 # LGS GLAO
maos dm_triple.conf dm.dx=0.3  # triple DM with 0.3 m actuator pitch
maos wfs_lgs_ttf_tt_twfs.conf powfs.dtrat=[1 1 1 100] # with LGS, TTF, TT, and truth WFS. The truth WFS must have dtrat>1.
maos evl_x.conf                # evaluate performance along the x axis.
```

Change aperture

```
maos aper.d=[10]    # 10 meter circular
maos aper.d=[10, 1] # 10 meter annular diameter with 1 meter inner obscuration
maos aper.d=[10, 1] aper.fnamp=aper.bin # with supplied amplitude map.
maos tmt.conf       # TMT aperture. Also keck.conf, gemini.conf, elt.conf.
```

When `aper.fnamp` is given, its diameter must agree with `aper.d` (within 1 m),
otherwise the amplitude map is not used. Set `aper.d=[0]` to take the
diameter from the amplitude map.

Change turbulence

```
maos atm_mk13n25p.conf # use another predefined profile. The default is atm_mk13n50p.conf
maos atm.r0z=0.1     # change r0 at zenith to 0.1m
maos sim.zadeg=45    # change zenith angle to 45 degrees (default is 30)
maos atm_single.conf # use single ground layer turbulence
```

Configuring WFS. Adjust the number of elements depending on how many powfs are
in use. A powfs is a type of WFS. Each type can have multiple WFS. The default
configuration has three: LGS, TTF NGS, and TT NGS.

```
maos powfs.noisy=[0]     # use noise free WFS for all wfs types
maos powfs.noisy=[1 0 0] # use noise free WFS for wfs type 1 and 2.
maos powfs.phystep=[-1]  # use geometric wfs instead of physical optics wfs for all
```

Adjust the controller

```
maos sim.ephi=0.3 # Change gain of the main integrator to 0.3
```

\subsection sect-run-output Output folder

With `-o DIR`, maos writes the following in `DIR`:

- `Res_<seed>.bin` and `Resp_<seed>.bin`: the wavefront error time history and
  other results. See \ref page40_results for the content and how to read them.
- `Res_<seed>.done`: marks a finished seed.
- `extra/`: additional results when `save.extra=1` (the default).
- `maos_<host>_<pid>.conf`: every configuration key with the value used. It
  starts with the inclusion of the main `.conf` file, commented out, followed
  by all the keys; keys that override the main configuration end with the
  comment `##override`. The laser launch telescope (`powfs.fnllt`) and pyramid
  WFS (`powfs.pywfs`) files are also saved by their keys (`powfs0.llt.d`,
  etc.), and the line that names them is commented out after an empty value;
  if it is uncommented, the files are read again and the keys override them.
  Rerun the same configuration with
  `maos -c maos_done.conf -o newdir`.
- `maos_<host>_<pid>.yaml`: every member of the parameter struct (`parms_t`) in
  YAML format after maos has checked and processed the input, so it
  shows the values actually used, which can differ from the `.conf` input (for
  example, options that are adjusted or disabled for the configuration), and
  derived values. Values are in internal units (e.g., radian instead of arcsec).
- `run_<host>_<pid>.log`: the log of the run.
- When the run finishes normally, these files are renamed to `maos_done.conf`,
  `maos_done.yaml`, and `run_done.log` (existing ones from a previous run are
  renamed to `maos_done.N.conf`, `maos_done.N.yaml`, and `run_done.N.log`). When
  the run is killed or fails, the log is renamed to `run_<host>_<pid>.err`. The
  symbolic links `maos_recent.conf`, `maos_recent.yaml`, and `run_recent.log`
  point to the most recent files.
- `setup/`: data structures prepared during setup when `save.setup=1`.
- `skysim/`: inputs for the sky coverage post processor when `sim.skysim=1`.
- PSF `.fits` files (`evlpsfcl_<seed>_x<thetax>_y<thetay>.fits`, etc.) when
  `evl.psfmean` or `evl.psfhist` is set.

Other `save.*` keys in \ref dbg save telemetry such as gradients, DM commands,
and OPDs.

\subsection sect-run-seeds Seeds, restarting, and multiple runs

`sim.seeds` is a list of random seeds (default `[1]`). Each seed is a separate
realization of the turbulence and noise, and the seeds are simulated one after
another in the same process:

```
maos sim.seeds=[1 2 3 4] -o mydir
```

When a seed finishes, maos creates `Res_<seed>.done` in the output folder.
When maos starts, it skips every seed that already has a `.done` file and every
seed that another maos process is running in the same folder (detected with a
lock file). Therefore:

- To stop a run, press Ctrl-C (SIGINT) or send SIGTERM: during the simulation,
  maos stops after the current step, saves the results so far as usual, and
  exits (the seed is not marked finished); a second signal, or one during the
  setup, quits at once.
- To resume after an interruption, rerun the same command. Finished seeds are
  skipped; an unfinished seed is restarted from the beginning.
- Several maos processes can share an output folder and a seed list; each seed
  is run only once.
- Use `-O` to rerun finished seeds anyway. If there is no seed left to run,
  maos prints `There are no seed to run. Use -O to override.` and exits.

`sim.start` and `sim.end` (default `0` and `500` in \ref sim) set the first and
last (exclusive) time step, or, with the unit `s`, the time in seconds
(`sim.end=10s` ends at 10 s, converted to the nearest step of `sim.dt`). With `sim.end=0`, maos only does the setup; with
`sim.end=-1`, it only processes the parameters and writes `maos_done.yaml`. `sim.dt` (default `1/600` s) is the loop time step.

\subsection sect-config Configuration files

All user modifiable options are configured through config files with suffix
\c .conf or `key=value` entries on the command line. The supplied default setup files
are stored in sub-folder \c config/maos. The config files are organized in a
modular way. One \c .conf file can include another \c .conf file with \c
include=filename.conf. The \c .conf files in \c config/maos
are self-documented. \ref page34_conf lists all of them.

All the options are in the form of \c key=value. The usual convention is:
if the entry in `parms` is called `parms->wfs.thetax`, the entry in the .conf file will
be in the form `wfs.thetax=value`.

\subsubsection sect-config-syntax Syntax

- Anything after `#` is a comment.
- A line ending with `\` continues on the next line.
- `include=file.conf` (or a line with only `file.conf`) reads another file at
  that place. A file that includes itself, directly or through others, is an
  error. `path=DIR` adds `DIR` (relative to the folder of the current file)
  to the search path.
- `include=once` as the first entry of a file means that the file is read only
  once; where it is included again, it is skipped with a warning that names both
  includers. `sim.conf`, `recon.conf`, and `dbg.conf` have it, since reading
  them again would silently reset the values set after them, and so do
  `maos_recent.conf` and skyc's `skyc.conf`. The WFS and DM files do not:
  including them again is how WFS types and DMs are added. It also marks a
  complete configuration: a `.conf` that has it, or includes a file that has
  it, given first on the command line without `-c` is the main `.conf` in place
  of `default.conf` (`maos scao_ngs.conf` is `maos -c scao_ngs.conf`).
- `key=value` sets a value. The same key can be set many times; the value read
  last wins (see \ref sect-config-override).
- `key+=[...]` appends to the array read so far and `key-=[...]` removes the
  given values from its end. Both values must be enclosed in `[]`. The result
  counts as set at that place, like `key=value`.
- `key=ref:other.key` uses the value of another key, e.g.,
  `sim.aplo=ref:sim.aphi`.
- Numbers can be written as simple expressions without spaces, such as `1/600`,
  `0.5*2`, or `30+5`. `inf` and `nan` are accepted.
- Keys whose values are choices accept names in place of the numbers, e.g.,
  `powfs.type=py` (pyramid WFS) or `powfs.type=[sh py]`, `recon.split=ahst`,
  or `tomo.alg=cg`. The names, matched ignoring case, are listed in
  `config/maos/enums.conf` (\ref enums), which is generated from the code and
  loaded automatically; numbers still work. A line `key: name=value ...` there
  gives the names of the values of a key (also for `powfs<i>.key`).
- Numerical arrays are enclosed in `[]` with entries separated by spaces or
  commas: `[1 2 3]` or `[1, 2, 3]`.
  - `n@m` repeats the number `n` `m` times: `[0.5@3]` is `[0.5 0.5 0.5]`.
  - A factor can be applied to the whole array: `[1 2 3]*2`, `2*[1 2 3]`,
    `[1 2 3]/2`, `2/[1 2 3]`, or `[1 2 3]+1`.
  - `;` starts a new column: `[1 2 3; 4 5 6]` has 3 rows and 2 columns.
    A trailing `'` transposes: `[1 2 3; 4 5 6]'` has 2 rows and 3 columns.
  - A key that takes a numerical array can also take a file name (`.bin` or
    `.fits`, optionally gzipped) that contains the array.
- Strings may be enclosed in single or double quotes. Quotes are needed only
  when the string contains spaces or commas. String arrays use `[]` with
  entries separated by commas: `["a.bin", "b.bin"]` or `[a.bin,b.bin]`;
  quoted entries may also be separated by spaces: `["a.bin" "b.bin"]`.
  `[]` is an empty array; `[""]` is an array with one empty string.
- Many per-type arrays, such as most `powfs.*` keys, accept either one value per
  element or a single value that is used for all elements.
- The WFS types (`powfs.*` arrays, one element per type) are defined in
  blocks, one per type:
  ```
  powfs.new=shngs       #starts a type (the name is used in messages)
  powfs.type=sh         #required in each type (no default)
  powfs.dsa=0           #the value of this type
  powfs.wvl=[0.7e-6]    #several values (powfs.nwvl) of this type
  powfs.nwfs=1
  wfs.thetax=[0]        #one value per WFS (powfs.nwfs) of this type
  wfs.thetay=[0]
  powfs.end             #ends the type, in the same file
  ```
  Keys not set in a block take the default of the array (a single value), which
  `powfs_common.conf` gives and describes. A block may include another type
  file to start from it; that file's own `powfs.new` and `powfs.end` are then
  ignored, and later values replace earlier ones (see `powfs_shtt.conf`).
  `powfs.reset` (in `powfs_none.conf`, included before the types) removes the
  types defined before. An array set after the blocks, e.g., `powfs.dsa=[...]`
  or `wfs.thetax=[...]`, replaces the values of all types. On the command line,
  write `powfs.end=` and `powfs.reset=`. Files that define a type by appending
  to each array (`powfs.dsa+=[...]` after `powfs_none.conf`) still work, but a
  key cannot be set both ways. Without blocks, the arrays give the types, as
  `maos_recent.conf` saves them (after `powfs.reset` if the types differ from
  the main config file): `powfs.type` has one entry for each type and sets their
  number (it has no default: each block sets it); the other arrays may have a single entry for all types. In a block, `llt.key=value` and
  `pywfs.key=value` set the laser launch telescope (`powfs.fnllt`) and pyramid
  WFS (`powfs.pywfs`) parameters of this type (see \ref sect-sodium). The file
  is read as if included at the place where its key is set, so these keys must
  come after it. Elsewhere they are given as `powfs1.llt.key=value`
  (`powfs1_llt.key` is the old name).
- A single element of such an array is set by putting its index (from 0) after
  the first part of the key: `powfs1.dsa=-3` sets `powfs.dsa` of WFS type 1,
  and `wfs6.thetax=12` sets `wfs.thetax` of WFS 6, leaving the other elements
  as they are. It overrides the array if it is read after it; an array read
  later replaces it (with a warning if the element was given on the command
  line). An index out of range is an error (the key is not recognized). Keys whose
  number of values per type varies, such as `powfs.wvl`, take only the whole
  array; changing `powfs.nwfs` or `powfs.nwvl` this way also needs the
  matching `wfs.*` or `powfs.wvl` arrays.

Old key names that have been renamed are listed in \ref changes and are
converted automatically, with a warning if the key was renamed with `=>`.

\subsubsection sect-config-override Overriding and checking keys

Configuration is read in this order, and the value read last wins:

1. The main `.conf` file (`-c FILE.conf`, or `default.conf`) and all files it includes.
2. The command line, from left to right: `key=value` entries and `.conf` files
   (with the files they include) alike.

So `maos a.conf x=1` uses `x=1`, while `maos x=1 a.conf` uses the value of `x`
in `a.conf` if it sets one. Setting a key again to the value it has still
counts as setting it there. The two parts differ only in how keys are checked
(below). A file named by a key, such as the laser launch telescope file of
`powfs.fnllt` or the pyramid WFS file of `powfs.pywfs`, is read as if included
where that key is set: its keys (`llt.*`, `pywfs.*`) set before that place are
an error, or, if the file is named on the command line and they are in the main
`.conf` file, replaced with a warning.

maos checks that every supplied key is used:

- A key on the command line that maos does not recognize is an error, so a
  misspelled key cannot silently be ignored. In the main `.conf` file, and for `dbg.*`
  keys, it is only a warning. Set `MAOS_PERMISSIVE=1` to make all of these
  warnings.
- A key that maos reads but is not set in any `.conf` file is an error. The
  supplied `.conf` files set every key, so this only happens with incomplete
  custom main `.conf` files, e.g., an old one used with a newer maos.
  `MAOS_PERMISSIVE=1` takes such keys as 0 or empty with a warning instead.
  `MAOS_PERMISSIVE` may be set in the shell, on the command line, or in a `.conf` file.
- Invalid values or array lengths are errors.

The full list of keys and values supplied is saved to `maos_done.conf` in the
output folder, and the values after the checks and adjustments of maos to
`maos_done.yaml` (see \ref sect-run-output).

\subsubsection sect-config-org Organization

The recommended way to organize config files for a specific problem is to
keep a baseline \c .conf file that specifies all the necessary \c key=value
entries, usually by including other \c .conf files. The default entry is
`default.conf` unless `-c file.conf` is supplied on the command line.

Put the values you want to change on the command line (quote them if your shell
requires it) or in one or more overriding `.conf` files in the simulation
folder.

The \c .conf files in the \c config/maos folder are only modified during
code development and should not be modified by the end user. Use overriding
\c .conf files in simulation folders or embed configurations on the command
line to modify the values.

In the \c config/maos folder, there are a few
baseline \c .conf files that are complete for each configuration:

- \ref mcao_lgs for LGS MCAO simulations (the default through \ref default),
- \ref mcao_ngs for NGS MCAO simulations,
- \ref scao_lgs for single conjugate LGS simulation,
- \ref scao_ngs for single conjugate NGS simulation,
- \ref scao_pywfs for single conjugate NGS simulation with a pyramid WFS,
- \ref ltao for LGS LTAO simulations,
- \ref glao for GLAO simulations.

Each of these files includes a few other \c .conf files by specifying \c
include=`filename.conf`. For example, all of them
include the following common `.conf` files that are independent of the
simulation mode or geometry.

- \ref sim to specify general simulation parameters such as the telescope
  aperture (it includes `keck.conf` from `systems/`), loop gain, number of time steps, etc.,
- \ref recon to specify reconstruction parameters in closed loop,
- \ref dbg to specify debugging, plotting, saving, and loading parameters.

The following list the exclusive `.conf` files used to specify a particular
set of configurations. Each group should only appear once.

- `atm_*.conf` (in `atm/`): a preconfigured turbulence profile. The second
  line of each file gives the number of layers, the site, the percentile, and
  r0 at zenith.

  | Files | Layers | Site and condition |
  |-------|--------|--------------------|
  | `atm_mk13n<p>p` (`p` = 5 to 95) | 7 | Mauna Kea 13N, `p` percentile |
  | `atm_mk13n<p>p_13layer` (`p` = 25, 50, 75) | 13 | Mauna Kea 13N, `p` percentile |
  | `atm_mk<g>pGL_<f>pFA` | 14 | Mauna Kea, `g` percentile ground layer and `f` percentile free atmosphere |
  | `atm_arm<p>p`, `atm_orm<p>p`, `atm_spm<p>p` | 7 | Cerro Armazones, Roque de los Muchachos Observatory, San Pedro Martir |
  | `atm_elt50p` | 35 | ELT (Cerro Armazones) median, from MORFEO |
  | `atm_srd` | 6 | TMT NFIRAOS SRD |
  | `atm_single` | 1 | a single layer at the ground |

  `atmr_single.conf` uses a single reconstruction layer.
- `dm_*.conf` (in `dm/`): the deformable mirror configuration.
- `fov_*.conf` (in `fov/`): the science FoV (`evl_*.conf`) and DM fitting FoV (`fit_*.conf`).
- `wfs_*.conf` (in `wfs/`): the set of WFS types. Each is composed of `powfs_*.conf` files.
  \ref powfs_none (included first) clears the WFS list, and each `powfs_*.conf`
  defines one WFS type in a block (see \ref sect-config-syntax). The laser launch telescope (`llt_*.conf`),
  pyramid WFS (`pywfs.conf`), and dithering (`dither_*.conf`) options are also in `wfs/`.
- `systems/*.conf`: telescope apertures (`keck.conf`, `tmt.conf`, `gemini.conf`, `elt.conf`, `gmt.conf`),
  the baselines (`scao_*`, `mcao_*`, `ltao`, `glao`), and complete configurations of
  existing or planned AO systems.

The top folder `config/maos` keeps \ref default and the common files above
(\ref sim, \ref recon, \ref dbg, and \ref changes). Files are found by name in
any sub-folder, so `include=` and `-c` need no folder.

For example, the default configuration \ref mcao_lgs includes \ref mcao_base and
\ref wfs_lgs_ttf_tt. \ref mcao_base includes \ref sim, \ref dm_dual for a dual DM
system, \ref atm_mk13n50p for the Maunakea 13N median seeing turbulence profile,
\ref fov_sq34 for the science FoV (\ref evl_sq34, Simpson weighting on 3x3
points in the square 34x34 arcsec FoV) and the DM fitting FoV (\ref fit_sq34, the same
points), \ref recon, and \ref dbg. \ref wfs_lgs_ttf_tt defines six LGS WFS, one
tip/tilt/focus NGS WFS, and two tip/tilt NGS WFS.

For an MCAO configuration, the DM fitting FoV can be larger than the science FoV
in order to sharpen diffraction limited TTF NGS. For an LTAO configuration, use
\ref fit_oa to set only on axis DM fitting FoV. A GLAO system can be simulated
by having a single DM but with a wide DM fitting FoV, as an alternative to
setting `recon.glao=1` which averages WFS measurements before reconstruction.

See \ref page33_example for more detailed explanations.

\subsection sect-run-results Looking at the results

The main result, the wavefront error time history, is in `Res_<seed>.bin`
of the output folder:

- `drawres first` plots it with `drawdaemon` (see \ref compile-drawres).
- In Python, with `scripts` in `PYTHONPATH`, `maos_result.py` averages it over
  time and seeds:
  ```
  from maos_result import *
  res,fds=maos_res('first')   # field averaged WFE variance in nm^2
  print(np.sqrt(res))          # high order, tip/tilt, and low order RMS WFE in nm
  ```
- `readbin('first/Res_1.bin')` (Python, `readbin.py`) or `read('Res_1')` (the
  MATLAB mex routine) read any result file.

\ref page40_results describes all the output files and how to read them.

\section sect-run-advanced Advanced usage

\subsection sect-run-sched Scheduler and detached runs

When maos runs in the foreground (no `-d` and no `-r`), it starts right away and
reports its progress to the scheduler, which is launched automatically if it is
not already running. The `monitor` program (GTK or the browser interface)
connects to the scheduler to show the progress of all jobs and to plot results.

With `-d` or `-r host`, maos hands the job to the scheduler, which queues it
and launches it when enough CPUs (and GPUs) are free. If the scheduler cannot be
reached, maos warns and runs the job by itself in the background. Without
`-f`, such a job still waits until enough CPUs are idle. When maos is built with
`--disable-scheduler` (or `--enable-release`, or on a cluster with its own job
scheduling, see \ref compile-options), detached jobs start immediately; use the
cluster's job scheduler to queue them.

\subsection sect-run-batch Running many simulations

Parameter studies are run as many independent maos jobs, each with its own
output folder. With `-d`, each job is handed to the scheduler, which queues
the jobs and starts them as CPUs (and GPUs) become free, so a whole study can
be submitted at once:

```
for r0 in 0.1 0.15 0.2 ;do
    maos -d atm.r0z=$r0 sim.seeds=[1 2 3] -o r0_$r0
done
```

- The queued and running jobs are listed in the browser or `monitor`, where
  they can also be killed. Use `-n` to limit the threads of each job, so
  that more jobs run at the same time.
- `maos -r host ...` queues the job on another host (see
  \ref compile-monitor).
- A job that was interrupted is resumed by rerunning the same command, see
  \ref sect-run-seeds.
- Larger studies, such as the error budget below or the sky coverage, are
  scripted in `scripts/simulations`.
- `scripts/maos_cleanres.sh folder ...` removes the large intermediate files
  of finished result folders, keeping `Res_*.bin`, `Resp_*.bin`, the `.done`
  files, the configuration, and the logs.

\subsection sect-run-gpu GPU selection

When maos is compiled with CUDA, it uses the GPUs by default. Without `-g` or
`-G`, maos uses all usable GPUs that have enough free memory, the least busy
ones first. Use `-g i` (repeatable) to select GPUs by their `nvidia-smi` index,
`-G N` to use `N` automatically selected GPUs, or `-g-1` to run on CPU only.
Without them, maos runs on the CPU if no GPU can be used; with `-g i` or `-G
N`, that is an error (as is a GPU of `-g` that does not exist or cannot be
used, or a maos compiled without CUDA), and `-G N` warns if fewer than `N` GPUs
can be used.
Setting the environment variable `MAOS_GPU_DISABLE_<i>=1` excludes GPU `i` from
use.

Which parts of the simulation run on the GPU is controlled by the `gpu.*` keys
in \ref sim, all enabled (`1`) by default: `gpu.wfs` (wavefront sensors),
`gpu.evl` (performance evaluation), `gpu.tomo` (tomography), `gpu.fit` (DM
fitting), `gpu.lsr` (least squares reconstruction), `gpu.psf` (PSF
accumulation), and `gpu.moao`. maos turns off some of them automatically when
the configuration is not supported on GPU, for example `gpu.evl` when
`evl.rmax>1`, or `gpu.tomo` when `tomo.cxxalg` is not 0. `gpu.mvmstream` (8)
is the number of columns that the MVM assembly (`recon.mvm`) solves
concurrently in each GPU, reduced to fit the GPU memory.

\subsection sect-config-path Search path

The configuration folder is the first of the following that exists:

1. `config/maos` next to the maos executable,
2. `$MAOS_CONFIG_PATH/config/maos` or `$MAOS_CONFIG_PATH/maos`,
3. `config/maos` in the source tree that maos was compiled from,
4. `~/.aos/config-<version>/maos`.

`.conf` files and data files named in them (e.g. `aper.fnamp`) are searched in
the folder where maos is launched (before changing into the `-o` folder),
then in the configuration folder and its sub-folders (e.g., `atm`, `bin`, and
`systems`; every sub-folder is searched, so files can be grouped in new
sub-folders), then in folders added by `-p` or `path=`. An absolute path is
used as is.

Without `-c`, the main file is `~/.aos/default.conf` if it exists, otherwise
`default.conf` found through the search path (so a `default.conf` in the
launch folder takes precedence).

\subsection sect-config-params Guide to the main parameters

The table below lists the most frequently changed keys in each group. The
defaults are in the listed file; the comment next to each key in that file
describes it.

| Group | File | Main keys |
|-------|------|-----------|
| `aper` | \ref sim, `systems/keck.conf` | `aper.d` (outer and inner diameter, `[11.0 2.4]` from `keck.conf`), `aper.fnamp` (pupil amplitude map), `aper.rotdeg` |
| `sim` | \ref sim | `sim.seeds`, `sim.end` (500), `sim.dt` (1/600), `sim.zadeg` (30), `sim.closeloop` (1), `sim.ephi` (0.5, high order integrator gain), `sim.alhi` (extra latency), `sim.eplo`, `sim.fcfocus`, `sim.idealtomo`, `sim.evlol`, `sim.skysim` |
| `atm` | \ref sim, `atm/atm_*.conf` | `atm.r0z` (0.186 m in \ref atm_mk13n50p), `atm.L0` (30 m), `atm.ht`, `atm.wt`, `atm.ws`, `atm.wddeg`, `atm.frozenflow`, `atm.size`, `atm.dx` (1/64 m) |
| `atmr` | \ref sim | `atmr.ht`, `atmr.wt` (reconstructed layers, default follow `atm`), `atmr.os` |
| `dm` | \ref sim, `dm_*.conf` | `dm.ht`, `dm.dx` (0.5 m actuator pitch), `dm.offset`, `dm.iac`, `dm.stroke`, `dm.actstuck`, `dm.actfloat` |
| `powfs` | `powfs_*.conf`, \ref powfs_common | per WFS type: `powfs.type` (0: SHWFS, 1: pyramid), `powfs.dsa`, `powfs.nwfs`, `powfs.hs`, `powfs.wvl`, `powfs.dtrat`, `powfs.siglev`, `powfs.bkgrnd`, `powfs.rne`, `powfs.noisy`, `powfs.phystep`, `powfs.phytype_recon`, `powfs.pixtheta`, `powfs.pixpsa`, `powfs.nearecon`, `powfs.neasim`, `powfs.fnllt` |
| `wfs` | `powfs_*.conf` | per WFS: `wfs.thetax`, `wfs.thetay` (arcsec, concatenated for all WFS types), `wfs.siglev` |
| `llt` | \ref llt_CL, \ref llt_SL | laser launch telescope and sodium layer: `llt.d`, `llt.ox`, `llt.oy`, `llt.fnprof`, `llt.fnrange` |
| `evl` | \ref sim, `evl_*.conf` | `evl.thetax`, `evl.thetay`, `evl.wt`, `evl.fov`, `evl.wvl`, `evl.psfmean`, `evl.psfisim`, `evl.isim`, `evl.psfsize`, `evl.psfcrop`, `evl.psfgridsize` |
| `fit` | \ref recon, `fit_*.conf` | `fit.thetax`, `fit.thetay`, `fit.wt`, `fit.fov`, `fit.alg`, `fit.actslave` |
| `recon`, `tomo`, `lsr` | \ref recon | `recon.alg` (mvr, lsr), `recon.split` (ahst), `recon.glao`, `recon.mvm`, `recon.modal`, `recon.psd`, `tomo.alg`, `tomo.precond`, `tomo.maxit`, `lsr.alg`, `lsr.actslave` |
| `ncpa` | \ref sim | `ncpa.surf`, `ncpa.calib` (1), `ncpa.thetax`, `ncpa.thetay` |
| `moao` | \ref sim | `moao.dx`, `moao.gdm`, `evl.moao`, `powfs.moao` |
| `gpu` | \ref sim | `gpu.wfs`, `gpu.evl`, `gpu.tomo`, `gpu.fit`, `gpu.lsr`, `gpu.psf`, `gpu.moao`, `gpu.mvmstream` (see \ref sect-run-gpu) |
| `save`, `plot`, `load`, `dbg` | \ref dbg | `save.setup`, `save.run`, `save.all`, `save.extra`, `plot.all`, `plot.setup`, `plot.run`, `load.*` |

Values that have physical units use SI units unless noted otherwise. Angles
such as `wfs.thetax` and `evl.thetax` are in arcsec. When `evl.fov` (or
`fit.fov`) is not 0 or 1, `evl.thetax` and `evl.thetay` are given in units of
`evl.fov` (the full width in arcsec) and scaled by it. Similarly, when
`powfs.astscale` is not 0 or 1, `wfs.thetax` and `wfs.thetay` of that powfs
are multiplied by it, so the asterism is given with a radius of 0.5 and
`powfs.astscale` is its diameter in arcsec (maos checks the radius unless all
WFS of the powfs are on axis).

Instead of a list of points, `evl.thetax` or `fit.thetax` can describe the
field, e.g., `fit.thetax='type=cir; nring=5'` with `fit.fov=408` (the value
must start with `type=`; unknown entries are an error):

- `type=cir`: the center and `nring-1` rings of 8 points (the outer ring at the
  edge). `type=rect` or `type=square`: a grid of `2*nring-1` points per side,
  `clip=1` removes the points outside the inscribed circle (or ellipse).
- `ratio` (default 1): the aspect ratio y/x of the field; `fov` is the larger
  dimension.
- `wt=uniform` (default): every point has the same weight (as `fit_cir60.conf`,
  for a uniform correction). `wt=area`: each point is weighted by the area it
  represents (annuli for `cir`, cells with half weight at the edges for
  `rect`), as for a field average in `evl`.
- `fov` must be larger than 1 (the diameter in arcsec). The values of
  `thetay` and `wt` set before (e.g., by `fit_oa.conf`) are ignored; setting
  them non-empty after the description is an error.

\subsection sect-run-env Environment variables

The following environment variables are read by maos. Variables starting with
`MAOS_` can also be given as `MAOS_X=value` in a `.conf` file or on the command
line, which sets the environment variable before it is used. This does not
work for `MAOS_CONFIG_PATH` and the low level flags at the
end of this section, which are read before the configuration is loaded; set
them in the shell.

| Variable | Default | Description |
|----------|---------|-------------|
| `MAOS_CONFIG_PATH` | (unset) | Folder that contains the configuration files: `$MAOS_CONFIG_PATH/config/maos` or `$MAOS_CONFIG_PATH/maos`. See \ref sect-config-path. |
| `MAOS_LOG_LEVEL` | 0 | Amount of output, from -5 to 5. -3: errors and warnings only; -2: also the most important information; -1: also useful information; 0: all information; 1, 2, 3: increasing amount of debugging output. |
| `MAOS_PERMISSIVE` | 0 | Set to 1 to turn the errors for unrecognized keys (or keys used more than once) into warnings, and to take keys not set in any `.conf` as 0 or empty. |
| `MAOS_NO_WFS` | 0 | Set to 1 to skip all WFS calls (for debugging and timing). |
| `MAOS_NO_EVL` | 0 | Set to 1 to skip performance evaluation calls. |
| `MAOS_NO_RECON` | 0 | Set to 1 to skip reconstruction calls. |
| `MAOS_KEEP_MEM` | 0 | Set to 1 to keep some temporary memory between time steps. |
| `MAOS_TOMOSCALE` | 1e-12 | Scaling applied to the turbulence regularization terms in tomography to keep numbers in range, needed for single precision. |
| `MAOS_MEM_DEBUG` | 0 (1 in debug builds) | Set to 1 to enable malloc/free accounting, which reports memory leaks at exit with the backtrace of their allocation, or 2 to record only the address and size (faster, less memory). |
| `MAOS_MEM_VERBOSE` | 0 | Set to 1 or 2 to print every malloc/free call. |
| `MAOS_MEM_FUNTRACE` | 0 | Set to 1 to record the allocating function name instead of a backtrace in memory accounting. |
| `MAOS_GPU_DISABLE_<i>` | (unset) | Set to a nonzero value to exclude GPU `<i>` (nvidia-smi index). |
| `MAOS_MISREG_SEQ` | 1 | Random seed used to randomize WFS misregistration set by `powfs.misregx`, `powfs.misregy`, and `powfs.misregc`. |
| `MAOS_SCHEDULER_SOCKET` | (unset) | Absolute path of the unix socket of a separate scheduler instance, e.g., for a test build, used instead of the default one (see \ref sched-conn). The scheduler launched by maos serves it, without TCP ports unless `MAOS_SCHEDULER_PORT` is set. Set it in the shell. |
| `MAOS_SCHEDULER_PORT` | (unset) | TCP port of the scheduler, replacing `~/.aos/port` or the one computed from the user name (the browser monitor uses it, and libwebsockets the port + 100). Set it in the shell. |
| `MAOS_DRAW_NOREUSE` | 0 | Set to 1 to start a new `drawdaemon` window instead of reusing an existing one. |
| `OMP_NUM_THREADS` | (unset) | When smaller than the number of online processors, sets the default number of threads (see `-n`). |
| `CUDA_LAUNCH_BLOCKING` | (unset) | When nonzero, maos uses only the default CUDA stream. |
| `MAOS_DIRECT_LAUNCH` | (internal) | Set by the scheduler when it launches a job. Do not set it. |

The following variables are for testing and developing maos:
`MAOS_PYWFS_DEBUG`, `MAOS_PYWFS_TT_DUAL`, `MAOS_PYWFS_PSIZE` (default 3),
`MAOS_PYWFS_FULL` (pyramid WFS), `MAOS_LGS_SPH_PSD`, `MAOS_SODIUM_FIT`,
`MAOS_DITHER_ND`, `MAOS_DITHER_MD2`, `MAOS_DITHER_MD3`, and the low level flags
`MAOS_PROP_GRID_MAP_OPTIM`, `MAOS_LOC_MAP_EXTEND`, `MAOS_SVD_SDD_THRES`, and
`MAOS_CN2EST_NO_NEGATIVE`.

\subsection sect-run-check Checking a new configuration

Before launching a long or large study with a new configuration:

- Run a few steps (`sim.end=10`) in the foreground. Configuration errors,
  such as misspelled keys or arrays of the wrong length, are reported at
  startup (see \ref sect-config-override).
- Check the values actually used in `maos_done.yaml` (or
  `maos_recent.yaml`) of the output folder. `maos_done.conf` has the input.
- `plot.setup=1` plots the geometry: the pupil, the WFS subapertures, the DM
  actuators, and the guide star and science directions. `save.setup=1`
  saves the setup data to `setup/` (see \ref page40_results).
- `MAOS_LOG_LEVEL=1` prints more details (see \ref sect-run-env).
- Run the same configuration with `-g-1` (CPU) and on the GPU, and compare
  the results.

\subsection sect-ebb Error budget breakdown

There are options to allow probing for error budget items, such as DM fitting error, tomography error, etc.

```
maos -c scao_ngs.conf sim.closeloop=0 atm.frozenflow=1 sim.idealtomo=1 # step1: single DM fitting on axis
maos -c mcao_ngs.conf sim.closeloop=0 atm.frozenflow=1 sim.idealtomo=1 # step1b: Multiconjugate DM fitting over a field
maos -c scao_ngs.conf sim.closeloop=0 atm.frozenflow=1 powfs.phystep=[-1] powfs.noisy=[0] # step2: noise free classic AO simulation with geometric SHWFS.
maos -c mcao_ngs.conf sim.closeloop=0 atm.frozenflow=1 powfs.phystep=[-1] powfs.noisy=[0] # step2b: noise free MCAO with geometric SHWFS.
maos -c mcao_ngs.conf powfs.phystep=[-1] powfs.noisy=[0] # step3: noise free MCAO with geometric SHWFS in closed loop simulation.
maos -c mcao_ngs.conf powfs.noisy=[0] # step4: noise free MCAO with physical optics WFS.
maos -c mcao_lgs.conf # step5: noisy MCAO with physical optics LGS WFS.
```

Note that the option `sim.closeloop=0 atm.frozenflow=1` uses open loop
correction (no servo lag) with frozen flow turbulence. The option
`sim.idealtomo=1` enables DM fitting directly from turbulence rather than from
tomography output. For open loop simulations, truth WFS should not be included
or should be disabled with `sim.eptwfs=0`, and non-iterative solvers
(`tomo.alg=0`, `fit.alg=0`) usually work better than CG.

The following error budget items are computed:

- `DM fitting error`: step1 gives DM fitting error which depends on the actuator spacing.
- `DM projection error`: the quadrature difference between step1 and step1b gives DM projection error which depends on the field of view and number of DMs.
- `WFS aliasing error`: the quadrature difference between step1 and step2 gives WFS aliasing error.
- `Tomography error`: the quadrature difference between the RSS of the three terms above and step2b is the tomography error which depends on the asterism geometry.
- `Servo lag error`:  the quadrature difference between step2b and step3 gives servo lag error.
- `WFS nonlinearity error`: the quadrature difference between step3 and step4 gives WFS non-linearity error.
- `WFS noise effect`: the quadrature difference between step4 and step5 gives WFS noise error.

Other keys in \ref sim that help isolate error terms:

- `sim.evlol=1` evaluates the uncorrected (open loop) turbulence only and skips
  WFS and reconstruction.
- `sim.idealwfs=1` uses only the turbulence in the DM correctable space for the
  WFS (removes aliasing). It conflicts with `sim.wfsalias`.
- `sim.wfsalias=1` studies the WFS aliasing by projecting the turbulence onto
  the space orthogonal to the DM vector space.
- `sim.idealevl=1` evaluates the performance only in the DM correctable space,
  ignoring DM fitting and projection error.
- `sim.noatm=1` disables the atmosphere, e.g., to evaluate telescope surface
  errors only.

\subsection advanced Modeling options

\subsubsection sect-surface Specifying Surface OPDs

We can optionally set up one or more static surfaces that cover science fields
and/or wavefront sensors. Each surface file must contain a 2-d array of the
OPD with a header specifying the following keys. If `dx` is missing, it is
computed from `D` (the diameter) or assumed to be 1/64 m. If `ox` or `oy` is
missing, the OPD is centered on the pupil.

```
dx  the sampling in x direction (first dimension).
dy  the sampling in y direction (second dimension). Default is dx.
ox  the origin in x direction.
oy  the origin in y direction.
h   the height conjugation of this surface (default 0)
vx  the frozen flow wind speed along x of this surface (0 for static)
vy  the frozen flow wind speed along y of this surface (0 for static)
```

Optionally, the header can also include the following keys to indicate its coverage

```
SURFNAME=name       #name of the surface. M1 or M2 for the primary or secondary mirror.
                    #M1 and M2 are rotated by aper.rotdeg. M1 is also shifted by aper.misreg.
SURFEVL=[1 1 1 ...] #length: nevl. 1: enabled for this science evaluation direction (assume all 1 if omitted)
SURFWFS=[1 1 1 ...] #length: 1, nwfs, or npowfs. 1: enabled for this WFS (assume all 1 if omitted)
```

Use the \c write mex routine, \c writebin.m, or \c aolib.writebin to write the bin file:
```
   write(OPD, header, 'opd1.bin')
```
Or simply use fits format. Put the list of surface file names in key \c ncpa.surf (\c surf is an accepted alias).
```
   maos ncpa.surf=['opd1.bin','opd2.bin', 'opd3.fits']
```

It is also possible to generate a surface on the fly with an inline
description. The keys are `r0` (in m) or `rms` (in nm), `slope` (PSD power law,
default -11/3), `L0` (default `nx*dx`), `nx` (default 2048), `ny`, `dx`
(default 1/64), `seed`, `ht`, `vx`, `vy`, plus the coverage keys above. `mode=n`
generates the Zernike mode `n` with the given `rms` instead.
```
maos ncpa.surf=["'r0=0.1;slope=-4;SURFEVL=1;', 'r0=0.2; slope=-4;SURFWFS=1 1 1 1 1 1 0 0 0'"]
maos ncpa.surf=["'r0=0.1;slope=-4;L0=30;nx=2048;dx=1./64;SURFEVL=1;SURFWFS=0'"]
```
The double quote is necessary here to group the single quoted entries together.

The amplitude map of the telescope can be specified with
`aper.fnamp=aper.bin` with a similar data format, with OPD replaced by
amplitude map between 0 and 1. By default, NCPA are calibrated (`ncpa.calib=1`
uses all DMs, 2 uses only the ground DM). Use `ncpa.calib=0` to disable calibration.

<!---
We can also setup one or more tilted M3 surfaces that are common to science
fields and wavefront sensors. Put the list of surface files in key \c
tsurf. Each surface file must contain a 2-d array with a header specifying
the following keys:

```
dx    the sampling in x direction (first dimension).
dy    the sampling in y direction (second dimension).
ox    the origin in x direction.
oy    the origin in y direction.
txdeg the x tilt angle in degrees wrt beam (90 is perp)
tydeg the y tilt angle in degrees wrt beam (90 is perp)
ftel  the telescope effective focal length
fexit the distance between the exit pupil and the focus
fsurf the distance between the center of the M3 surface and the focus.
```
-->
\subsubsection sect-wfs WFS Configuration

The WFS configuration is mostly supplied in \c powfs, which applies to all
the wfs belonging to this type. For wfs specific parameters, use \c wfs. If
there is a single number in \c powfs.[key], it applies to all powfs. The
following lists a few common options

```
powfs.noisy=[0]         #set noise free for all powfs
powfs.noisy=[1 0 0]     #set noise free only for powfs 1 and 2.
powfs.phystep=[0 -1 -1] #use physical optics wfs for the first type (high order), and geometric for the remaining (t/t/f)
powfs.phytype_recon=[1 2 2] #pixel processing 1: use matched filter, 2: cog
powfs.siglev=[900 100 100]  #signal level per subaperture per frame at sim.dtref for physical optics wfs mode.
powfs.bkgrnd=[10 0 0]   #background level per pixel per frame at sim.dtref
powfs.rne=[3 1 1]       #read out noise for physical optics wfs mode
powfs.nearecon=[20 2 1] #noise equivalent angle in milli-arcsecond for geometric wfs mode
powfs.neasim=[20 2 1]   #nea for simulation. -1 to match nearecon.
powfs.gtype_recon=[2 1 1] #gradient operator (GP) of the reconstruction. 0: average gradient, 1: Zernike tilt, 2: physical optics
```

With \c powfs.gtype_recon=2 (Shack-Hartmann WFS with physical optics), the
gradient operator from the pupil grid of the reconstruction to the gradients is
the response of the gradients in use (matched filter or CoG) to a +/- step of
\c powfs.gpstep wavelengths at each point of the grid, computed from the
images at the operating point (the calibrated NCPA of the WFS, the static
uplink OPD, and the elongation, without turbulence or noise) at setup. It
includes the optical gain and the response of the partially illuminated
subapertures. It is not rebuilt when the matched filter is updated.

WFS specific parameters usually include WFS coordinates
```
wfs.thetax=[]           #specify the x coordinate in arcsec
wfs.thetay=[]           #specify the y coordinate in arcsec
```

\subsubsection sect-perfevl Point Spread Function

MAOS only computes RMS averaged wavefront errors by default, which are saved to
\c Res_[seed].bin and \c Resp_[seed].bin. When desired, PSF computation can be
enabled for some or all of the science evaluation directions (`evl.psf`). Modify \c
evl.thetax , \c evl.thetay , and \c evl.wt to modify evaluation directions and
relative weighting for field averaging. Notice that this will significantly slow
down the simulation. Use the following parameters to enable PSF computation.
```
maos evl.psfisim=20 evl.psfmean=1 # start averaging 20 steps after sim.start, save averaged PSF once in the end.
maos evl.psfmean=100            # also save the averaged PSF every 100 steps.
maos evl.psfmean=1 evl.psfol=1  # also include open loop PSF
maos evl.psfmean=1 evl.psfsize=[1024]     # only save center part 1024x1024 of the PSF
maos evl.psfmean=1 evl.psfgridsize=[4096] # specify PSF FFT grid size to control the sampling.
maos evl.psfmean=1 evl.psfcrop=0          # do not crop the PSF to 95% ensquared energy (the default).
```
`evl.psfsize` and `evl.psfgridsize` take one value for all wavelengths or one
value per wavelength in `evl.wvl`. Odd values are increased by 1, as the PSF is
centered at pixel `n/2`.

\subsubsection sect-act Actuator Slaving

Due to pupil obscuration, there may be actuators that are not sensed by the
WFS and therefore cannot be accurately reconstructed. The actuator coupling
coefficient, computed using DM fitting ray tracing (HA in minimum variance
reconstruction) or gradient interaction matrix (GA in least squares
reconstruction), is used to determine how accurately an actuator is
sensed/controlled. Activated by

      lsr.actslave=1 #or 2, for lsr (default 1)
      fit.actslave=1 #or 2, for mvr (default 1)

- \c actslave=1 enables implementation with threshold \c .actthres
(`lsr.actthres=0.7`, `fit.actthres=0.1` by default). When an
actuator is outside of the pupil, its coupling coefficient is usually very
small. When it is below the threshold, its value is slaved to its neighboring
actuators.
- \c actslave=2 in addition enables implementation with threshold \c
.actthres2 (`lsr.actthres2=0.8`, `fit.actthres2=0.7`). When an actuator is hidden by secondary mirror support struts,
it may still have relatively strong coupling, but regions separated by the
struts may have different piston values, the so called island effect. The
mitigation method is to limit the value gap around such actuators whose
coupling is below .actthres2.

\subsubsection sect-segment Segment and petal errors

Random segment and petal errors can be added to the telescope pupil and
controlled during the simulation. They are seeded from \c sim.seeds and, with
\c save.extra=1, saved to \c extra/segment_ts_[seed].bin and \c
extra/petal_ts_[seed].bin. The same screens are applied to the science
evaluation and to the WFS, on CPU and GPU.

The segment geometry is given by \c aper.segment, which is defined along with
the pupil (e.g., \ref keck, the default, and \ref tmt or \ref elt): type (1 for
hexagon), segment vertex to vertex diameter, gap, outer diameter, and optionally
inner diameter, f/# and orientation. Random segment errors are enabled by a
non-zero RMS:

      aper.segment_rms=[100 50] #piston RMS in nm, tip/tilt RMS in nrad (each axis)
      aper.segment_tau=0        #correlation time in s (AR(1) process). 0: static for each seed

Segment piston (and tip/tilt) is controlled with

      recon.segment=1           #1: piston, 2: piston and tip/tilt
      recon.segment_nframe=1s    #number of WFS frames to average the gradients for each update, or the time with unit s
      recon.segment_step=10      #simulation step to start segment control
      recon.segment_gain=0.5     #integrator gain
      recon.segment_prior=[100 50] #expected segment piston (nm) and tip/tilt (nrad) RMS
      recon.segment_clip=0.25    #limit of the segment piston command in wavelengths of the WFS
      recon.segment_saat=0.5     #subapertures less illuminated than this are not used
      recon.segment_phy=0.05     #step (in wavelengths) of the physical optics interaction matrix. 0: geometric

It uses the pseudo open loop gradients of the high order Shack-Hartmann WFS,
which are computed for these WFS even if the reconstructor does not use them
(e.g., \c recon.alg=1). The segment modes and the turbulence seen by each WFS
are estimated jointly, using the turbulence covariance and \c
recon.segment_prior as priors, since a WFS cannot tell a segment step from smooth
turbulence on the subaperture scale. Global piston, tip/tilt and focus are
removed from the estimate. The partially illuminated subapertures at the pupil
edge (normalized area below \c recon.segment_saat) are not used in it: their
physical optics response to a segment step differs from the geometric model.
For WFS with physical optics, the gradients of the segment modes are modeled
with a physical optics interaction matrix (\c recon.segment_phy>0) instead of
the geometric one: the images of the subapertures that each segment mode
changes (shwfs_mkg_phy()) at the operating point (the calibrated NCPA of the
WFS, the static uplink OPD, and the elongation of the simulation, without
turbulence) with a +/- step of the mode, processed with the gradient algorithm
and model images in use (e.g., the matched filter). It captures the optical
gain of the matched filter on these images and its response at the segment
gaps. It is rebuilt when the matched filter or the CoG references are updated
(dithering, sodium profile fitting).
The result updates a separate segment actuator command; the DM is not used.
The segment piston command is clipped to \c recon.segment_clip times the
shortest wavelength of the WFS: a WFS measures the piston step between
segments only modulo its wavelength, and the response of the (constrained)
matched filter to a segment step depends on the remaining step, so that a
segment could otherwise drift to a wrong solution (e.g., one wave off) in long
simulations without turbulence. It requires closed loop simulation and hexagonal
segments.

The petals are the pupil regions separated by the secondary mirror support
struts. They are defined by \c aper.petal along with the pupil (\c [6 0] in
\ref keck, \ref tmt and \ref elt):

      aper.petal=[6 0]          #number of petals, orientation in degrees relative to aper.rotdeg

Random differential petal piston is enabled by

      aper.petal_rms=100        #RMS in nm
      aper.petal_tau=0          #correlation time in s (AR(1) process). 0: static for each seed

Petal piston is controlled with \c recon.petal=1, which uses phase retrieval on
the PSFs of the low order WFS. These WFS must use physical optics (\c
powfs.phystep not -1). Its timing is set by \c
recon.petal_nframe (frames of the low order WFS) and \c recon.petal_step, its integrator gain by \c
recon.petal_gain, \c recon.petal_clip limits the petal actuator command
(\c recon.petal=2) to a fraction of the shortest wavelength of the low order
WFS, beyond which phase retrieval cannot see it (wrong estimates, as with
turbulence, otherwise make it run away), \c recon.petal_nrep sets the number of
phase retrieval iterations, and \c recon.petal_tt selects whether
tip/tilt modes are included. By default (\c recon.petal_joint=3), the phase
retrieval of all subapertures of both WFS runs jointly: in each iteration, their pupil
phases are fitted together to the petal pistons, common to all, the tip/tilt
of each WFS, and optionally the focus (2) and astigmatism (3) of the TTF OIWFS
(only the antisymmetric part of the phase of the TT OIWFS is fitted, as its
image does not measure the symmetric petal modes). This is more accurate with
turbulence, and runs in the GPU with \c gpu.wfs. With \c recon.petal_joint=0,
each subaperture of the TTF OIWFS is solved alone, the results are stitched
together, and the TT OIWFS is then solved starting from them. The two combinations of petal
pistons that have tip/tilt in the pupil are not well separated from the
turbulence tip/tilt by the low order WFS, and drift with turbulence; \c
recon.petal_ttgain scales their gain (0 does not correct them). The
defaults (10 frames, gain 0.02) are made for turbulence; without turbulence,
every frame (\c recon.petal_nframe=1) at a gain of about 0.2 converges
quickly (1 overshoots). If \c aper.petal does not set the number of
petals, \c recon.petal uses 6. With \c recon.petal=1, the estimate is
corrected with the ground DM, and the reference vectors of the high order WFS
are offset so that their loop keeps the correction. With \c recon.petal=2,
it updates a separate petal actuator command in the pupil instead, as
segment control does: the petal modes are corrected with the petal modes
themselves (for example, with segmented mirror pistons), so the correction has
no DM fitting error, and the DM and the high order WFS reference vectors are not
changed. For example, to simulate and control both,

      maos powfs.phystep=[0 0 0] aper.segment_rms=[100 0] recon.segment=1 aper.petal_rms=100 recon.petal=1

With \c plot.run=1, the simulated error, the control command and the residual
on the science aperture are plotted separately for petals and segments in the
\c Pupil tab. The petal command and residual are in the petal mode space;
with \c recon.petal=1, the correction is applied through the DM. The time
history of the petal estimate (\c Petal) and of the RMS segment estimate,
command, and simulated input (\c Segment) are plotted in the \c Res tab along with the wavefront
error.

\subsubsection sect-sodium Sodium range variation

The sodium range variation is specified through the LLT configuration key \c
llt.fnrange in \ref llt_CL or \ref llt_SL, which is selected by
`powfs.fnllt`. To override it, set \c llt.fnrange in the block of the LGS WFS
type, or use \c powfs0.llt.fnrange, where `0` is the index of the LGS powfs.
\c llt.fnrange outside of the blocks applies to the only LGS WFS type (an error
if there are several). The same applies to the keys of the pyramid WFS
(`pywfs.*`, from `powfs.pywfs`). Values set this way, after the key that names
the file, override those of the file (see \ref sect-config-override). The file should contain additional change (wrt fnprof) of
sodium height in meters with dimension nx1 or nxnLGS where \c n can be less
than, equal to or greater than the length of simulation and nLGS is the
number of LGS in this powfs (6 for NFIRAOS).

The range variation is simulated by adding corresponding focus mode to LGS WFS wavefront.

\subsubsection pixel-background Rayleigh backscatter

The Rayleigh backscatter effect can be introduced using `powfs.bkgrndfn=[filename,]`
which contains the background level for each pixel per frame, defined at
`sim.dtref`. The file contains a cell array of `nsa*1` (shared by all WFS) or
`nsa*nwfs`, where `nwfs` is the number of `wfs` for this `powfs`, and each cell
contains a `npixpsax*npixpsay` numerical array. The subapertures are ordered as
in `powfs0_saloc.bin`. `powfs.bkgrndfnc` specifies the part that is subtracted
(calibrated).

\subsection maos_skycoverage Sky coverage

The sky coverage simulation is done in two parts. \c maos is run first to prepare NGS mode and WFS PSF time series:

\c maos -c nfiraos_lgs.conf skyc_10.conf -o 50p_za0_ncpa

The second step is to run \c skyc in the sky sim folder
\c cd 50p_za0_ncpa/skysim
\c skyc -d -o APD_JHKs_typeImr

The results are stored in \c Res1_1.bin for \c maos seed 1, \c skyc seed 1. There are \c skyc.nsky (500 by default) columns with the following row definitions:

1. Total residual error
2. Residual atmospheric (included in \c maos simulations) error in NGS modes
3. Residual atmosphere error only in tip/tilt modes.
4. Residual windshake if `skyc.psd_ws` is set and `skyc.addws=0`.
5. Estimated error.
6. Residual atmospheric error in NGS modes on axis only.
7. Residual atmospheric error in tip/tilt modes on axis only.
8. Selected NGS WFS sampling frequency.
9. Index into \c Res1_1_aster.bin.
10. Index of the selected asterism.

See \ref skycoverage for details and \ref page40_results for further explanation and results interpretation.
