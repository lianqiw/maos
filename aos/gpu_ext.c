/*
  Copyright 2009-2026 Lianqi Wang
  
  This file is part of Multithreaded Adaptive Optics Simulator (MAOS).

  MAOS is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software
  Foundation, either version 3 of the License, or (at your option) any later
  version.

  MAOS is distributed in the hope that it will be useful, but WITHOUT ANY
  WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
  A PARTICULAR PURPOSE.  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with
  MAOS.  If not, see <http://www.gnu.org/licenses/>.
*/
#include "wfs_gpu.h"
#include "phase_gpu.h"
/*
  Weak placeholders of the GPU functions that the aos routines call, in their
  own object file so that they are not inlined into the callers: pywfs_mkg()
  calls gpu_pywfs_mkg() when pywfs_t.gpu is set, and petal_solve() calls
  gpu_gs_solve() for the subapertures with a GPU handle (petal_set_gpu()), and
  petal_joint_solve() gpu_gs_joint_solve() (petal_joint_set_gpu()). They
  return NULL or nonzero (not done). The functions of cuda/aos replace them when
  linked (cuda/aos/pywfs.cu, which maos links as it makes the GPU pyramid WFS,
  and cuda/aos/phase.cu, which it links as it makes the GPU handles of
  gpu_gs_new() and gpu_gs_joint_new()). Compiled also with CUDA, so
  that the programs that link aos without cuda (skyc, tools, tests) link.
*/
/**
   Pyramid WFS interaction matrix in GPU, as pywfs_mkg() (cuda/aos/pywfs.cu).

   @param[in] cupywfs The handle.
   @param[in] locin Locations where the modes are defined.
   @param[in] locfft The pupil grid (possibly distorted) of the WFS. NULL for that of the handle.
   @param[in] mod Modes to poke, one per column. NULL to poke each point of locin.
   @param[in] displacex Displacement along x of locin from the WFS pupil (m).
   @param[in] displacey Displacement along y of locin from the WFS pupil (m).
   @return The interaction matrix, or NULL if not compiled with CUDA.
*/
__attribute__((weak)) dmat *gpu_pywfs_mkg(gpu_pywfs_t *cupywfs, const loc_t *locin, const loc_t *locfft, const dmat *mod,
	real displacex, real displacey){
	(void)cupywfs; (void)locin; (void)locfft; (void)mod; (void)displacex; (void)displacey;
	return NULL;
}
/**
   Gerchberg-Saxton phase retrieval in GPU, as gerchberg_saxton() (cuda/aos/phase.cu).

   @param[out] pphi1 The final pupil phase estimate (radian). Can be NULL.
   @param[out] mphi1 The phase update in modes. Can be NULL.
   @param[in] gs The handle.
   @param[in] amp2 Focal plane amplitude, with peak in center.
   @param[in] phi1b The initial pupil phase estimate (radian). Can be NULL.
   @param[in] nrep Number of iterations.
   @return 0 if done, nonzero if not compiled with CUDA.
*/
__attribute__((weak)) int gpu_gs_solve(dmat **pphi1, dmat **mphi1, gpu_gs_t *gs, const dmat *amp2, const dmat *phi1b, int nrep){
	(void)pphi1; (void)mphi1; (void)gs; (void)amp2; (void)phi1b; (void)nrep;
	return -1;
}
/**
   Free a handle of gpu_gs_new() (cuda/aos/phase.cu).

   @param[in] gs The handle. May be NULL.
*/
__attribute__((weak)) void gpu_gs_free(gpu_gs_t *gs){
	(void)gs;
}
/**
   Joint phase retrieval of several subapertures in GPU of a handle of
   gpu_gs_joint_new() (cuda/aos/phase.cu).

   @param[out] mphi1 The modal estimate.
   @param[in] gs The handle.
   @param[in] amp2 Focal plane amplitude of each subaperture, with peak in center.
   @param[in] nrep Number of iterations.
   @return 0 if done, nonzero if not compiled with CUDA.
*/
__attribute__((weak)) int gpu_gs_joint_solve(dmat **mphi1, gpu_gs_joint_t *gs, const dcell *amp2, int nrep){
	(void)mphi1; (void)gs; (void)amp2; (void)nrep;
	return -1;
}
/**
   Free a handle of gpu_gs_joint_new() (cuda/aos/phase.cu).

   @param[in] gs The handle. May be NULL.
*/
__attribute__((weak)) void gpu_gs_joint_free(gpu_gs_joint_t *gs){
	(void)gs;
}
