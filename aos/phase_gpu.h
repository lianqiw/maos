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
#ifndef AOS_LIB_PHASE_GPU_H
#define AOS_LIB_PHASE_GPU_H
#include "../math/mathdef.h"
/**
   \file phase_gpu.h
   Phase retrieval by the Gerchberg-Saxton algorithm in GPU, as
   gerchberg_saxton() of phase.h, with the pupil amplitude, the modes, the work
   arrays, and the FFT plans kept in GPU for repeated use (e.g., by petal mode
   reconstruction, petal.h). Implemented in cuda/aos when compiled with CUDA;
   otherwise gpu_gs_new() prints an error and returns NULL. gpu_gs_solve() and
   gpu_gs_free() have weak placeholders in aos/gpu_ext.c, which do nothing, so
   that the aos routines that use a handle link without CUDA.
*/
/**
   Gerchberg-Saxton phase retrieval in GPU for a pupil amplitude and modes,
   made by gpu_gs_new() and freed by gpu_gs_free().
*/
typedef struct gpu_gs_t gpu_gs_t;
gpu_gs_t *gpu_gs_new(const dmat *amp1, const dmat *mode, const dmat *rmod, real fembed, int igpu);
int gpu_gs_solve(dmat **pphi1, dmat **mphi1, gpu_gs_t *gs, const dmat *amp2, const dmat *phi1b, int nrep);
void gpu_gs_free(gpu_gs_t *gs);
/**
   Joint Gerchberg-Saxton phase retrieval of several subapertures in GPU, as
   gerchberg_saxton_joint(), made by gpu_gs_joint_new() and freed by
   gpu_gs_joint_free().
*/
typedef struct gpu_gs_joint_t gpu_gs_joint_t;
gpu_gs_joint_t *gpu_gs_joint_new(const dcell *amp1, const dmat *mode, const dmat *rmod, real fembed, int igpu);
int gpu_gs_joint_solve(dmat **mphi1, gpu_gs_joint_t *gs, const dcell *amp2, int nrep);
void gpu_gs_joint_free(gpu_gs_joint_t *gs);
#endif
