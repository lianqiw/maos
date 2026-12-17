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
#include "phase_gpu.h"
/*
  Placeholder, compiled only without CUDA (aos/Makefile.am). With CUDA, the
  function is in cuda/aos/phase.cu. gpu_gs_solve() and gpu_gs_free() have weak
  placeholders in aos/gpu_ext.c.
*/
/**
   Copy the pupil amplitude and modes of Gerchberg-Saxton phase retrieval to a
   GPU (cuda/aos/phase.cu).

   @param[in] amp1 Pupil amplitude map.
   @param[in] mode Modal matrix, or NULL.
   @param[in] rmod Modal reconstructor, used with mode.
   @param[in] fembed Embedding factor of amp1 for the FFT.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
gpu_gs_t *gpu_gs_new(const dmat *amp1, const dmat *mode, const dmat *rmod, real fembed, int igpu){
	(void)amp1; (void)mode; (void)rmod; (void)fembed; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Copy the pupil amplitudes and modes of joint Gerchberg-Saxton phase
   retrieval to a GPU (cuda/aos/phase.cu).

   @param[in] amp1 Pupil amplitude of each subaperture.
   @param[in] mode Stacked modal matrix.
   @param[in] rmod Joint modal reconstructor.
   @param[in] fembed Embedding factor of amp1 for the FFT.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
gpu_gs_joint_t *gpu_gs_joint_new(const dcell *amp1, const dmat *mode, const dmat *rmod, real fembed, int igpu){
	(void)amp1; (void)mode; (void)rmod; (void)fembed; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
