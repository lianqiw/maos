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
/*
  Weak placeholders of the GPU functions that the aos routines call, in their
  own object file so that they are not inlined into the callers: pywfs_mkg()
  calls gpu_pywfs_mkg() when pywfs_t.gpu is set. They return NULL (not done).
  The functions of cuda/aos replace them when linked (cuda/aos/pywfs.cu, which
  maos links as it makes the GPU pyramid WFS). Compiled also with CUDA, so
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
