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
#include "atm_gpu.h"
/*
  Placeholders used when not compiled with CUDA. The functions in cuda/lib
  replace them (weak symbols) when linked.
*/
/**
   Copy turbulence layers to a GPU (cuda/lib/aolib_gpu.cu).

   @param[in] cfg The layers.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
__attribute__((weak)) cuatm_t *cuatm_new(const atm_screen_cfg_t *cfg, int igpu){
	(void)cfg; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   OPD of the turbulence layers in GPU, as atm_opd().

   @param[in,out] opd The OPD (m), nloc*nframe, accumulated into. Allocated if NULL.
   @param[in] cuatm The handle.
   @param[in] loc The points in the pupil.
   @param[in] hs Height (m) of the source; INFINITY for a natural star.
   @param[in] thetax Direction (radian) along x of the source.
   @param[in] thetay Direction (radian) along y of the source.
   @param[in] dt Time step (s).
   @param[in] isim0 Index of the first time step (time isim0*dt).
   @param[in] nframe Number of time steps.
*/
__attribute__((weak)) void cuatm_opd(dmat **opd, cuatm_t *cuatm, const loc_t *loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe){
	(void)opd; (void)cuatm; (void)loc; (void)hs; (void)thetax; (void)thetay; (void)dt; (void)isim0; (void)nframe;
	warning("Not compiled with CUDA.\n");
}
/**
   Same as cuatm_opd(), with the OPD in GPU memory (device pointer of the GPU
   floating point type, cuwfs_real_size() bytes, nloc*nframe), accumulated
   into. Waits for the GPU work to finish.

   @param[in,out] opd Device pointer to the OPD (m), accumulated into.
   @param[in] cuatm The handle.
   @param[in] loc The points in the pupil.
   @param[in] hs Height (m) of the source; INFINITY for a natural star.
   @param[in] thetax Direction (radian) along x of the source.
   @param[in] thetay Direction (radian) along y of the source.
   @param[in] dt Time step (s).
   @param[in] isim0 Index of the first time step (time isim0*dt).
   @param[in] nframe Number of time steps.
*/
__attribute__((weak)) void cuatm_opd_dev(void *opd, cuatm_t *cuatm, const loc_t *loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe){
	(void)opd; (void)cuatm; (void)loc; (void)hs; (void)thetax; (void)thetay; (void)dt; (void)isim0; (void)nframe;
	warning("Not compiled with CUDA.\n");
}
/**
   Free the handle made by cuatm_new().

   @param[in] cuatm The handle.
*/
__attribute__((weak)) void cuatm_free(cuatm_t *cuatm){
	(void)cuatm;
}
