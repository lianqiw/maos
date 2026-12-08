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
#ifndef AOS_LIB_ATM_GPU_H
#define AOS_LIB_ATM_GPU_H
#include "turbulence.h"
/**
   \file atm_gpu.h
   Moving turbulence layers in GPU, for use outside of maos (e.g., from
   Python). Implemented in cuda/lib when compiled with CUDA (bin/aolib.so then
   includes them); otherwise the functions print an error and return NULL or do
   nothing.
*/
/**
   Turbulence layers in GPU, made by gpu_atm_new() from the layers of an
   atm_screen_cfg_t (copied to the GPU) and freed by gpu_atm_free(). gpu_atm_opd() works
   as atm_opd().
*/
typedef struct gpu_atm_t gpu_atm_t;
gpu_atm_t *gpu_atm_new(const atm_screen_cfg_t *cfg, int igpu);
void gpu_atm_opd(dmat **opd, gpu_atm_t *cuatm, const loc_t *loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe);
void gpu_atm_opd_dev(void *opd, gpu_atm_t *cuatm, const loc_t *loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe);
void gpu_atm_free(gpu_atm_t *cuatm);
#endif
