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
#ifndef AOS_LIB_EVL_GPU_H
#define AOS_LIB_EVL_GPU_H
#include "loc.h"
#include "locfft.h"
/**
   \file evl_gpu.h
   Science evaluation of OPDs on an aperture in GPU, for use outside of maos
   (e.g., from Python). Implemented in cuda/lib when compiled with CUDA
   (bin/aolib.so then includes them); otherwise the functions print an error
   and return NULL or do nothing. As for the WFS of wfs_gpu.h, the handle keeps
   the GPU data and the FFT plans, and the CPU objects it is made from must not
   be freed before it.
*/
/**
   Evaluation on an aperture in GPU, made by cuevl_new() and freed by
   cuevl_free(). cuevl_ptt() works as loc_calc_ptt() and cuevl_psf() as the
   squared magnitude of locfft_psf() with sum2one=0 (the peak is the Strehl),
   for several frames at once.
*/
typedef struct cuevl_t cuevl_t;
cuevl_t *cuevl_new(const loc_t *loc, const dmat *amp, const locfft_t *locfft, const lmat *psfsize, int igpu);
void cuevl_ptt(dmat **rms, dmat **coeff, cuevl_t *cuevl, const dmat *opd);
void cuevl_psf(dcell **psf, cuevl_t *cuevl, const dmat *opd);
void cuevl_free(cuevl_t *cuevl);
/*
  Variants that take the OPD in GPU memory (device pointers of the GPU
  floating point type, cuwfs_real_size() bytes) on the GPU of the handle, one
  frame after another. The PSF of wavelength iwvl is accumulated into psf in
  GPU memory. Each call waits for its GPU work to finish.
*/
void cuevl_ptt_dev(dmat **rms, dmat **coeff, cuevl_t *cuevl, const void *opd, long nframe);
void cuevl_psf_dev(void *psf, cuevl_t *cuevl, const void *opd, long nframe, int iwvl);
#endif
