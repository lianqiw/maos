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
#include "evl_gpu.h"
/*
  Placeholders used when not compiled with CUDA. The functions in cuda/lib
  replace them (weak symbols) when linked.
*/
/**
   Copy an aperture to a GPU for evaluation (cuda/lib/aolib_gpu.cu).

   @param[in] loc The aperture loc.
   @param[in] amp The amplitude on loc, normalized to sum to 1 for the usual wavefront error.
   @param[in] locfft For the PSF: made by locfft_new() on loc and amp. NULL to disable the PSF.
   @param[in] psfsize Size of the PSF of each wavelength (1: Strehl only). NULL for the full FFT grid.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
__attribute__((weak)) cuevl_t *cuevl_new(const loc_t *loc, const dmat *amp, const locfft_t *locfft, const lmat *psfsize, int igpu){
	(void)loc; (void)amp; (void)locfft; (void)psfsize; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Wavefront error and piston/tip/tilt coefficients in GPU, as loc_calc_ptt(),
   for each frame.

   @param[out] rms PR, TT, and PTTR variance, 3*nframe. Allocated if NULL. Skipped if rms is NULL.
   @param[out] coeff Piston, tip, and tilt coefficients, 3*nframe. Allocated if NULL. Skipped if coeff is NULL.
   @param[in] cuevl The handle.
   @param[in] opd The OPD on loc, one column for each frame.
*/
__attribute__((weak)) void cuevl_ptt(dmat **rms, dmat **coeff, cuevl_t *cuevl, const dmat *opd){
	(void)rms; (void)coeff; (void)cuevl; (void)opd;
	warning("Not compiled with CUDA.\n");
}
/**
   PSF intensity of each wavelength in GPU, as the squared magnitude of
   locfft_psf() with sum2one=0 (the peak is the Strehl), summed over the frames.

   @param[in,out] psf The PSF of each wavelength, accumulated into. Allocated if NULL.
   @param[in] cuevl The handle.
   @param[in] opd The OPD on loc (m), one column for each frame.
*/
__attribute__((weak)) void cuevl_psf(dcell **psf, cuevl_t *cuevl, const dmat *opd){
	(void)psf; (void)cuevl; (void)opd;
	warning("Not compiled with CUDA.\n");
}
/**
   Free the handle made by cuevl_new().

   @param[in] cuevl The handle.
*/
__attribute__((weak)) void cuevl_free(cuevl_t *cuevl){
	(void)cuevl;
}
/**
   Same as cuevl_ptt(), with the OPD in GPU memory.

   @param[out] rms PR, TT, and PTTR variance, 3*nframe. Allocated if NULL. Skipped if rms is NULL.
   @param[out] coeff Piston, tip, and tilt coefficients, 3*nframe. Allocated if NULL. Skipped if coeff is NULL.
   @param[in] cuevl The handle.
   @param[in] opd Device pointer to the OPD, nloc*nframe.
   @param[in] nframe Number of frames.
*/
__attribute__((weak)) void cuevl_ptt_dev(dmat **rms, dmat **coeff, cuevl_t *cuevl, const void *opd, long nframe){
	(void)rms; (void)coeff; (void)cuevl; (void)opd; (void)nframe;
	warning("Not compiled with CUDA.\n");
}
/**
   Same as cuevl_psf() for one wavelength, with the OPD and PSF in GPU memory.

   @param[in,out] psf Device pointer to the PSF (psfsize*psfsize), accumulated into.
   @param[in] cuevl The handle.
   @param[in] opd Device pointer to the OPD, nloc*nframe.
   @param[in] nframe Number of frames.
   @param[in] iwvl The wavelength index.
*/
__attribute__((weak)) void cuevl_psf_dev(void *psf, cuevl_t *cuevl, const void *opd, long nframe, int iwvl){
	(void)psf; (void)cuevl; (void)opd; (void)nframe; (void)iwvl;
	warning("Not compiled with CUDA.\n");
}
