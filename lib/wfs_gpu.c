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
  Placeholders used when not compiled with CUDA. The functions in cuda/lib
  replace them (weak symbols) when linked.
*/
/**
   Copy a pyramid WFS to a GPU (cuda/lib/aolib_gpu.cu).

   @param[in] pywfs The CPU pyramid WFS, used by the handle until it is freed.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
__attribute__((weak)) cupywfs_t *cupywfs_new(const pywfs_t *pywfs, int igpu){
	(void)pywfs; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Pyramid WFS sub-pupil intensities in GPU, as pywfs_ints().

   @param[in,out] ints The intensity, nsa*(nside*nframe), accumulated into.
   Allocated if NULL.
   @param[in] cupywfs The handle.
   @param[in] opd The OPD on pywfs->locfft->loc (m), one column for each frame.
   @param[in] siglev The signal level per subaperture.
*/
__attribute__((weak)) void cupywfs_ints(dmat **ints, cupywfs_t *cupywfs, const dmat *opd, real siglev){
	(void)ints; (void)cupywfs; (void)opd; (void)siglev;
	warning("Not compiled with CUDA.\n");
}
/**
   Pyramid WFS gradients in GPU, as pywfs_grad(). Replaces the result.

   @param[out] grad The gradients, (nsa*ng)*nframe. Allocated if NULL.
   @param[in] cupywfs The handle.
   @param[in] ints The intensity, nsa*(nside*nframe).
*/
__attribute__((weak)) void cupywfs_grad(dmat **grad, cupywfs_t *cupywfs, const dmat *ints){
	(void)grad; (void)cupywfs; (void)ints;
	warning("Not compiled with CUDA.\n");
}
/**
   Pyramid WFS interaction matrix in GPU, as pywfs_mkg() without distortion.

   @param[in] cupywfs The handle.
   @param[in] locin Locations where the modes are defined.
   @param[in] mod Modes to poke, one per column. NULL to poke each point of locin.
   @param[in] displacex Displacement along x of locin from the WFS pupil (m).
   @param[in] displacey Displacement along y of locin from the WFS pupil (m).
   @return The interaction matrix, or NULL if not compiled with CUDA.
*/
__attribute__((weak)) dmat *cupywfs_mkg(cupywfs_t *cupywfs, const loc_t *locin, const dmat *mod, real displacex, real displacey){
	(void)cupywfs; (void)locin; (void)mod; (void)displacex; (void)displacey;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Copy a Shack-Hartmann WFS to a GPU (cuda/lib/aolib_gpu.cu).

   @param[in] lenslet The lenslet array.
   @param[in] det The detector.
   @param[in] uplink The launched beam (with amp). NULL: no uplink.
   @param[in] amp Amplitude on lenslet->pts.
   @param[in] icol Column of det->srot, pixoffx, pixoffy, and the DTF nominal to use (for a WFS of a type).
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
__attribute__((weak)) cushwfs_t *cushwfs_new(const shwfs_lenslet_t *lenslet, const shwfs_det_t *det, const beam_t *uplink,
	const dmat *amp, int icol, int igpu){
	(void)lenslet; (void)det; (void)uplink; (void)amp; (void)icol; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Set the elongation transfer functions of a Shack-Hartmann WFS in GPU.

   @param[in] cushwfs The handle.
   @param[in] etf ETF of each wavelength (from mketf()), with the DTF nominal fused in. NULL: use the DTF.
   @param[in] etf2 Second ETF for interpolation. May be NULL.
   @param[in] illt Column of the ETFs to use (the LLT).
*/
__attribute__((weak)) void cushwfs_set_etf(cushwfs_t *cushwfs, const etf_t *etf, const etf_t *etf2, int illt){
	(void)cushwfs; (void)etf; (void)etf2; (void)illt;
	warning("Not compiled with CUDA.\n");
}
/**
   Shack-Hartmann WFS subaperture images in GPU, as shwfs_ints().

   @param[in,out] ints Images, pixpsax*pixpsay of each subaperture in turn for each frame (column), as
   shwfs_ints_frames(), accumulated into. Allocated if NULL.
   @param[in] cushwfs The handle.
   @param[in] opd OPD (m) on lenslet->pts, one column for each frame.
   @param[in] uplink_opd OPD (m) of the uplink, one column for each frame or for all. NULL: no uplink.
   @param[in] etf2wt Weight of the second ETF.
   @param[in] siglev Photons per frame of a fully illuminated subaperture.
   @param[in] wvlwts Fraction of the photons in each wavelength.
*/
__attribute__((weak)) void cushwfs_ints(dmat **ints, cushwfs_t *cushwfs, const dmat *opd, const dmat *uplink_opd, real etf2wt,
	real siglev, const dmat *wvlwts){
	(void)ints; (void)cushwfs; (void)opd; (void)uplink_opd; (void)etf2wt; (void)siglev; (void)wvlwts;
	warning("Not compiled with CUDA.\n");
}
/**
   Shack-Hartmann WFS gradients in GPU, as shwfs_grad(), for the matched
   filter and CoG. The model arrays of cfg are copied to the GPU at each call,
   so pass several frames at once. Gradients of subapertures with
   saa<cfg->saat are zero.

   @param[out] grad Gradients, (2*nsa)*nframe. Allocated if NULL.
   @param[in] cushwfs The handle.
   @param[in] ints Images, pixpsax*pixpsay of each subaperture in turn for each frame (column).
   @param[in] cfg The configuration as for shwfs_grad(); det is not used (the handle has it).
*/
__attribute__((weak)) void cushwfs_grad(dmat **grad, cushwfs_t *cushwfs, const dmat *ints, const shwfs_grad_cfg_t *cfg){
	(void)grad; (void)cushwfs; (void)ints; (void)cfg;
	warning("Not compiled with CUDA.\n");
}
/**
   Add noise to the images of cushwfs_ints() and cushwfs_ints_dev(): photon
   noise of the signal and background, read out noise, and the removal of the
   calibrated background, with the levels of the detector (rne, bkgrnd,
   bkgrndc, qe, bkgrnd2, bkgrnd2c of the column of the WFS).

   @param[in] cushwfs The handle.
   @param[in] seed Seed of the random numbers. Negative: no noise.
*/
__attribute__((weak)) void cushwfs_noise(cushwfs_t *cushwfs, int seed){
	(void)cushwfs; (void)seed;
	warning("Not compiled with CUDA.\n");
}
/**
   Free a Shack-Hartmann WFS handle.

   @param[in] cushwfs The handle.
*/
__attribute__((weak)) void cushwfs_free(cushwfs_t *cushwfs){
	(void)cushwfs;
}
/**
   Size of the floating point type of the GPU arrays of the *_dev functions.

   @return 4 or 8, or 0 if not compiled with CUDA.
*/
__attribute__((weak)) int cuwfs_real_size(void){
	return 0;
}
/**
   cupywfs_ints() with arrays in GPU memory.

   @param[in,out] ints Intensities, nsa*nside per frame, accumulated into.
   @param[in] cupywfs The handle.
   @param[in] opd OPD (m), nloc per frame.
   @param[in] nframe Number of frames.
   @param[in] siglev The signal level per subaperture.
*/
__attribute__((weak)) void cupywfs_ints_dev(void *ints, cupywfs_t *cupywfs, const void *opd, long nframe, real siglev){
	(void)ints; (void)cupywfs; (void)opd; (void)nframe; (void)siglev;
	warning("Not compiled with CUDA.\n");
}
/**
   cupywfs_grad() with arrays in GPU memory.

   @param[out] grad Gradients, nsa*ng per frame.
   @param[in] cupywfs The handle.
   @param[in] ints Intensities, nsa*nside per frame.
   @param[in] nframe Number of frames.
*/
__attribute__((weak)) void cupywfs_grad_dev(void *grad, cupywfs_t *cupywfs, const void *ints, long nframe){
	(void)grad; (void)cupywfs; (void)ints; (void)nframe;
	warning("Not compiled with CUDA.\n");
}
/**
   cushwfs_ints() with arrays in GPU memory.

   @param[in,out] ints Images, pixpsax*pixpsay of each subaperture (nsa) per frame, accumulated into.
   @param[in] cushwfs The handle.
   @param[in] opd OPD (m) on lenslet->pts per frame.
   @param[in] uplink_opd OPD (m) of the uplink, nuplink per frame or for all frames (see nuplink). NULL: a zero
   OPD of |nuplink| points if nuplink is not 0, otherwise no uplink.
   @param[in] nuplink Number of points of uplink_opd per frame; negative: one uplink_opd of -nuplink points for all frames.
   @param[in] nframe Number of frames.
   @param[in] etf2wt Weight of the second ETF.
   @param[in] siglev Photons per frame of a fully illuminated subaperture.
   @param[in] wvlwts Fraction of the photons in each wavelength (CPU array).
*/
__attribute__((weak)) void cushwfs_ints_dev(void *ints, cushwfs_t *cushwfs, const void *opd, const void *uplink_opd, long nuplink,
	long nframe, real etf2wt, real siglev, const dmat *wvlwts){
	(void)ints; (void)cushwfs; (void)opd; (void)uplink_opd; (void)nuplink; (void)nframe; (void)etf2wt; (void)siglev; (void)wvlwts;
	warning("Not compiled with CUDA.\n");
}
/**
   cushwfs_grad() with arrays in GPU memory.

   @param[out] grad Gradients, 2*nsa per frame.
   @param[in] cushwfs The handle.
   @param[in] ints Images, pixpsax*pixpsay of each subaperture per frame.
   @param[in] nframe Number of frames.
   @param[in] cfg The configuration as for cushwfs_grad() (CPU arrays).
*/
__attribute__((weak)) void cushwfs_grad_dev(void *grad, cushwfs_t *cushwfs, const void *ints, long nframe, const shwfs_grad_cfg_t *cfg){
	(void)grad; (void)cushwfs; (void)ints; (void)nframe; (void)cfg;
	warning("Not compiled with CUDA.\n");
}
/**
   Add noise to the intensities of cupywfs_ints() and cupywfs_ints_dev():
   photon noise of the signal and background, and read out noise; the
   background is removed.

   @param[in] cupywfs The handle.
   @param[in] seed Seed of the random numbers. Negative: no noise.
   @param[in] rne Read out noise (electron) per pixel.
   @param[in] bkgrnd Background (photon) per pixel per frame.
*/
__attribute__((weak)) void cupywfs_noise(cupywfs_t *cupywfs, int seed, real rne, real bkgrnd){
	(void)cupywfs; (void)seed; (void)rne; (void)bkgrnd;
	warning("Not compiled with CUDA.\n");
}
/**
   Free a pyramid WFS handle.

   @param[in] cupywfs The handle.
*/
__attribute__((weak)) void cupywfs_free(cupywfs_t *cupywfs){
	(void)cupywfs;
}
