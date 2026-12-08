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
#ifndef AOS_LIB_WFS_GPU_H
#define AOS_LIB_WFS_GPU_H
#include "pywfs.h"
#include "shwfs.h"
/**
   \file wfs_gpu.h

   WFS in GPU for use outside of maos (e.g., from Python). Implemented in
   cuda/lib when compiled with CUDA (bin/aolib.so then includes them);
   otherwise the functions print an error and return NULL or do nothing.

   A handle keeps the GPU data, work arrays, and FFT plans, so repeated calls
   only copy the inputs and outputs. The CPU object it is made from must not
   be freed before the handle.
*/

/**
   Pyramid WFS in GPU, made from a pywfs_t by gpu_pywfs_new() and freed by
   gpu_pywfs_free(). gpu_pywfs_ints() and gpu_pywfs_grad() work as pywfs_ints() and
   pywfs_grad(), also for several frames at once.
*/
typedef struct gpu_pywfs_t gpu_pywfs_t;
gpu_pywfs_t *gpu_pywfs_new(const pywfs_t *pywfs, int igpu);
void gpu_pywfs_ints(dmat **ints, gpu_pywfs_t *cupywfs, const dmat *opd, real siglev);
void gpu_pywfs_grad(dmat **grad, gpu_pywfs_t *cupywfs, const dmat *ints);
dmat *gpu_pywfs_mkg(gpu_pywfs_t *cupywfs, const loc_t *locin, const loc_t *locfft, const dmat *mod, real displacex, real displacey);
void gpu_pywfs_noise(gpu_pywfs_t *cupywfs, int seed, real rne, real bkgrnd);
void gpu_pywfs_free(gpu_pywfs_t *cupywfs);

/**
   Shack-Hartmann WFS in GPU, made by gpu_shwfs_new() from the lenslet array, the
   detector, and the uplink beam of a WFS, and freed by gpu_shwfs_free().
   gpu_shwfs_ints() works as shwfs_ints_frames() (the images of each frame in a
   column; the noise is set by gpu_shwfs_noise()), and gpu_shwfs_grad() as
   shwfs_grad_frames() for the matched filter, CoG, and correlation.
*/
typedef struct gpu_shwfs_t gpu_shwfs_t;
gpu_shwfs_t *gpu_shwfs_new(const shwfs_lenslet_t *lenslet, const shwfs_det_t *det, const beam_t *uplink,
	const dmat *amp, int icol, int igpu);
void gpu_shwfs_set_etf(gpu_shwfs_t *cushwfs, const etf_t *etf, const etf_t *etf2, int illt);
void gpu_shwfs_ints(dmat **ints, gpu_shwfs_t *cushwfs, const dmat *opd, const dmat *uplink_opd, real etf2wt,
	real siglev, const dmat *wvlwts);
void gpu_shwfs_grad(dmat **grad, gpu_shwfs_t *cushwfs, const dmat *ints, const shwfs_grad_cfg_t *cfg);
void gpu_shwfs_noise(gpu_shwfs_t *cushwfs, int seed);
void gpu_shwfs_free(gpu_shwfs_t *cushwfs);

/*
  Variants that take arrays in GPU memory (device pointers, e.g., from CuPy or
  PyTorch via __cuda_array_interface__ or DLPack) of the GPU floating point
  type (gpu_real_size() bytes: float unless compiled with double precision
  GPU code) on the GPU of the handle, so that the data stay in the GPU between
  calls. The layouts are those of the CPU variants, frame after frame. The
  outputs are accumulated (intensities, images) or replaced (gradients); with
  noise (gpu_shwfs_noise(), gpu_pywfs_noise()) the noise is added to the output
  intensities or images, which should then be zero on input. Each call waits
  for its GPU work to finish.
*/
int gpu_real_size(void);
int gpu_count(void);
void gpu_pywfs_ints_dev(void *ints, gpu_pywfs_t *cupywfs, const void *opd, long nframe, real siglev);
void gpu_pywfs_grad_dev(void *grad, gpu_pywfs_t *cupywfs, const void *ints, long nframe);
void gpu_shwfs_ints_dev(void *ints, gpu_shwfs_t *cushwfs, const void *opd, const void *uplink_opd, long nuplink, long nframe,
	real etf2wt, real siglev, const dmat *wvlwts);
void gpu_shwfs_grad_dev(void *grad, gpu_shwfs_t *cushwfs, const void *ints, long nframe, const shwfs_grad_cfg_t *cfg);
#endif
