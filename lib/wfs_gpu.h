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
   Pyramid WFS in GPU, made from a pywfs_t by cupywfs_new() and freed by
   cupywfs_free(). cupywfs_ints() and cupywfs_grad() work as pywfs_ints() and
   pywfs_grad(), also for several frames at once.
*/
typedef struct cupywfs_t cupywfs_t;
cupywfs_t *cupywfs_new(const pywfs_t *pywfs, int igpu);
void cupywfs_ints(dmat **ints, cupywfs_t *cupywfs, const dmat *opd, real siglev);
void cupywfs_grad(dmat **grad, cupywfs_t *cupywfs, const dmat *ints);
dmat *cupywfs_mkg(cupywfs_t *cupywfs, const loc_t *locin, const dmat *mod, real displacex, real displacey);
void cupywfs_noise(cupywfs_t *cupywfs, int seed, real rne, real bkgrnd);
void cupywfs_free(cupywfs_t *cupywfs);

/**
   Shack-Hartmann WFS in GPU, made by cushwfs_new() from the lenslet array, the
   detector, and the uplink beam of a WFS, and freed by cushwfs_free().
   cushwfs_ints() works as shwfs_ints_frames() (the images of each frame in a
   column; the noise is set by cushwfs_noise()), and cushwfs_grad() as
   shwfs_grad_frames() for the matched filter, CoG, and correlation.
*/
typedef struct cushwfs_t cushwfs_t;
cushwfs_t *cushwfs_new(const shwfs_lenslet_t *lenslet, const shwfs_det_t *det, const beam_t *uplink,
	const dmat *amp, int icol, int igpu);
void cushwfs_set_etf(cushwfs_t *cushwfs, const etf_t *etf, const etf_t *etf2, int illt);
void cushwfs_ints(dmat **ints, cushwfs_t *cushwfs, const dmat *opd, const dmat *uplink_opd, real etf2wt,
	real siglev, const dmat *wvlwts);
void cushwfs_grad(dmat **grad, cushwfs_t *cushwfs, const dmat *ints, const shwfs_grad_cfg_t *cfg);
void cushwfs_noise(cushwfs_t *cushwfs, int seed);
void cushwfs_free(cushwfs_t *cushwfs);

/*
  Variants that take arrays in GPU memory (device pointers, e.g., from CuPy or
  PyTorch via __cuda_array_interface__ or DLPack) of the GPU floating point
  type (cuwfs_real_size() bytes: float unless compiled with double precision
  GPU code) on the GPU of the handle, so that the data stay in the GPU between
  calls. The layouts are those of the CPU variants, frame after frame. The
  outputs are accumulated (intensities, images) or replaced (gradients); with
  noise (cushwfs_noise(), cupywfs_noise()) the noise is added to the output
  intensities or images, which should then be zero on input. Each call waits
  for its GPU work to finish.
*/
int cuwfs_real_size(void);
void cupywfs_ints_dev(void *ints, cupywfs_t *cupywfs, const void *opd, long nframe, real siglev);
void cupywfs_grad_dev(void *grad, cupywfs_t *cupywfs, const void *ints, long nframe);
void cushwfs_ints_dev(void *ints, cushwfs_t *cushwfs, const void *opd, const void *uplink_opd, long nuplink, long nframe,
	real etf2wt, real siglev, const dmat *wvlwts);
void cushwfs_grad_dev(void *grad, cushwfs_t *cushwfs, const void *ints, long nframe, const shwfs_grad_cfg_t *cfg);
#endif
