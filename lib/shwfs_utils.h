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
#ifndef AOS_LIB_SHWFS_UTILS_H
#define AOS_LIB_SHWFS_UTILS_H
#include "shwfs.h"
/**
   \file shwfs_utils.h

   Shack-Hartmann WFS subaperture images modeled from the final OTF (fotf, from
   gensei()) shifted by a tip/tilt, and two uses of the model: the maximum a
   posteriori (MaxAP) gradient estimate, which fits the model to an image, and
   the linearity of a pixel processing algorithm (shwfs_grad()) over a scan of
   spot shifts.

   These are library tools for studies outside of the simulation (from C,
   Python, or Matlab): maos and shwfs_grad() do not use them.
*/
/**
   The image model: the final OTF of each subaperture shifted by a tip/tilt and
   sampled by the detector. The pointers are borrowed. Set it with designated
   initializers; fields that are not set are 0 and take the default.
*/
typedef struct shwfs_fotf_cfg_t{
	const ccell *fotf;     /**<Final OTF of each subaperture and wavelength of the WFS, nsa*nwvl (from gensei()). Required.*/
	const dtf_t *dtf;      /**<Detector transfer function of each wavelength (from mkdtf()), which sets the wavelengths,
	                          the PSF sampling of fotf, and the pixels. Required.*/
	int icol;              /**<The column of dtf->si to use.*/
	const dmat *wvlwts;   /**<Fraction of the photons in each wavelength. Required.*/
	real siglev;           /**<Photons of a fully illuminated subaperture per frame.*/
	real pixthetax;        /**<Pixel size (radian) along x, or radial for radial pixels. Required.*/
	real pixthetay;        /**<Pixel size (radian) along y, or azimuthal for radial pixels. Required.*/
	const dmat *srot;      /**<Angle (radian) of the radial direction of each subaperture for radial pixels. NULL: x/y pixels.*/
}shwfs_fotf_cfg_t;
void shwfs_fotf_ints(dmat **ints, long isa, real gx, real gy, real scale, const shwfs_fotf_cfg_t *cfg);
/**
   Input of shwfs_maxap() and shwfs_maxap_grad(). The pointers are borrowed.
*/
typedef struct shwfs_maxap_cfg_t{
	const shwfs_fotf_cfg_t *model; /**<The image model. Required.*/
	int noisy;             /**<Weight the residual by the noise variance of the model image.*/
	real bkgrnd;           /**<Background (photon per pixel) in the noise variance.*/
	real rne;              /**<Read out noise (electron per pixel) in the noise variance.*/
	const dmat *saa;       /**<Area (normalized) of each subaperture. Required by shwfs_maxap_grad(), which sets nsa.*/
	real saat;             /**<shwfs_maxap_grad() does not compute the gradients of subapertures with saa<saat.*/
}shwfs_maxap_cfg_t;
int shwfs_maxap(real g[3], const dmat *ints, long isa, const shwfs_maxap_cfg_t *cfg);
void shwfs_maxap_grad(dmat **pgrad, const dcell *ints, const shwfs_maxap_cfg_t *cfg);
/**
   Input of shwfs_linearity(). The pointers are borrowed. Set grad to test a
   pixel processing algorithm of shwfs_grad(), or maxap to test MaxAP.
*/
typedef struct shwfs_linearity_cfg_t{
	const shwfs_fotf_cfg_t *model; /**<The image model. Required.*/
	const shwfs_grad_cfg_t *grad;  /**<The pixel processing algorithm to test. Its column of the images is 0.*/
	const shwfs_maxap_cfg_t *maxap;  /**<Test MaxAP instead (when grad is NULL).*/
	const dmat *sep;       /**<Spot shifts (pixel) to scan. Default (NULL): -2 to 2 in steps of 0.1.*/
}shwfs_linearity_cfg_t;
dcell *shwfs_linearity(const shwfs_linearity_cfg_t *cfg);
#endif
