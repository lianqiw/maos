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
#ifndef AOS_LIB_SODIUM_FIT_H
#define AOS_LIB_SODIUM_FIT_H
#include "loc.h"
#include "mkdtf.h"
/**
   \file sodium_fit.h

   Estimation of the sodium layer profile and the subaperture gradients from the
   average subaperture images of a laser guide star (LGS) Shack-Hartmann WFS.
*/

/**
   Input of sodium_fit(). Describes the LGS WFS that took the images and the
   fitting options. The pointers are borrowed (not freed by sodium_fit()). Set
   it with designated initializers so that fields of the same type are not
   mixed up; fields that are not set are 0 and take the default.
*/
typedef struct sodium_fit_cfg_t{
	/*The WFS. Required unless marked optional.*/
	const dccell *sepsf;  /**<Short exposure PSF of each subaperture and wavelength, from gensepsf().*/
	const dtf_t *dtf;     /**<Detector transfer function of each wavelength, from mkdtf().*/
	const loc_t *saloc;   /**<Subaperture grid. Used to remove focus from the gradients.*/
	const dcell *srot;    /**<Angle (radian) from the LLT to each subaperture, for each LLT.*/
	const dcell *srsa;    /**<Distance (m) from the LLT to each subaperture, for each LLT.*/
	const dcell *saa;     /**<Subaperture area (normalized) for each image column. Optional.*/
	const dmat *siglev;   /**<Signal level (photons per subaperture per frame) of each image column.*/
	const dmat *wvlwts;   /**<Weight of each wavelength.*/
	const dcell *gradoff; /**<Gradient offset (radian), e.g., of NCPA. Optional. It is the initial
						     gradient of the fit and the gradient of the i0, gx, gy output.*/
	real hs;              /**<Focus range of the LGS WFS (m).*/
	real htel;            /**<Altitude of the telescope (m).*/
	real za;              /**<Zenith angle (radian).*/
	/*Fitting options.*/
	real dh;              /**<Sampling of the sodium profile in altitude (m). Default (0): 500 m.*/
	real hmin;            /**<Lowest altitude of the sodium profile (m). Default (0): 80 km.*/
	real hmax;            /**<Highest altitude of the sodium profile (m). Default (0): 105 km.*/
	real svdthres;        /**<Relative SVD threshold of the least squares fit. Default (0): 1e-3.*/
	int niter;            /**<Number of iterations of fitting the profile and the gradients. Default (0): 1.*/
	const char *fnsave;   /**<Prefix of the files to save the intermediate results to. Optional.*/
}sodium_fit_cfg_t;
/**
   Data of sodium_fit() kept for the next call with the same configuration: the
   model images of each altitude bin, and the gradients they are made with.
   Made by sodium_fit_cache_new(), filled by sodium_fit(), freed by sodium_fit_cache_free().
*/
typedef struct sodium_fit_cache_t sodium_fit_cache_t;

sodium_fit_cache_t *sodium_fit_cache_new(void);
void sodium_fit(dmat **sodium, dcell **grad, dcell **i0, dcell **gx, dcell **gy,
	const dcell *i0in, const sodium_fit_cfg_t *cfg, sodium_fit_cache_t *cache);
void sodium_fit_cache_free(sodium_fit_cache_t *cache);
#endif
