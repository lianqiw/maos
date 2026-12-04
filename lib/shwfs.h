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
#ifndef AOS_LIB_SHWFS_H
#define AOS_LIB_SHWFS_H
#include "loc.h"
#include "mkdtf.h"
#include "beam.h"
/**
   \file shwfs.h
   Geometry of the subapertures of a Shack-Hartmann WFS: the subaperture grid,
   the points in each subaperture, the lenslet fill factor, the subaperture area,
   the selection of subapertures, the geometric gradients, and the center of
   gravity (CoG) mask, noise, and gradient offset.
*/
loc_t* shwfs_saloc(int order, real dsa, real din, real misreg, real misreg_aper);
pts_t* shwfs_pts(const loc_t* saloc, real dsa, real dx);
dmat* shwfs_safill(int nxsa, real safill2d);
dmat* shwfs_saa(const dmat* amp, long npsa);
dmat* shwfs_saa_max(const dcell* saa, real alpha);
void shwfs_sa_isolated(pts_t* pts, dmat* saa, real saat);
dspcell* shwfs_mkg(loc_t* loc, dcell* amp, const loc_t* saloc, const dcell* saa, real saat);
dccell* shwfs_saimcc(const pts_t* pts, const dcell* amp);
void shwfs_grad_geom(dmat** grad, const pts_t* pts, const dmat* opd, const dmat* amp, const dsp* GS0, const dcell* imcc);
dcell* shwfs_cog_mask(const dcell* i0, real thres);
dmat* shwfs_cog_nea(dmat** i0, dmat** cogmask, dmat** bkgrnd2, dmat** bkgrnd2c, const real* srot, long nsa, real cogthres, real cogoff, int ntry, rand_t* rstat, real bkgrnd, real bkgrndc, real rne, real pixthetax, real pixthetay);
void shwfs_cog_gradoff(dmat* gradoff, dmat** i0, dmat** cogmask, long nsa, real cogthres, real cogoff, real pixthetax, real pixthetay);
/**
   Algorithm to compute the gradients from the subaperture images (shwfs_grad_cfg_t.type).
*/
enum PTYPE{
    PTYPE_MF=1,    /**<Matched filter.*/
    PTYPE_COG=2,   /**<Center of gravity.*/
    PTYPE_MAP=3,   /**<Maximum a posteriori (deprecated). Not supported by shwfs_grad().*/
    PTYPE_CORR=4,  /**<Correlation with i0, peak first.*/
    PTYPE_CORRS=5, /**<Correlation with i0, sum first (deprecated).*/
    PTYPE_TOT
};
/**
   Input of shwfs_grad(). The pointers are borrowed. Set it with designated
   initializers; fields that are not set are 0 and take the default.

   The images and the model arrays (marked nsa*ncol) may hold all the WFS of a
   type, one column each: column icol is used, or column 0 if there is only one.
*/
typedef struct shwfs_grad_cfg_t{
	int type;              /**<Algorithm (enum PTYPE) except PTYPE_MAP. Required.*/
	int icol;              /**<The column of the images and the model arrays to use.*/
	const dmat *saa;       /**<Area (normalized) of each subaperture of the WFS, which sets nsa. Required.*/
	real saat;             /**<The gradients of subapertures with saa<saat are not computed (left as is).*/
	real pixthetax;        /**<Pixel size (radian) along x, or radial for radial pixels. Required.*/
	real pixthetay;        /**<Pixel size (radian) along y, or azimuthal for radial pixels. Required.*/
	const dmat *srot;      /**<Angle (radian) of the radial direction of each subaperture of the WFS for radial pixels. NULL: x/y pixels.*/
	int sigmatch;          /**<Normalization of the intensity. 0: by the model (linear), 1: by the image of each
	                          subaperture, 2: by the images of all the subapertures.*/
	real siglev;           /**<Photons of a fully illuminated subaperture. For CoG with sigmatch=0 without i0sum.*/
	/*Matched filter*/
	const dcell *mtche;    /**<Matched filter (2 x npix) of each subaperture, nsa*ncol. Required for PTYPE_MF.*/
	const dmat *i0sum;     /**<Sum of the model image of each subaperture, nsa*ncol. Required for PTYPE_MF with sigmatch=1.
	                          For CoG with sigmatch=0, the sum of the pixels included (or see cogsum).*/
	const dmat *i0sumsum;  /**<Sum of i0sum of each column, ncol*1. Required for PTYPE_MF with sigmatch=2.*/
	/*Center of gravity*/
	real cogthres;         /**<Threshold (photon) of the pixels included in CoG. Not used with cogmask.*/
	real cogoff;           /**<Offset (photon) to remove from the pixels in CoG.*/
	const dcell *cogmask;  /**<Weight of each pixel of each subaperture in CoG (from shwfs_cog_mask()), nsa*ncol. Optional.*/
	const dmat *cogsum;    /**<Sum of the model image in CoG of each subaperture, nsa*ncol. Used instead of i0sum for CoG. Optional.*/
	/*Correlation*/
	const dcell *i0;       /**<Model image of each subaperture, nsa*ncol. Required for PTYPE_CORR and PTYPE_CORRS.*/
}shwfs_grad_cfg_t;
void shwfs_grad(dmat **pgrad, const dcell *ints, const shwfs_grad_cfg_t *cfg);
/**
   Input of shwfs_ints(): the subapertures, the detector, the optional laser
   guide star, and the OPD of one frame. The pointers are borrowed. Set it with
   designated initializers; fields that are not set are 0 and take the default.
*/
typedef struct shwfs_ints_cfg_t{
	/*The subapertures and the detector. Required.*/
	const pts_t *pts;     /**<The subapertures (from shwfs_pts()): nsa origins and nxsa*nxsa points of spacing dx in each.*/
	const dmat *amp;      /**<Amplitude of the pupil on pts, nxsa*nxsa*nsa.*/
	const dtf_t *dtf;     /**<Detector transfer function of each wavelength (from mkdtf()), which sets the
	                         wavelengths, the PSF sampling, and the pixels.*/
	int embfac;           /**<Embedding factor of the wavefront for the FFT. It must be the one of dtf. Default (0): 2.*/
	real areascale;       /**<Scaling of the intensity so that a fully illuminated subaperture
	                         gives siglev: 1 for square and 4/pi for (quadrant) circular subapertures. Default (0): 1.*/
	/*The laser guide star. Optional.*/
	const etf_t *etf;     /**<Elongation transfer function of each wavelength, from mketf(). The DTF nominal is fused in.*/
	const etf_t *etf2;    /**<Second ETF, to interpolate between etf and etf2 (e.g., as the sodium profile evolves).*/
	real etf2wt;          /**<Weight of etf2, in [0, 1]. etf has the weight of 1-etf2wt.*/
	int illt;             /**<Index of the LLT, which is the column of etf and dtf (for multiple LLTs).*/
	const beam_t *uplink; /**<The beam launched to make the guide star (e.g., by the LLT). Required if uplink_opd is set.*/
	const dmat *uplink_opd;/**<OPD (m) of the uplink on uplink->loc. NULL: the uplink is not included.*/
	/*The frame.*/
	const dmat *opd;      /**<OPD (m) on pts, nxsa*nxsa*nsa. Required.*/
	real siglev;          /**<Photons per frame of a fully illuminated subaperture.*/
	const dmat *wvlwts;   /**<Fraction of the photons in each wavelength. Required.*/
	const dmat *gradref;  /**<Gradients (radian, x then y) to remove from the PSF of pistat. NULL: center by CoG.*/
}shwfs_ints_cfg_t;
/**
   Work space of shwfs_ints(). Made by shwfs_ints_work_new(), freed by shwfs_ints_work_free().
*/
typedef struct shwfs_ints_work_t shwfs_ints_work_t;
shwfs_ints_work_t *shwfs_ints_work_new(void);
void shwfs_ints_work_free(shwfs_ints_work_t *work);
void shwfs_ints(dcell *ints, ccell *psfout, dcell *pistat, const shwfs_ints_cfg_t *cfg,
	long isa0, long isa1, shwfs_ints_work_t *work);
void shwfs_cog_nea_sa(real* nea, const dmat* ints, const dmat* cogmask, real cogthres, real cogoff, int ntry,
  rand_t* rstat, real bkgrnd, real bkgrndc, const dmat* bkgrnd2i, const dmat* bkgrnd2ic, real rne
);
#endif
