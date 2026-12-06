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
#include "locfft.h"
#include "sodium_fit.h"
/**
   \file shwfs.h
   Geometry of the subapertures of a Shack-Hartmann WFS: the subaperture grid,
   the points in each subaperture, the lenslet fill factor, the subaperture area,
   the selection of subapertures, the geometric gradients, the polar coordinate
   of the subapertures from a point (such as the laser launch location), the OTF
   size, the pixel offsets, the center of gravity (CoG) mask, noise, gradient
   offset, and denominator, the gradients from pixel intensities, and the noise
   of pixel intensities.

   The data of a type of Shack-Hartmann WFS are grouped by what they describe:
   the lenslet array (shwfs_lenslet_t), the detector (shwfs_det_t), the model of
   the subaperture images used for pixel processing (shwfs_model_t), and the
   laser guide star (shwfs_lgs_t). Each owns its data and is freed by its *_free().
*/
/**
   The lenslet array of a type of Shack-Hartmann WFS.
*/
typedef struct shwfs_lenslet_t{
	pts_t *pts;            /**<The subapertures (from shwfs_pts()): the lower left point of each and the points in it.*/
	real areascale;        /**<Scaling of the intensity so that a fully illuminated subaperture gives the signal level: 1 for square and 4/pi for (quadrant) circular subapertures.*/
	dspcell *GS0;          /**<Average gradient operator of each WFS (from shwfs_mkg()). May be NULL.*/
	dccell *saimcc;        /**<Inverse of the piston/tip/tilt covariance of each subaperture of each WFS for the zernike tilt (from shwfs_saimcc()). May be NULL.*/
	locfft_t **fieldstop;  /**<Field stop (focal plane mask) of each WFS. May be NULL.*/
	int nfieldstop;        /**<Number of entries of fieldstop.*/
}shwfs_lenslet_t;
void shwfs_lenslet_free(shwfs_lenslet_t *lenslet);
/**
   The detector of a type of Shack-Hartmann WFS. The background levels are per
   frame (integrated over the sampling period).
*/
typedef struct shwfs_det_t{
	int pixpsax;           /**<Number of pixels along x (or radial) of each subaperture.*/
	int pixpsay;           /**<Number of pixels along y (or azimuthal) of each subaperture.*/
	real pixthetax;        /**<Pixel size (radian) along x, or radial for radial pixels.*/
	real pixthetay;        /**<Pixel size (radian) along y, or azimuthal for radial pixels.*/
	dcell *srot;           /**<Angle (radian) of the radial direction of each subaperture (one column for each launch location, or WFS) for radial pixels. NULL: x/y pixels.*/
	int embfac;            /**<Embedding factor of the wavefront for the FFT. Default (0): 2.*/
	int notfx;             /**<Size of the OTF (PSF) along x.*/
	int notfy;             /**<Size of the OTF (PSF) along y.*/
	dmat *pixoffx;         /**<Offset (pixel) of the image along x (or radial) of each subaperture. May be NULL.*/
	dmat *pixoffy;         /**<Offset (pixel) of the image along y (or azimuthal) of each subaperture. May be NULL.*/
	dtf_t *dtf;            /**<Detector transfer function of each wavelength (from mkdtf()).*/
	real rne;              /**<Read out noise (electron) per pixel per frame.*/
	dmat *qe;              /**<Quantum efficiency of each pixel. May be NULL.*/
	real bkgrnd;           /**<Background (photon) per pixel per frame.*/
	real bkgrndc;          /**<Background (photon) per pixel per frame removed by calibration.*/
	dcell *bkgrnd2;        /**<Background image of each subaperture (nsa*1 or nsa*nwfs) per frame. May be NULL.*/
	dcell *bkgrnd2c;       /**<Background image removed by calibration of each subaperture. May be NULL.*/
}shwfs_det_t;
void shwfs_det_free(shwfs_det_t *det);
/**
   Configuration of shwfs_det_new(). The arrays are referenced (not copied) by
   the detector.
*/
typedef struct shwfs_det_cfg_t{
	const pts_t *pts;      /**<The subapertures (dsa and nxsa). Required.*/
	const dmat *wvl;       /**<Wavelength (m) of each DTF. Required.*/
	int pixpsax;           /**<Number of pixels along x (or radial) of each subaperture. Required.*/
	int pixpsay;           /**<Number of pixels along y (or azimuthal) of each subaperture. Required.*/
	real pixthetax;        /**<Pixel size (radian) along x, or radial for radial pixels. Required.*/
	real pixthetay;        /**<Pixel size (radian) along y, or azimuthal for radial pixels. Required.*/
	const dcell *srot;     /**<Angle (radian) of the radial direction of each subaperture for radial pixels. NULL: x/y pixels.*/
	int embfac;            /**<Embedding factor of the wavefront for the FFT. Default (0): 2.*/
	int notf;              /**<Size of the OTF (rounded up to even). 0: from the field of view of the detector (shwfs_notf()).*/
	const dmat *pixoffx;   /**<Offset (pixel) of the image along x (or radial) of each subaperture. May be NULL.*/
	const dmat *pixoffy;   /**<Offset (pixel) of the image along y (or azimuthal) of each subaperture. May be NULL.*/
	real pixblur;          /**<Blurring of the pixels (charge diffusion), as a fraction of the pixel size.*/
	real rne;              /**<Read out noise (electron) per pixel per frame.*/
	const dmat *qe;        /**<Quantum efficiency of each pixel. May be NULL.*/
	real bkgrnd;           /**<Background (photon) per pixel per frame.*/
	real bkgrndc;          /**<Background (photon) per pixel per frame removed by calibration.*/
	const dcell *bkgrnd2;  /**<Background image of each subaperture (nsa*1 or nsa*nwfs) per frame. May be NULL.*/
	const dcell *bkgrnd2c; /**<Background image removed by calibration of each subaperture. May be NULL.*/
}shwfs_det_cfg_t;
shwfs_det_t *shwfs_det_new(const shwfs_det_cfg_t *cfg);
/**
   The model of the subaperture images of a type of Shack-Hartmann WFS used for
   pixel processing (matched filter, CoG, correlation). The arrays have a column
   for each WFS, or a single column shared by all.
*/
typedef struct shwfs_model_t{
	dccell *sepsf;         /**<Short exposure PSF of each subaperture and wavelength.*/
	dcell *i0;             /**<Short exposure image of each subaperture.*/
	dcell *gx;             /**<Derivative of i0 along x (or radial).*/
	dcell *gy;             /**<Derivative of i0 along y (or azimuthal).*/
	dmat *i0sum;           /**<Sum of i0 of each subaperture.*/
	dmat *i0sumsum;        /**<Sum of i0sum of each column.*/
	dcell *mtche;          /**<Matched filter (2 x npix) of each subaperture, along x/y even with radial pixels.*/
	dcell *cogmask;        /**<Weight of each pixel in CoG (from shwfs_cog_mask()).*/
	dmat *cogsum;          /**<Sum of the pixels of i0 included in CoG (threshold or mask) of each subaperture (from shwfs_cog_sum()).*/
}shwfs_model_t;
void shwfs_model_free(shwfs_model_t *model);
/**
   The laser guide star of a type of Shack-Hartmann WFS: the launch, the sodium
   profile, and the elongation. etfprep and etfsim may be the same.
*/
typedef struct shwfs_lgs_t{
	beam_t *llt;           /**<The beam launched by the laser launch telescope (uplink).*/
	dcell *srot;           /**<Polar angle of each subaperture from each launch location (from shwfs_srot()).*/
	dcell *srsa;           /**<Distance of each subaperture from each launch location (from shwfs_srot()).*/
	dmat *srsamax;         /**<Maximum of srsa of each launch location.*/
	dcell *sodium;         /**<Sodium profile (range and density of each column) for simulation.*/
	dcell *sodiumprep;     /**<Sodium profile for the model images (i0), if different. May be NULL.*/
	etf_t *etfprep;        /**<Elongation transfer function for the model images (i0).*/
	etf_t *etfsim;         /**<Elongation transfer function for simulation. May be the same as etfprep.*/
	dccell *sodium_sepsf;  /**<Short exposure PSF (without NCPA) kept for sodium profile fitting.*/
}shwfs_lgs_t;
void shwfs_lgs_etf_release(shwfs_lgs_t *lgs, etf_t **petf);
void shwfs_lgs_free(shwfs_lgs_t *lgs);
loc_t* shwfs_saloc(int order, real dsa, real din, real misreg, real misreg_aper);
pts_t* shwfs_pts(const loc_t* saloc, real dsa, real dx);
dmat* shwfs_safill(int nxsa, real safill2d);
dmat* shwfs_saa(const dmat* amp, long npsa);
dmat* shwfs_saa_max(const dcell* saa, real alpha);
void shwfs_sa_isolated(pts_t* pts, dmat* saa, real saat);
long shwfs_sa_reduce(pts_t *pts, loc_t *saloc, loc_t *loc, dcell *amp, dcell *saa, loccell *loc_tel, real saat);
dspcell* shwfs_mkg(loc_t* loc, dcell* amp, const loc_t* saloc, const dcell* saa, real saat);
dccell* shwfs_saimcc(const pts_t* pts, const dcell* amp);
void shwfs_grad_geom(dmat** grad, const pts_t* pts, const dmat* opd, const dmat* amp, const dsp* GS0, const dcell* imcc);
void shwfs_srot(dmat **srot, dmat **srsa, const loc_t *saloc, real dsa, real ox, real oy);
lmat *shwfs_sprint(const dmat *srot, const dmat *srsa, const dmat *saa, real saamin, real dprint, real ox, real oy, real dsa);
long shwfs_notf(long nxsa, real dsa, int embfac, real wvlmin, real fov);
void shwfs_pixoff_rot(dmat **pixoffx, dmat **pixoffy, const loc_t *saloc, real dsa, real angle, real pixtheta, int radpix);
void shwfs_pixoff_shift(dmat **pixoffx, dmat **pixoffy, long nsa, real gx, real gy, const dmat *srot);
dcell* shwfs_cog_mask(const dcell* i0, real thres);
dmat* shwfs_cog_nea(dmat** i0, dmat** cogmask, const shwfs_det_t *det, int icol, long nsa, real cogthres, real cogoff, int ntry, rand_t* rstat);
void shwfs_cog_gradoff(dmat* gradoff, dmat** i0, dmat** cogmask, long nsa, real cogthres, real cogoff, const shwfs_det_t *det);
void shwfs_cog_sum(real *cogsum, dmat **i0, dmat **cogmask, const shwfs_det_t *det, int icol, long nsa,
	real cogthres, real cogoff);
/**
   Algorithm to compute the gradients from the subaperture images (shwfs_grad_cfg_t.type).
*/
enum PTYPE{
    PTYPE_MF=1,    /**<Matched filter.*/
    PTYPE_COG=2,   /**<Center of gravity.*/
    PTYPE_MAP=3,   /**<Maximum a posteriori. Not supported by shwfs_grad(); use shwfs_map_grad() (shwfs_utils.h).*/
    PTYPE_CORR=4,  /**<Correlation with i0, peak first.*/
    PTYPE_CORRS=5, /**<Correlation with i0, sum first (deprecated).*/
    PTYPE_TOT
};
/**
   Input of shwfs_grad(). The pointers are borrowed. Set it with designated
   initializers; fields that are not set are 0 and take the default.

   The images and the model arrays (nsa*ncol) may hold all the WFS of a type,
   one column each: column icol is used, or column 0 if there is only one. The
   algorithms use these model arrays: the matched filter mtche, i0sum
   (sigmatch=1), or i0sumsum (sigmatch=2); CoG optionally cogmask, and cogsum or
   i0sum (sigmatch=0); correlation i0.
*/
typedef struct shwfs_grad_cfg_t{
	int type;              /**<Algorithm (enum PTYPE) except PTYPE_MAP. Required.*/
	int icol;              /**<The column of the images, the model arrays, and det->srot to use.*/
	const dmat *saa;       /**<Area (normalized) of each subaperture of the WFS, which sets nsa. Required.*/
	real saat;             /**<The gradients of subapertures with saa<saat are not computed (left as is).*/
	const shwfs_det_t *det;/**<The detector: pixel size and rotation (srot). Required.*/
	const shwfs_model_t *model;/**<The model of the images. Required except for CoG.*/
	int sigmatch;          /**<Normalization of the intensity. 0: by the model (linear), 1: by the image of each
	                          subaperture, 2: by the images of all the subapertures.*/
	real siglev;           /**<Photons of a fully illuminated subaperture. For CoG with sigmatch=0 without i0sum or cogsum.*/
	real cogthres;         /**<Threshold (photon) of the pixels included in CoG. Not used with model->cogmask.*/
	real cogoff;           /**<Offset (photon) to remove from the pixels in CoG.*/
}shwfs_grad_cfg_t;
void shwfs_grad(dmat **pgrad, const dcell *ints, const shwfs_grad_cfg_t *cfg);
/**
   Input of shwfs_ints(): the subapertures, the detector, the optional laser
   guide star, and the OPD of one frame. The pointers are borrowed. Set it with
   designated initializers; fields that are not set are 0 and take the default.
*/
typedef struct shwfs_ints_cfg_t{
	/*The subapertures and the detector. Required.*/
	const shwfs_lenslet_t *lenslet;/**<The lenslet array: the subapertures (pts: nsa origins and nxsa*nxsa points of spacing
	                         dx in each) and the intensity scaling (areascale; 0 is taken as 1).*/
	const dmat *amp;      /**<Amplitude of the pupil on lenslet->pts, nxsa*nxsa*nsa.*/
	const shwfs_det_t *det;/**<The detector: the detector transfer function of each wavelength (dtf), which sets the
	                         wavelengths, the PSF sampling, and the pixels, and its embedding factor (embfac).*/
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
void shwfs_ints_noise(dcell *ints, rand_t *rstat, real bkgrnd, real bkgrndc, dmat *const *bkgrnd2, dmat *const *bkgrnd2c,
	const dmat *qe, real rne, real excess);
#endif
