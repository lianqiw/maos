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
#ifndef AOS_LIB_MKDTF_H
#define AOS_LIB_MKDTF_H
#include "../math/mathdef.h"
/**
   \file mkdtf.h
   Routine to generate detector transfer function and elongation transfer function due to sodium layer.
*/

#ifndef DTF_FFT
/**
   How dtf_otf2ints() forms the image of pixels along x/y from the OTF. 0: evaluates the
   pixels directly from the OTF by DFT (ex, ey). 1: inverse FFT to the PSF, which is
   evaluated at the pixels (dtf_sample()). Both are exact. Radial pixels use the latter
   with bilinear interpolation.
*/
#define DTF_FFT 0
#endif
/**
   contains the data associated with a detector transfer function for a
   subaperture. The PSF is computed as
   \f$\textrm{PSF}=\frac{1}{N^2\sum(\textrm{amp}^2)}|\textrm{fftshift}\mathcal{F}[A
   \exp(-\frac{2\pi}{\lambda}\textrm{opd})]|^2\f$.  The subaperture image is
   computed as
   \f$I=\textrm{si}*\mathcal{F}^{-1}[\mathcal{F}[\textrm{PSF}\times\textrm{nominal}]]\f$
*/
typedef struct dtf_t{
    dcell* nominal;    /**<The FFT of the pixel functions, don't apply if etf exists .*/
    dspcell* si;       /**<The pixel selection for radial pixels (bilinear interpolation)*/
    dcell* sx;         /**<Exact evaluation at the pixels along x (notfx*pixpsax) when not radial*/
    dcell* sy;         /**<Exact evaluation at the pixels along y (notfy*pixpsay) when not radial*/
    ccell* ex;         /**<DFT from the OTF to the pixels along x (notfx*pixpsax) when not radial*/
    ccell* ey;         /**<DFT from the OTF to the pixels along y for the frequencies 0 to notfy/2 ((notfy/2+1)*pixpsay) when not radial*/
    real wvl;          /**<Wavelength*/
    real dtheta;       /**<Sampling of PSF*/
    cmat* Ux;          /**<Special frequency vector along x*/
    cmat* Uy;          /**<Special frequency vector along y*/
    real dxsa;         /**<Subaperture size*/
    real pixthetax;    /**<Pixel size along x (radial)*/
    real pixthetay;    /**<Pixel size along y (radial*/
    long notfx;        /**<FFT size along x*/
    long notfy;        /**<FFT size along y*/
    long pixpsax;      /**<Number of pixels along x*/
    long pixpsay;      /**<Number of pixels along y*/
    int radpix;        /**<1: Pixels are along radial/azimuthal direction*/
    int nwvl;          /**<Number of dtf_t*/
}dtf_t;

typedef struct etf_t{
    ccell* etf;          /**<Store the 2D ETF. nominal is fused in always.*/
    real hs;           /**<Guide star height*/
    int icol;            /**<Store the column index*/
    int nwvl;            /**<Number of dtf_t*/
}etf_t;
void dtf_otf(dmat **nominal, long notfx, long notfy, real pdthetax, real pdthetay, real pixrot, real pixblur, int treat);
dtf_t* mkdtf(const dmat* wvls, /**<List of wavelength*/
    real dxsa,        /**<Subaperture size*/
    real embfac,      /**<Embedding factor (2)*/
    long notfx,       /**<FFT size along x*/
    long notfy,       /**<FFT size along y*/
    long pixpsax,     /**<Number of pixels along x(r)*/
    long pixpsay,     /**<Number of pixels along y(a)*/
    real pixthetax,   /**<Pixel size along x (r)*/
    real pixthetay,   /**<Pixel size along y (a)*/
    const dmat* pixoffx,  /**<offset of image center from center of pixel array, along x or radial*/
    const dmat* pixoffy,  /**<offset of image center from center of pixel array, along y or azimuthal*/
    real pixblur,     /**<Pixel blur sigma(fraction of pixel)*/
    const dcell* pixrot /**<Rotation angle of pixels islands in each subaperture. for polar coordinate only*/
);
void dtf_sample(dmat* ints, const dtf_t* dtf, long isa, long icol, const cmat* psf, real alpha);
void dtf_otf2ints(dmat* ints, const dtf_t* dtf, long isa, long icol, cmat* otf, real alpha);
void dtf_otf2i0g(dmat* i0, dmat* gx, dmat* gy, const dtf_t* dtf, long isa, long icol, cmat* otf, real angle, real alpha);
void dtf_psf2i0g(dmat* i0, dmat* gx, dmat* gy, const dtf_t* dtf, const dmat* psf);
etf_t* mketf(const dtf_t* dtfs,  /**<The dtfs*/
    const_anyarray sodium, /**<The sodium profile. First column is coordinate.*/
    int icol,     /**<Which sodium profile to use*/
    const dcell* srot,  /**<Rotation angle of each subaperture. NULL for NGS WFS*/
    const dcell* srsa,  /**<Subaperture to LLT distance*/
    real hs,      /**<Guide star focus range*/
    real htel,    /**<Telescope altitude*/
    real za_rad, /**<Telescope zenith angle in radian*/
    int no_interp /**<Use direct sum instead of interpolation + FFT. Slower */
);
void dtf_free_do(dtf_t* dtfs);
void etf_free_do(etf_t* etfs);
/**frees dtf_t */
#define dtf_free(dtfs) if(dtfs){dtf_free_do(dtfs); dtfs=NULL;}
/**frees etf_t */
#define etf_free(etfs) if(etfs){etf_free_do(etfs); etfs=NULL;}
dmat* sodium_smooth(const dmat* profile, real dxnew);
dcell* sodium_smooth_cell(const dcell* profile, real dxnew);
#endif
