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
/**
   \file photon.h
   Photon flux of a star and the sky background in a subaperture from the
   magnitude, and the signal to noise ratio of a quadcell.
*/
#ifndef AOS_LIB_PHOTON_H
#define AOS_LIB_PHOTON_H
#include "../math/mathdef.h"
/**
   Zero magnitude flux and sky background of each band, e.g., read from a
   configuration file.
*/
typedef struct photon_zb_t{
	dmat *wvl;             /**<Center wavelength (m) of each band.*/
	dmat *Z;               /**<Zero magnitude flux (photon/s/m^2) of each band.*/
	dmat *B;               /**<Sky background (magnitude per arcsec^2) of each band.*/
	dmat *qe;              /**<Quantum efficiency of the detector in each band.*/
	dmat *thruput;         /**<Throughput of the telescope and instrument in each band.*/
	dmat *excessbkgrnd;    /**<Extra background from the optics as a ratio to the sky background in each band.*/
}photon_zb_t;
/**
   Configuration of photon_flux(). Set it with designated initializers; fields
   that are not set are 0 and take the default.
*/
typedef struct photon_flux_cfg_t{
	const photon_zb_t *zb; /**<Zero magnitude flux and sky background of each band. Required.*/
	const dmat *wvl;       /**<Wavelength (m) of each band of the star, which must be one of zb->wvl. Required.*/
	const dmat *mag;       /**<Magnitude of the star at each wavelength. Required.*/
	real dxsa;             /**<Side length (or diameter) of the subaperture (m). Required.*/
	int iscircle;          /**<1: the subaperture is a circle (or part of one), e.g., of a tip/tilt WFS. 0: square.*/
	real pixtheta;         /**<Pixel size (radian), for the background per pixel.*/
	real dt;               /**<Integration time (s). Required.*/
	real za;               /**<Zenith angle (radian).*/
	const dmat *strehl;    /**<Strehl ratio of the image at each wavelength. NULL: 1.*/
	real imperrnm;         /**<Implementation error (nm) that reduces the Strehl ratio.*/
	real rne;              /**<Read out noise (electron), for the quadcell SNR.*/
}photon_flux_cfg_t;
void photon_flux(dmat **pNp, real *Nptot, real *Nbtot, real *QCSNR, real *QCNEA, const photon_flux_cfg_t *cfg);
#endif
