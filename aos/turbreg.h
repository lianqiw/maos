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
#ifndef AOS_LIB_TURBREG_H
#define AOS_LIB_TURBREG_H
#include "loc.h"
/**
   \file turbreg.h

   Regularization of tomography with the inverse of the turbulence covariance,
   applied to the OPD of each layer on its grid xloc: by the inverse of the
   turbulence PSD in the Fourier domain (invpsd_t), or by the fractal operator
   (fractal_t). invpsd_apply() and fractal_apply() are the functions of a
   muv_t (exfun) for its diagonal blocks. Both remove the piston/tip/tilt of
   each layer from the input and the result, which the biharmonic
   regularization leaves free as well (see the Tomography section of the manual).

   Each struct keeps work arrays, used by one caller at a time (locked);
   concurrent callers use temporary arrays, so a struct can be used by several
   threads at the same time.
*/
/**
   Locked work arrays of invpsd_t and fractal_t.
*/
typedef struct turbreg_work_t turbreg_work_t;
#define TURBREG_NALIAS 6 /**<Aliases summed on each side by invpsd_layers().*/
/**
   The inverse turbulence PSD. Made by invpsd_new(), freed by invpsd_free().
*/
typedef struct invpsd_t{
	dcell *invpsd;      /**<Inverse PSD of each layer on the FFT grid of its xloc->map, with the scaling.*/
	turbreg_work_t *work;/**<Work arrays: the OPD of each layer embedded for the FFT.*/
	loccell *xloc;/**<The grid of each layer.*/
	int square;         /**<Each xloc is the full square grid of its map.*/
	dcell *imcc;        /**<Inverse of the piston/tip/tilt mode covariance of each layer, to remove them.*/
}invpsd_t;
/**
   The fractal operator. Made by fractal_new(), freed by fractal_free().
*/
typedef struct fractal_t{
	turbreg_work_t *work;/**<Work arrays: the OPD of each layer embedded in a square of (ninit-1)*2^k+1 points.*/
	loccell *xloc;/**<The grid of each layer.*/
	dmat *wt;           /**<Weight of each layer.*/
	real r0;            /**<Fried parameter (m) of all the layers.*/
	real L0;            /**<Outer scale (m).*/
	real scale;         /**<Scaling of the result.*/
	long ninit;         /**<Size of the initial screen made from the covariance. At least 2.*/
	dcell *imcc;        /**<Inverse of the piston/tip/tilt mode covariance of each layer, to remove them.*/
}fractal_t;
dcell *invpsd_layers(const loccell* xloc, real r0, real L0, const dmat *wt);
invpsd_t *invpsd_new(loccell *xloc, const dcell *invpsd, int square);
void invpsd_free(invpsd_t *A);
void invpsd_apply(dcell **xout, const void *A, const dcell *xin, real alpha, int xb, int yb);
fractal_t *fractal_new(loccell *xloc, real r0, real L0, const dmat *wt, real scale, long ninit);
void fractal_free(fractal_t *A);
void fractal_apply(dcell **xout, const void *A, const dcell *xin, real alpha, int xb, int yb);
#endif
