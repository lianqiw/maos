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
#ifndef AOS_LIB_TURBULENCE_H
#define AOS_LIB_TURBULENCE_H
/**
   \file turbulence.h
   Contains routines to generate atmospheric turbulence screens
*/
#include "loc.h"
typedef struct genatm_t{
    rand_t *rstat;   /**<The random stream*/
    real *wt;      /**<The layer weights*/
    real r0;       /**<The Fried Parameter*/
    real *L0;       /**<The outer scale*/
    real dx;       /**<The sampling*/
    real fmin;     /**<Minimum spatial frequency*/
    real fmax;     /**<Maximum spatial frequency*/
    real slope;    /**<Power slope of PSD. -11/3 for Von Karman, -4 for Biharmonic. -1 for fractal. */
    long nx;         /**<Number of pixels along x*/
    long ny;         /**<Number of pixels along y*/
    long nlayer;     /**<The number of layers*/
    long ninit;      /**<In Fractal method, the size of initial screen*/
    long share;      /**<Use file backend for sharing of atmosphere*/
    dmat *r0logpsds; /**<Spatial PSD of log(r0) (m)=beta*f^alpha. [alpha, beta, minfreq, maxfreq]*/
    mapcell *screen;  /**<The destination screen pointer*/
}genatm_t;
map_t *genatm_simple(real r0, real L0, real slope, real dx, long nx, int seed);
dmat *genatm_loc(const loc_t *loc, real r0, real L0, real slope, int seed);
//mapcell* genatm_from_spect(genatm_t *data);
mapcell* genscreen(genatm_t *data);
mapcell* genscreen_str(const char *keywords, int seed_default);
dmat* turbcov(const dmat *r, real rmax, real r0, real L0);
void spatial_psd(dmat **out, long nx, long ny, real dx, real strength, real L0,
		 real fmin, real fmax, real slope, real power);
dmat* turbpsd(long nx, long ny, real dx, real r0, real L0, real slope, real power);

real turb_theta0(real r0, int nht, const real *ht, const real *wt);
real turb_greenwood(real r0, int nps, const real *ws, const real *wt);
real turb_theta2(real r0, int nht, const real *ht, const real *wt, real hc1, real hc2);
/**
   Interpolation of the turbulence between the frames of atm_interp().
*/
enum ATM_INTERP{
	ATM_INTERP_STEP=0,   /**<No interpolation (stepwise).*/
	ATM_INTERP_LINEAR=1, /**<Linear.*/
	ATM_INTERP_SIN2=2,   /**<sin^2 weighting.*/
	ATM_INTERP_PCHIP=3,  /**<Piecewise cubic Hermite (p-chip) of 4 frames.*/
	ATM_INTERP_TOT
};
int atm_interp(real *wt, int ips, int isim, int dtrat, int natm, int interp);
/**
   Moving turbulence layers given by their screens, for atm_new() and atm_opd().
   The screens are periodic, sampled at dx, and centered on the origin as made by
   genscreen() (ox=-(nx/2)*dx). Each layer moves with the wind: at time t, the
   screen is shifted by (-vx*t, -vy*t).
*/
typedef struct atm_screen_cfg_t{
	const dcell *screen; /**<Phase screen (m) of each layer, nx*ny*/
	const dmat *ht;      /**<Height (m) of each layer*/
	const dmat *vx;      /**<Wind velocity (m/s) along x of each layer. NULL for 0*/
	const dmat *vy;      /**<Wind velocity (m/s) along y of each layer. NULL for 0*/
	real dx;             /**<Sampling (m) of the screens*/
}atm_screen_cfg_t;
mapcell *atm_new(const atm_screen_cfg_t *cfg);
void atm_opd(dmat **opd, const atm_screen_cfg_t *cfg, const loc_t *loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe);
#endif
