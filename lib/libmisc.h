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
   \file lib/libmisc.h
*/
#ifndef AOS_LIB_LIBMISC_H
#define AOS_LIB_LIBMISC_H
#include "../math/mathdef.h"
#include "accphi.h"
extern const real RAD2AS;
extern const real RAD2MAS;
extern const real MAS2RAD;
extern const real AS2RAD;

void addnoise(dmat *A, rand_t* rstat, 
	      const real bkgrnd, const real bkgrndc, 
	      const dmat *bkgrnd2, const dmat *bkgrnd2c,
	      const dmat* qe, real rne, real excess);
void addnoise_grad(dmat *grad, const dmat *neal, rand_t *srand);
rand_t *rand_new(int seed);
void rand_free(rand_t *rstat);
int cog_multi(dmat** cg, const dmat* im,	const dmat* loc,int wsize);
dmat *loc_calib(const dsp *GA, propdata_t *propdata, int maxorder);
dccell *wfe_fov_prep(const dmat *thetax, const dmat *thetay, real unit, int npath, int nwvl);
void wfe_fov_fill(dccell *res, const dcell *clep, int ipath, int isim);
void remove_mode(dcell *x, const dcell *M, const dcell *PM);
long psf_ee_size(const dmat *psf, real ee, real total);
real mag2flux(const dmat *bzero, real wvl, real mag);
const char *wvl2band(real wvl);
#endif
