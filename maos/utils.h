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
   \file maos/utils.h
*/

#ifndef AOS_MAOS_UTILS_H
#define AOS_MAOS_UTILS_H
#include "parms.h"
#include "types.h"


void remove_lock(int *fdlock, char **fnlock, long *seeds, long nseed, long iseed, int success);
arg_t* parse_args(int argc, const char *argv[]);
void free_arg(arg_t** parg);
char *evl_keywords(const parms_t *parms, const aper_t *aper, int ievl, int iwvl, int isim);
void evl_psf_push(zfarr *ca, long i, const dmat *psf, real psfcrop, real psftot, long *pcrop, real *strehl);
real *evl_psf_strehl(sim_t *simu, int ievl, int iwvl);

real wfsfocusadj(sim_t *simu, int iwfs);

real average_powfs(dmat* vec, lmat* wfs, int replace);
void wfsgrad_llt_tt(real *ttx, real *tty, sim_t *simu, int iwfs, int isim);
dmat *wfsgrad_lltopd(sim_t *simu, int iwfs, int isim, real hs);
void addlow2dm(dcell** dmval, const parms_t *parms, const recon_t *recon, const dcell* low_val, real gain);
void mode_screen_add(dmat *opd, const dsp *hmode, const dmat *ts, int isim, real alpha);
#endif
