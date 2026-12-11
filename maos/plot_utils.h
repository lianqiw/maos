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
   \file plot_utils.h

   Contains utility routines for plotting
*/
#ifndef AOS_MAOS_PLOT_UTILS_H
#define AOS_MAOS_PLOT_UTILS_H
#include "common.h"
void plot_loc(const char *fig, const parms_t *parms, int show_recon, int show_evl, loc_t *loc, real ht, const char *format,...) CHECK_ARG(7);
void plot_dir(const char* fig, const parms_t* parms, real totfov, const char* format, ...) CHECK_ARG(4);
void plot_setup(const parms_t *parms, const powfs_t *powfs, const aper_t *aper, const recon_t *recon);
void plot_dm(const parms_t *parms, const recon_t *recon, const dcell *ac, int modal, const char *title, const char *type);
void plot_dm_lo(sim_t *simu, dcell *merr, const char *title, const char *type);
void plot_dmreal(sim_t *simu);
void plot_recon(sim_t *simu);
void plot_gradoff(sim_t *simu, int iwfs);
void plot_mode_opd(const parms_t *parms, const aper_t *aper, const dsp *hmode, const dmat *err, real alpha,
	const dmat *cmd, real beta, const char *title, const char *fn);
void plot_history(dcell **hist, int *isim0, const dmat *val, int isim, const parms_t *parms,
	const char *const *legend, const char *title, const char *ylabel, const char *fn);
void plot_ts(plot_ts_t *pt, const dcell *ts, int nrow, int nstep, real dt, const char *const *rowname,
	const char *title, const char *ylabel, const char *fn);
void plot_ts_free(plot_ts_t *pt);
void plot_psf(const_anycell psf2s, const char *psfname, int type, int ievl, dmat* wvl, int zlog, real psfmin);
#endif