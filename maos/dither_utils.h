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
   \file dither_utils.h

   Contains utility routines to dithering or sodium profile fitting to update LGS WFS gain.
*/
#ifndef AOS_MAOS_DITHER_UTILS_H
#define AOS_MAOS_DITHER_UTILS_H
#include "common.h"
void gradoff_acc(sim_t* simu, int ipowfs);
int dither_ogstep(const powfs_cfg_t *p);
dither_t *dither_new_wrap(const parms_t *parms, const recon_t *recon, int iwfs);
void dither_acc(sim_t* simu, int iwfs);
void dither_post(sim_t* simu);
void sodium_fit_wrap(dmat** psodium, dcell** pgrad, dcell** pi0, dcell** pgx, dcell** pgy, const dcell* i0in, 
  const parms_t* parms, powfs_t* powfs, int ipowfs, real r0, real L0, int nrep, int use_cache, int isim);
#endif