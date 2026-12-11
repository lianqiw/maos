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
#ifndef AOS_MAOS_SIM_H
#define AOS_MAOS_SIM_H
/**
   \file sim.h

   Contains main simulation blocks.
*/
#include "common.h"
void *perfevl_ievl(thread_t *info);
void *perfevl(sim_t *simu);
void prep_cachedm(sim_t *simu);
void calc_cachedm(sim_t *simu);
void filter_dm(sim_t *simu);
void sim_update_recon_nea(sim_t *simu, int runtime);
void sim_update_recon_cn2(sim_t *simu, int runtime);
void update_dm(sim_t *simu);
void* wfsgrad(sim_t *simu);
void* wfsints(thread_t *thread_data);
void wfs_ideal_atm(sim_t *simu, dmat *opd, int iwfs, real alpha);
void* wfsgrad_iwfs(thread_t *info);
void* wfsgrad_post(thread_t *info);
void filter_fsm(sim_t *simu);
#endif
