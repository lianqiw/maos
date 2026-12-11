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
   \file segment_utils.h

   Simulated random segment errors in the pupil (aper.segment_rms) and segment
   control with pseudo open loop gradients (recon.segment).
*/
#ifndef AOS_MAOS_SEGMENT_UTILS_H
#define AOS_MAOS_SEGMENT_UTILS_H
#include "common.h"
void segment_screen_setup(const parms_t *parms, aper_t *aper, powfs_t *powfs);
void segment_screen_seed(sim_t *simu);
void segment_screen_plot(const sim_t *simu, int isim);
int segment_use_powfs(const parms_t *parms, int ipowfs);
segment_t *segment_new(const sim_t *simu);
void segment_free(segment_t *seg);
void segment_update(sim_t *simu);
void segment_recon(sim_t *simu);
void segment_cmd_update(sim_t *simu);
#endif
