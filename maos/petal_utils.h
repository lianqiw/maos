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
   \file petal_utils.h

   Simulated random petal piston in the pupil (aper.petal_rms) and petal mode
   reconstruction (recon.petal). The phase retrieval is implemented in aos/petal.c.
*/
#ifndef AOS_MAOS_PETAL_UTILS_H
#define AOS_MAOS_PETAL_UTILS_H
#include "common.h"
void petal_screen_setup(const parms_t *parms, aper_t *aper, powfs_t *powfs);
void petal_screen_seed(sim_t *simu);
void petal_screen_plot(sim_t *simu, int isim);
void petal_setup_wrap(recon_t *recon, const parms_t *parms, const powfs_t *powfs);
void petal_cmd_update(sim_t *simu);
void petal_recon(sim_t *simu);
#endif