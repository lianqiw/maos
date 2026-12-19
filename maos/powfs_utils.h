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
   \file powfs_utils.h

   WFS utilities that are used after setup or by other modules: the matched
   filter and CoG references from i0 (rebuilt after sodium profile fitting),
   the LGS elongation transfer function update, SHWFS gradients from pixel
   intensities, the LGS spherical aberration diagnostic, and reading per-WFS
   input files.
*/
#ifndef AOS_MAOS_POWFS_UTILS_H
#define AOS_MAOS_POWFS_UTILS_H
#include "common.h"
void shwfs_model_update(const parms_t* parms, powfs_t* powfs, int ipowfs, int update);
void setup_shwfs_etf(powfs_t *powfs, const parms_t *parms, int ipowfs, int mode, real col, real deltah, real thresh);
void powfs_runtime_etf(powfs_t *powfs, const parms_t *parms, int ipowfs, int second, real col, real deltah);
void powfs_runtime_etf_release(powfs_t *p, etf_t **petf);
const shwfs_model_t *powfs_model(const powfs_t *p);
const dcell *powfs_sanea(const powfs_t *p);
etf_t *powfs_etfsim(const powfs_t *p);
shwfs_model_t *powfs_model_rt(powfs_t *p);
dcell *powfs_sanea_rt(powfs_t *p);
int powfs_runtime_reset(const parms_t *parms, powfs_t *powfs, int ipowfs);
void shwfs_grad_wrap(dmat **pgrad, const dcell *ints, const parms_t *parms, const powfs_t *powfs, int iwfs, int phytype, int bkgrnd);
dsp *powfs_mkg_phy(const parms_t *parms, const powfs_t *powfs, int iwfsr, const dsp *modes, real step);
void lgs_wfs_sph_psd(const parms_t *parms, powfs_t *powfs, recon_t *recon, const int iwfs);
dcell *readwfs(const char *file, const parms_t *parms, int ipowfs);
#endif
