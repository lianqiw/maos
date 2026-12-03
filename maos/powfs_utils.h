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
   intensities, WFS linearity and LGS spherical aberration diagnostics,
   reading per-WFS input files, and the WFS pupil mask.
*/
#ifndef AOS_POWFS_UTILS_H
#define AOS_POWFS_UTILS_H
#include "common.h"
void print_nea(const dcell* sanea, const lcell* sprint, const loc_t* saloc);
void mtch_wrap(const parms_t* parms, powfs_t* powfs, const int ipowfs);
void cog_wrap(const parms_t* parms, powfs_t* powfs, int ipowfs, int update);
void setup_shwfs_etf(powfs_t *powfs, const parms_t *parms, int ipowfs, int mode, int icol, real deltah, real thresh);
void etf_release(powfs_t* powfs, etf_t** petf);
void shwfs_grad(dmat **pgrad, dmat *ints[], const parms_t *parms, const powfs_t *powfs, int iwfs, int phytype);
void maxapriori(real *g, const dmat *ints, const parms_t *parms, 
		const powfs_t *powfs, int iwfs, long isa, int noisy,
		real bkgrnd, real rne);
void wfslinearity(const parms_t *parms, powfs_t *powfs, const int iwfs);
void lgs_wfs_sph_psd(const parms_t *parms, powfs_t *powfs, recon_t *recon, const int iwfs);
dcell *readwfs(const char *file, const parms_t *parms, int ipowfs);
void wfspupmask(const parms_t *parms, loc_t *loc, dmat *amp, int iwfs);
#endif
