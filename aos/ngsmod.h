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
   \file ngsmod.h
   The low order (NGS) modes of ad hoc split tomography (AHST): tip/tilt, and
   for laser guide stars with several DMs the plate scale modes, focus, and
   astigmatism, on the DM grids and in the science field.
*/
#ifndef AOS_LIB_NGSMOD_H
#define AOS_LIB_NGSMOD_H
#include "../math/mathdef.h"
/**
   The low order (NGS) modes and their operators. Made by ngsmod_new() from the
   geometry; the reconstructors and projectors (GM, Rngs, Pngs, ...) are set by
   the caller.
*/
typedef struct ngsmod_t{
	real hs;               /**<Range of the high order (laser) guide stars.*/
	real hdm;              /**<Conjugation height of the upper DM.*/
	real scale;            /**<(1-hdm/hs)^-2.*/
	real aper_fcp;         /**<Piston of the focus mode x^2+y^2 over the science aperture.*/
	dcell *MCCP;           /**<Cross coupling of the modes in each science direction (ngsmod_mcc()).*/
	dmat *MCC;             /**<Cross coupling of the modes averaged over the science field. 2x2 for 1 DM, 5x5 for 2 DMs.*/
	dmat *IMCC_TT;         /**<Inverse of the cross coupling of the tip/tilt modes only.*/
	dmat *IMCC;            /**<Inverse of MCC.*/
	dmat *IMCC_F;          /**<Inverse of MCC including only the focus mode.*/
	dmat *MCCu;            /**<Upper triangular factor of MCC: MCCu'*MCCu=MCC.*/
	dcell *GM;             /**<Mode to gradient operator of each WFS.*/
	dccell *Rngs;          /**<Reconstructor from the gradients to the modes (pinv of GM, ngsmod_inv_gm()).*/
	dcell *Pngs;           /**<Projector from the DM commands to the modes.*/
	dcell *Modes;          /**<The modes on the DM grids (ngsmod_mode()).*/
	dcell *Pngs2;          /**<Projector from the DM commands to Modes2.*/
	dcell *Modes2;         /**<Modes of each DM (for Pngs2).*/
	dspcell *Wa;           /**<Aperture weighting Ha'*W*Ha.*/
	lmat *modvalid;        /**<Valid modes of the faster loop in multi-rate control.*/
	lmat *Mbias;           /**<1 for the modes that blend the LGS and NGS results.*/
	int nmod;              /**<Number of modes: 2 (tip/tilt), and 3 more for plate scale, 1 for focus, 2 for astigmatism.*/
	int ahst_focus;        /**<Convention of the plate scale modes (tomo.ahst_focus in maos): 0: the first creates focus in
	                          the science field, but not in the LGS. 1: no focus in the science field. 2: as 1, and the 2nd
	                          and 3rd create no astigmatism in the science field.*/
	int indfocus;          /**<Index of the focus mode. 0: none.*/
	int indps;             /**<Index of the first plate scale mode. 0: none.*/
	int indastig;          /**<Index of the first astigmatism mode. 0: none.*/
}ngsmod_t;
/**
   Configuration of ngsmod_new(). Set it with designated initializers; fields
   that are not set are 0 and take the default.
*/
typedef struct ngsmod_cfg_t{
	real hs;               /**<Range of the high order (laser) guide stars (m). inf for NGS. Required.*/
	real hdm;              /**<Conjugation height of the upper DM (m). 0 with one DM.*/
	real fcp;              /**<Piston of the focus mode x^2+y^2 over the science aperture (as loc_mcc_ptt()).*/
	int ahst_focus;        /**<Convention of the plate scale modes (see ngsmod_t.ahst_focus).*/
	int ps;                /**<1: include the three plate scale modes (several DMs and a science field).*/
	int focus;             /**<1: include the focus mode (e.g., for NGS focus tracking with LGS).*/
	int astig;             /**<1: include the two astigmatism modes.*/
}ngsmod_cfg_t;
ngsmod_t *ngsmod_new(const ngsmod_cfg_t *cfg);
void ngsmod_free(ngsmod_t *ngsmod);
dcell *ngsmod_mcc(const ngsmod_t *ngsmod, const loc_t *loc, const dmat *amp, const dmat *mcc, const dmat *thetax, const dmat *thetay);
void ngsmod_dm(dcell **dmc, const ngsmod_t *ngsmod, const loccell *aloc, const dmat *mode, real gain);
dcell *ngsmod_mode(const ngsmod_t *ngsmod, const loccell *aloc);
void ngsmod_dot(real pttr_out[3], real pttrcoeff_out[3], real ngsmod_out[8], const ngsmod_t *ngsmod,
	const loc_t *loc, const dmat *amp, real ipcc, const dmat *imcc, const real *opd, real thetax, real thetay);
int ngsmod_dot_post(real pttr_out[3], real pttrcoeff_out[3], real ngsmod_out[8], real tot, const real coeff[6],
	const ngsmod_t *ngsmod, real ipcc, const dmat *imcc, real thetax, real thetay);
void ngsmod_opd(dmat *iopd, const loc_t *loc, const ngsmod_t *ngsmod, real thetax, real thetay, const real *mode, real alpha);
dcell *ngsmod_inv_gm(const dcell *GM, const dspcell *saneai, const lmat *wfsmask, const ngsmod_t *ngsmod, lmat **pMctrl);
#endif
