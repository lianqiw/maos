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
#include "../math/mathdef.h"
#include "accphi.h"
#include "mkh.h"
#include "mkw.h"
#include "actuator.h"
#include "pcg.h"
#include "moaofit.h"
/**
   \file moaofit.c
   Fitting of a MOAO DM. See moaofit.h.
*/
/**
   Make the operators of the MOAO fitting.

   @param[in] cfg The input.
   @return The fitting; free with moaofit_free().
*/
moaofit_t *moaofit_new(const moaofit_cfg_t *cfg){
	if(!cfg||!cfg->aloc||NX(cfg->aloc)!=1||!P(cfg->aloc, 0)||!cfg->floc||!cfg->W0||!cfg->W1){
		error("Invalid input: aloc (1x1), floc, W0, and W1 are required\n");
	}
	if(cfg->lrt_ptt&&!(cfg->D>0)){
		error("D is required for lrt_ptt\n");
	}
	moaofit_t *fit=mycalloc(1, moaofit_t);
	fit->cfg=*cfg;
	loccell *aloc=cfg->aloc;
	fit->HA=dspcellnew(1, 1);
	P(fit->HA, 0)=mkh(ADDR((propdata_t){.locin=P(aloc, 0), .locout=cfg->floc}));
	if(cfg->actstuck&&cfg->stuck_fit){
		act_stuck(aloc, fit->HA, cfg->actstuck);
	}
	if(cfg->actfloat){
		act_float(aloc, &fit->HA, NULL, cfg->actfloat);
	}
	if(cfg->lrt_ptt){
		fit->NW=dcellnew(1, 1);
		const long nloc=P(aloc, 0)->nloc;
		dmat *NW=P(fit->NW, 0)=dnew(nloc, 3);
		const real scl=1./nloc;
		const real scl2=scl*2./cfg->D;
		const real *locx=P(aloc, 0)->locx;
		const real *locy=P(aloc, 0)->locy;
		for(long iloc=0; iloc<nloc; iloc++){
			/*No piston/tip/tilt on the DM. */
			P(NW, iloc, 0)=scl;/*piston; */
			P(NW, iloc, 1)=scl2*locx[iloc];/*tip */
			P(NW, iloc, 2)=scl2*locy[iloc];/*tilt */
		}
	}
	if(cfg->slave){
		fit->actcpl=act_coupling(fit->HA, cfg->W1);
		fit->actslave=slaving(aloc, fit->actcpl, cfg->stuck_fit?cfg->actstuck:NULL, cfg->actfloat,
			0.1, 1./cfg->floc->nloc, 1);
	}
	return fit;
}
/**
   Free the fitting made by moaofit_new().

   @param[in] fit The fitting. Can be NULL.
*/
void moaofit_free(moaofit_t *fit){
	if(!fit) return;
	dspcellfree(fit->HA);
	dcellfree(fit->NW);
	dcellfree(fit->actcpl);
	dspcellfree(fit->actslave);
	free(fit);
}
/**
   Right hand side of the fitting: xout+=alpha*HA'*W*opd.

   @param[in,out] xout The DM commands (1x1), accumulated into. Allocated if NULL.
   @param[in] fit The fitting.
   @param[in] opd The OPD (m) on floc to fit.
   @param[in] alpha Scaling factor.
*/
void moaofit_rhs(dcell **xout, const moaofit_t *fit, const dmat *opd, real alpha){
	if(!fit||!opd||NX(opd)!=fit->cfg.floc->nloc){
		error("Invalid input: opd should have %ld points\n", fit?fit->cfg.floc->nloc:0);
	}
	dcell *xp=dcellnew(1, 1);
	P(xp, 0)=ddup(opd);
	mkw_apply(xp, fit->cfg.W0, fit->cfg.W1, NULL);
	dcellmm(xout, fit->HA, xp, "tn", alpha);
	dcellfree(xp);
}
/**
   Left hand side of the fitting, xout+=alpha*(HA'*W*HA+NW*NW'+actslave)*xin. A
   cgfun_t with A the moaofit_t.

   @param[in,out] xout The output, accumulated into. Allocated if NULL.
   @param[in] A The moaofit_t.
   @param[in] xin The DM commands (1x1).
   @param[in] alpha Scaling factor.
*/
void moaofit_lhs(dcell **xout, const void *A, const dcell *xin, real alpha){
	const moaofit_t *fit=(const moaofit_t *)A;
	dcell *xp=NULL;
	dcellmm(&xp, fit->HA, xin, "nn", 1.);
	mkw_apply(xp, fit->cfg.W0, fit->cfg.W1, NULL);
	dcellmm(xout, fit->HA, xp, "tn", alpha);
	dcellfree(xp);xp=NULL;
	dcellmm(&xp, fit->NW, xin, "tn", 1);
	dcellmm(xout, fit->NW, xp, "nn", alpha);
	dcellfree(xp);
	dcellmm(xout, fit->actslave, xin, "nn", alpha);
}
/**
   Fit the DM to the OPD with CG (cfg.maxit iterations, warm restart from the
   input with cfg.cgwarm) and clip the commands to cfg.stroke.

   @param[in,out] a The DM commands. Allocated if NULL. Used as the first guess with cfg.cgwarm.
   @param[in] fit The fitting.
   @param[in] opd The OPD (m) on floc to fit.
   @return The number of clipped actuators.
*/
int moaofit_solve(dmat **a, const moaofit_t *fit, const dmat *opd){
	dcell *rhs=NULL;
	moaofit_rhs(&rhs, fit, opd, 1);
	dcell *ac=dcellnew(1, 1);
	if(!*a) *a=dnew(P(fit->cfg.aloc, 0)->nloc, 1);
	P(ac, 0)=*a;
	pcg(&ac, moaofit_lhs, fit, NULL, NULL, rhs, fit->cfg.cgwarm, fit->cfg.maxit);
	int nclip=0;
	if(fit->cfg.stroke>0&&isfinite(fit->cfg.stroke)){
		nclip=dclip(*a, -fit->cfg.stroke, fit->cfg.stroke);
	}
	P(ac, 0)=NULL;
	dcellfree(ac);
	dcellfree(rhs);
	return nclip;
}
/**
   Fit the DM in each direction to the OPD of the layers minus the common DMs
   ray traced in that direction (moaofit_solve()), as gpu_moaofit_solve() does.

   @param[in,out] a The DM commands of each direction (ndir x 1). Allocated if NULL.
   @param[in] fit The fitting.
   @param[in] xloc The grid of each layer (with its height in ht).
   @param[in] x The OPD (m) of each layer.
   @param[in] aloc The grid of each common DM (with its height in ht). May be NULL.
   @param[in] ac The commands of the common DMs. May be NULL.
   @param[in] thetax The direction (radian) along x of each MOAO DM.
   @param[in] thetay The direction (radian) along y of each MOAO DM.
   @param[in] hs The range (m) of each direction (inf for a natural star).
*/
void moaofit_solve_dirs(dcell **a, const moaofit_t *fit, const loccell *xloc, const dcell *x,
	const loccell *aloc, const dcell *ac, const dmat *thetax, const dmat *thetay, const dmat *hs){
	if(!a||!fit||!xloc||!x||NX(x)!=NX(xloc)||!thetax||!thetay||!hs
		||PN(thetay)!=PN(thetax)||PN(hs)!=PN(thetax)||(ac&&(!aloc||NX(ac)!=NX(aloc)))){
		error("Invalid input: xloc and x, thetax, thetay, and hs (the same length), aloc for ac are required\n");
	}
	const long ndir=PN(thetax);
	const loc_t *floc=fit->cfg.floc;
	if(!*a) *a=dcellnew(ndir, 1);
	dmat *opd=dnew(floc->nloc, 1);
	for(long idir=0; idir<ndir; idir++){
		dzero(opd);
		for(long ips=0; ips<NX(xloc); ips++){
			prop(ADDR((propdata_t){.locin=P(xloc, ips), .phiin=P(P(x, ips)), .locout=floc, .phiout=P(opd), .alpha=1,
				.hs=P(hs, idir), .thetax=P(thetax, idir), .thetay=P(thetay, idir)}));
		}
		for(long idm=0; ac&&idm<NX(ac); idm++){
			if(!P(ac, idm)) continue;
			prop(ADDR((propdata_t){.locin=P(aloc, idm), .phiin=P(P(ac, idm)), .locout=floc, .phiout=P(opd), .alpha=-1,
				.hs=P(hs, idir), .thetax=P(thetax, idir), .thetay=P(thetay, idir)}));
		}
		moaofit_solve(&P(*a, idir), fit, opd);
	}
	dfree(opd);
}
