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
#include "recon_utils.h"
#include "recon.h"
#include "ahst.h"
#include "sim.h"

/**
 * \file recon_utils.h
   Reusable utilities for wavefront reconstruction and DM fitting, supporting recon.c
*/

/**
   Compute and save PSF reconstruction telemetry.  For pseudo open loop
   estimations, like high order loop, we add opdr to, and subtract dmpsol from
   the OPD.  For closed loop estimations, like ahst low order or lsr, we add
   dmerr_lo, and dmerr to the OPD.

   @param[in,out] simu The simulation struct. simu->ecov is accumulated into.
   @param[in] opdr Tomography output (pseudo open loop estimate) on xloc. May be NULL.
   @param[in] dmpsol DM commands used for pseudo open loop gradients. May be NULL.
   @param[in] dmerr High order closed loop DM error signal. May be NULL.
   @param[in] dmerr_lo Low order closed loop error signal (NGS modes). May be NULL.
*/
void psfr_calc(sim_t* simu, dcell* opdr, dcell* dmpsol, dcell* dmerr, dcell* dmerr_lo){
	const parms_t* parms=simu->parms;
	recon_t* recon=simu->recon;
	/* The tomography estimates, opdr is pseudo open loop estimates. We need to
	   subtract the constribution of the added DM command to form closed loop
	   estimates.
	*/
	dcell* dmtmp=NULL;
	if(opdr&&parms->dbg.useopdr){
	/* The original formulation using Hx*x-Ha*a.  Changed from ploc to plocs
	   on July 18, 2011. Ploc is too low sampled. Make sure the sampling of
	   plocs is not too big.  Deprecated. Use dm space instead.
	*/
		if(dmpsol){/*Pseudo OL estimates */
			if(parms->recon.split==SPLIT_AHST){
			/* We will remove NGS modes from dmlast which is in NULL modes of
			   tomography reconstructor (is this 100% true)?  SHould we remove NGS
			   modes from final OPD, xx, instead?*/
				dcell* tmp=dcelldup(dmpsol);/*The DM command used for high order. */
				ngsmod_remove(simu, tmp);/*remove NGS modes as we do in ahst. */
				dcelladd(&dmtmp, 1, tmp, -1);
				dcellfree(tmp);
			} else{
				dcelladd(&dmtmp, 1, dmpsol, -1);
			}
		}

		loc_t* locs=simu->aper->locs;
		dmat* xx=dnew(locs->nloc, 1);
		for(int ievl=0; ievl<parms->evl.nevl; ievl++){
			real hs=P(parms->evl.hs, ievl);
			if(P(parms->evl.psfr, ievl)){
				dzero(xx);
				if(opdr){
					const int npsr=recon->npsr;
					/*First compute residual opd: Hx*x-Ha*a*/
					for(int ips=0; ips<npsr; ips++){
						propdata_t propdata={.phiin=P(P(opdr, ips)), .locout=locs, .phiout=P(xx), .alpha=1, .hs=hs, .thetax=P(parms->evl.thetax, ievl), .thetay=P(parms->evl.thetay, ievl)};
						if(parms->tomo.square){/*square xloc */
							propdata.mapin=P(recon->xmap, ips);
						} else{
							propdata.locin=P(recon->xloc, ips);
						}
						prop(&propdata);
					}
				}
				if(dmtmp){
					for(int idm=0; idm<parms->ndm; idm++){
						prop(ADDR((propdata_t){.locin=P(recon->aloc, idm), .phiin=P(P(dmtmp, idm)), .locout=locs,
							.phiout=P(xx), .alpha=1, .hs=hs, .thetax=P(parms->evl.thetax, ievl), .thetay=P(parms->evl.thetay, ievl)}));
					}
				}
				dmm(&P(simu->ecov, ievl), 1, xx, xx, "nt", 1);
				if(parms->dbg.ecovxx){
					zfarr_push(simu->save->ecovxx[ievl], simu->reconisim, xx);
				}
			}/*if psfr[ievl] */
		}/*ievl */
		dfree(xx);
	} else{/*Do Ha in postproc, so just do a. */
		if(dmerr){/*high order closed loop estimates. (lsr)*/
			dcelladd(&dmtmp, 1, dmerr, 1);
		}
		if(dmerr_lo){/*In AHST, dmerr_lo is CL Estimation.*/
			addlow2dm(&dmtmp, parms, recon, dmerr_lo, 1);
		}
		dcellmm(&simu->ecov, dmtmp, dmtmp, "nt", 1);
	}
	dcellfree(dmtmp);
}


/**
   Prepare arrays for cn2 estimation. Multiple pairs can be used to do Cn2
   Estimation. The result will be an average of them.

   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
   @return The Cn2 estimation struct, or NULL if cn2est_new() returns NULL. Newly allocated; the caller frees it with cn2est_free().
*/
cn2est_t* cn2est_prepare(const parms_t* parms, const powfs_t* powfs){
	dmat* pair=parms->cn2.pair;
	int npair=(int)(NX(pair)*NY(pair));
	int ipowfs=-1;
	for(int ind=0; ind<npair; ind++){
		int iwfs=(int)P(pair, ind);
		if(ipowfs==-1){
			ipowfs=parms->wfs[iwfs].powfs;
		} else if(ipowfs!=parms->wfs[iwfs].powfs){
			error("All wfs in parms->cn2.pair do not belong to the same powfs\n");
		}
	}
	dmat* wfstheta=dnew(parms->nwfs, 2);
	dmat* ptheta=wfstheta/*PDMAT*/;
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		P(ptheta, iwfs, 0)=parms->wfs[iwfs].thetax;
		P(ptheta, iwfs, 1)=parms->wfs[iwfs].thetay;
	}
	dmat* ht=0;
	if(parms->cn2.keepht){
		ht=dnew(parms->atmr.nps, 1);
		for(int iht=0; iht<NX(ht); iht++){
			P(ht, iht)=P(parms->atmr.ht, iht);
		}
	} else{
		int nht=parms->cn2.nhtomo;
		ht=dnew(nht, 1);
		real dht=parms->cn2.hmax/(real)(nht-1);
		if(dht<=0) error("Invalid hmax or nhtomo\n");
		for(int iht=0; iht<nht; iht++){
			P(ht, iht)=dht*iht;
		}
	}
	dmat* hs=dnew(parms->nwfs, 1);
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		P(hs, iwfs)=parms->wfs[iwfs].hs;
	}
	cn2est_t* cn2est=cn2est_new(pair, wfstheta, powfs[ipowfs].saloc, powfs[ipowfs].saamax, parms->cn2.saat,
		hs, ht, parms->cn2.keepht, parms->atmr.L0);
	dfree(hs);
	dfree(wfstheta);
	if(cn2est){
		cn2est->os=dnew(NX(ht), 1);
		if(!parms->cn2.keepht){
			/*preserve the number of over sampled layers. */
			int osc=0;
			for(int ips=0; ips<parms->atmr.nps; ips++){
				if(P(parms->atmr.os, ips)>1){
					osc++;
					if(P(parms->atmr.os, ips)!=2){
						error("os is not 2. adept this code to it.\n");
					}
				}
			}
			for(int iht=0; iht<NX(ht); iht++){
				if(iht<osc){
					P(cn2est->os, iht)=2;
				} else{
					P(cn2est->os, iht)=1;
				}
			}
		} else{
			for(int iht=0; iht<NX(ht); iht++){
				P(cn2est->os, iht)=P(parms->atmr.os, iht);
			}
		}
		if(parms->cn2.verbose){
			cn2est->dmht=dnew(parms->ndm, 1);
			for(int idm=0; idm<parms->ndm; idm++){
				P(cn2est->dmht, idm)=parms->dm[idm].ht;
			}
		}
		if(parms->save.setup>1){
			writebin(cn2est->overlapi, "cn2_overlapi");
			writebin(cn2est->iPnk, "cn2_iPnk");
			writebin(cn2est->Pnk, "cn2_Pnk");
			writebin(cn2est->ht, "cn2_ht");
			writebin(cn2est->wtconvert, "cn2_wtconvert");
		}
	}
	dfree(ht);
	return cn2est;
}
/**
   Implemented mechanism to move height of layers. Not yet implemented: errors out.

   @param[in,out] recon The reconstruction struct. Unused.
*/
static void cn2est_moveht(recon_t* recon){
	(void)recon;
	/*cn2est_t *cn2est=recon->cn2est; */
	/*
	  Implemented mechanism to move height of layers. Need to redo HXF, GX, etc.
	*/
	error("moveht not yet implemented");
}

/**
   Wrapper of Cn2 Estimation operations in recon.c. Pushes the gradients and
   estimates the Cn2 profile every cn2.step steps, and optionally updates the
   tomography weights.

   @param[in,out] cn2res Saved results. cn2res[0] holds r0 and cn2res[1] holds the layer weights, one column per estimation. May be NULL.
   @param[in,out] icn2 Number of estimations saved in cn2res (per seed).
   @param[in,out] recon The reconstruction struct. recon->wt, r0, and L0 are updated if cn2.tomo is set.
   @param[in] parms The parameter struct.
   @param[in] grad The WFS gradients.
   @param[in,out] tomo_update Set to 1 if the tomography needs to be updated (kept if already set).
*/
void cn2est_isim(dcell* cn2res, int *icn2, recon_t* recon, const parms_t* parms, const dcell* grad, int* tomo_update){
	cn2est_t* cn2est=recon->cn2est;
	cn2est_push(cn2est, grad);
	if(cn2est->count%parms->cn2.step==0){
		int nset=cn2est->count/parms->cn2.step;
		cn2est_est(cn2est, parms->cn2.verbose);/*do the CN2 estimation */
		if(cn2res && *icn2<NX(P(cn2res, 0))){
			P(P(cn2res, 0), *icn2)=cn2est->r0m;
			memcpy(PCOL(P(cn2res, 1), *icn2), P(P(cn2est->wtrecon, 0)),
				NX(cn2est->htrecon)*sizeof(real));
		}
		(*icn2)++;
		if(parms->cn2.tomo&&!(cn2est->r0m>0)){
			warning("cn2est: no valid estimate; the tomography is not updated.\n");
		}else if(parms->cn2.tomo){
			if(parms->cn2.moveht){
				cn2est_moveht(recon);
			}

			if(parms->cn2.verbose){
				info2("Updating tomography weights\n");
			}
			/*Changes recon parameters. cannot be parallel with tomofit(). */
			/*wtrecon is referenced so should be updated automaticaly. */
			if(P(recon->wt)!=P(P(cn2est->wtrecon, 0))){
				dfree(recon->wt);
				recon->wt=dref(P(cn2est->wtrecon, 0));
			}
			recon->r0=cn2est->r0m;
			recon->L0=cn2est->L0;

			if(!*tomo_update){//2 (NEA update) also updates the cn2 regularization.
				*tomo_update=1;
			}
		}
		if(parms->cn2.reset&&(nset%parms->cn2.reset)==0){//after r0m is used.
			cn2est_reset(cn2est);
		}
	}
}
