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
 * \file ahst.h
   Contains functions to setup NGS modes and reconstructor
   using AHST for one or more DMs.  Use parms->wfsr instead of parms->wfs for wfs
   information, which hands GLAO mode correctly.

   Notice that update of this file may require GPU code update accordingly
*/

/*
  The NGS modes themselves (geometry, cross coupling, modes on the DM grids and
  the science OPD, and their reconstructor) are in aos/ngsmod.c.
  2010-07-23: Added tikholnov regularization to Wa.
*/
#include "ahst.h"
#include "utils.h"

/**
   AHST parameters that are related to the geometry only, and
   will not be updated when estimated WFS measurement noise changes.

   The low order (NGS) modes are tip/tilt, plus, when the high order WFS are
   LGS (finite range): the three plate scale modes (indps) for multiple DMs and
   evaluation directions, focus (indfocus) when there is a non-LGS WFS with
   order>1, and astigmatism (indastig) for LTAO with multiple high order WFS.
   It computes the modal cross coupling in the science field (MCCP, MCC, IMCC),
   the modes on the DM grids (Modes), the mode to NGS gradient interaction
   matrix (GM), and the projectors (Pngs, Pngs2) and biases (Mbias) used to
   remove the NGS modes from the LGS DM commands according to tomo.ahst_wt.

   @param[in] parms Simulation parameters.
   @param[in,out] recon Reconstructor. recon->ngsmod is allocated and set up.
   @param[in] aper Aperture of science evaluation.
*/
void ngsmod_prep(const parms_t* parms, recon_t* recon, const aper_t* aper){
	if(recon->ngsmod){
		warning("Should only be called once\n");
		return;
	}
	const int ndm=parms->ndm;
	if(ndm>1&&fabs(parms->dm[0].ht)>1000){
		error("Unsupported configuration. First DM is not on ground\n");
	}
	int nffngs=0;
	real hs=NAN;
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		if(!parms->powfs[ipowfs].llt && parms->powfs[ipowfs].order>1){
			nffngs++;
		}
		if(parms->powfs[ipowfs].lo||parms->powfs[ipowfs].skip) continue;
		if(isnan(hs)){
			hs=parms->powfs[ipowfs].hs;
		} else{
			if(!isinf(hs)||!isinf(parms->powfs[ipowfs].hs)){
				if(fabs(hs-parms->powfs[ipowfs].hs)>1000){
					//High order GS at different altitude.
					hs=INFINITY; break;
				}
			}
		}
	}
	if(isnan(hs)){
		hs=90e3;
	}
	ngsmod_cfg_t ncfg={.hs=hs, .hdm=ndm>1?parms->dm[ndm-1].ht:0, .fcp=aper->fcp, .ahst_focus=parms->tomo.ahst_focus};
	if(!isinf(hs)){	//LGS WFS.
		ncfg.ps=(ndm>1&&parms->evl.nevl>1);//Plate scale mode for multi-dm with fov
		ncfg.focus=(nffngs>0);//Enable focus blending between LGS and NGS.
		ncfg.astig=(!ncfg.ps&&ncfg.focus&&parms->nhiwfs>1);//Astigmatism for LTAO
	}
	ngsmod_t* ngsmod=recon->ngsmod=ngsmod_new(&ncfg);//hdm is the upper DM
	info("Low order modes: nmod=%d, mffocus=%d, ahst_focus=%d, indps=%d, indfocus=%d, indastig=%d\n",
		ngsmod->nmod, parms->sim.mffocus, parms->tomo.ahst_focus, ngsmod->indps, ngsmod->indfocus, ngsmod->indastig);
	/*modal cross coupling matrix along science for performance evaluation. */
	ngsmod->MCCP=ngsmod_mcc(ngsmod, aper->locs, aper->amp, aper->mcc, parms->evl.thetax, parms->evl.thetay);//for all directions, including zero weight ones (clemp)
	if(NX(ngsmod->MCCP)==1){
		ngsmod->MCC=dref(P(ngsmod->MCCP,0));
	} else{
		ngsmod->MCC=NULL;
		for(int ievl=0; ievl<parms->evl.nevl; ievl++){
			dadd(&ngsmod->MCC, 1, P(ngsmod->MCCP,ievl), P(parms->evl.wt,ievl));
		}
	}
	dmat* MCCl=dchol(ngsmod->MCC);
	ngsmod->MCCu=dtrans(MCCl); dfree(MCCl);//convert mode to meter
	if(parms->save.setup){
		writebin(recon->ngsmod->MCC, "ahst_MCC");
	}
	ngsmod->IMCC=dinvspd(ngsmod->MCC);
	dmat* MCC=ngsmod->MCC;
	ngsmod->IMCC_TT=dnew(2, 2);
	P(ngsmod->IMCC_TT,0)=P(MCC, 0, 0);
	P(ngsmod->IMCC_TT,1)=P(MCC, 1, 0);
	P(ngsmod->IMCC_TT,2)=P(MCC, 0, 1);
	P(ngsmod->IMCC_TT,3)=P(MCC, 1, 1);
	dinvspd_inplace(ngsmod->IMCC_TT);
	if(ngsmod->indfocus){
		ngsmod->IMCC_F=dnew(ngsmod->nmod, ngsmod->nmod);
		const int indfocus=ngsmod->indfocus;
		P(ngsmod->IMCC_F, indfocus, indfocus)=1./P(ngsmod->MCC, indfocus, indfocus);
	}
	/*the ngsmodes defined on the DM.*/
	ngsmod->Modes=ngsmod_mode(ngsmod, recon->aloc);
	if(parms->recon.modal){
		dcell *tmp=ngsmod->Modes; ngsmod->Modes=NULL;
		dcellmm(&ngsmod->Modes, recon->amodpinv, tmp, "nn", 1);
		dcellfree(tmp);
	}
	if(recon->actstuck&&!parms->recon.modal&&parms->dbg.recon_stuck){
		warning("Apply stuck actuators to ngs modes\n");
		act_zero(recon->aloc, recon->ngsmod->Modes, recon->actstuck);
	}
	/*
	  ngsmod to NGS gradient interaction matrix. In modal control, the Modes are
	  defined in actuator space, but GA is in modal space for skip==0 WFS.
	*/
	if(parms->recon.split==SPLIT_AHST&&!parms->tomo.ahst_idealngs&&parms->ntipowfs){
		ngsmod->GM=dcellnew(parms->nwfsr, 1);
		for(int iwfs=0; iwfs<parms->nwfsr; iwfs++){
			int ipowfs=parms->wfsr[iwfs].powfs;
			if(parms->powfs[ipowfs].skip!=3
				&&(parms->powfs[ipowfs].lo||(parms->recon.split && !parms->powfs[ipowfs].trs))){
				for(int idm=0; idm<parms->ndm; idm++){
					dcellmm(&P(ngsmod->GM, iwfs), P(recon->GAlo, iwfs, idm), P(ngsmod->Modes, idm), "nn", 1);
				}
			}
		}
		info2("Low order control includes WFS");
		for(int iwfs=0; iwfs<parms->nwfsr; iwfs++){
			if(P(ngsmod->GM, iwfs)) info2(" %d", iwfs);
		}
		info2("\n");
	}
	/**
	   To Decouple LGS reconstruction from ngsmodes.

	   parms->tomo.ahst_wt control NGS modes removal from LGS DM commands
	   if ahst_wt==1: Rngs*GA*dmerr is zero
	   if ahst_wt==2: Doesn't perturb NGS modes in science direction. Retired. use ahst_wt==3 instead.
	   if ahst_wt==3: Identity weighting.
	   if ahst_wt==4: if ndm=2. Move all 2nd order modes from upper DM to ground DM. if ndm==1, remove 2nd order modes.

	   ahst_wt==1 is different from others as it considers aliasing errors of the NGS WFS.
	   ahst_wt==2 or 3 is virtually identical. ahst_wt=2 is retired as of 12/11/2024 since it is similar to 3 and never used.
	*/
	dcell *wts=NULL;
	if(!parms->recon.modal && parms->tomo.ahst_wt>1){
		wts=dcellnew(parms->ndm, 1);
		for(int idm=0; idm<parms->ndm; idm++){
			loc_t *aloc=P(recon->aloc, idm);
			long nloc=aloc->nloc;
			dmat *wt=P(wts,idm)=dnew(nloc, 1);
			real r2max=pow(parms->aper.d*0.5, 2);
			for(long i=0; i<PN(wt); i++){
				real r2=aloc->locx[i]*aloc->locx[i]+aloc->locy[i]*aloc->locy[i];
				P(wt, i)=r2<r2max?1:0;
			}
		}
	}
	if(parms->tomo.ahst_wt>1){/*Identity weighting. */
		ngsmod->Pngs=dcellpinv(ngsmod->Modes, wts);
	}
	if(parms->tomo.ahst_wt==4){
		/*Remove 2nd order modes from the upper DM and place on ground DM with a scaling factor
			which is handled by scaling the aperture D. This method works for more than 2 DMs.*/
		ngsmod->Modes2=dcellnew(parms->ndm, parms->ndm);
		for(int idm=0; idm<parms->ndm; idm++){
			real ht=parms->dm[idm].ht;
			real sc=1.-ht/ngsmod->hs;
			P(ngsmod->Modes2, idm, idm)=zernike(P(recon->aloc, idm), -parms->aper.d*sc, 0, ngsmod->nmod==2?1:2, 0);
			if(NY(P(ngsmod->Modes2, idm, idm))>ngsmod->nmod+1){//Modes2 include piston as an additional term
				dresize(P(ngsmod->Modes2, idm, idm), NX(P(ngsmod->Modes2, idm, idm)), ngsmod->nmod+1);
			}
		}
		if(parms->recon.modal){
			dcell *tmp=ngsmod->Modes2; ngsmod->Modes2=NULL;
			dcellmm(&ngsmod->Modes2, recon->amodpinv, tmp, "nn", 1);
			dcellfree(tmp);
		}
		ngsmod->Pngs2=dcellpinv(ngsmod->Modes2, wts);
	}
	if(parms->tomo.ahst_wt!=4){
		ngsmod->Mbias=lnew(ngsmod->nmod, 1);
		if(ngsmod->indfocus && parms->sim.lpfocus<1){//LGS focus is not ignored
			P(ngsmod->Mbias, ngsmod->indfocus)=1;
		}
		if(ngsmod->indastig) {
			P(ngsmod->Mbias, ngsmod->indastig)=1;
			P(ngsmod->Mbias, ngsmod->indastig+1)=1;
		}
		//lshow(ngsmod->Mbias, "Mbias");
		if(lsum(ngsmod->Mbias)==0){
			lfree(ngsmod->Mbias);
		}
	}
	dcellfree(wts);
	if(parms->save.setup){
		writebin(ngsmod->Modes, "ahst_Modes");
		writebin(ngsmod->GM, "ahst_GM");
		if(ngsmod->Pngs) writebin(ngsmod->Pngs, "ahst_Pngs_wt%d", parms->tomo.ahst_wt);
		if(ngsmod->Pngs2) writebin(ngsmod->Pngs2, "ahst_Pngs2_wt%d", parms->tomo.ahst_wt);
		if(ngsmod->Modes2) writebin(ngsmod->Modes2, "ahst_Modes2");
	}
}
/**
   setup NGS modes reconstructor in ahst mode.

    When tomo.ahst_wt=1:

	\f$ Rngs=GM^\dagger=(GM'*W_N*GM)^{-1}*GM'*W_N \f$  where W_N is recon->saneai
	\f$ M^\dagger=Rngs*GA \f$ #reconstruct mode from NGS measurements equals to original mode
	\f$ Pngs=M*M^\dagger=M*Rngs*GA \f$ satisfies Rngs*GA*Pngs=Rngs*GA
	In other words, \f$ M^\dagger=(M^T W_G M)^{-1}*M^T W_G with W_G=(GA^T*W_N*GA) \f$

	Projector has the properties: \f$ M*Pngs*(1-M*Pngs)=0 \f$

   @param[in] parms Simulation parameters.
   @param[in,out] recon Reconstructor. recon->ngsmod->Rngs (and Pngs if tomo.ahst_wt==1) are updated.
*/
void ngsmod_setup(const parms_t* parms, recon_t* recon){
	ngsmod_t* ngsmod=recon->ngsmod;
	if(parms->recon.split==SPLIT_AHST&&!parms->tomo.ahst_idealngs&&parms->ntipowfs){
		cellfree(ngsmod->Rngs);
		ngsmod->Rngs=dccellnew(2, 1);
		P(ngsmod->Rngs,0)=ngsmod_inv_gm(ngsmod->GM, recon->saneai, NULL, ngsmod, 0);

		if(parms->sim.dtrat_lo!=parms->sim.dtrat_lofast){
			//Reconstructor for the faster loop in Multi-rate control
			int nwfsr=parms->nwfsr;
			lmat* wfsmask=lnew(nwfsr, 1);
			for(int iwfsr=0; iwfsr<nwfsr; iwfsr++){
				int ipowfs=parms->wfsr[iwfsr].powfs;
				if(parms->powfs[ipowfs].dtrat==parms->sim.dtrat_lofast&&P(ngsmod->GM, iwfsr)){
					P(wfsmask, iwfsr)=1;
				}
			}
			P(ngsmod->Rngs,1)=ngsmod_inv_gm(ngsmod->GM, recon->saneai, wfsmask, ngsmod, &ngsmod->modvalid);
			lfree(wfsmask);
		}
	}
	if(parms->tomo.ahst_wt==1){
		dcellzero(ngsmod->Pngs);
		dcellmm((cell **)&ngsmod->Pngs, P(ngsmod->Rngs, 0), recon->GAlo, "nn", 1);
	}
	if(parms->save.setup){
		writebin(ngsmod->Rngs, "ahst_Rngs");
		if(ngsmod->Pngs) writebin(ngsmod->Pngs, "ahst_Pngs_wt%d", parms->tomo.ahst_wt);
	}
}
/**
   Split NGS mode error from dmerr

   @param[out] Merr NGS mode error. Allocated if NULL.
   @param[in] simu Simulation data.
   @param[in,out] dmerr DM error signal. NGS modes are removed in place.
*/
void ngsmod_split(dcell **Merr, sim_t *simu, dcell *dmerr){
	const ngsmod_t *ngsmod=simu->recon->ngsmod;
	dcellzero(*Merr);
	dcellmm(Merr, simu->recon->ngsmod->Pngs, dmerr, "nn", 1);
	dcellmm(&dmerr, ngsmod->Modes, *Merr, "nn", -1);
}
/**
   remove NGS modes from LGS DM commands. \todo handle 3 DM case.

   @param[in,out] simu Simulation data. The intermediate NGS mode vectors are updated.
   @param[in,out] dmerr LGS DM error signal. NGS modes are removed in place.
*/
void ngsmod_remove(sim_t* simu, dcell* dmerr){
	const recon_t* recon=simu->recon;
	const parms_t* parms=simu->parms;
	const ngsmod_t* ngsmod=recon->ngsmod;
	if(!dmerr||!ngsmod->Pngs) return;

	if(parms->tomo.ahst_wt==4){//this is equivalent to ahst_wt=1 for 2 dms.
		//simu->Mtmp_lo is 1x1 of nmod. Pngs2 output is ndm x 1 of nmod+1 (includes piston).
		dcell *Mtmp=NULL;
		dcellmm(&Mtmp, ngsmod->Pngs2, dmerr, "nn", 1);
		//if ndm==1, remove all 2nd order modes from ground DM since LGS cannot sense them properly
		//if ndm>1 and ahst_keepfocus=0, remove focus from all DMs. LGS focus is not reliable
		//merge 2nd order modes from upper DMs to ground DM.
		const int nmod2=(int)NX(P(Mtmp, 0));
		const int im0=parms->ndm==1?nmod2:(parms->tomo.ahst_keepfocus?3:4);
		for(int im=im0; im<nmod2; im++){
			P(P(Mtmp, 0), im)=0;
			for(int idm=1; idm<parms->ndm; idm++){
				P(P(Mtmp, 0), im)-=P(P(Mtmp, idm), im);
			}
		}
		dcellmm(&dmerr, ngsmod->Modes2, Mtmp, "nn", -1);//t/t are removed from all dms.
		dcellfree(Mtmp);
	}else{
		dcellzero(simu->Mngs_hi);
		dcellmm(&simu->Mngs_hi, ngsmod->Pngs, dmerr, "nn", 1);
		if(ngsmod->Mbias){
			dcelladd(&simu->Mngs_hi_acc, 1, simu->Mngs_hi, 1);
			simu->Mngs_hi_nacc++;
			for(int imod=0; imod<ngsmod->nmod; imod++){
				if(!P(ngsmod->Mbias, imod)){
					P(P(simu->Mbias, 0), imod)=P(P(simu->Mngs_hi, 0),imod);//remove LGS result
				}//else: remove bias
			}
			dcellmm(&dmerr, ngsmod->Modes, simu->Mbias, "nn", -1);
		}else{
			dcellmm(&dmerr, ngsmod->Modes, simu->Mngs_hi, "nn", -1);
		}
	}
	//dshow(P(simu->Mngs, 0), "Mngs");
}
