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
#include "common.h"
#include "sim.h"
#include "ahst.h"
#include "save.h"
#include "plot_utils.h"
#include "petal_utils.h"
#include "segment_utils.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
/*
   Collection of functions for servo filtering of DM commands.

   Applies hysterisis. Input dmcmd is command to the DM and output dmreal is the
   actual position the DM goes to.
*/

/**
   Send LPF TT to TTM. Use DMTT, DMPTT to take into account possible stuck actuators.

   @param[in] recon Reconstructor.
   @param[in,out] dmcmd DM commands. Tip/tilt is removed and the high pass filtered tip/tilt is put on the ground DM.
   @param[in,out] ttm Tip/tilt mirror command (low pass filtered).
   @param[in] lp Low pass filter gain.
*/
static inline void ttsplit_do(const recon_t* recon, dcell* dmcmd, dmat* ttm, real lp){
#if 1
	int ndm=(int)NX(dmcmd);
	real totaltt[2]={0,0};
	real tt1[2];
	for(int idm=0; idm<ndm; idm++){
		tt1[0]=tt1[1]=0;
		dmulvec(tt1, P(recon->DMPTT,idm), P(P(dmcmd,idm)), 1);
		dmulvec(P(P(dmcmd,idm)), P(recon->DMTT,idm), tt1, -1);
		for(int i=0; i<2; i++){
			totaltt[i]+=tt1[i];
		}
	}
	P(ttm,0)=P(ttm,0)*(1-lp)+lp*totaltt[0];
	P(ttm,1)=P(ttm,1)*(1-lp)+lp*totaltt[1];
	totaltt[0]-=P(ttm,0);
	totaltt[1]-=P(ttm,1);
	//Put HPF'ed to ground DM.
	dmulvec(P(P(dmcmd,0)), P(recon->DMTT,0), totaltt, 1);
#else
	//Only touch ground DM
	real tt1[2]={0,0};
	dmulvec(tt1, P(recon->DMPTT,0), P(P(dmcmd,0)), 1);
	P(ttm,0)=P(ttm,0)*(1-lp)+lp*tt1[0];
	P(ttm,1)=P(ttm,1)*(1-lp)+lp*tt1[1];
	dmulvec(P(P(dmcmd,0)), P(recon->DMTT,0), P(ttm), -1);
#endif
}

/**
   Clip DM commands to the actuator stroke limit with dmclip_stroke().
   @param[in] simu Simulation data.
   @param[in,out] dmcmd DM commands to clip in place.
*/
static inline void clipdm(sim_t* simu, dcell* dmcmd){
	const parms_t* parms=simu->parms;
	if(!dmcmd) return;
	/*
	  clip integrator. This both limits the output and
	  feeds back the clip since we are acting on the integrator directly.
	*/
	if(!parms->sim.dmclip) return;
	for(int idm=0; idm<parms->ndm; idm++){
		long nclip=dmclip_stroke(P(dmcmd, idm), parms->dm[idm].stroke);
		if(simu->reconisim<10) simu->nclip_max=0;
		if(nclip>simu->nclip_max){
			simu->nclip_max=nclip;
			info2("Step %5d DM %d: %ld actuators clipped\n", simu->reconisim, idm, nclip);
		}
	}
}
/**
   Set the command of stuck actuators to their stuck position.
   @param[in] simu Simulation data.
   @param[in,out] dmcmd DM commands to modify in place.
*/
static inline void clipdm_dead(const sim_t* simu, dcell* dmcmd){
	if(!dmcmd) return;
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	if(!recon->actstuck) return;
	for(int idm=0; idm<parms->ndm; idm++){
		if(!P(recon->actstuck,idm)) continue;
		const long nact=P(recon->aloc,idm)->nloc;
		for(long iact=0; iact<nact; iact++){
			real val=P(P(recon->actstuck,idm),iact)*1e-9;
			if(val){
				P(P(dmcmd,idm),iact)=val;
			}
		}
	}
}
/**
   Clip the inter-actuator stroke of DM commands with dmclip_ia().
   @param[in] simu Simulation data.
   @param[in,out] dmcmd DM commands to clip.
*/
static inline void clipdm_ia(const sim_t* simu, dcell* dmcmd){
	if(!dmcmd) return;
	const parms_t* parms=simu->parms;
	if(!parms->sim.dmclipia) return;
	recon_t* recon=simu->recon;
	for(int idm=0; idm<parms->ndm; idm++){
		real iastroke;
		dmat* dm;
		if(parms->dm[idm].strokescale){ //convert dm to voltage
			dm=dinterp1(P(parms->dm[idm].strokescale,0), 0, P(dmcmd,idm), NAN);
			iastroke=parms->dm[idm].iastroke;//voltage.
		} else{
			dm=P(dmcmd,idm);
			iastroke=parms->dm[idm].iastroke*2;//surface to opd
		}
		long count=dmclip_ia(dm, P(recon->aloc, idm), iastroke, recon->actstuck?P(recon->actstuck, idm):NULL);
		if(count>0&&simu->reconisim<10){
			info2("Step %d, DM %d: %ld actuators over ia limit (print will be disabled after 10 steps).\n",
				simu->reconisim, idm, count);
		}
		if(parms->dm[idm].strokescale){//convert back to opd
			dmat* dm2=dinterp1(P(parms->dm[idm].strokescale,1), 0, dm, NAN);
			dcp(&P(dmcmd,idm), dm2);
			dfree(dm); dfree(dm2);
		}
	}
}

/**
   Update DM command for next cycle using info from last cycle (two cycle delay) in closed loop mode 
	for step running at isim:
		reconstructor uses gradients exposure at step isim-1
		dmpsol and dmreal output is for step isim+1
		wfspsol output is for DM shape at step isim. Uses for reconstruction at the next timestep.

   @param[in,out] simu Simulation data.
*/
static void filter_cl(sim_t* simu){
	/*
	  2009-11-02: Moved to the end of isim loop to update
	  for next step.  only need to cache a single dmerrlast
	  now.

	  2009-12-23: Updated low fs to do lead filter/type II

	  2010-01-07: Create an option to merge the last
	  integrator in the hi/lo loop to simulation the actual
	  block diagram. removed dmreal_hi, Mreal_lo;

	  2010-01-08: Changed the filtering scheme by computing
	  dm command for next cycle instead of maintianing last
	  step error information.

	  2010-01-13: Implemented aphi.
	  a(n)=a(n-1)+ep*e(n-2) or
	  a(n)=0.5*(a(n-1)+a(n-2))+ep*e(n-2);
	*/
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	assert(parms->sim.closeloop);
	/*copy dm computed in last cycle. This is used in next cycle (already after perfevl) */
	const int isim=simu->reconisim;
	//dbg("reconisim=%d\n", isim);

	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
	//Record dmpsol for this time step for each powfs before updating it (z^-1).
	//Do not reference the data, even for dtrat==1
		if(!parms->powfs[ipowfs].psol||!parms->powfs[ipowfs].dtrat) continue;
		//Restart after the accumulation is used by calc_gradol() at reconisim+1==k*dtrat, which runs before this.
		real alpha=((isim+1)%parms->powfs[ipowfs].dtrat==0)?0:1;
		dcelladd(&P(simu->wfspsol,ipowfs), alpha, simu->dmpsol, 1./parms->powfs[ipowfs].dtrat);
	}
	/*Do the servo filtering. First simulate a drop frame*/
	int drop=0;
	if(simu->dmerr&&parms->dbg.drop_frame){
		if(parms->dbg.drop_frame>0){
			if((isim+1)%parms->dbg.drop_frame==0){//evenly
				drop=1;
			}
		} else if(parms->dbg.drop_frame<0){//use random draws
			real tmp=randu(simu->misc_rand);
			if(tmp*(-parms->dbg.drop_frame)<1.){
				drop=1;
			}
		}
	}
	dcell* dmerr=0;
	if(drop){
		warning("Drop a frame at step %d\n", isim);
	} else{
		dmerr=simu->dmerr;
	}
	//dmoff, dmint_add, and petal_cmd_add are updated by wfsgrad() and segment_cmd_add by reconstruct(), which may run in parallel.
	pthread_mutex_lock(&simu->dmadd_mutex);
	if(dmerr && simu->dmoff){
		dcelladd(&dmerr, 1, simu->dmoff, 1);
	}
	if(simu->dmint_add){//petal_recon() output
		servo_add(simu->dmint, simu->dmint_add, 1);
		dcellfree(simu->dmint_add);
	}
	petal_cmd_update(simu);//petal_recon() output
	segment_cmd_update(simu);//segment_recon() output
	pthread_mutex_unlock(&simu->dmadd_mutex);
	//always run servo_filter even if dmerr is NULL.
	servo_filter(simu->dmint, dmerr);

	if(simu->Mint_lo && simu->Merr_lo){
		/*Low order in split tomography only. fused integrator*/
		if(servo_filter(simu->Mint_lo, simu->Merr_lo)&&parms->sim.fuseint){
			/*accumulate to the main integrator. Use mpreint to properly account
			 * for type II controler. Gain is already applied.*/
			dcellzero(simu->dmtmp);
			addlow2dm(&simu->dmtmp, parms, recon, simu->Mint_lo->mpreintc, 1);
			servo_add(simu->dmint, simu->dmtmp, 1);
		}
	}
	/*The following are moved from the beginning to the end because the
	  gradients are now from last step.*/
	servo_output(simu->dmint, &simu->dmtmp);
	/*For MVST, the low order command is added before dmpsol so that the
	  pseudo open loop gradients of both LGS and NGS WFS contain the full DM
	  correction, as assumed by the MVST reconstructor (recon_split_lo()
	  subtracts the low order integrator output from the NGS mode estimate).
	  For AHST, the LGS do not sense the NGS modes.*/
	const int lo_in_psol=parms->recon.split==2;
	if(lo_in_psol&&simu->Mint_lo&&!parms->sim.fuseint){
		servo_output(simu->Mint_lo, &simu->Mtmp_lo);
		addlow2dm(&simu->dmtmp, parms, recon, simu->Mtmp_lo, 1);
	}
	//dmpsol should not contain DM NCPA vector, which may not be recovered by reconstruction.
	//for modal reconstruction, it should be before the conversion.
	if(parms->psol){
		dcellcp(&simu->dmpsol, simu->dmtmp);//dmpsol should be before extrapolation
		if(parms->recon.psol&&recon->actstuck&&!parms->recon.modal&&parms->dbg.recon_stuck){
			//zero stuck actuators so that gradpsol still contains gradients caused
			//by stuck actuators, so that MVR can smooth it out.
			act_stuck_cmd(recon->aloc, simu->dmpsol, recon->actstuck);
		}
	}
	if(!lo_in_psol&&simu->Mint_lo&&!parms->sim.fuseint){
		servo_output(simu->Mint_lo, &simu->Mtmp_lo);
		addlow2dm(&simu->dmtmp, parms, recon, simu->Mtmp_lo, 1);
	}
}
/**
   Post process the DM commands: convert to zonal space, apply tip/tilt split, focus offloading, dithering, NCPA,
   clipping, and hysteresis to obtain simu->dmreal.

   @param[in,out] simu Simulation data.
*/
static void postproc_dm(sim_t* simu){
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	const int isim=simu->reconisim;
	if(parms->recon.modal){//convert to zonal space
		dcellzero(simu->dmcmd);
		dcellmm(&simu->dmcmd, simu->recon->amod, simu->dmtmp, "nn", 1);
	}else if(simu->recon->actextrap && !parms->recon.psol){
		//Extrapolate to edge actuators in LSR
		dcellzero(simu->dmcmd);
		dcellmm(&simu->dmcmd, simu->recon->actextrap, simu->dmtmp, "nn", 1);
	} else {
		dcellcp(&simu->dmcmd, simu->dmtmp);
	}
	//always in zonal space following this.
	if(simu->ttmreal){
		ttsplit_do(recon, simu->dmcmd, simu->ttmreal, parms->sim.lpttm);
	}
	if(parms->sim.focus2tel&&isim%parms->sim.dtrat_hi==0){//offloading DM focus mode to telescope.
		dcellcp(&simu->telfocusreal, simu->telfocusint);
		dcellmm(&simu->telfocusint, recon->RFdm, simu->dmcmd, "nn", parms->sim.epfocus2tel);
	}
	if(recon->dither_m){
		//Change phase in dither_amp_calc if phase of dithering is changed
		//this is for step isim+1
		//2023-05-20: bias by pi/2 so that it works with npoint==2
		real anglei=M_PI*0.5+((isim+1)/recon->dither_dtrat)*(2*M_PI/recon->dither_npoint);
		dcelladd(&simu->dmcmd, 1, recon->dither_m, sin(anglei));
	}

	if(parms->ncpa.preload==1&&recon->dm_ncpa){
		info_once("Add NCPA after integrator\n");
		dcelladd(&simu->dmcmd, 1, recon->dm_ncpa, 1);
	}

	if(parms->dbg.dmoff){
		info_once("Add injected DM offset vector\n");
		int icol=(isim+1)%NY(parms->dbg.dmoff);
		for(int idm=0; idm<parms->ndm; idm++){
			dadd(&P(simu->dmcmd,idm), 1, P(parms->dbg.dmoff, idm, icol), 1);
		}
	}
	//Need to clip
	if(!parms->recon.modal&&(parms->sim.dmclip||parms->sim.dmclipia||recon->actstuck)){
		int feedback=parms->sim.closeloop && ((parms->sim.dmclip||parms->sim.dmclipia)||(recon->actstuck&&parms->dbg.recon_stuck));
		if(feedback){
			dcellcp(&simu->dmtmp2, simu->dmcmd);
		}
		if(parms->sim.dmclip) clipdm(simu, simu->dmcmd);
		if(parms->sim.dmclipia) clipdm_ia(simu, simu->dmcmd);
		if(recon->actstuck&&parms->dbg.recon_stuck) clipdm_dead(simu, simu->dmcmd);
		if(feedback){
			dcelladd(&simu->dmtmp2, 1, simu->dmcmd, -1); //find what is clipped
			servo_add(simu->dmint, simu->dmtmp2, -1);//remove from integrator (anti wind up)
			if(parms->psol) dcelladd(&simu->dmpsol, 1, simu->dmtmp2, -1);//remove from dmpsol.
		}
		if(recon->actstuck&&!parms->dbg.recon_stuck) clipdm_dead(simu, simu->dmcmd);
	}
	/*This is after the integrator output and clipping*/
	if(simu->dmhist){
		for(int idm=0; idm<parms->ndm; idm++){
			if(P(simu->dmhist,idm)){
				dhistfill(&P(simu->dmhist,idm), P(simu->dmcmd,idm), 0,
					parms->dm[idm].histbin, parms->dm[idm].histn);
			}
		}
	}

	if(recon->moao&&!parms->gpu.moao){
		if(simu->dm_wfs){
			const int nwfs=parms->nwfs;
			for(int iwfs=0; iwfs<nwfs; iwfs++){
				int ipowfs=parms->wfs[iwfs].powfs;
				int imoao=parms->powfs[ipowfs].moao;
				if(imoao<0) continue;
				real g=parms->moao[imoao].gdm;
				dadd(&P(simu->dm_wfs, iwfs, 0), 1-g, P(simu->dm_wfs, iwfs, 1) , g);
			}
		}
		if(simu->dm_evl){
			const int nevl=parms->evl.nevl;
			int imoao=parms->evl.moao;
			real g=parms->moao[imoao].gdm;
			for(int ievl=0; ievl<nevl; ievl++){
				dadd(&P(simu->dm_evl, ievl, 0), 1-g, P(simu->dm_evl, ievl, 1), g);
			}
		}
	}
	/*hysteresis. */
	if(simu->hyst){
		hyst_dcell(simu->hyst, simu->dmreal, simu->dmcmd);
	} else{
		dcellcp(&simu->dmreal, simu->dmcmd);
	}
}
/**
   Servo filter for FSM commands.

   Optionally average the FSM error of the WFS of a powfs (commonfsm). For each
   WFS, output the integrator to fsmcmd before updating it with this step's
   error for the correct delay. For LGS with a common LLT FSM (llt.fcfsm>0),
   offload the average FSM command to the LLT FSM (ltpm) by frequency split or
   an integrator, depending on llt.epfsm. Then inject the tip/tilt dithering
   signal for the next step and apply the FSM dynamics (sho_step) to get
   fsmreal. simu->fsmerr is reset to NULL.

   @param[in,out] simu Simulation data.
*/
void filter_fsm(sim_t* simu){
	const parms_t* parms=simu->parms;
	if(!simu->fsmint) return;

	if(simu->fsmerr){//use common FSM. not good
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(parms->powfs[ipowfs].llt && parms->powfs[ipowfs].commonfsm){
				warning_once("powfs%d: Using common fsm\n", ipowfs);
				dmat* fsmerr=0;
				real scale=1./parms->powfs[ipowfs].nwfs;
				for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
					int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
					dadd(&fsmerr, 1, P(simu->fsmerr,iwfs), scale);
				}
				for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
					int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
					dcp(&P(simu->fsmerr,iwfs), fsmerr);
				}
				dfree(fsmerr);
			}
		}
	}
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		int hasinput=0;
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
			if(!simu->fsmint[iwfs]) continue;
			/*fsmerr is from gradients from this time step. so output integrator before update for correct delay*/
			servo_output(simu->fsmint[iwfs], &P(simu->fsmcmd, iwfs));
			hasinput=servo_filter(simu->fsmint[iwfs], simu->fsmerr?P(simu->fsmerr, iwfs):NULL);
		}
		//lgs wfs common fsm
		if(parms->powfs[ipowfs].llt&&parms->powfs[ipowfs].llt->nllt==1&&parms->powfs[ipowfs].llt->fcfsm>0){
			int remove=parms->powfs[ipowfs].llt->epfsm>0.25; //when gain is higher than 0.25, need to remove LLT_FSM position from FSM.
			if(remove){//use frequency split offloading to LLT_FSM
				dzero(P(simu->ltpm_cmd, ipowfs));
				real scale=1./parms->powfs[ipowfs].nwfs;
				for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
					int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
					dadd(&P(simu->ltpm_cmd, ipowfs), 1, P(simu->fsmcmd, iwfs), scale);
					//remove position from previous step. (with time lag)
					dadd(&P(simu->fsmcmd, iwfs), 1, P(simu->ltpm_real, ipowfs), -1);
				}
			} else if(hasinput){//integrator based offloading to LLT_FSM
				real scale=parms->powfs[ipowfs].llt->epfsm/parms->powfs[ipowfs].nwfs;
				for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
					int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
					dadd(&P(simu->ltpm_cmd, ipowfs), 1, P(simu->fsmcmd, iwfs), scale);
				}
			}
			sho_step(&P(simu->ltpm_real, ipowfs), simu->ltpm_sho[ipowfs],
				P(simu->ltpm_cmd, ipowfs), parms->sim.dt, 0);
		}
	}

	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		const int ipowfs=parms->wfs[iwfs].powfs;
		/*Inject dithering command, for step isim+1*/
		if(parms->powfs[ipowfs].dither==1){//T/T dithering.
			//adjust delay due to propagation, and computation delay.
			const real adjust=parms->powfs[ipowfs].alfsm+1-parms->powfs[ipowfs].dtrat+0.5;//0.5 is for testing. the value here shouldn't matter
			//Use isim+1 because the command is for next time step.
			//minus adjust for delay
			real anglei=(2*M_PI/parms->powfs[ipowfs].dither_npoint);
			real angle=(simu->wfsisim+1-adjust)*anglei;
			P(P(simu->fsmcmd, iwfs), 0)-=parms->powfs[ipowfs].dither_amp*cos(angle);
			P(P(simu->fsmcmd, iwfs), 1)-=parms->powfs[ipowfs].dither_amp*sin(angle);
		}

		sho_step(&P(simu->fsmreal, iwfs), simu->fsmsho?simu->fsmsho[iwfs]:NULL,
			P(simu->fsmcmd, iwfs), parms->sim.dt, 0);
	}
	/*info("fsmerr=%d fsmint[0]=%g, fsmint[1]=%g. fsmreal=%g\n", simu->fsmerr?1:0,
		simu->fsmint->mint->p[0]->p[0]->p[0], simu->fsmint->mint->p[1]->p[0]->p[0], simu->fsmreal->p[0]->p[0]);*/

	simu->fsmerr=NULL;
}

/**
   Simulate turbulence on the DM

   @param[in,out] simu Simulation data. simu->dmreal (or simu->dmrealsq) is updated.
*/
void turb_dm(sim_t* simu){
	const parms_t* parms=simu->parms;
	if(!simu->dmadd) return;
	for(int idm=0; idm<parms->ndm; idm++){
		if(!P(simu->dmadd,idm)) continue;
		const int icol=(simu->reconisim+1)%P(simu->dmadd,idm)->ny;
		if(P(simu->dmadd,idm)->nx==P(simu->dmreal,idm)->nx){//match
			real *restrict p2=P(P(simu->dmreal, idm));
			const real *p=PCOL(P(simu->dmadd, idm), icol);
			for(long i=0; i<P(simu->dmadd,idm)->nx; i++){
				p2[i]+=p[i];
			}
		} else{//dmrealsq is the same as dmreal.
			dmat *tmp=drefcols(P(simu->dmadd, idm), icol, 1);
			loc_embed(P(simu->dmrealsq,idm), P(simu->recon->aloc,idm), tmp, 1, 1);
			dfree(tmp);
		}
	}
}
/**
   Update various quantities upon updating dmreal.

   @param[in,out] simu Simulation data.
*/
void update_dm(sim_t* simu){
	const parms_t* parms=simu->parms;
	if(!parms->fit.square&&simu->dmrealsq){
	/* Embed DM commands to a square array for fast ray tracing */
		for(int idm=0; idm<parms->ndm; idm++){
			loc_embed(P(simu->dmrealsq,idm), P(simu->recon->aloc,idm), P(simu->dmreal,idm), 1, 0);
		}
	}
#if USE_CUDA
	if(parms->gpu.wfs||parms->gpu.evl){
		gpu_dmreal2gpu(simu->dmrealsq);
	}
#endif
	calc_cachedm(simu);
}

/**
   Does the servo filtering by calling filter_cl() or using the open loop error directly.

   @param[in,out] simu Simulation data.
*/
void filter_dm(sim_t* simu){
	const parms_t* parms=simu->parms;
	if(parms->sim.evlol) return;
	if(parms->sim.closeloop){
		filter_cl(simu);//output integrator to dmtmp
	} else{
		if(simu->dmerr&&P(parms->sim.ephi,0)>0){
			dcellcp(&simu->dmtmp, simu->dmerr);
		} else{
			dcellzero(simu->dmtmp);
		}
		if(simu->Merr_lo&&P(parms->sim.eplo,0)>0){
			addlow2dm(&simu->dmtmp, parms, simu->recon, simu->Merr_lo, 1);
		}
	}
	postproc_dm(simu);
#if USE_CUDA
	if(simu->recon->moao){
		if(parms->gpu.moao){
			gpu_moao_filter(simu);
		} else if(parms->gpu.wfs||parms->gpu.evl){//copy DM commands to GPU
			gpu_moao_2gpu(simu);
		}
	}
#endif
	turb_dm(simu);
	update_dm(simu);
	//mark no output to handle mutiple dtrat case.
	simu->dmerr=0;
	simu->Merr_lo=0;
	plot_dmreal(simu);
	petal_screen_plot(simu, simu->reconisim>0?simu->reconisim:0);
	segment_screen_plot(simu, simu->reconisim>0?simu->reconisim:0);
	save_dmreal(simu);
	//Record NGS mode correction time history
	if(simu->corrNGSm&&P(simu->Mint_lo->mintc, 0)){
		if(simu->reconisim+2<parms->sim.end){
			real *pcorrNGSm=PCOL(simu->corrNGSm, simu->reconisim+2);
			memcpy(pcorrNGSm, P(P(simu->Mint_lo->mintc, 0), 0), sizeof(real)*NX(simu->corrNGSm));
		}
	}
}
