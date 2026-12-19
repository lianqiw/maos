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
#include "sim_utils.h"
#include "plot_utils.h"
#include "segment_utils.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
/**
 * \file perfevl.c
 * Performance evaluation
 * */
/*
  2009-11-02
  improve threading effiency by devoting 1 thread to do accphi
  2nd thread to do another type of accphi, or doing evaluation.
  lean about futex.

  2009-11-03 the averaging part is not reentrant. the ievl=0
  thread may lag behind ievl=1 thread etc, causing the
  summation to be inaccurat. move it int a separate routine
  that are not threaded.
*/
#define TIMING 0
#if TIMING == 1
#define TIM(A) real tk##A=myclockd()
#else
#define TIM(A)
#endif
extern int KEEP_MEM;
/**
   Propagate only controllable component of turbulence to evaluation grid.

   @param[in] simu The simulation struct. simu->dmprojsq contains the controllable turbulence projected onto DM grids.
   @param[in,out] iopdevl OPD on the evaluation grid; accumulated into.
   @param[in] ievl Index of the evaluation direction.
   @param[in] alpha Scaling factor.
*/
static void perfevl_ideal_atm(sim_t* simu, dmat* iopdevl, int ievl, real alpha){
	const parms_t* parms=simu->parms;
	const aper_t* aper=simu->aper;
	const real hs=P(parms->evl.hs,ievl);

	for(int idm=0; idm<parms->ndm; idm++){
		loc_t* locs=aper->locs;
		if(aper->locs_dm&&P(aper->locs_dm, ievl, idm)){
			locs=P(aper->locs_dm, ievl, idm);
		}
		prop(ADDR((propdata_t){.mapin=P(simu->dmprojsq,idm), .locout=locs, .phiout=P(iopdevl),
			.alpha=alpha, .hs=hs, .thetax=P(parms->evl.thetax,ievl), .thetay=P(parms->evl.thetay,ievl)}));
	}
}

/**
   Compute closed loop PSF for an evaluation direction and accumulate it into the
   time averaged PSF and/or the PSF time history. Also plots the PSF.

   @param[in] parms The parameter struct.
   @param[in] aper The aperture struct.
   @param[in] psfname Name of the PSF for plotting.
   @param[in,out] evlpsfmean Time averaged PSF (nwvl x nevl); accumulated into if evl.psfmean is set.
   @param[in,out] evlpsfhist PSF time history files (one per direction); the PSF is appended if evl.psfhist is set.
   @param[in] iopdevl OPD (m) on the evaluation grid.
   @param[in] ievl Index of the evaluation direction.
*/
static void perfevl_psfcl(const parms_t* parms, const aper_t* aper, const char* psfname,
	dcell* evlpsfmean, zfarr** evlpsfhist,
	dmat* iopdevl, int ievl){
	/* the OPD after this time will be tilt removed. Don't use for performance
	evaluation. */
	ccell* psf2s=0;
	locfft_psf(&psf2s, aper->locfft, iopdevl, parms->evl.psfsize, 0);
	int nwvl=parms->evl.nwvl;
	if(parms->evl.psfmean){
		dcell* pevlpsfmean=evlpsfmean/*PDELL*/;
		for(int iwvl=0; iwvl<nwvl; iwvl++){
			cabs2_to(&P(pevlpsfmean, iwvl, ievl), 1, P(psf2s,iwvl), 1);
		}
	}
	if(parms->evl.psfhist){
		zfarr_push(evlpsfhist[ievl], -1, psf2s);
	}
	if((parms->plot.run==1 && ievl==0) || parms->plot.run>1){
		plot_psf(psf2s, psfname, 1, ievl, parms->evl.wvl, parms->plot.psf!=2, parms->plot.psfmin);
	}
	ccellfree(psf2s);
}
/**
   Add the open loop OPD (piston or piston/tip/tilt removed) of a direction to
   the open loop PSF and OPD statistics (evl.psfol).

   @param[in,out] simu Simulation data. The accumulators are updated.
   @param[in] ievl The evaluation direction.
   @param[in] opd The open loop OPD.
*/
static void perfevl_ol_add(sim_t* simu, int ievl, const dmat* opd, ccell* psf2s){
	const parms_t* parms=simu->parms;
	if(parms->evl.cov){
		dmm(&simu->evlopdcovol, 1, opd, opd, "nt", 1);
	}
	if(parms->evl.cov || parms->evl.opdmean){
		dadd(&simu->evlopdmeanol, 1, opd, 1);
	}
	if(psf2s){
		for(int iwvl=0; iwvl<parms->evl.nwvl; iwvl++){
			cabs2_to(&P(simu->evlpsfolmean,iwvl), 1, P(psf2s,iwvl), 1);
		}
		if(parms->plot.run){
			plot_psf(psf2s, "OL", 0, ievl, parms->evl.wvl, parms->plot.psf!=2, parms->plot.psfmin);
		}
	}
}
/**
   The open loop PSF of the directions of a thread partition (perfevl_ol()).
   @param[in,out] info The thread partition of the directions; data is the sim_t and thread_data the ccell* of each direction.
   @return NULL.
*/
static void* perfevl_ol_psf(thread_t* info){
	sim_t* simu=(sim_t*)info->data;
	ccell** psfs=(ccell**)info->thread_data;
	for(long ievl=info->start; ievl<info->end; ievl++){
		if(P(simu->evlopdol, ievl)){
			locfft_psf(&psfs[ievl], simu->aper->locfft, P(simu->evlopdol, ievl), simu->parms->evl.psfsize, 0);
		}
	}
	return NULL;
}
/**
   With evl.psfol=2, add the open loop OPD of each direction, saved by
   perfevl_ievl(), to the open loop PSF and OPD statistics in the order of the
   directions, after all directions are done, so that the result does not
   depend on the order the threads finish.

   @param[in,out] simu Simulation data.
*/
static void perfevl_ol(sim_t* simu){
	const parms_t* parms=simu->parms;
	if(!simu->evlopdol||simu->perfisim<parms->evl.psfisim) return;
	const int nevl=parms->evl.nevl;
	ccell** psfs=NULL;
	if(parms->evl.psfmean){//the PSF of the directions in parallel, added in order below
		psfs=mycalloc(nevl, ccell*);
		thread_t* tdata=thread_prep(0, nevl, nevl, perfevl_ol_psf, simu);
		for(int it=0; it<nevl; it++) tdata[it].thread_data=psfs;
		CALL_THREAD(tdata, 1);
		free(tdata);
	}
	for(int ievl=0; ievl<nevl; ievl++){
		if(P(simu->evlopdol, ievl)){
			perfevl_ol_add(simu, ievl, P(simu->evlopdol, ievl), psfs?psfs[ievl]:NULL);
			dfree(P(simu->evlopdol, ievl));
		}
		if(psfs) ccellfree(psfs[ievl]);
	}
	free(psfs);
}
/**
   Compute the wavefront error and mode coefficients of opd when evl.rmax>1.
   The first three entries are the same as loc_calc_ptt() (PR, TT, and PTTR
   variance; piston in m and tip/tilt in radian) so that the output is
   compatible with evl.rmax=1. Entry imod>=3 contains the variance after
   removing the first imod+1 orthonormal Zernike modes and the coefficient of
   mode imod (m).

   @param[out] rmsout Wavefront variance (nmod).
   @param[out] coeffout Mode coefficients (nmod). Skipped if NULL.
   @param[in] aper Aperture of science evaluation.
   @param[in] nmod Number of modes (evl.nmod).
   @param[in] opd Science OPD defined on aper->locs.
*/
static void perfevl_calc_mod(real* rmsout, real* coeffout, const aper_t* aper, int nmod, real* opd){
	loc_calc_ptt(rmsout, coeffout, aper->locs, aper->ipcc, aper->imcc, P(aper->amp), opd);
	real rms2[nmod];
	real coeff2[nmod];
	loc_calc_mod(rms2, coeff2, aper->mod, P(aper->amp), opd);
	for(int imod=3; imod<nmod; imod++){
		rmsout[imod]=rms2[imod];
		if(coeffout) coeffout[imod]=coeff2[imod];
	}
}
/*computes the wavefront mode/error, and ngsmod. Same operation for OL/CL
  evaluations.*/
#define PERFEVL_WFE(pclep, pclmp, cleNGSmp)			\
if(parms->evl.split){/*for split tomography */	\
	dmat*  pcleNGSmp=P(cleNGSmp,ievl);				\
	/*compute the dot product of wavefront with NGS mode for that direction */ \
	if(nmod==3){							\
	    ngsmod_dot(PCOL(pclep,isim),PCOL(pclmp,isim), PCOL(pcleNGSmp,isim), \
			    recon->ngsmod, aper->locs, aper->amp, aper->ipcc, aper->imcc, P(iopdevl), \
			    P(parms->evl.thetax,ievl), P(parms->evl.thetay,ievl));	\
	}else{/*more modes are wanted. */				\
	    ngsmod_dot(NULL,NULL, PCOL(pcleNGSmp,isim),		\
			    recon->ngsmod, aper->locs, aper->amp, aper->ipcc, aper->imcc, P(iopdevl), \
			    P(parms->evl.thetax,ievl), P(parms->evl.thetay,ievl));	\
	    perfevl_calc_mod(PCOL(pclep,isim),PCOL(pclmp,isim), aper, nmod, P(iopdevl)); \
	}								\
}else{/*for integrated tomography. */				\
	if(nmod==3){							\
	    loc_calc_ptt(PCOL(pclep,isim),PCOL(pclmp,isim), aper->locs, aper->ipcc, aper->imcc, P(aper->amp), P(iopdevl)); \
	}else{								\
	    perfevl_calc_mod(PCOL(pclep,isim),PCOL(pclmp,isim), aper, nmod, P(iopdevl));	\
	}								\
}									\

/**
   Performance evaluation for each direction in parallel mode.

   For each direction: form the open loop OPD by ray tracing the turbulence
   (or the controllable part with sim.idealevl, or the cached ground layer),
   adding wind shake, petal and segment errors, and the surfaces along the
   science path; compute the open loop wavefront error and modes (and the open
   loop PSF/OPD statistics for evl.psfol). Unless sim.evlol, subtract the
   correction (DM, tip/tilt mirror, segment, telescope focus, MOAO DM, or the
   tomography output directly with evl.tomo) and compute the closed loop error
   and modes, and accumulate the closed loop OPD mean, covariance and PSF for
   directions with evl.psf set. With split tomography, the NGS mode dot
   products are also computed for perfevl_mean(). For evl.psf&2, a reference to
   the OPD is kept in simu->evlopd for NGS mode removal in perfevl_mean().

   @param[in,out] info Thread info. info->data is the simulation struct and [info->start, info->end) is the range of directions.
   @return NULL.
*/
void* perfevl_ievl(thread_t* info){
	sim_t* simu=(sim_t*)info->data;
	const parms_t* parms=simu->parms;
	const aper_t* aper=simu->aper;
	const recon_t* recon=simu->recon;
	const int isim=simu->perfisim;
	const real atmscale=(simu->atmscale&&!parms->atm.dtrat)?P(simu->atmscale,isim):1;
	const int nmod=parms->evl.nmod;
	const int imoao=parms->evl.moao;
	const real dt=parms->sim.dt;
	dmat* iopdevl=0;
	if(KEEP_MEM){
		if(!info->thread_data){
			info->thread_data=dnew(aper->locs->nloc, 1);
		}
		iopdevl=dmat_cast(info->thread_data);
	}
	for(int ievl=(int)info->start; ievl<info->end; ievl++){
		const int do_psf_cov=(parms->evl.psfmean||parms->evl.psfhist||parms->evl.cov||parms->evl.opdmean)
			&&isim>=parms->evl.psfisim&&P(parms->evl.psf,ievl);
		const int save_evlopd=parms->save.evlopd>0&&((isim+1)%parms->save.evlopd)==0;
		if(!iopdevl){
			iopdevl=dnew(aper->locs->nloc, 1);
		} else{
			dzero(iopdevl);
		}
		TIM(0);
		/*Setup pointers for easy usage */
		dmat* polmp=P(simu->olmp, ievl);/*OL mode for each dir in P, Tip, Tilt */
		dmat* polep=P(simu->olep, ievl);/*OL error for each dir in PR, TT, PTTR*/
		dmat *pclmp=P(simu->clmp, ievl);/*CL mode for each dir in P, Tip, Tilt*/
		dmat* pclep=P(simu->clep, ievl);/*CL error for each dir in PR, TT, PTTR*/

		/*atmosphere contribution. */
		if(parms->sim.idealevl){
			perfevl_ideal_atm(simu, iopdevl, ievl, 1);
		} else if(simu->atm&&!parms->sim.wfsalias){
			if(simu->evlopdground){
				dcp(&iopdevl, simu->evlopdground);
			}
			const int nps=parms->atm.nps;
			/*fix me: the ray tracing of the same part must be performed in the same thread. */
			for(int ips=0; ips<nps; ips++){
				if(ips!=simu->perfevl_iground||!simu->evlopdground||parms->atm.dtrat>0){
					int ind=ievl+parms->evl.nevl*ips;
					propdata_t *evl_propdata=&simu->evl_propdata_atm[ind];
					evl_propdata->phiout=P(iopdevl);
					if(parms->atm.dtrat>0){
						real wt;
						int iframe=atm_interp(&wt, ips, isim, parms->atm.dtrat, (int)NX(simu->atm), parms->atm.interp);
						evl_propdata->alpha=atmscale*wt;
						evl_propdata->mapin=P(simu->atm, iframe);
						if(ievl==0) dbg("perfevl: isim=%d, atm frame=%d, wt=%g\n", isim, iframe, evl_propdata->alpha);
					}else{
						evl_propdata->shiftx=-P(simu->atm,ips)->vx*isim*dt;
						evl_propdata->shifty=-P(simu->atm,ips)->vy*isim*dt;
						evl_propdata->alpha=atmscale;
					}
					CALL_THREAD(simu->evl_prop_atm[ind], 1);
				}
			}
		}
		if(simu->telws){/*Wind shake */
			real tmp=P(simu->telws,isim);
			real angle=simu->winddir?P(simu->winddir,0):0;
			real ptt[3]={0, tmp*cos(angle), tmp*sin(angle)};
			loc_add_ptt(iopdevl, ptt, aper->locs);
		}
		mode_screen_add(iopdevl, aper->hpetal, simu->petal_ts, isim, 1);
		mode_screen_add(iopdevl, aper->hseg, simu->segment_ts, isim, 1);
		/*Add surfaces along science path. prepared in setup_surf.c */
		if(aper->opdadd&&P(aper->opdadd,ievl)){
			dadd(&iopdevl, 1, P(aper->opdadd,ievl), 1);
		}

		TIM(1);
		if(save_evlopd && simu->save->evlopdol){
			zfarr_push(simu->save->evlopdol[ievl], simu->perfisim, iopdevl);
		}
		if(parms->plot.run){
			draw_opdamp("Evlol", aper->locs, iopdevl, aper->amp1,
				(plot_opts_t){.zlim=parms->plot.opdmax, .title="Science Open Loop OPD", .xlabel="x (m)", .ylabel="y (m)"}, "OL %d", ievl);
		}
		PERFEVL_WFE(polep, polmp, simu->oleNGSmp);
		/*evaluate time averaged open loop PSF. */
		if((parms->evl.psfmean||parms->evl.cov||parms->evl.opdmean)
			&&isim>=parms->evl.psfisim
			&&((parms->evl.psfol==1&&ievl==parms->evl.indoa)
				||(parms->evl.psfol==2&&P(parms->evl.psf,ievl)))){
			  /*Compute on axis OL psf. */
			dmat* opdevlcopy=NULL;
			if(P(parms->evl.pttr,ievl)){
				dcp(&opdevlcopy, iopdevl);
				loc_sub_ptt(opdevlcopy, PCOL(polmp, isim), aper->locs);
			} else if(parms->evl.cov||parms->evl.opdmean){
				dcp(&opdevlcopy, iopdevl);
				dadds(opdevlcopy, -P(polmp, 0, isim));
			} else{
				opdevlcopy=dref(iopdevl);
			}
			if(parms->evl.psfol==2){//added in the order of the directions by perfevl_ol()
				dcp(&P(simu->evlopdol, ievl), opdevlcopy);
			} else{
				ccell* psf2s=NULL;
				if(parms->evl.psfmean){
					locfft_psf(&psf2s, aper->locfft, opdevlcopy, parms->evl.psfsize, 0);
				}
				perfevl_ol_add(simu, ievl, opdevlcopy, psf2s);
				ccellfree(psf2s);
			}
			dfree(opdevlcopy);
		}
		if(parms->sim.evlol) continue;
		TIM(2);
		if(parms->recon.petal==PETAL_ACTUATOR){//petal actuator
			mode_screen_add(iopdevl, aper->hpetal, simu->petal_cmd, isim, -1);
		}
		mode_screen_add(iopdevl, aper->hseg, simu->segment_cmd, isim, -1);//segment control
		if(simu->telfocusreal){
			loc_add_focus(iopdevl, aper->locs, -P(P(simu->telfocusreal,0),0));
		}
		if(parms->evl.tomo){
			/*
			  evaluate tomography performance: Apply ideal correction using
			  tomography output directly.
			*/
			if(simu->opdr){
				map_t xmap;
				const int npsr=parms->atmr.nps;
				for(int ipsr=0; ipsr<npsr; ipsr++){
					propdata_t propdata={.locout=aper->locs, .phiout=P(iopdevl), .alpha=-1, .hs=P(parms->evl.hs,ievl), 
						.thetax=P(parms->evl.thetax,ievl), .thetay=P(parms->evl.thetay,ievl)};
					if(parms->tomo.square){
						memcpy(&xmap, P(recon->xmap,ipsr), sizeof(map_t));
						xmap.p=P(P(simu->opdr,ipsr));
						propdata.mapin=&xmap;
					} else{
						propdata.locin=P(recon->xloc,ipsr);
						propdata.phiin=P(P(simu->opdr,ipsr));
					}
					prop(&propdata);
				}
			}
		} else{
			/* Apply dm correction. tip/tilt command is contained in DM commands */
			if(simu->dmreal){
				int ndm=parms->ndm;
				for(int idm=0; idm<ndm; idm++){
					int ind=ievl+parms->evl.nevl*idm;
					simu->evl_propdata_dm[ind].phiout=P(iopdevl);
					CALL_THREAD(simu->evl_prop_dm[ind], 1);
				}
			}
			if(simu->ttmreal){
				real ptt[3]={0, -P(simu->ttmreal,0), -P(simu->ttmreal,1)};
				loc_add_ptt(iopdevl, ptt, aper->locs);
			}
		}
		TIM(4);
		if(imoao>-1){
			dmat** dmevl=P(simu->dm_evl);
			if(dmevl[ievl]){
			/**
			   prop is faster than spmulvec. \fixme check definition of misreg
			*/
			prop(ADDR((propdata_t){.locin=P(recon->moao[imoao].aloc,0), .phiin=P(dmevl[ievl]),
				.locout=aper->locs, .phiout=P(iopdevl), .alpha=-1}));
			}
		}

		if(parms->plot.run){
			draw_opdamp("Evlcl", aper->locs, iopdevl, aper->amp1,
				(plot_opts_t){.zlim=parms->plot.opdmax, .title="Science Closed Loop OPD", .xlabel="x (m)", .ylabel="y (m)"}, "CL %d", ievl);
		}
		if(save_evlopd){
			zfarr_push(simu->save->evlopdcl[ievl], isim, iopdevl);
		}

		/*Evaluate closed loop performance. */
		PERFEVL_WFE(pclep, pclmp, simu->cleNGSmp);
		TIM(5);
		if(do_psf_cov){
			if((P(parms->evl.psf,ievl)&2)){
			/* even if psfpttr=1, referencing is ok.  Change to copy if
			   incompatible in the future.*/
				P(simu->evlopd,ievl)=dref(iopdevl);
			}
			if((P(parms->evl.psf,ievl)&1)){
			/** opdcov does not have p/t/t removed. do it in postproc is necessary*/
				if(P(parms->evl.pttr,ievl)){
					warning_once("Removing piston/tip/tilt from OPD.\n");
					loc_sub_ptt(iopdevl, PCOL(pclmp, isim), aper->locs);
				} else if(parms->evl.cov||parms->evl.opdmean){/*remove piston */
					dadds(iopdevl, -P(pclmp, 0, isim));
				}
				if(P(parms->evl.psfr,ievl)){
					if(parms->evl.cov){
						dmm(&P(simu->evlopdcov,ievl), 1, iopdevl, iopdevl, "nt", 1);
					}
					if(parms->evl.cov||parms->evl.opdmean){
						dadd(&P(simu->evlopdmean,ievl), 1, iopdevl, 1);
					}
				}/*opdcov */
				if(parms->evl.psfmean||parms->evl.psfhist){/*Evaluate closed loop PSF.	 */
					perfevl_psfcl(parms, aper, "CL", simu->evlpsfmean, simu->save->evlpsfhist, iopdevl, ievl);
				}/*do_psf */
			}
		}
		TIM(6);
#if TIMING==1
		info2("Evl %d timing:ray atm %.4f evlol %.4f ray dm %.4f evlcl %.4f PSF %.4f\n",
			ievl, tk1-tk0, tk2-tk1, tk4-tk2, tk5-tk4, tk6-tk5);
#endif
	}
	if(!KEEP_MEM){
		dfree(iopdevl);
	}
	return NULL;
}
/**
   Evaluation field averaged performance.

   Average the open and closed loop wavefront error of all directions with
   evl.wt. With split tomography (evl.split), the weighted NGS mode dot
   products are converted to NGS modes with IMCC and the closed loop error is
   split into the LGS (high order), tip/tilt, NGS, and focus parts (simu->clem),
   also per direction (simu->clemp) using MCCP. With tomo.ahst_idealngs=2 the
   NGS mode residual is used as the low order error signal (simu->Merr_lo).
   The NGS mode removed OPD statistics and PSF (evl.psf&2) are then computed.
   Finally, it detects loop divergence and requests exit after more than 10
   consecutive diverging steps.

   @param[in,out] simu The simulation struct. The field averaged results are stored in it.
*/
static void perfevl_mean(sim_t* simu){
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	const int isim=simu->perfisim;
	const int nevlmod=parms->evl.nmod;
	const int nevl=parms->evl.nevl;
	/*Field average the OL error */
	for(int imod=0; imod<nevlmod; imod++){
		P(simu->ole,imod,isim)=0;
		for(int ievl=0; ievl<nevl; ievl++){
			real wt=P(parms->evl.wt,ievl);
			P(simu->ole,imod,isim)+=wt*P(P(simu->olep,ievl),imod,isim);
		}
	}
	if(parms->sim.evlol){
		simu->status->clerrhi=sqrt(P(simu->ole, 0, isim))*1e9;//pttr
		simu->status->clerrlo=sqrt(P(simu->ole, 1, isim))*1e9;//tt
		return;
	}
		/*Field average the CL error */
	for(int imod=0; imod<nevlmod; imod++){
		P(simu->cle,imod,isim)=0;
		for(int ievl=0; ievl<nevl; ievl++){
			real wt=P(parms->evl.wt,ievl);
			P(simu->cle,imod,isim)+=wt*P(P(simu->clep,ievl),imod,isim);
		}
	}


	if(parms->evl.split){
		/* convert cleNGSm into mode and put NGS mode WVE into clem. */
		int nngsmod=recon->ngsmod->nmod;
		//Compute dot product of NGS mode with OPD
		real pcleNGSdot[nngsmod];
		memset(pcleNGSdot, 0, sizeof(real)*nngsmod);
		real poleNGSdot[nngsmod];
		memset(poleNGSdot, 0, sizeof(real)*nngsmod);

		for(int ievl=0; ievl<nevl; ievl++){
			real wt=P(parms->evl.wt,ievl);
			real* pcleNGSdotp=PCOL(P(simu->cleNGSmp,ievl),isim);
			real* poleNGSdotp=PCOL(P(simu->oleNGSmp,ievl),isim);
			for(int imod=0; imod<nngsmod; imod++){
				pcleNGSdot[imod]+=pcleNGSdotp[imod]*wt;
				poleNGSdot[imod]+=poleNGSdotp[imod]*wt;
			}
		}
		//Determine NGS modes from dot product
		real tt=dwdot(pcleNGSdot, recon->ngsmod->IMCC_TT, pcleNGSdot);
		real ngs=dwdot(pcleNGSdot, recon->ngsmod->IMCC, pcleNGSdot);
		real tot=P(simu->cle, 0, isim);
		real focus=0;
		if(recon->ngsmod->indfocus){
			focus=dwdot(pcleNGSdot, recon->ngsmod->IMCC_F, pcleNGSdot);
		}
		real lgs=tot-ngs;
		//Turn dot product to modes
		real* pcleNGSm=PCOL(simu->cleNGSm, isim);
		dmulvec(pcleNGSm, recon->ngsmod->IMCC, pcleNGSdot, 1);
		real* poleNGSm=PCOL(simu->oleNGSm, isim);
		dmulvec(poleNGSm, recon->ngsmod->IMCC, poleNGSdot, 1);
		//NGS mode residual for clemp and NGS mode removal. pcleNGSm may get mintc added below.
		real* pcleNGSmr=pcleNGSm;
		real cleNGSm_res[nngsmod];
		if(parms->recon.split){
			if(simu->parms->tomo.ahst_idealngs==1){
				//Magically remove NGS modes
				tt=0;
				ngs=0;
				focus=0;
			} else if(simu->parms->tomo.ahst_idealngs==2){
				//Simulate close loop correction using ideal NGS mod.
				simu->Merr_lo=simu->Merr_lo_store;
				if(!P(simu->Merr_lo,0)){//allocated on first use
					P(simu->Merr_lo,0)=dnew(nngsmod, 1);
				}
				memcpy(P(P(simu->Merr_lo,0)), pcleNGSm, nngsmod*sizeof(real));
				//Add current low order command to form PSOL measurement for skyc.
				const dcell* mintc=P(simu->Mint_lo->mintc,0);//empty before the first low order update.
				if(mintc&&P(mintc,0)){
					memcpy(cleNGSm_res, pcleNGSm, nngsmod*sizeof(real));
					pcleNGSmr=cleNGSm_res;
					for(int imod=0; imod<nngsmod; imod++){
						pcleNGSm[imod]+=P(P(mintc,0),imod);
					}
				}
			}
		}
		//Record NGS mode RMS error time history
		P(simu->clem, 0, isim)=lgs;  /*high order mode */
		P(simu->clem, 1, isim)=tt;    /*t/t modes */
		P(simu->clem, 2, isim)=ngs;   /*low order modes including t/t */
		if(recon->ngsmod->indfocus){
			P(simu->clem, 3, isim)=focus;
		}
		simu->status->clerrlo=sqrt(ngs)*1e9;
		simu->status->clerrhi=sqrt(lgs)*1e9;
		/*compute error spliting to tip/tilt and high order for each direction.*/
		for(int ievl=0; ievl<parms->evl.nevl; ievl++){
			/*New calculation. Notice that the calculations are for
			  (phi-Hm*m)'*W*(phi-Hm*m) where m is cleNGSm, phi is opdevl
			  and W is aperture weighting. The calculation is equivalent
			  to phi'*W*phi-2*phi'*W*(Hm*m)+(Hm*m)'*W*(Hm*m).
			  phi'*W*phi is the clep phi'*W*Hm is the same as
			  pcleNGSmp'; (Hm*m)'*W*(Hm*m) = m'*(Hm'*W*Hm)*m. (Hm'*W*Hm)
			  is simply MCCp.
			*/
			if(!P(recon->ngsmod->MCCP,ievl)) continue;
			real* pcleNGSmp=PCOL(P(simu->cleNGSmp,ievl), isim);
			real sum=0;
			for(int imod=0; imod<nngsmod; imod++){
				sum+=pcleNGSmp[imod]*pcleNGSmr[imod];
			}
			real sum2=dwdot(pcleNGSmr, P(recon->ngsmod->MCCP,ievl), pcleNGSmr);
			real tot2=P(P(simu->clep,ievl),0,isim)-2.*sum+sum2;
			P(P(simu->clemp,ievl),0,isim)=tot2;/*LGS mode */
			P(P(simu->clemp,ievl),1,isim)=tt;/*TT mode */
			P(P(simu->clemp,ievl),2,isim)=P(P(simu->clep,ievl),0,isim)-tot2;/*PR-LGS */
		}
		int do_psf=(parms->evl.psfmean||parms->evl.psfhist);
		if(isim>=parms->evl.psfisim&&(do_psf||parms->evl.cov||parms->evl.opdmean)){
#if USE_CUDA
			if(parms->gpu.evl){
				gpu_perfevl_ngsr(simu, pcleNGSmr);
			} else{
#endif
				const aper_t* aper=simu->aper;
OMP_TASK_FOR(4)				
				for(long ievl=0; ievl<parms->evl.nevl; ievl++){
					if((P(parms->evl.psf,ievl)&2)){

						dmat* iopdevl=P(simu->evlopd,ievl);
						ngsmod_opd(iopdevl, aper->locs, recon->ngsmod,
							P(parms->evl.thetax,ievl), P(parms->evl.thetay,ievl),
							pcleNGSmr, -1);
						if(parms->plot.run){
							draw_opdamp("Evlcl", aper->locs, iopdevl, aper->amp1,
								(plot_opts_t){.zlim=parms->plot.opdmax, .title="Science Closed loop OPD", .xlabel="x (m)", .ylabel="y (m)"}, "ngsr %ld", ievl);
						}
						if(P(parms->evl.pttr,ievl)){
							/*we cannot use clmp because the removed ngsmod
							  has tip/tilt component*/
							real ptt[3];
							loc_calc_ptt(NULL, ptt, aper->locs, aper->ipcc, aper->imcc, P(aper->amp), P(iopdevl));
							loc_sub_ptt(iopdevl, ptt, aper->locs);
						}
						if(P(parms->evl.psfr,ievl)){
							if(parms->evl.cov){
								dmm(&P(simu->evlopdcov_ngsr,ievl), 1, iopdevl, iopdevl, "nt", 1);
							}
							if(parms->evl.opdmean){
								dadd(&P(simu->evlopdmean_ngsr,ievl), 1, iopdevl, 1);
							}
						}
						if(do_psf){
							perfevl_psfcl(parms, aper, "NGSR", simu->evlpsfmean_ngsr, simu->save->evlpsfhist_ngsr, iopdevl, (int)ievl);
						}
						dfree(P(simu->evlopd,ievl));
					}
				}
#if USE_CUDA
			}
#endif
		}/*ideal ngs */
	} else{/*if not split */
		simu->status->clerrhi=sqrt(P(simu->cle,2,isim))*1e9;
		simu->status->clerrlo=sqrt(P(simu->cle,1,isim))*1e9;
	}/*if split */

	if(parms->sim.noatm==0){
		if(P(simu->cle,0,isim)>MAX(P(simu->ole,0,isim)*100, 1e-12)){
			simu->diverge_count++;
			warning("Step %5d: The loop is diverging: OL: %g CL: %g\n",
				isim, sqrt(P(simu->ole,0,isim))*1e9,
				sqrt(P(simu->cle,0,isim))*1e9);
			simu->last_report_time=0; //force print out.
			draw_single=0;
			if(simu->diverge_count>10){
				warning("Exit after this time step.\n");
				signal_caught=1;
			}
		} else{
			simu->diverge_count=0;
		}
	}
}
/**
   Save telemetry.
   PSFs are cumulatively averaged.

   @param[in,out] simu The simulation struct.
*/
static void perfevl_save(sim_t* simu){
	const parms_t* parms=simu->parms;
	const int isim=simu->perfisim;
	if(parms->evl.psfmean&&CHECK_SAVE(parms->evl.psfisim, parms->sim.end, isim, parms->evl.psfmean)){
		info2("Step %5d: Output PSF (cumulative average).\n", isim);
		int nacc=(simu->perfisim+1-parms->evl.psfisim);//total accumulated.
		const real scale=1./(real)nacc;
		if(!parms->sim.evlol){
			dcellscale(simu->evlpsfmean, scale);
			dcell* pcl=simu->evlpsfmean/*PDELL*/;
			for(int ievl=0; ievl<parms->evl.nevl; ievl++){
				if(!simu->save->evlpsfmean[ievl]
					||!P(simu->evlpsfmean,ievl)) continue;
				for(int iwvl=0; iwvl<parms->evl.nwvl; iwvl++){
					free(P(pcl, iwvl, ievl)->keywords);//update keywords for exposure time.
					P(pcl, iwvl, ievl)->keywords=evl_keywords(simu->parms, simu->aper, ievl, iwvl, isim);
					evl_psf_push(simu->save->evlpsfmean[ievl], isim*parms->evl.nwvl+iwvl, P(pcl, iwvl, ievl),
						parms->evl.psfcrop, P(simu->aper->psftot, iwvl), &P(simu->aper->psfcrop, iwvl, ievl), evl_psf_strehl(simu, ievl, iwvl));
				}
			}
			dcellscale(simu->evlpsfmean, 1./scale);
		}
		if(!parms->sim.evlol){
			dcellscale(simu->evlpsfmean_ngsr, scale);
			dcell* pcl=simu->evlpsfmean_ngsr/*PDELL*/;
			for(int ievl=0; ievl<parms->evl.nevl; ievl++){
				if(!simu->save->evlpsfmean_ngsr[ievl]
					||!P(simu->evlpsfmean_ngsr,ievl)) continue;
				for(int iwvl=0; iwvl<parms->evl.nwvl; iwvl++){
					free(P(pcl, iwvl, ievl)->keywords);
					P(pcl, iwvl, ievl)->keywords=evl_keywords(simu->parms, simu->aper, ievl, iwvl, isim);
					evl_psf_push(simu->save->evlpsfmean_ngsr[ievl], isim*parms->evl.nwvl+iwvl, P(pcl, iwvl, ievl),
						parms->evl.psfcrop, P(simu->aper->psftot, iwvl), &P(simu->aper->psfcrop, iwvl, ievl), NULL);
				}
			}
			dcellscale(simu->evlpsfmean_ngsr, 1./scale);
		}
		if(parms->evl.psfol){
			real scaleol=(parms->evl.psfol==2)?(scale/parms->evl.npsf):(scale);
			dcellscale(simu->evlpsfolmean, scaleol);
			dmat** pcl=P(simu->evlpsfolmean);
			for(int iwvl=0; iwvl<parms->evl.nwvl; iwvl++){
				if(!P(simu->evlpsfolmean,iwvl)) continue;
				free(pcl[iwvl]->keywords);
				pcl[iwvl]->keywords=evl_keywords(simu->parms, simu->aper, -1, iwvl, isim);
				evl_psf_push(simu->save->evlpsfolmean, isim*parms->evl.nwvl+iwvl, pcl[iwvl],
					parms->evl.psfcrop, P(simu->aper->psftot, iwvl), &P(simu->aper->psfolcrop, iwvl), evl_psf_strehl(simu, -1, iwvl));
			}
			dcellscale(simu->evlpsfolmean, 1./scaleol);
		}
	}
	if(parms->evl.cov&&CHECK_SAVE(parms->evl.psfisim, parms->sim.end, isim, parms->evl.cov)){
		info2("Step %5d: Output opdcov (cumulative average)\n", isim);
		int nacc=(simu->perfisim+1-parms->evl.psfisim);//total accumulated.
		const real scale=1./(real)nacc;
		dcellscale(simu->evlopdcov, scale);
		dcellscale(simu->evlopdcov_ngsr, scale);
		for(int ievl=0; ievl<parms->evl.nevl; ievl++){
			if(P(simu->evlopdcov, ievl)){
				zfarr_push(simu->save->evlopdcov[ievl], isim, P(simu->evlopdcov, ievl));
			}
			if(P(simu->evlopdcov_ngsr, ievl)){
				zfarr_push(simu->save->evlopdcov_ngsr[ievl], isim, P(simu->evlopdcov_ngsr, ievl));
			}
		}
		dcellscale(simu->evlopdcov, 1./scale);
		dcellscale(simu->evlopdcov_ngsr, 1./scale);
		if(parms->evl.psfol){
			const real scaleol=(parms->evl.psfol==2)?(scale/parms->evl.npsf):(scale);
			dscale(simu->evlopdcovol, scaleol);
			zfarr_push(simu->save->evlopdcovol, isim, simu->evlopdcovol);
			dscale(simu->evlopdcovol, 1./scaleol);
		}
	}
	if(parms->evl.opdmean&&CHECK_SAVE(parms->evl.psfisim, parms->sim.end, isim, parms->evl.opdmean)){
		info2("Step %5d: Output opdmean (cumulative average)\n", isim);
		int nacc=(simu->perfisim+1-parms->evl.psfisim);//total accumulated.
		const real scale=1./(real)nacc;
		dcellscale(simu->evlopdmean, scale);
		dcellscale(simu->evlopdmean_ngsr, scale);
		for(int ievl=0; ievl<parms->evl.nevl; ievl++){
			if(P(simu->evlopdmean, ievl)){
				zfarr_push(simu->save->evlopdmean[ievl], isim, P(simu->evlopdmean,ievl));
				if(parms->plot.run){
					draw_opdamp("Evlclm", simu->aper->locs, P(simu->evlopdmean, ievl), simu->aper->amp1,
						(plot_opts_t){.zlim=parms->plot.opdmax, .title="Science Closed Loop OPD Mean", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "CL mean %d", ievl);
				}
			}
			if(P(simu->evlopdmean_ngsr, ievl)){
				zfarr_push(simu->save->evlopdmean_ngsr[ievl], isim, P(simu->evlopdmean_ngsr,ievl));
				if(parms->plot.run){
					draw_opdamp("Evlclm", simu->aper->locs, P(simu->evlopdmean_ngsr, ievl), simu->aper->amp1,
						(plot_opts_t){.zlim=parms->plot.opdmax, .title="Science Closed Loop OPD Mean", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "CL mean ngsr %d", ievl);
				}
			}
		}

		dcellscale(simu->evlopdmean, 1./scale);
		dcellscale(simu->evlopdmean_ngsr, 1./scale);

		if(parms->evl.psfol){
			const real scaleol=(parms->evl.psfol==2)?(scale/parms->evl.npsf):(scale);
			dscale(simu->evlopdmeanol, scaleol);
			zfarr_push(simu->save->evlopdmeanol, isim, simu->evlopdmeanol);
			if(parms->plot.run){
				draw_opdamp("Evlol", simu->aper->locs, simu->evlopdmeanol, simu->aper->amp1,
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="Science Open Loop OPD Mean", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "OL mean");
			}
			dscale(simu->evlopdmeanol, 1./scaleol);
		}
	}
}


/**
   Peformance evaluation on science FoV.

   Evaluate performance by calling perfevl_ievl in parallel and then calls
   perfevl_mean to field average. Notice that the science FoV can be different
   from the DM fitting FoV, which is tuned to better sharpen the NGS

   \todo Write a standalone routine that can plot results, using techniques
   developped in drawdaemon.

   @param[in,out] simu The simulation struct.
   @return NULL.
*/
void* perfevl(sim_t* simu){
	real tk_start=PARALLEL==1?simu->tk_istart:myclockd();
	const parms_t* parms=simu->parms;
	if(!parms->gpu.evl&&parms->evl.nevl>1){ //Cache the ground layer.
		int ips=simu->perfevl_iground;
		if(ips!=-1&&simu->atm&&!parms->sim.idealevl&&!parms->atm.dtrat){
			if(!simu->evlopdground){
				simu->evlopdground=dnew(simu->aper->locs->nloc, 1);
			} else{
				dzero(simu->evlopdground);
			}
			const int ievl=0;//doesn't matter for ground layer.
			int ind=ievl+parms->evl.nevl*ips;
			const int isim=simu->perfisim;
			const real dt=parms->sim.dt;
			const real atmscale=simu->atmscale?P(simu->atmscale,isim):1;
			propdata_t *evl_propdata=&simu->evl_propdata_atm[ind];
			evl_propdata->phiout=P(simu->evlopdground);
			evl_propdata->shiftx=-P(simu->atm,ips)->vx*isim*dt;
			evl_propdata->shifty=-P(simu->atm,ips)->vy*isim*dt;
			evl_propdata->alpha=atmscale;
			CALL_THREAD(simu->evl_prop_atm[ind], 1);
		}
	}
	if(PARALLEL!=1||!parms->gpu.evl){
		CALL_THREAD(simu->perfevl_pre, 0);
	}
	if(simu->perfevl_post){//only in GPU mode
		CALL_THREAD(simu->perfevl_post, 0);
	}
#if USE_CUDA
	if(parms->gpu.evl){
		gpu_perfevl_ol(simu);
	} else
#endif
		perfevl_ol(simu);
	perfevl_mean(simu);
#if USE_CUDA
	if(parms->gpu.evl&&parms->gpu.psf){
		gpu_perfevl_save(simu);
	} else
#endif
		perfevl_save(simu);
	simu->tk_eval=myclockd()-tk_start;
	return NULL;
}
