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
#include "save.h"
#include "plot_utils.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
/**
   Setup the mapping from the petal piston to OPD on the science (aper->locs)
   and WFS (powfs[].loc) pupil grids for random petal piston (aper.petal_rms)
   and the petal actuator (recon.petal=2).
   The modes are defined in the pupil plane, so the same mapping applies to all
   directions.

   @param[in] parms The parameter struct.
   @param[in,out] aper The aperture struct. hpetal is set.
   @param[in,out] powfs The powfs struct array. hpetal is set. May be NULL.
*/
void petal_screen_setup(const parms_t *parms, aper_t *aper, powfs_t *powfs){
	if(parms->aper.petal_rms<=0&&parms->recon.petal!=PETAL_ACTUATOR) return;
	if(parms->aper.petal_rms>0){
		info("Simulating %g nm RMS petal piston with %d petals and %g s correlation time.\n",
			parms->aper.petal_rms*1e9, parms->aper.npetal, parms->aper.petal_tau);
	}
	aper->hpetal=petal_mkh_loc(aper->locs, parms->aper.npetal, parms->aper.petaltheta);
	for(int ipowfs=0; powfs&&ipowfs<parms->npowfs; ipowfs++){
		if(parms->powfs[ipowfs].nwfs&&powfs[ipowfs].loc){
			powfs[ipowfs].hpetal=petal_mkh_loc(powfs[ipowfs].loc, parms->aper.npetal, parms->aper.petaltheta);
		}
	}
	if(parms->save.setup){
		writebin(aper->hpetal, "aper_hpetal");
	}
}
/**
   Generate the random petal piston time series for the current seed. Each
   petal follows a first order autoregressive process with correlation time
   aper.petal_tau (static if 0, in which case only one time step is stored).
   The average petal piston is removed and the result has RMS of
   aper.petal_rms on average.

   @param[in,out] simu The simulation struct. petal_ts and petal_cmd are set.
*/
void petal_screen_seed(sim_t *simu){
	const parms_t *parms=simu->parms;
	const aper_t *aper=simu->aper;
	dfree(simu->petal_ts);
	dfree(simu->petal_cmd);
	dfree(simu->petal_cmd_add);
	if(!aper->hpetal) return;
	const long np=NY(aper->hpetal);
	if(parms->recon.petal){
		simu->petal_cmd=dnew(np, 1);
	}
	if(parms->aper.petal_rms<=0) return;
	const real tau=parms->aper.petal_tau;
	rand_t rstat;
	seed_rand(&rstat, lrand(simu->misc_rand));
	simu->petal_ts=dnew(np, tau>0?parms->sim.end:1);
	ar1_ts(simu->petal_ts, 0, np, parms->aper.petal_rms, tau>0?exp(-parms->sim.dt/tau):1, 1, &rstat);
	if(parms->save.extra){
		writebin(simu->petal_ts, "extra/petal_ts_%d", simu->seed);
	}
}
/**
   Plot the simulated petal error, the petal control command, and the residual
   on the science aperture when plot.run is set. The command and residual are
   in the petal mode space: with recon.petal=1, the correction is applied
   through the DM, and they do not include the DM fitting error. Only the
   displayed pages are computed.

   @param[in] simu The simulation struct.
   @param[in] isim Time step index.
*/
void petal_screen_plot(sim_t *simu, int isim){
	const parms_t *parms=simu->parms;
	const aper_t *aper=simu->aper;
	if(!parms->plot.run||!aper->hpetal) return;
	dmat *err=drefcols(simu->petal_ts, NY(simu->petal_ts)==1?0:isim, 1);
	plot_mode_opd(parms, aper, aper->hpetal, err, 1, NULL, 0, "Simulated Petal Error", "Petal Error");
	if(simu->petal_cmd){
		//petal_cmd is updated by petal_recon() which may run in parallel.
		pthread_mutex_lock(&simu->dmadd_mutex);
		dmat *cmd=ddup(simu->petal_cmd);
		pthread_mutex_unlock(&simu->dmadd_mutex);
		plot_mode_opd(parms, aper, aper->hpetal, NULL, 0, cmd, 1, "Petal Control Command", "Petal Command");
		plot_mode_opd(parms, aper, aper->hpetal, err, 1, cmd, -1, "Petal Residual", "Petal Residual");
		dfree(cmd);
	}
	dfree(err);
}
/**
   Setup petaling mode control when recon.petal is set: petal modes on the ground
   DM (recon->apetal, for recon.petal=1) and petal reconstructors for the TTF and TT OIWFS,
   whose phase retrieval runs in the GPU of the OIWFS when the WFS run in GPU.

   @param[in,out] recon The reconstruction struct. apetal and petal are allocated and set.
   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
*/
void petal_setup_wrap(recon_t *recon, const parms_t *parms, const powfs_t *powfs){
	if(!parms->recon.petal) return;
	if(parms->recon.petal==PETAL_DM){
		int idm=parms->idmground;
		recon->apetal=petal_mkh_loc(P(recon->aloc,idm), parms->aper.npetal, parms->aper.petaltheta);
		if(parms->save.setup){
			writebin(recon->apetal, "apetal");
		}
	}
	recon->petal=mycalloc(2, petal_t*);
	for(int ir=0; ir<2; ir++){
		int ipowfs=0;
		if(ir==0&&parms->ittfpowfs!=-1){
			ipowfs=parms->ittfpowfs;
		} else if(ir==1&&parms->ittpowfs!=-1){
			ipowfs=parms->ittpowfs;
		} else{
			continue;
		}
		real nembed=2;
		real dsa=powfs[ipowfs].lenslet->pts->dsa;
		real dtheta=parms->powfs[ipowfs].wvlmean/(nembed*dsa);
		real pdtheta=parms->powfs[ipowfs].pixtheta/dtheta;
		dbg("powfs[%d].pdtheta=%g\n", ipowfs, pdtheta);
		if(fabs(pdtheta-1)>0.01){
			warning("TODO: pdtheta!=1 requries resampling PSFs\n");
		}
		//only withtt only for t/t oiwfs unless petal_tt>1. 
		//enable it for TTF OIWFS sometimes results in a clocking gradient pattern.
		int withtt=(parms->powfs[ipowfs].order==1||parms->recon.petal_tt>1)?parms->recon.petal_tt:0;
		recon->petal[ir]=petal_new(powfs[ipowfs].lenslet->pts->loc, powfs[ipowfs].loc->dx, P(powfs[ipowfs].amp, 0),
			pdtheta, parms->powfs[ipowfs].pixblur, parms->aper.npetal, parms->aper.petaltheta, parms->recon.petal_npsf, withtt);
		if(parms->save.setup){
			petal_save(recon->petal[ir], "petal_%d", ir);
		}
#if USE_CUDA
		if(parms->gpu.wfs){//phase retrieval in the GPU of the WFS
			const int igpu=gpu_wfs_igpu((int)P(parms->powfs[ipowfs].wfs, 0));
			for(long isa=0; isa<petal_nsa(recon->petal[ir]); isa++){
				const dmat *amp, *mode, *rmod;
				real fembed;
				petal_gs_input(&amp, &mode, &rmod, &fembed, recon->petal[ir], isa);
				petal_set_gpu(recon->petal[ir], isa, gpu_gs_new(amp, mode, rmod, fembed, igpu));
			}
		}
#endif
	}
}
/**
   Background thread to run the slow petal reconstruction. Sets simu->petal_done
   to 1 when finished.

   @param[in,out] psimu The simulation struct. simu->petal_m is updated from simu->petal_i0.
   @return NULL.
*/
static void *wfsgrad_petal_thread(void *psimu){
	sim_t *simu=(sim_t *)psimu;
	const int nrep=simu->parms->recon.petal_nrep;
	for(int ir=0; ir<2; ir++){
		if(!simu->recon->petal[ir]) continue;//this step is not configured.
		//WFS images are centered between the central pixels; petal_solve() expects (n/2, n/2).
		//Shift a copy: petal_i0[ir,1] is not refreshed for a step that is not due and would be shifted again.
		dcell *ints=dcelldup(P(simu->petal_i0, ir, 1));
		for(long isa=0; isa<PN(ints); isa++){
			dshift_fft(P(ints, isa), 0.5, 0.5);
		}
		dmat *phib=ir==1?P(simu->petal_m, 0):NULL;//2nd step use first step as input (if available).
		petal_solve(NULL, &P(simu->petal_m, ir), simu->recon->petal[ir], ints, phib, nrep);
		dcellfree(ints);
	}
	__atomic_store_n(&simu->petal_done, 1, __ATOMIC_RELEASE);
	return NULL;
}
/**
   Apply the petal estimate of the last reconstruction. With recon.petal=1,
   update the reference vectors of the high order WFS and hand the DM update to
   filter_cl() through simu->dmint_add (filter may run in parallel). With
   recon.petal=2, the petal actuator corrects the petal modes in the pupil,
   which the high order WFS also see, so neither the DM nor the reference
   vectors are changed. The command update is handed to filter_cl() through
   simu->petal_cmd_add. The i0 accumulated so far is discarded, as it was taken
   before the correction and would measure it again.

   @param[in,out] simu The simulation struct.
   @param[in] isim The time step.
   @param[in] irout The step (0: TTF OIWFS, 1: TT OIWFS) whose estimate is used.
   @param[in] rad2m Conversion of the estimate from radian to m.
*/
static void petal_apply(sim_t *simu, int isim, int irout, real rad2m){
	const parms_t *parms=simu->parms;
	//post-processing petalling results
	dmat *petal_out=P(simu->petal_m, irout);
	dadds(petal_out, -dmean(petal_out));//remove piston
	dscale(petal_out, rad2m);//convert to m
	if(parms->plot.run){
		dmat *petal_nm=ddup(petal_out);
		dscale(petal_nm, 1e9);
		plot_history(&simu->petal_hist, &simu->petal_hist_isim, petal_nm, isim, parms, NULL,
			"Petal Estimate", "Petal Piston (nm)", "Petal");
		dfree(petal_nm);
	}
	const real gain=parms->recon.petal_gain;
	if(parms->recon.petal==PETAL_DM){//through the ground DM
		int idm=parms->idmground;
		if(!simu->petal_dm){
			simu->petal_dm=dcellnew(parms->ndm, 1);
		}
		dcellzero(simu->petal_dm);//dmtmp cannot be used here as it is used by filter() which may run in parallel.
		dspmm(&P(simu->petal_dm, idm), simu->recon->apetal, petal_out, "nn", 1);
		if(1){
			warning_once("Remove p/t/t from dm petal offset.\n");
			loc_remove_ptt(P(simu->petal_dm, idm), P(simu->recon->aloc, idm), NULL, NULL, 0);
		}
		for(int jwfs=0; jwfs<parms->nwfs; jwfs++){
			int jpowfs=parms->wfs[jwfs].powfs;
			if(parms->powfs[jpowfs].lo) continue;
			const int jwfsr=parms->recon.glao?jpowfs:jwfs;//GA is indexed by reconstruction WFS
			dcellmm(&P(simu->gradoff, jwfs), P(simu->recon->GA, jwfsr, idm), P(simu->petal_dm, idm), "nn", -gain);
		}
		if(parms->plot.run){
			draw_opd("DM", P(simu->recon->aloc, idm), P(simu->petal_dm, idm),
				(plot_opts_t){.zlim=parms->plot.opdmax, .title="DM Petal Error Signal (Hi)", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "Petal %d", idm);
			plot_gradoff(simu, -1);
		}
	}
	//dmint and petal_cmd are used by filter_cl() and perfevl() which may run in parallel. filter_cl() adds dmint_add to dmint and petal_cmd_add to petal_cmd.
	pthread_mutex_lock(&simu->dmadd_mutex);
	if(parms->recon.petal==PETAL_DM){
		dcelladd(&simu->dmint_add, 1, simu->petal_dm, gain);
	}
	if(simu->petal_cmd&&PN(simu->petal_cmd)==PN(petal_out)){
		dadd(&simu->petal_cmd_add, 1, petal_out, gain);
	}
	pthread_mutex_unlock(&simu->dmadd_mutex);
	/*Discard the i0 accumulated while the thread was running. It was taken before this
	  correction and would measure it again, which overshoots when the thread takes many
	  steps (e.g., with GPU). dmint_add is used by filter_cl() of this or the next step
	  (it may run in parallel), and the WFS sees the DM one step later.*/
	for(int ir=0; ir<2; ir++){
		dcellzero(P(simu->petal_i0, ir, 0));
		P(simu->petal_nacc, ir)=0;
	}
	simu->petal_due=0;
	simu->petal_istart=isim+2;
}
/**
   Reconstruct petal modes. The function is now split into three parts:
   Part 1: accumulate i0 at the end of every WFS frame and mark it due once recon.petal_nframe
   frames are accumulated.
   Part 2: join the background thread once it has finished (or at the last step) and do
   post-processing to update the reference vectors. The DM update is handed to filter_cl()
   through simu->dmint_add as filter may run in parallel. The i0 accumulated so far is
   discarded, as it was taken before the correction and would measure it again.
   Part 3: launch a new background thread for the due i0 when no thread is running. If the
   previous thread is still running, i0 keeps accumulating and the launch is deferred, so the
   main loop never waits for the reconstruction. The step at which the result is applied then
   depends on the speed of the simulation. With recon.petal_async=0, the reconstruction runs
   in this step instead and its result is applied immediately, which is deterministic.

   @param[in,out] simu The simulation struct.
*/
void petal_recon(sim_t *simu){
	const parms_t *parms=simu->parms;

	if(!simu->petal_i0){
		simu->petal_i0=dccellnew(2,2);//first column for accumulation, second column for storage
	}
	if(!simu->petal_m){
		simu->petal_m=dcellnew(3,1);
	}
	if(!simu->petal_nacc){
		simu->petal_nacc=lnew(2,1);
	}
	int isim=simu->wfsisim;
	//The final petal estimate is from the last configured step: TT OIWFS (ir=1) if available, otherwise TTF OIWFS (ir=0).
	const int irout=parms->ittpowfs!=-1?1:0;
	const int ipowfs_out=irout==1?parms->ittpowfs:parms->ittfpowfs;
	if(ipowfs_out==-1) return;//petal_setup_wrap() did not set up any petal reconstructor.
	const real rad2m=parms->powfs[ipowfs_out].wvlmean/TWOPI;//radian to m
	for(int ir=0; ir<2; ir++){
		int ipowfs=0;
		if(ir==0&&parms->ittfpowfs!=-1){
			ipowfs=parms->ittfpowfs;
		} else if(ir==1&&parms->ittpowfs!=-1){
			ipowfs=parms->ittpowfs;
		}else{
			continue;
		}
		const int dtrat=parms->powfs[ipowfs].dtrat;
		if((isim+1)%dtrat!=0) continue;//the image is complete at the end of a WFS frame
		const int isim0=isim+1-dtrat;//first step of the frame
		if(isim0<parms->powfs[ipowfs].phystep || isim0<parms->recon.petal_step || isim0<simu->petal_istart) continue;
		int iwfs=(int)P(parms->powfs[ipowfs].wfs, 0);
		dcelladd(&P(simu->petal_i0, ir, 0), 1, P(simu->ints, iwfs), 1);
		if(++P(simu->petal_nacc, ir)>=parms->recon.petal_nframe){
			simu->petal_due|=1<<ir;
		}
	}
	if(simu->petal_running && (__atomic_load_n(&simu->petal_done, __ATOMIC_ACQUIRE) || isim+1==parms->sim.end)){//join previous thread and finish up
		pthread_join(simu->petal_thread, NULL);
		simu->petal_running=0;
		petal_apply(simu, isim, irout, rad2m);
	}
	if(simu->petal_due && !simu->petal_running && isim+1<parms->sim.end){//launch a thread to do the task
		for(int ir=0; ir<2; ir++){
			if(!(simu->petal_due&(1<<ir))) continue;
			//normalization is not necessary
			if(parms->save.recon){
				writebin(P(simu->petal_i0, ir, 0), "petal_i0_%d_%d", ir, isim);
			}
			//The thread reads petal_i0[ir,1] only. petal_i0[ir,0] keeps accumulating while it runs.
			dcelladd(&P(simu->petal_i0, ir, 1), 0, P(simu->petal_i0, ir, 0), 1);
			dcellzero(P(simu->petal_i0, ir, 0));
			P(simu->petal_nacc, ir)=0;
		}
		simu->petal_due=0;
		simu->petal_isim=isim;
		simu->petal_done=0;
		if(parms->recon.petal_async){
			simu->petal_running=1;
			pthread_create(&simu->petal_thread, NULL, wfsgrad_petal_thread, simu);
		}else{//reconstruct now and apply the result in this step: deterministic
			wfsgrad_petal_thread(simu);
			petal_apply(simu, isim, irout, rad2m);
		}
	}
}
/**
   Apply the pending petal control update to the command. Called by
   filter_cl() with dmadd_mutex locked, when perfevl and wfsgrad are done.

   @param[in,out] simu The simulation struct.
*/
void petal_cmd_update(sim_t *simu){
	if(!simu->petal_cmd_add) return;
	dadd(&simu->petal_cmd, 1, simu->petal_cmd_add, 1);
	dfree(simu->petal_cmd_add);
#if USE_CUDA
	if(simu->parms->recon.petal==PETAL_ACTUATOR&&(simu->parms->gpu.wfs||simu->parms->gpu.evl)){
		gpu_petal_cmd2gpu(simu->petal_cmd);
	}
#endif
}
