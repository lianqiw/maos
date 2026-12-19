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
#include <unistd.h>
#include <search.h>
#include <sys/stat.h>
#include <sys/types.h>
#include "common.h"
#include "recon.h"
#include "recon_utils.h"
#include "powfs.h"
#include "sim.h"
#include "sim_utils.h"
#include "plot_utils.h"
#include "fdpcg.h"
#include "save.h"
#include "segment_utils.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
#if HAVE_NUMA_H
#include <numa.h>
#endif
extern int KEEP_MEM;

int sim_pipe[2]={0,0};
/**
   \file sim.c

   Contains main simulation blocks.
*/
/**
   Initialize the simulation runtime data struct.
   \callgraph

   @param[in] iseed Index of the seed in parms->sim.seeds.
   @return Newly allocated simulation struct, also stored in global->simu; freed with sim_free(). NULL if
   another MAOS holds the lock for this seed.
*/
sim_t* maos_iseed(int iseed){
	const parms_t* parms=global->parms;
	powfs_t* powfs=global->powfs;
	aper_t* aper=global->aper;
	recon_t* recon=global->recon;
	if(parms->fdlock&&parms->fdlock[iseed]<0){
		warning("Another MAOS is already running. Skip seed %ld\n",
			P(parms->sim.seeds, iseed));
		return 0;
	}
	sim_t* simu=sim_init(parms, powfs, aper, recon, iseed);
	if(iseed==0) simu->tk_s0=myclockd();
	simu->tk_si=myclockd();
	global->simu=simu;
	global->iseed=iseed;

	if(parms->atm.frozenflow){
		genatm(simu);/*Generating atmospheric screen(s) that frozen flows.*/
		if(parms->tomo.predict){
			if(recon->HXWtomo){
				setup_recon_HXW(simu->recon, simu->parms, simu->atm);
			}
			if(parms->tomo.precond==PCG_FD){
				fdpcg_free(recon->fdpcg);
				recon->fdpcg=fdpcg_prepare(parms, recon, powfs, parms->tomo.predict?simu->atm:NULL);
			}
		}
	}
#if USE_CUDA
	if(parms->gpu.evl||parms->gpu.wfs){
		/*Put here for the initial transfer to avoid messing up timing due to transfering. */
		gpu_atm2gpu(simu->atm, simu->atmscale, parms, iseed, parms->sim.start);/*takes 0.4s for NFIRAOS. */
	}
	if(parms->tomo.predict&&parms->gpu.tomo&&!parms->recon.mvm){
		gpu_update_recon_cn2(parms, recon);//the wind velocity of the seed for prediction
	}
#endif
	if(parms->tomo.predict&&parms->recon.mvm&&parms->atm.frozenflow){
		//The MVM, assembled with the tomography, predicts with the wind velocity of the seed (genatm()).
		setup_recon_mvm_update(parms, recon, powfs);
	}
	return simu;
}
/**
   Prepare before each isim

   @param[in,out] simu Simulation data.
*/
void prepare_isim(sim_t *simu){
	const parms_t *parms=simu->parms;
	recon_t *recon=simu->recon;

	if(!parms->atm.frozenflow){
		//Do not put this one inside parallel single so that FFT can use parallel for
		genatm(simu);
		/*re-seed the atmosphere in case atm is loaded from shm/file */
		seed_rand(simu->atm_rand, lrand(simu->init_rand));
	}
#if USE_CUDA
	if(parms->gpu.evl||parms->gpu.wfs){
	/*may need to copy another part */
		gpu_atm2gpu(simu->atm, simu->atmscale, parms, simu->iseed, simu->perfisim);
	}
#endif
	update_wfsflags(simu);
	if(simu->wfsisim>parms->sim.start){
		sim_update_sodium(simu);
	}
	if(parms->sim.dmproj){
		/* temporarily disable FR.M so that Mfun is used.*/
		cell *FRM=recon->fit->FR.M; recon->fit->FR.M=NULL;
		/* Mfun traces the atmosphere at reconisim, which lags by one step in
		 closed loop. dmproj is used at wfsisim and perfisim. No other task runs now.*/
		const int reconisim=simu->reconisim; simu->reconisim=simu->wfsisim;
		muv_solve(&simu->dmproj, &recon->fit->FL, &recon->fit->FR, NULL);
		simu->reconisim=reconisim;
		recon->fit->FR.M=FRM;/*set FR.M back*/
		if(parms->save.dm){
			zfarr_push(simu->save->dmproj, simu->wfsisim, simu->dmproj);
		}
		if(parms->plot.run&&simu->dmproj){
			plot_dm(parms, recon, simu->dmproj, 0, "ATM to DM Projection (Hi)", "Proj Hi");
		}
		if(!parms->fit.square){
			/* Embed DM commands to a square array for fast ray tracing */
			for(int idm=0; idm<parms->ndm; idm++){
				loc_embed(P(simu->dmprojsq, idm), P(recon->aloc, idm), P(simu->dmproj, idm), 1, 0);
			}
		}
#if USE_CUDA
		if(parms->gpu.evl||parms->gpu.wfs){
			gpu_dmproj2gpu(simu->dmprojsq);
		}
#endif
	}
	if(!simu->pause&&parms->sim.end>10+parms->sim.start&&parms->sim.dtrat_hi+simu->wfsisim<parms->sim.end&&!signal_caught){
		draw_single=1;//Only draw active frame.
	} else{
		draw_single=0;
	}
}
/**
   Rebuild the NEA dependent part of the reconstructor (saneai, the dithering
   DM mode reconstructor, and the control matrices of setup_recon_control()) on
   CPU and GPU.

   @param[in,out] simu Simulation data.
   @param[in] runtime 1: use the NEA updated during simulation (powfs.rt, see
   dither_post()). 0: restore the setup-time reconstructor at the start of a seed
   (the caller resets recon->wt, r0, and L0 with setup_recon_wt()).

   The MVM, if used, is rebuilt (setup_recon_mvm_update()), followed by the
   other parts that depend on saneai or the reconstructor: the noise
   propagation estimate recon->sigmanhi (recon.psd=2) and the segment
   reconstructor (recon.segment, CPU only). The noise covariance recon->ecnn
   (sim.ecnn) is a setup-time diagnostic and is not updated.
*/
void sim_update_recon_nea(sim_t *simu, int runtime){
	const parms_t *parms=simu->parms;
	recon_t *recon=simu->recon;
	setup_recon_saneai(recon, parms, simu->powfs, runtime);
	setup_recon_dither_dm(recon, simu->powfs, parms);//depends on saneai
	setup_recon_control(recon, parms, simu->powfs);
	recon->nea_update=runtime;
	if(parms->gpu.tomo&&simu->opdr){
		dcellzero(simu->opdr);//zero out warm restart data. [essential in GPU.]
	}//In CPU, keep it as the initial guess of CG. Zeroing it makes evl.tomo evaluate a zero tomography result for one step.
#if USE_CUDA
	if(parms->gpu.tomo){
		gpu_update_recon_control(parms, recon);
	}
#endif
	setup_recon_mvm_update(parms, recon, simu->powfs);
	setup_recon_sigmanhi(recon, parms, 0);//needs the MVM
	if(parms->recon.segment){
		segment_update(simu);//uses saneai
	}
}
/**
   Update the tomography regularization (and the MVM) with the turbulence
   profile in recon->wt, r0, and L0 on CPU and GPU.

   @param[in,out] simu Simulation data.
   @param[in] runtime 1: use the profile estimated during simulation (cn2est_isim()).
   0: restore the setup-time reconstructor at the start of a seed (the caller,
   sim_restore_setup(), resets recon->wt, r0, and L0 with setup_recon_wt()).
*/
void sim_update_recon_cn2(sim_t *simu, int runtime){
	const parms_t *parms=simu->parms;
	recon_t *recon=simu->recon;
	setup_recon_update_cn2(recon, parms);//also updates GPU (at a seed restore, sim_restore_setup() has reset recon->wt, r0, and L0)
	setup_recon_mvm_update(parms, recon, simu->powfs);
	recon->cn2_update=runtime;
}
/**
   Post process each isim: update the reconstructor if requested by simu->tomo_update,
   and the segment control estimator if requested by simu->segment_rebuild.

   @param[in,out] simu Simulation data.
*/
void postproc_isim(sim_t *simu){
	int segment_done=0;
	if(simu->tomo_update){//This part causes random CUDA error in Geforce.
		if(simu->tomo_update==1){//Only update cn2 regularization term
			sim_update_recon_cn2(simu, 1);
		} else{//Also update noise in reconstructor, with the NEA updated by dither_post(). Includes the cn2 regularization.
			sim_update_recon_nea(simu, 1);
			segment_done=1;
		}
		simu->tomo_update=0;
	}
	if(simu->segment_rebuild){//the model of the images changed (recon.segment_phy)
		if(!segment_done){
			segment_update(simu);
		}
		simu->segment_rebuild=0;
	}
}

/*Wrappers with the thread_fun signature for QUEUE().*/
static void *reconstruct_job(void *simu){ return reconstruct((sim_t *)simu); }
static void *perfevl_job(void *simu){ return perfevl((sim_t *)simu); }
static void *wfsgrad_job(void *simu){ return wfsgrad((sim_t *)simu); }
/**
   Simulation for each time step.

   Callable from matlab.
   \callgraph

   @param[in] isim Time step index.
*/
void maos_isim(int isim){
	sim_t* simu=global->simu;
	const parms_t* parms=simu->parms;
	int simstart=parms->sim.start;
	tp_counter_t group={0};
	extern int NO_RECON, NO_WFS, NO_EVL;
	if(isim==simstart+1){//skip slow first step.
		simu->tk_i1=myclockd();
	}
	simu->tk_istart=myclockd();//step start time
	simu->wfsisim=isim;
	simu->perfisim=isim;
	simu->status->isim=isim;
	if(!parms->sim.closeloop){
		simu->reconisim=isim;
	} else{//work on gradients from last time step for parallelization.
		simu->reconisim=isim-1;
	}
	prepare_isim(simu);
	if(PARALLEL==1){
		/*
		  We do the big loop in parallel to make better use the
		  CPUs. Notice that the reconstructor is working on grad from
		  last time step so that there is no confliction in data access.

		  Launch perfevl_pre and wfsgrad_pre to allow gpu code to execute in advance.
		*/

		//With tomo.ahst_idealngs=2, perfevl sets simu->Merr_lo used by reconstruct, so it runs first (as with PARALLEL=0).
		const int evl_first=parms->tomo.ahst_idealngs==2;
		if(!NO_RECON&&!evl_first){
			/*It uses the gradients of the last step, so it runs concurrently
			  with the WFS and evaluation of this step. Queued before them,
			  as the wait for their GPU queueing below waits for all the
			  tasks queued before (OpenMP taskwait).*/
			QUEUE(&group, reconstruct_job, simu, 1, 0);
		}
		{//Queue the GPU work of perfevl and wfsgrad (no stream sync). Wait for these tasks only before calling sync.
			tp_counter_t group_pre={0};
#if _OPENMP >= 201511
#pragma omp taskgroup
#endif
			{
				if(parms->gpu.evl&&!NO_EVL){
					QUEUE_THREAD(&group_pre, simu->perfevl_pre, 0);
				}
				if(parms->tomo.ahst_idealngs!=1&&parms->gpu.wfs&&!NO_WFS){
					QUEUE_THREAD(&group_pre, simu->wfsgrad_pre, 0);//task for each wfs
				}
			}
#if !(_OPENMP >= 201511)
			WAIT(&group_pre, 0);
#endif
			(void)group_pre;
		}
		if(!NO_EVL&&evl_first){
			QUEUE(&group, perfevl_job, simu, 1, 0);
			WAIT(&group, 0);
		}
		if(!NO_RECON&&evl_first){
			QUEUE(&group, reconstruct_job, simu, 1, 0);
		}
		if(!NO_EVL&&!evl_first){
			QUEUE(&group, perfevl_job, simu, 1, 0);
		}
		if(!NO_WFS){
			if(parms->tomo.ahst_idealngs==1){
				/*when we want to apply idealngs correction, wfsgrad need to wait for perfevl. */
				WAIT(&group, 0);
			}
			QUEUE(&group, wfsgrad_job, simu, 1, 0);
		}
		if(!NO_RECON){
			//wait for all tasks to finish before modifying grad and dmreal
			WAIT(&group, 0);
			shift_grad(simu);/*before filter() */
			filter_dm(simu);/*updates dmreal, so has to be after prefevl/wfsgrad is done. */
		}
		WAIT(&group, 0);
	} else{/*PARALLEL=0: do the big loop in serial mode. */
		if(parms->sim.closeloop){
			if(!NO_EVL) perfevl(simu);/*before wfsgrad so we can apply ideal NGS modes */
			if(!NO_WFS)	wfsgrad(simu);/*output grads to gradcl, gradol */
			if(!NO_RECON){
				reconstruct(simu);/*uses grads from gradlast cl, gradlast ol. */
				shift_grad(simu);
				filter_dm(simu);
			}
		} else{/*in OL mode,  */
			if(!NO_WFS)	wfsgrad(simu);
			if(!NO_RECON){
				shift_grad(simu);
				reconstruct(simu);
				filter_dm(simu);
			}
			if(!NO_EVL) perfevl(simu);
		}
	}
	postproc_isim(simu);
	simu->tk_iend=myclockd();
	print_progress(simu);
}
/**
   Closed loop simulation main loop.

   It calls sim_init() to initialize the simulation struct, and then calls
   maos_isim() for each simulation time step. Arranged this way so that
   maos_isim() can be called from matlab.
   \callgraph
*/
void maos_sim(){
	const parms_t* parms=global->parms;
	int simend=parms->sim.end;
	int simstart=parms->sim.start;
	if(sim_pipe[0]==0){
		if(pipe(sim_pipe)){
			sim_pipe[0]=-1;//indicate error
			sim_pipe[1]=-1;//indicate error
			info_errno("pipe");
		}
	}
	dbg("PARALLEL=%d, NTHREAD=%d\n", PARALLEL, NTHREAD);
	long rescount=0;
	dmat* restot=dnew(parms->evl.nmod, 1);
	dmat* psfstrehl=NULL;//Strehl ratio of the time averaged PSF summed over seeds
	long nstrehl=0;
	for(int iseed=0; iseed<parms->sim.nseed&&!signal_caught; iseed++){
		sim_t* simu=NULL;
		while(iseed<parms->sim.nseed&&!(simu=maos_iseed(iseed))){//skip seeds locked by another maos
			iseed++;
		}
		if(!simu) break;
#ifdef HAVE_NUMA_H
		numa_set_localalloc();
#endif
		for(int isim=simstart; isim<simend&&!signal_caught; isim++){
			maos_isim(isim);
			if(simu->pause>0&&isim%simu->pause==0){
				simu->pause=mypause(0, sim_pipe[0]);
			}
		}/*isim */
		const long nsim=simu->perfisim+1;//number of steps evaluated (less than sim.end if the run stopped early)
		/*The mean is averaged from evl.isim (after 0.2 of the steps by default), or over
		  all steps in open loop. A fixed starting point keeps the number of
		  steps averaged, and therefore the reported mean, independent of
		  rounding differences (e.g., GPU vs CPU or the number of threads),
		  which moved a starting point detected from the convergence of the
		  error.*/
		long isim0=parms->sim.evlol?simstart:parms->evl.isim;//at least sim.start: steps before it are not simulated (NAN)
		if(isim0>=nsim) isim0=(simstart+nsim)/2;//the run stopped early
		if(isim0>nsim) isim0=nsim;//nothing evaluated
		/*Compute average performance*/
		const dmat* cle=parms->sim.evlol?simu->ole:simu->cle;
		for(long i=isim0; i<nsim; i++){
			for(long imod=0; imod<parms->evl.nmod; imod++){
				P(restot, imod)+=P(cle, imod, i);
			}
		}
		rescount+=(nsim-isim0);

		simu->status->clerrhi=sqrt(P(restot, 2)/rescount)*1e9;
		simu->status->clerrlo=sqrt(P(restot, 1)/rescount)*1e9;
		simu->status->tot=simu->status->mean;
#if defined(__linux__) || defined(__APPLE__)
		scheduler_report(simu->status);
#endif
		if(simu->psfstrehl){
			dadd(&psfstrehl, 1, simu->psfstrehl, 1);
			nstrehl++;
		}
		sim_free(simu);
		remove_lock(parms->fdlock, parms->fnlock, P(parms->sim.seeds), PN(parms->sim.seeds), iseed, signal_caught==0);
		global->simu=NULL;
	}/*seed */

	info3("Mean: ");
	for(long imod=0; imod<parms->evl.nmod; imod++){
		info3("%.4g ", sqrt(P(restot, imod)/rescount)*1e9);//4 significant digits
	}
	info3(" nm (%ld points).\n", rescount);
	dfree(restot);
	if(psfstrehl){/*Strehl ratio of the time averaged PSF (center value) averaged over seeds*/
		info3("%-16s", "Wavelength (um):");
		for(long iwvl=0; iwvl<NX(psfstrehl); iwvl++){
			info3(" %6g", P(parms->evl.wvl, iwvl)*1e6);
		}
		info3("\n");
		for(int icol=1; icol>=0; icol--){//open loop, then closed loop
			if(isnan(P(psfstrehl, 0, icol))) continue;//not computed
			info3("%-16s", icol?"PSF Strehl OL:":"PSF Strehl CL:");
			for(long iwvl=0; iwvl<NX(psfstrehl); iwvl++){
				info3(" %6.3f", P(psfstrehl, iwvl, icol)/nstrehl);
			}
			info3("\n");
		}
		dfree(psfstrehl);
	}
}
