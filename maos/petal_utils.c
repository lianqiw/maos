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
/**
   Setup petaling mode control when recon.petal is set: petal modes on the ground
   DM (recon->apetal) and petal reconstructors for the TTF and TT OIWFS.

   @param[in,out] recon The reconstruction struct. apetal and petal are allocated and set.
   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
*/
void petal_setup_wrap(recon_t *recon, const parms_t *parms, const powfs_t *powfs){
	if(!parms->recon.petal) return;
	int idm=parms->idmground;
	recon->apetal=petal_mkh_loc(P(recon->aloc,idm), 6, parms->aper.rot);
	if(parms->save.setup){
		writebin(recon->apetal, "apetal");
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
		real dsa=powfs[ipowfs].pts->dsa;
		real dtheta=parms->powfs[ipowfs].wvlmean/(nembed*dsa);
		real pdtheta=parms->powfs[ipowfs].pixtheta/dtheta;
		dbg("powfs[%d].pdtheta=%g\n", ipowfs, pdtheta);
		if(fabs(pdtheta-1)>0.01){
			warning("TODO: pdtheta!=1 requries resampling PSFs\n");
		}
		//only withtt only for t/t oiwfs unless petaltt>1. 
		//enable it for TTF OIWFS sometimes results in a clocking gradient pattern.
		int withtt=(parms->powfs[ipowfs].order==1||parms->recon.petaltt>1)?parms->recon.petaltt:0;
		recon->petal[ir]=petal_setup(powfs[ipowfs].pts->loc, powfs[ipowfs].loc->dx, P(powfs[ipowfs].amp, 0),
			pdtheta, parms->powfs[ipowfs].pixblur, parms->aper.rot, parms->recon.petalnpsf, withtt);
		if(parms->save.setup){
			petal_save(recon->petal[ir], "petal_%d", ir);
		}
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
	const int nrep=8;
	for(int ir=0; ir<2; ir++){
		if(!simu->recon->petal[ir]) continue;//this step is not configured.
		dmat *phib=ir==1?P(simu->petal_m, 0):NULL;//2nd step use first step as input (if available).
		petal_solve(NULL, &P(simu->petal_m, ir), simu->recon->petal[ir], P(simu->petal_i0, ir, 1), phib, nrep);
	}
	__atomic_store_n(&simu->petal_done, 1, __ATOMIC_RELEASE);
	return NULL;
}
/**
   Reconstruct petal modes. The function is now split into three parts:
   Part 1: accumuate i0 at every time step and mark it due if a reconstruction is due.
   Part 2: join the background thread once it has finished (or at the last step) and do
   post-processing to update the reference vectors. The DM update is handed to filter_cl()
   through simu->dmint_add as filter may run in parallel.
   Part 3: launch a new background thread for the due i0 when no thread is running. If the
   previous thread is still running, i0 keeps accumulating and the launch is deferred, so the
   main loop never waits for the reconstruction.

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
		if(isim<parms->powfs[ipowfs].phystep || isim<parms->recon.petalstep) continue;
		int iwfs=(int)P(parms->powfs[ipowfs].wfs, 0);
		dcelladd(&P(simu->petal_i0, ir, 0), 1, P(simu->ints, iwfs), 1);
		if((isim+1-parms->powfs[ipowfs].step)%parms->recon.petaldtrat==0){
			simu->petal_due|=1<<ir;
		}
	}
	if(simu->petal_running && (__atomic_load_n(&simu->petal_done, __ATOMIC_ACQUIRE) || isim+1==parms->sim.end)){//join previous thread and finish up
		pthread_join(simu->petal_thread, NULL);
		simu->petal_running=0;
		//post-processing petalling results
		dmat *petal_out=P(simu->petal_m, irout);
		dadds(petal_out, -dmean(petal_out));//remove piston
		dshow(petal_out, "Step%6d (from %d): petal output:", isim, simu->petal_isim);
		dscale(petal_out, rad2m);//convert to m
		int idm=parms->idmground;
		if(!simu->petal_dm){
			simu->petal_dm=dcellnew(parms->ndm, 1);
		}
		dcellzero(simu->petal_dm);//dmtmp cannot be used here as it is used by filter() which may run in parallel.
		real gain=parms->recon.petaldtrat==1?0.5:1;//gain of 1 can be used if peltadtrat>1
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
			int draw_single_save=draw_single; draw_single=0;
			drawopd("DM", P(simu->recon->aloc, idm), P(simu->petal_dm, idm), parms->plot.opdmax, "DM Petal Error Signal (Hi)", "x (m)", "y (m)", "Petal %d", idm);
			plot_gradoff(simu, -1);
			draw_single=draw_single_save;
		}
		//dmint is used by filter_cl() which may run in parallel. filter_cl() adds dmint_add to dmint.
		pthread_mutex_lock(&simu->dmadd_mutex);
		dcelladd(&simu->dmint_add, 1, simu->petal_dm, gain);
		pthread_mutex_unlock(&simu->dmadd_mutex);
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
		}
		simu->petal_due=0;
		simu->petal_isim=isim;
		simu->petal_done=0;
		simu->petal_running=1;
		pthread_create(&simu->petal_thread, NULL, wfsgrad_petal_thread, simu);
	}
}
