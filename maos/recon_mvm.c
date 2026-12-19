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
#include "recon.h"
#include "mvm_client.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
/**
   \file recon_mvm.c

   Contains routines that setup the matrix for matrix vector multiply

*/
/**
   Assemble the MVM matrix for the least squares reconstructor (recon.alg is RECON_LSR).

   @param[in,out] recon The reconstruction struct. recon->MVM is set.
   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
*/
static void
setup_recon_lsr_mvm(recon_t* recon, const parms_t* parms, const powfs_t* powfs){
	info("Assembling LSR MVM in CPU\n");
	dcell* MVM=NULL;
	if(recon->LR.Mfun||parms->lsr.alg==ALG_CG){
	/*
	  First create an identity matrix. then solve each column one by one.
	*/
		const int ndm=parms->ndm;
		const int nwfs=parms->nwfsr;
		int ntotgrad=0;
		long* ngrad=P(recon->ngrad);
		for(int iwfs=0; iwfs<nwfs; iwfs++){
			int ipowfs=parms->wfsr[iwfs].powfs;
			ntotgrad+=powfs[ipowfs].saloc->nloc*2;
		}
		MVM=dcellnew(ndm, nwfs);
		for(int iwfs=0; iwfs<nwfs; iwfs++){
			int ipowfs=parms->wfsr[iwfs].powfs;
			if(!parms->powfs[ipowfs].skip){
				for(int idm=0; idm<ndm; idm++){
					P(MVM,idm,iwfs)=dnew(P(recon->anloc,idm), powfs[ipowfs].saloc->nloc*2);
				}
			}
		}

		dcell* res=NULL;
		int curg=0, curwfs=0;
		dmat* eye=dnew(ntotgrad, 1);
		dcell* eyec=d2cellref(eye, ngrad, nwfs);
		for(int ig=0; ig<ntotgrad; ig++){
			info_progress(ig, ntotgrad);
			if(ig) P(eye,ig-1)=0;
			P(eye,ig)=1;
			if(!parms->powfs[parms->wfsr[curwfs].powfs].skip){
				dcellzero(res);
				muv_solve(&res, &recon->LL, &recon->LR, eyec);
			}
			for(int idm=0; idm<ndm; idm++){
				dmat* to=P(MVM,idm,curwfs);
				if(to){
					memcpy(PCOL(to, curg), P(P(res,idm)), NX(to)*sizeof(real));
				}
			}
			curg++;
			if(curg>=ngrad[curwfs]){
				curwfs++;
				curg=0;
			}
		}
		dcellfree(res);
		dcellfree(eyec);
		dfree(eye);
	} else{
		dcell* LR=NULL;
		if(P(recon->LR.M,0)->id==M_REAL){
			LR=dcelldup(dcell_cast(recon->LR.M));//copy: modified below
		} else{
			dspcellfull(&LR, dspcell_cast(recon->LR.M), 'n', 1);
		}
		if(recon->LR.U&&recon->LR.V){
			dcellmm(&LR, recon->LR.U, recon->LR.V, "nt", -1);
		}
		muv_solve(&MVM, &recon->LL, NULL, LR);
		dcellfree(LR);
	}
	recon->MVM=dcell2m(MVM);
	dcellfree(MVM);
}


/**
   Assemble the MVM matrix for the minimum variance reconstructor (recon.alg is
   RECON_MVR) with mvm_mvr() from the tomography and fitting operators, using
   the algorithms set by tomo.alg and fit.alg. The actuators are solved on the
   threads, each with one thread (recon->nthread is 1 meanwhile).

   @param[in,out] recon The reconstruction struct. recon->MVM is set.
   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
*/
static void
setup_recon_mvr_mvm(recon_t* recon, const parms_t* parms, const powfs_t* powfs){
	info("Assembling MVR MVM in CPU\n");
	const int nwfs=parms->nwfsr;
	lmat* ngrad=lnew(nwfs, 1);
	for(int iwfs=0; iwfs<nwfs; iwfs++){
		int ipowfs=parms->wfsr[iwfs].powfs;
		if(!parms->powfs[ipowfs].skip){
			P(ngrad, iwfs)=powfs[ipowfs].saloc->nloc*2;
		}
	}
	const int recon_nthread=recon->nthread;
	recon->nthread=1;//make sure only 1 thread is used per actuator
	recon->MVM=mvm_mvr(&recon->fit->FL, &recon->fit->FR, &recon->RL, &recon->RR, recon->anloc, ngrad, recon->actcpl);
	recon->nthread=recon_nthread;//restore for the simulation (e.g., fdpcg_apply)
	lfree(ngrad);
}

/**
   Assemble matrix to do matrix vector multiply. Split from setup_recon because GPU may be used.

   @param[in] parms The parameter struct.
   @param[in,out] recon The reconstruction struct. recon->MVM is set if not already.
   @param[in] powfs The powfs struct array.
*/
void setup_recon_mvm(const parms_t* parms, recon_t* recon, const powfs_t* powfs){
	TIC;tic;
	if(!parms->recon.mvm) return;
	if(!recon->MVM){//GPU has not assembled the MVM.
		if(parms->recon.alg==RECON_MVR){
			setup_recon_mvr_mvm(recon, parms, powfs);
		} else{
			setup_recon_lsr_mvm(recon, parms, powfs);
		}
	}
	if(!parms->load.mvm&&(parms->save.setup||parms->save.mvm||parms->save.recon)){
		writebin(recon->MVM, "MVM.bin");
	}
	if(parms->sim.mvmport){
		mvm_client_init(parms->sim.mvmhost, parms->sim.mvmport, recon->MVM, parms->sim.mvmngpu);
	}
	toc2("setup_recon_mvm");
}
/**
   Rebuild the MVM after the reconstructor is updated during simulation (NEA
   update by sim_update_recon_nea() or turbulence profile update by
   sim_update_recon_cn2(), and their restoration at the start of a seed). The
   MVM is assembled in GPU if gpu.tomo and gpu.fit are set, otherwise in CPU,
   and copied to the GPU reconstructor if the GPU does the MVM. It is not saved.
   A loaded MVM (load.mvm) or the one in the MVM server (sim.mvmport) is not
   updated.

   @param[in] parms The parameter struct.
   @param[in,out] recon The reconstruction struct. recon->MVM is replaced.
   @param[in] powfs The powfs struct array.
*/
void setup_recon_mvm_update(const parms_t* parms, recon_t* recon, const powfs_t* powfs){
	if(!parms->recon.mvm||parms->sim.idealtomo) return;
	if(parms->load.mvm){
		warning("The loaded MVM (load.mvm) is not updated with the reconstructor.\n");
		return;
	}
	if(parms->sim.mvmport){
		warning("The MVM in the MVM server (sim.mvmport) is not updated with the reconstructor.\n");
		return;
	}
	TIC;tic;
	info("Rebuild the MVM.\n");
	dfree(recon->MVM);
#if USE_CUDA
	if(parms->gpu.tomo&&parms->gpu.fit){
		gpu_update_recon_mvm(parms, recon);//assemble in GPU and use it.
	}
#endif
	if(!recon->MVM){
		if(parms->recon.alg==RECON_MVR){
			setup_recon_mvr_mvm(recon, parms, powfs);
		} else{
			setup_recon_lsr_mvm(recon, parms, powfs);
		}
	}
#if USE_CUDA
	if(parms->gpu.lsr){//LSR (gpu.tomo and gpu.fit are not set)
		gpu_update_recon_mvm(parms, recon);//copy to GPU.
	}
#endif
	toc2("setup_recon_mvm_update");
}
