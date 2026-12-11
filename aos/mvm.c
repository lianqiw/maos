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
#include "mvm.h"
/**
   \file mvm.c
   Assembly of the MVM control matrix. See mvm.h.
*/
typedef struct{
	const muv_t *FL, *FR, *RL, *RR;
	const lmat *nact;   /**<Number of actuators of each DM*/
	const dcell *actcpl;/**<Coupling of each actuator. May be NULL*/
	dcell *MVMt;        /**<The transpose of the MVM, ngrad*nact blocks of each WFS and DM*/
	long (*curp)[2];    /**<The DM and actuator index of each actuator*/
	long ntotact;       /**<Total number of actuators*/
}mvm_mvr_t;
/**
   The rows of the MVM for a range of actuators: FLI=FL^-1*e, FRT=FR'*FLI,
   RLT=RL^-1*FRT, and RRT=RR'*RLT, the row of the actuator.

   @param[in] info [info->start, info->end) is the range of actuators. info->data is mvm_mvr_t.
   @return NULL.
*/
static void *mvm_mvr_iact(thread_t *info){
	mvm_mvr_t *data=(mvm_mvr_t *)info->data;
	const long ndm=NX(data->nact);
	const long nwfs=NX(data->MVMt);
	dcell *FLI=NULL;
	dcell *FRT=NULL;
	dcell *RLT=NULL;
	dcell *RRT=NULL;
	dmat *eye=dnew(data->ntotact, 1);
	dcell *eyec=d2cellref(eye, P(data->nact), ndm);
	TIC;tic;
	for(long iact=info->start; iact<info->end; iact++){
		const long curdm=data->curp[iact][0];
		const long curact=data->curp[iact][1];
		if(data->actcpl&&P(P(data->actcpl, curdm), curact)<EPS){
			continue;
		}
		dcellzero(FRT);
		dcellzero(RRT);
		/*Apply F_L*/
		P(eye, iact)=1;
		muv_solve(&FLI, data->FL, NULL, eyec);
		P(eye, iact)=0;
		/*Apply F_R'*/
		muv_trans(&FRT, data->FR, FLI, 1);
		/*Apply R_L*/
		dcellzero(RLT);//no warm restart.
		muv_solve(&RLT, data->RL, NULL, FRT);
		/*Apply R_R'*/
		muv_trans(&RRT, data->RR, RLT, 1);
		for(long iwfs=0; iwfs<nwfs; iwfs++){
			dmat *to=P(data->MVMt, iwfs, curdm);
			if(to){
				memcpy(PCOL(to, curact), P(P(RRT, iwfs)), NX(to)*sizeof(real));
			}
		}
		info("Mean time is %.3f seconds\n", (myclockd()-tk)/(1+iact-info->start));
	}
	dcellfree(FLI);
	dcellfree(FRT);
	dcellfree(RLT);
	dcellfree(RRT);
	dfree(eye);
	dcellfree(eyec);
	return NULL;
}
/**
   Assemble the MVM of the minimum variance reconstructor, a=MVM*g with
   MVM=FL^-1*FR*RL^-1*RR, from its rows: each actuator is solved for with the
   transposes of the operators (they are symmetric for the left hand sides), with
   the actuators on the threads. The operators must be thread safe (as the
   functions of aos/tomo.h, aos/dmfit.h, and aos/turbreg.h are).

   @param[in] FL The left hand side of DM fitting.
   @param[in] FR The right hand side of DM fitting.
   @param[in] RL The left hand side of tomography.
   @param[in] RR The right hand side of tomography.
   @param[in] nact Number of actuators of each DM.
   @param[in] ngrad Number of gradients of each WFS; 0 for a WFS not used (no columns in the MVM).
   @param[in] actcpl Coupling of each actuator to the aperture; an actuator below EPS has a zero row. May be NULL.
   @return The MVM, (sum nact)*(sum ngrad).
*/
dmat *mvm_mvr(const muv_t *FL, const muv_t *FR, const muv_t *RL, const muv_t *RR,
	const lmat *nact, const lmat *ngrad, const dcell *actcpl){
	if(!FL||!FR||!RL||!RR||!nact||!ngrad){
		error("Invalid input: FL, FR, RL, RR, nact, and ngrad are required\n");
	}
	const long ndm=NX(nact);
	const long nwfs=NX(ngrad);
	long ntotact=0;
	for(long idm=0; idm<ndm; idm++){
		ntotact+=P(nact, idm);
	}
	long (*curp)[2]=(long(*)[2])mymalloc(ntotact*2, long);
	for(long idm=0, count=0; idm<ndm; idm++){
		for(long iact=0; iact<P(nact, idm); iact++){
			curp[count][0]=idm;
			curp[count][1]=iact;
			count++;
		}
	}
	dcell *MVMt=dcellnew(nwfs, ndm);
	for(long idm=0; idm<ndm; idm++){
		for(long iwfs=0; iwfs<nwfs; iwfs++){
			if(P(ngrad, iwfs)>0){
				P(MVMt, iwfs, idm)=dnew(P(ngrad, iwfs), P(nact, idm));
			}
		}
	}
	mvm_mvr_t data={FL, FR, RL, RR, nact, actcpl, MVMt, curp, ntotact};
	thread_t *tdata=thread_prep(0, ntotact, NTHREAD, mvm_mvr_iact, &data);
	CALL_THREAD(tdata, 1);
	free(tdata);
	dcell *MVM=dcelltrans(MVMt);
	dcellfree(MVMt);
	dmat *res=dcell2m(MVM);
	dcellfree(MVM);
	free(curp);
	return res;
}
/**
   The preconditioner of the tomography in mvm_tomo_fit(), on one thread as the
   actuators are on the threads.
*/
static void mvm_fdpcg_precond(dcell **xout, const void *A, const dcell *xin){
	fdpcg_apply(xout, (const fdpcg_t *)A, xin, 1);
}
/**
   Assemble the MVM of the minimum variance reconstructor (mvm_mvr()) from the
   operators of tomography (tomo_R(), tomo_L(), solved with CG) and a DM fitting.

   @param[in] fit The DM fitting (dmfit_new() with cfg.assemble).
   @param[in] op The inputs of the tomography operators, e.g., tomo_geom_op().
   @param[in] fdpcg The preconditioner of the tomography (tomo_geom_fdpcg()). May be NULL.
   @param[in] maxit Maximum CG iterations of the tomography.
   @return The MVM, (sum nact)*(sum ngrad), without columns for the WFS in op->skip.
*/
dmat *mvm_tomo_fit(const dmfit_t *fit, const tomo_op_t *op, const fdpcg_t *fdpcg, int maxit){
	if(!fit||!op||!op->GP){
		error("Invalid input: fit and op are required\n");
	}
	if(!fit->FR.M){
		error("The fitting should be assembled (cfg.assemble)\n");
	}
	muv_t RR={.Mfun=tomo_R, .Mtfun=tomo_Rt, .Mdata=(void *)op};
	muv_t RL={.Mfun=tomo_L, .Mdata=(void *)op, .pfun=fdpcg?mvm_fdpcg_precond:NULL, .pdata=(void *)fdpcg,
		.alg=1, .maxit=maxit};
	const loccell *aloc=fit->cfg.aloc;
	lmat *nact=lnew(NX(aloc), 1);
	for(long idm=0; idm<NX(aloc); idm++){
		P(nact, idm)=P(aloc, idm)->nloc;
	}
	const long nwfs=NX(op->GP);
	lmat *ngrad=lnew(nwfs, 1);
	for(long iwfs=0; iwfs<nwfs; iwfs++){
		const dsp *GP=P(op->GP, iwfs);
		if(GP&&!(op->skip&&P(op->skip, iwfs))){
			P(ngrad, iwfs)=NX(GP);
		}
	}
	dmat *res=mvm_mvr(&fit->FL, &fit->FR, &RL, &RR, nact, ngrad, fit->actcpl);
	lfree(nact);
	lfree(ngrad);
	return res;
}
