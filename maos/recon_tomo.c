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
#include "fdpcg.h"
#include "recon_utils.h"

/**
 * \file recon_tomo.c
 * @brief Setup tomography parameters
 * 
 */
 

/**
   Regularization terms for tomography. Can be called multiple times for Cn2 update.

   @param[in,out] recon The reconstruction struct. recon->L2, invpsd, or fractal, and ZZT are set; recon->wt is clipped and normalized.
   @param[in] parms The parameter struct.
*/
void
setup_recon_tomo_reg(recon_t* recon, const parms_t* parms){
	//info("setup_recon_tomo_reg\n");
	/*Free existing struct if already exist.  */
	free_recon_cxx(recon);
	if(parms->tomo.assemble){
	/*We need the old copy of L2 when we update the turbulence profile. */
		dspcellfree(recon->L2save);
		recon->L2save=recon->L2;
	} else{
		dspcellfree(recon->L2);
	}
	recon->L2=NULL;
	/*When layers get a weight less than tomo.minwt, we put it at tomo.minwt
	  to avoid regularization unstability issues.*/
	dclip(recon->wt, parms->tomo.minwt, 1);
	/*normalize the weights to sum to 1. */
	dnormalize_sumabs(recon->wt, 1);
	const int npsr=recon->npsr;
	recon->cxxalg=parms->tomo.cxxalg;
	/*test_cxx(recon, parms); */
	if(parms->tomo.cxxalg==CXX_BIHARMONIC){
		if(parms->load.cxx){
			recon->L2=dspcellread("%s", parms->load.cxx);
			if(NX(recon->L2)!=npsr||NY(recon->L2)!=npsr){
				error("Wrong format of loaded L2\n");
			}
		} else{
			recon->L2=dspcellnew(npsr, npsr);
			for(int ips=0; ips<npsr; ips++){
				if(parms->tomo.square){/*periodic bc */
					P(recon->L2,ips,ips)=laplacian_map
					(P(recon->xmap,ips)->nx, P(recon->xmap,ips)->ny,
						P(recon->xloc,ips)->dx, recon->r0,
						P(recon->wt,ips));
				} else{/*reflecive bc */
					P(recon->L2,ips,ips)=laplacian_loc
					(P(recon->xloc,ips), recon->r0,	P(recon->wt,ips));
				}
			}
		}
		if(parms->save.setup>1){
			writebin(recon->L2, "L2");
		}
		dspcellscale(recon->L2, sqrt(parms->tomo.cxxscale*TOMOSCALE));
	}
	if(parms->tomo.cxxalg==CXX_INVPSD||(parms->tomo.cxxalg==CXX_FRACTAL&&parms->tomo.precond==PCG_FD)){
		dcell *invpsd=NULL;
		if(parms->load.cxx){
			invpsd=dcellread("%s", parms->load.cxx);
			if(NX(invpsd)!=npsr||NY(invpsd)!=1){
				error("Wrong format of loaded invpsd\n");
			}
		} else{
			invpsd=invpsd_layers(recon->xloc, recon->r0, recon->L0, recon->wt);
		}
		if(parms->save.setup){
			writebin(invpsd, "recon_invpsd");
		}
		//invpsd is applied once (not as L2'*L2), so it takes the full scaling.
		dcellscale(invpsd, parms->tomo.cxxscale*TOMOSCALE);
		recon->invpsd=invpsd_new(recon->xloc, invpsd, parms->tomo.square);
		dcellfree(invpsd);
	}
	if(parms->tomo.cxxalg==CXX_FRACTAL){
		//applied once. same scaling as invpsd.
		//the profile in use (clipped by tomo.minwt, normalized, and updated by the Cn2 estimation), as invpsd
		recon->fractal=fractal_new(recon->xloc, recon->r0, recon->L0, recon->wt,
			parms->tomo.cxxscale*TOMOSCALE, parms->tomo.ninit);
	}

	if(parms->tomo.piston_cr){
	/*when add constraint, make sure the order of
	  magnitude are at the same range.*/
		dspcellfree(recon->ZZT);
		recon->ZZT=dspcellnew(npsr, npsr);
		for(int ips=0; ips<npsr; ips++){
			real r0=recon->r0;
			real dx=P(recon->xloc,ips)->dx;
			real wt=P(recon->wt,ips);
			real val=pow(laplacian_coef(r0, wt, dx), 2)*1e-6;
			/*dbg("Scaling of ZZT is %g\n",val); */
			/*piston mode eq 47 in Brent 2002 paper */
			int icenter=loc_center(P(recon->xloc,ips));
			long nloc=P(recon->xloc,ips)->nloc;
			dsp* ZZT=P(recon->ZZT, ips, ips)=dspnew(nloc, nloc, 1);
			long icol;
			int count=0;
			for(icol=0; icol<nloc; icol++){
				ZZT->pp[icol]=count;
				if(icol==icenter){
					ZZT->pi[count]=icenter;
					ZZT->px[count]=val;
					count++;
				}
			}
			ZZT->pp[nloc]=count;
		}
		if(parms->save.setup){
			writebin(recon->ZZT, "recon_ZZT");
		}
		dspcellscale(recon->ZZT, parms->tomo.cxxscale*TOMOSCALE);
	}
	setup_recon_tomo_op(recon, parms, NULL);//L2, invpsd, fractal, and ZZT are replaced
}

/**
   assemble tomography matrix. In CG mode, this function is not executed if
   tomo.assemble=0, Instead, the algorithm is contained in recon.c. When you
   modify anything, make sure you also do it there.

   For integrated tomograhy:

   \f$\hat{x}=(G_{lgs}^{T}C_{lgs}^{-1}G_{lgs}+C_{x}^{-1}+G_{ngs}^{T}C_{ngs}^{-1}
   G_{ngs})^{-1}(G_{lgs}^{T}C_{lgs}^{-1}s_{lgs}+G_{ngs}^{T}C_{ngs}^{-1}s_{ngs}){\equiv}RL^{-1}RR s.\f$

   For split tomography, the terms regarding NGS are dropped:

   \f$\hat{x}_{lgs}=(G_{lgs}^{T}C_{lgs}^{-1}G_{lgs}+C_{x}^{-1})^{-1}
   G_{lgs}^{T}C_{lgs}^{-1}s_{lgs}\equiv R_L^{-1} R_R s.\f$

   The left hand side of linear equation (inside the inverse) is stored in RL.
   The right hand side of the linear equation (outside of the inverse) is stored
   in RR. The terms regarding the NGS are handled using low rank terms. The
   gradients from LGS and NGS and concatenated to \f$s\f$.

   In the LGS part, there is a global tip/tilt removal operator because LGS is
   insensitive to global tip/tilts.

   For details see www.opticsinfobase.org/abstract.cfm?URI=josaa-19-9-1803

   @param[in,out] recon The reconstruction struct. recon->RR and recon->RL are set.
   @param[in] parms The parameter struct.
*/
void setup_recon_tomo_matrix(recon_t* recon, const parms_t* parms){
	/*if not cg or forced, build explicitly the tomography matrix. */
	int npsr=recon->npsr;
	int nwfs=parms->nwfsr;
	/*Free OLD matrices if any. */
	muv_free(&recon->RR);
	muv_free(&recon->RL);
	print_mem("Before assembling tomo matrix");

	if(parms->load.tomo){
	/*right hand side. */
		warning("Loading saved recon->RR\n");
		/*file names match those written with save.recon below. */
		recon->RR.M=readbin("tomo_RRM");
		if(zfexist("tomo_RRU")){
			recon->RR.U=dcellread("tomo_RRU");
			recon->RR.V=dcellread("tomo_RRV");
		}
		/*Left hand side */
		warning("Loading saved recon->RL\n");
		recon->RL.M=readbin("tomo_RLM");
		recon->RL.U=dcellread("tomo_RLU");
		recon->RL.V=dcellread("tomo_RLV");
		/*RL.C and RL.MI are loaded below.*/
	} else{
		info("Building recon->RR\n");
		const dspcell* saneai=recon->saneai;
		/*
		  Reconstruction Right hand side matrix. In split tomography mode, low
		  order NGS are skipped. recon->GXtomo contains GXs that only
		  participate in tomography.
		*/
		dcellmm(&recon->RR.M, recon->GXtomo, saneai, "tn", 1);
		if(recon->TTF){
			//Tip/tilt and diff focus removal low rand terms for LGS WFS.
			dcellmm(&recon->RR.U, recon->RR.M, recon->TTF, "nn", 1);
			recon->RR.V=dcelltrans(recon->PTTF);
		}

		info("Building recon->RL\n"); /*left hand side matrix */
		cell *GtC_hi=cellnew(npsr, parms->nwfsr);
		//RL.M only contains high order WFS even in split=0 case.
		for(int iwfs=0; iwfs<parms->nwfsr; iwfs++){
			int ipowfs=parms->wfsr[iwfs].powfs;
			if(!parms->powfs[ipowfs].lo && !parms->powfs[ipowfs].skip){
				for(int ipsr=0; ipsr<npsr; ipsr++){
					P(GtC_hi, ipsr, iwfs)=cellref(P(recon->RR.M, ipsr, iwfs));
				}
			}
		}
		dcellmm(&recon->RL.M, GtC_hi, recon->GXhi, "nn", 1);
		cellfree(GtC_hi);
		dspcell* RLM=dspcell_cast(recon->RL.M);
		if(parms->tomo.piston_cr){
			/*single point piston constraint. no need tikholnov.*/
			info("Adding ZZT to RLM\n");
			for(int ips=0; ips<npsr; ips++){
				dspadd(&P(RLM, ips, ips), 1, P(recon->ZZT,ips,ips), 1);
			}
			dspcellfree(recon->ZZT);
		}
		/*Apply tikholnov regularization.*/
		if(fabs(parms->tomo.tikcr)>1.e-15){
			/*Estimated from the Formula */
			real maxeig=pow(recon->neamhi*P(recon->xloc,0)->dx, -2);
			real tikcr=parms->tomo.tikcr;
			info("Adding tikhonov constraint of %.1e to RLM\n", tikcr);
			info("The maximum eigen value is estimated to be around %.1e\n", maxeig);
			dcelladdI(recon->RL.M, tikcr*maxeig);
		}
		/*add L2 and ZZT */
		switch(parms->tomo.cxxalg){
		case CXX_BIHARMONIC:/*Add L2'*L2 to RL.M */
			for(int ips=0; ips<npsr; ips++){
				dsp* tmp=dspmulsp(P(recon->L2,ips,ips), P(recon->L2,ips,ips), "tn");
				if(!tmp){
					error("L2 is empty!!\n");
				}
				dspadd(&P(RLM, ips, ips), 1, tmp, 1);
				dspfree(tmp);
			}
			break;
		case CXX_INVPSD:/*Need to apply invpsd separately */
			recon->RL.extra=recon->invpsd;
			recon->RL.exfun=invpsd_apply;
			break;
		case CXX_FRACTAL:/*Need to apply fractal separately */
			recon->RL.extra=recon->fractal;
			recon->RL.exfun=fractal_apply;
		}
		/*Symmetricize, remove values below 1e-15*max and sort RLM (optional). */
		/*dspcellsym(recon->RL.M); */
		if(recon->TTF_LHS || recon->PTTF_LHS){
			dcellmm(&recon->RL.U, recon->RR.M, recon->TTF_LHS, "nn", 1);
			dcellmm(&recon->RL.V, recon->GX, recon->PTTF_LHS, "tt", 1);
		}
		if(!parms->recon.split){
			/*Left hand side low rank terms for low order wfs. Only in left hand side for integrated tomography. */
			dcell* ULo=dcellnew(npsr, nwfs);
			dcell* VLo=dcellnew(npsr, nwfs);
			for(int iwfs=0; iwfs<nwfs; iwfs++){
				int ipowfs=parms->wfsr[iwfs].powfs;
				if(!parms->powfs[ipowfs].skip && parms->powfs[ipowfs].lo){
					for(int ips=0; ips<npsr; ips++){
						dspfull(&P(ULo, ips, iwfs), dsp_cast(P(recon->RR.M, ips, iwfs)), 'n', -1);
						dspfull(&P(VLo, ips, iwfs), P(recon->GX, iwfs, ips), 't', 1);
					}
				}
			}
			dcellcat_to(&recon->RL.U, ULo, 2);
			dcellcat_to(&recon->RL.V, VLo, 2);
		
			dcellfree(ULo);
			dcellfree(VLo);
		}
		/*Remove empty cells. */
		//dcelldropempty(&recon->RR.U,2);
		//dcelldropempty(&recon->RR.V,2);
		dcelldropempty(&recon->RL.U, 2);
		dcelldropempty(&recon->RL.V, 2);

		if(recon->RL.U){
			/* balance UV. may not be necessary. Just to compare well against laos. */
			real r0=recon->r0;
			real dx=P(recon->xloc,0)->dx;
			real val=laplacian_coef(r0, 1, dx);/*needs to be a constant */
			dcellscale(recon->RL.U, 1./val);
			dcellscale(recon->RL.V, val);
		}
		/*collect statistics.*/
		long nll=0, nlr=0;
		if(recon->RR.U){
			for(int i=0; i<NY(recon->RR.U);i++){
				if(P(recon->RR.U,0,i)){
					nlr+=P(recon->RR.U,0,i)->ny;
				}
			}
		}
		if(recon->RL.U){
			for(int i=0; i<NY(recon->RL.U);i++){
				if(P(recon->RL.U,0,i)){
					nll+=P(recon->RL.U,0,i)->ny;
				}
			}
		}
		info("Tomography number of Low rank terms: %ld in RHS, %ld in LHS\n", nlr, nll);
		if(parms->save.recon){
			writebin(recon->RR.M, "tomo_RRM");
			writebin(recon->RR.U, "tomo_RRU");
			writebin(recon->RR.V, "tomo_RRV");

			writebin(recon->RL.M, "tomo_RLM.bin");/*disable compression */
			writebin(recon->RL.U, "tomo_RLU");
			writebin(recon->RL.V, "tomo_RLV");
		}
			}
	if((parms->tomo.alg==ALG_CBS||parms->tomo.alg==ALG_SVD)&&parms->tomo.bgs){
	/* We need cholesky decomposition in CBS or MVST method. */
		muv_direct_diag_prep(&(recon->RL), (parms->tomo.alg==ALG_SVD)*parms->tomo.svdthres);
	}
	if(((parms->tomo.alg==ALG_CBS||parms->tomo.alg==ALG_SVD)&&!parms->tomo.bgs)||(parms->sim.ecnn&&!parms->recon.mvm)){
		if(parms->load.tomo){
			if(parms->tomo.alg==ALG_CBS&&zfexist("tomo_RLC")){
				recon->RL.C=chol_read("tomo_RLC");
			}
			if(parms->tomo.alg==ALG_SVD&&zfexist("tomo_RLMI")){
				recon->RL.MI=dread("tomo_RLMI");
			}
		}
		if(!recon->RL.C&&!recon->RL.MI){
			muv_direct_prep(&(recon->RL), (parms->tomo.alg==ALG_SVD)*parms->tomo.svdthres);
		}
		print_mem("After cholesky/svd");
	}

	if(parms->save.recon){
		if(recon->RL.C){
		//chol_convert(recon->RL.C, 1);
			chol_save(recon->RL.C, "tomo_RLC.bin");
		}
		if(recon->RL.MI){
			writebin(recon->RL.MI, "tomo_RLMI");
		}
		if(recon->RL.Up){
			writebin(recon->RL.Up, "tomo_RLUp");
			writebin(recon->RL.Vp, "tomo_RLVp");
		}
		if(recon->RL.CB){
			for(int ib=0; ib<recon->RL.nb; ib++){
				chol_save(recon->RL.CB[ib], "recon_RLCB_%d.bin", ib);
			}
		}
		if(recon->RL.MIB){
			writebin(recon->RL.MIB, "tomo_RLMIB");
		}
	}
	/*Don't free PTT. Used in forming LGS uplink err */
	print_mem("After assemble tomo matrix");
}

/**
   Sets up the tomogrpahy turbulence reconstruction structs including wavefront
   reconstructor and DM fitting operator \callgraph

   Calls setup_recon_tomo_matrix()
   and setup_recon_fit_matrix() to setup the tomography and DM
   fitting matrix.

   AHST is handled in setup_ngsmod().

   MVST is handled in setup_recon_mvst().

   MOAO is handled in setup_recon_moao().

   @param[in,out] recon The reconstruction struct.
   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
*/
/**
   Set the inputs of the tomography operators (recon->tomo, aos/tomo.h) from
   recon and parms: references to the operators in recon, and the parameters of
   each WFS in recon->tomo_wfs. Called whenever the referenced arrays are
   replaced (setup_recon_tomo(), setup_recon_tomo_reg()) and, for predictive
   tomography, with the turbulence of each seed for the shift of the layers
   along the wind.

   @param[in,out] recon The reconstruction struct. recon->tomo is set.
   @param[in] parms The parameter struct.
   @param[in] atm The turbulence of the seed (wind velocity for tomo.predict), or NULL to keep the current velocity.
*/
void setup_recon_tomo_op(recon_t* recon, const parms_t* parms, const mapcell* atm){
	const int nwfs=parms->nwfsr;
	const int npsr=recon->npsr;
	if(!recon->tomo_wfs){
		recon->tomo_wfs=dcellnew(9, 1);
		for(int i=0; i<7; i++){
			P(recon->tomo_wfs, i)=dnew(nwfs, 1);
		}
		recon->tomo_skip=lnew(nwfs, 1);
		for(int iwfs=0; iwfs<nwfs; iwfs++){
			const int ipowfs=parms->wfsr[iwfs].powfs;
			const int shwfs=parms->powfs[ipowfs].type==WFS_SH;
			P(P(recon->tomo_wfs, 0), iwfs)=parms->wfsr[iwfs].hs;
			P(P(recon->tomo_wfs, 1), iwfs)=parms->wfsr[iwfs].thetax;
			P(P(recon->tomo_wfs, 2), iwfs)=parms->wfsr[iwfs].thetay;
			P(P(recon->tomo_wfs, 3), iwfs)=shwfs?parms->wfsr[iwfs].misregx:0;//ray tracing misregistration of the Shack-Hartmann WFS only
			P(P(recon->tomo_wfs, 4), iwfs)=shwfs?parms->wfsr[iwfs].misregy:0;
			P(P(recon->tomo_wfs, 5), iwfs)=recon->wfsr[iwfs].misregc;
			P(P(recon->tomo_wfs, 6), iwfs)=parms->sim.dt*(parms->powfs[ipowfs].dtrat+1+parms->sim.alhi);//delay for prediction
			P(recon->tomo_skip, iwfs)=parms->powfs[ipowfs].skip?1:0;
		}
	}
	if(parms->tomo.predict&&atm){
		/*wind velocity of the layers*/
		dinit(&P(recon->tomo_wfs, 7), npsr, 1);
		dinit(&P(recon->tomo_wfs, 8), npsr, 1);
		for(int ips=0; ips<npsr; ips++){
			const int ips0=(int)P(parms->atmr.indps, ips);
			P(P(recon->tomo_wfs, 7), ips)=P(atm, ips0)->vx;
			P(P(recon->tomo_wfs, 8), ips)=P(atm, ips0)->vy;
		}
	}
	tomo_op_t* cfg=&recon->tomo;
	if(!cfg->work) cfg->work=tomo_work_new();
	cfg->ploc=recon->ploc;
	cfg->xmap=(parms->tomo.square&&!parms->dbg.tomo_hxw)?recon->xmap:NULL;
	cfg->HXW=recon->HXWtomo;
	cfg->GP=recon->GP;
	cfg->neai=recon->saneai;
	cfg->TTF=recon->TTF;
	cfg->PTTF=recon->PTTF;
	cfg->TTF_LHS=recon->TTF_LHS;
	cfg->PTTF_LHS=recon->PTTF_LHS;
	cfg->L2=recon->L2;
	switch(parms->tomo.cxxalg){
	case CXX_INVPSD:
		cfg->invpsd=recon->invpsd;
		cfg->fractal=NULL;
		break;
	case CXX_FRACTAL:
		cfg->invpsd=NULL;
		cfg->fractal=recon->fractal;
		break;
	default:
		cfg->invpsd=NULL;
		cfg->fractal=NULL;
	}
	cfg->ZZT=recon->ZZT;
	cfg->skip=recon->tomo_skip;
	cfg->hs=P(recon->tomo_wfs, 0);
	cfg->thetax=P(recon->tomo_wfs, 1);
	cfg->thetay=P(recon->tomo_wfs, 2);
	cfg->misregx=P(recon->tomo_wfs, 3);
	cfg->misregy=P(recon->tomo_wfs, 4);
	cfg->misregc=P(recon->tomo_wfs, 5);
	cfg->delay=parms->tomo.predict?P(recon->tomo_wfs, 6):NULL;
	cfg->vx=P(recon->tomo_wfs, 7);
	cfg->vy=P(recon->tomo_wfs, 8);
}
void setup_recon_tomo(recon_t* recon, const parms_t* parms, const powfs_t* powfs){
	TIC;tic;
	/*setup inverse noise covariance matrix. */
	/*prepare for tomography setup */
	setup_recon_tomo_reg(recon, parms);
	//Release the references from the previous setup (when the reconstructor is updated).
	dcellfree(recon->TTF_LHS);
	dcellfree(recon->PTTF_LHS);
	if(!parms->recon.split || parms->tomo.splitlrt){
		//Tomography low rank term
		int full=(!parms->recon.split||parms->tomo.splitlrt==2);
		recon->TTF_LHS=dcellref(full?recon->TTF:recon->FF);
		recon->PTTF_LHS=dcellref(full?recon->PTTF:recon->PFF);
		if(parms->recon.split==SPLIT_AHST){
			//To avoid rank deficienciy in AHST, we do not remove the modes in the first wfs.
			//MVST needs them removed in all wfs to match the right hand side.
			for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
				if(parms->powfs[ipowfs].nwfsr>0	&& !parms->powfs[ipowfs].skip){
					int iwfs=(int)P(parms->powfs[ipowfs].wfsr, 0);
					if(recon->TTF_LHS) dfree(P(recon->TTF_LHS, iwfs, iwfs));
					if(recon->PTTF_LHS) dfree(P(recon->PTTF_LHS, iwfs, iwfs));
				}
			}
		}
	}else{
		info("No low rank terms in tomography left hand side.\n");
	}
	if(parms->tomo.assemble||parms->recon.split==SPLIT_MVST){
	/*assemble the matrix only if not using CG CG apply the
	  individual matrices on fly to speed up and save memory. */
		setup_recon_tomo_matrix(recon, parms);
	}

	if(parms->tomo.precond==PCG_FD){
		fdpcg_free(recon->fdpcg); recon->fdpcg=NULL;
		recon->fdpcg=fdpcg_prepare(parms, recon, powfs, NULL);
	}

	setup_recon_tomo_op(recon, parms, NULL);
	/*Fall back function method if .M is NULL */
	recon->RL.Mfun=tomo_L;
	recon->RL.Mdata=&recon->tomo;
	recon->RR.Mfun=tomo_R;
	recon->RR.Mtfun=tomo_Rt;
	recon->RR.Mdata=&recon->tomo;
	if(parms->tomo.alg==ALG_CG){/*CG */
		switch(parms->tomo.precond){
		case PCG_NONE:/*no preconditioner */
			recon->RL.pfun=NULL;
			recon->RL.pdata=NULL;
			break;
		case PCG_FD:
			recon->RL.pfun=fdpcg_precond;
			recon->RL.pdata=recon;
			break;
		default:
			error("Invalid tomo.precond");
		}
	}
	recon->RL.alg=parms->tomo.alg;
	recon->RL.bgs=parms->tomo.bgs;
	recon->RL.warm=parms->tomo.cgwarm;
	recon->RL.maxit=parms->tomo.maxit;

	toc2("setup_recon_tomo");
}

