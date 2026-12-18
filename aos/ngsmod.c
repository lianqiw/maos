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
   \file ngsmod.c
   The low order (NGS) modes of ad hoc split tomography: their cross coupling in
   the science field, the modes on the DM grids and the science OPD, the inner
   products of a science OPD with them, and their reconstructor.

   The modes are in not normalized Zernike space (radian), multiplied by 2R to
   get Zernike modes. When there is misregistration or distortion between the
   DM and the science pupil, the modes on the DM remain intact, but their effect
   on the science OPD needs ray tracing.
*/
#include "ngsmod.h"
/**
   Make the low order (NGS) modes of ad hoc split tomography from the geometry.
   The modes are tip/tilt, then the three plate scale modes (cfg->ps), focus
   (cfg->focus), and the two astigmatism modes (cfg->astig) in this order.

   @param[in] cfg The geometry and the modes to include.
   @return The modes, to be freed by ngsmod_free(). The cross coupling and the
   operators are set by the caller, e.g., with ngsmod_mcc() and ngsmod_mode().
*/
ngsmod_t *ngsmod_new(const ngsmod_cfg_t *cfg){
	if(!cfg||!(cfg->hs>0)){
		error("Invalid input: hs is required.\n");
		return NULL;
	}
	ngsmod_t* ngsmod=mycalloc(1, ngsmod_t);
	ngsmod->ahst_focus=cfg->ahst_focus;
	ngsmod->aper_fcp=cfg->fcp;
	ngsmod->nmod=2; //Basic tip/tilt mode.
	if(cfg->ps){
		ngsmod->indps=ngsmod->nmod;
		ngsmod->nmod+=3;
	}
	if(cfg->focus){
		ngsmod->indfocus=ngsmod->nmod;
		ngsmod->nmod+=1;
	}
	if(cfg->astig){
		ngsmod->indastig=ngsmod->nmod;
		ngsmod->nmod+=2;
	}
	ngsmod->hs=cfg->hs;
	ngsmod->hdm=cfg->hdm;
	ngsmod->scale=pow(1.-ngsmod->hdm/ngsmod->hs, -2);
	return ngsmod;
}
/**
   computes the cross-coupling of NGS modes in science field.
   MCC=(M'*Ha'*W*Ha*M) where M is ngsmod on DM, Ha is propagator from DM to
   science. W is weighting in science.

   @param[in] ngsmod The modes (from ngsmod_new()).
   @param[in] loc The science aperture grid.
   @param[in] ampm The amplitude (weighting) on loc, normalized to sum to 1.
   @param[in] aMCC The piston/tip/tilt cross coupling on loc (loc_mcc_ptt()).
   @param[in] thetaxs The science directions along x (radian).
   @param[in] thetays The science directions along y (radian).
   @return Newly allocated cross-coupling matrix for each direction. The caller frees it.
*/
dcell* ngsmod_mcc(const ngsmod_t *ngsmod, const loc_t *loc, const dmat *ampm, const dmat *aMCC, const dmat *thetaxs, const dmat *thetays){
	if(!ngsmod||!loc||!ampm||!aMCC||!thetaxs||!thetays||PN(thetays)!=PN(thetaxs)){
		error("Invalid input: ngsmod, loc, amp, mcc, thetax, and thetay are required.\n");
		return NULL;
	}
	const loc_t* plocs=loc;
	const long nevl=PN(thetaxs);
	const real* x=plocs->locx;
	const real* y=plocs->locy;
	long nloc=plocs->nloc;
	const real* amp=P(ampm);
	const int nmod=ngsmod->nmod;
	dcell* mcc=dcellnew(nevl, 1);
	for(int ievl=0; ievl<nevl; ievl++){
		dmat* MCC=P(mcc,ievl)=dnew(nmod, nmod);
		P(MCC, 0, 0)=P(aMCC, 1, 1);
		P(MCC, 1, 1)=P(aMCC, 2, 2);
		P(MCC, 0, 1)=P(MCC, 1, 0)=P(aMCC, 2, 1);
	}

	if(ngsmod->nmod>2){
		TIC;tic;
		real* mod[nmod];
		mod[0]=(real*)x;
		mod[1]=(real*)y;
		for(int imod=2; imod<nmod; imod++){
			mod[imod]=mymalloc(nloc, real);
		}
		/*dc component of the focus mod. subtract during evaluation. */
		/*this is not precisely R^2/2 due to obscuration */

		const real MCC_fcp=ngsmod->aper_fcp;
		const real ht=ngsmod->hdm;
		const real scale=ngsmod->scale;
		const real scale1=1.-scale;
		//dmat *modvec=dnew(nmod, 1);
		for(int ievl=0; ievl<nevl; ievl++){
			dmat* MCC=P(mcc,ievl);
			real thetax=P(thetaxs,ievl);
			real thetay=P(thetays,ievl);

			for(long iloc=0; iloc<nloc; iloc++){
				real xx=x[iloc]*x[iloc];
				real xy=x[iloc]*y[iloc];
				real yy=y[iloc]*y[iloc];
				//remove piston in focus
				if(ngsmod->indps){
					if(ngsmod->ahst_focus){
						mod[ngsmod->indps][iloc]=//mod[2] has no focus effect on science
							-2.*ht*scale*(thetax*x[iloc]+thetay*y[iloc]);
					} else{
						mod[ngsmod->indps][iloc]=scale1*(xx+yy-MCC_fcp)
							-2.*ht*scale*(thetax*x[iloc]+thetay*y[iloc]);
					}
					if(ngsmod->ahst_focus==2){//no astigmatism effect on science
						mod[ngsmod->indps+1][iloc]=
							-2.*ht*scale*(thetax*x[iloc]-thetay*y[iloc]);
						mod[ngsmod->indps+2][iloc]=
							-ht*scale*(thetay*x[iloc]+thetax*y[iloc]);
					}else{
						mod[ngsmod->indps+1][iloc]=scale1*(xx-yy)
							-2.*ht*scale*(thetax*x[iloc]-thetay*y[iloc]);
						mod[ngsmod->indps+2][iloc]=scale1*(xy)
							-ht*scale*(thetay*x[iloc]+thetax*y[iloc]);
					}
				}
				if(ngsmod->indastig){
					mod[ngsmod->indastig][iloc]=(xx-yy);
					mod[ngsmod->indastig+1][iloc]=(xy);
				}
				if(ngsmod->indfocus){
					mod[ngsmod->indfocus][iloc]=(xx+yy-MCC_fcp);//for focus tracking
				}
			}

			for(int jmod=0; jmod<nmod; jmod++){
				for(int imod=jmod; imod<nmod; imod++){
					if(imod<2&&jmod<2) continue;
					real tmp=dvecdot(mod[imod], mod[jmod], amp, nloc);
					P(MCC, imod, jmod)=P(MCC, jmod, imod)=tmp;
				}
			}
		}//for(ievl)
		//dfree(modvec);
		for(int imod=2; imod<nmod; imod++){
			free(mod[imod]);
		}
		toc2("mcc");
	}

	return mcc;
}

/**
   Convert NGS modes to DM actuator commands using analytical expression. For >2
   DMs, we only put NGS modes on ground and top-most DM.

   Used to create ngsmod->Modes.

   @param[in,out] dmc DM actuator commands to accumulate to. Allocated if NULL.
   @param[in] ngsmod The modes.
   @param[in] alocs The actuator grid of each DM.
   @param[in] M NGS mode vector (nmod elements).
   @param[in] gain Scaling factor of the modes.
*/

void ngsmod_dm(dcell** dmc, const ngsmod_t* ngsmod, const loccell *alocs, const dmat* M, real gain){
	if(!M) return;
	if(!ngsmod||!alocs||PN(M)!=ngsmod->nmod){
		error("Invalid input: ngsmod, aloc, and the mode vector of nmod elements are required.\n");
		return;
	}
	real scale=ngsmod->scale;
	//The MCC_fcp depends weakly on the aperture sampling.
	real MCC_fcp=ngsmod->aper_fcp;
	loc_t*const* aloc=P(alocs);
	//convert mode vector and add to dm commands
	const int ndm=(int)NX(alocs);
	if(!*dmc){
		*dmc=dcellnew(ndm, 1);
	}
	for(int idm=0; idm<ndm; idm++){
		if(!P(*dmc,idm)){
			P(*dmc,idm)=dnew(aloc[idm]->nloc, 1);
		}
	}

	//first dm
	const real* pm=P(M);

	for(int idm=0; idm<ndm; idm++){
		real* p=P(P(*dmc,idm));
		long nloc=aloc[idm]->nloc;
		real* xloc=aloc[idm]->locx;
		real* yloc=aloc[idm]->locy;
		if(idm==0){
			real focus=0, astigx=0, astigy=0;
			if(ngsmod->indfocus){//focus is a mode
				focus=pm[ngsmod->indfocus];
			}
			if(ngsmod->indastig){
				astigx=pm[ngsmod->indastig];
				astigy=pm[ngsmod->indastig+1];
			}

			if(ngsmod->indps){//ps mode
				if(ngsmod->ahst_focus){
					focus+=pm[ngsmod->indps]*scale;//scaled to avoid focus mode in science.
				} else{
					focus+=pm[ngsmod->indps];
				}
				if(ngsmod->ahst_focus==2){
					astigx+=pm[ngsmod->indps+1]*scale;
					astigy+=pm[ngsmod->indps+2]*scale;
				}else{
					astigx+=pm[ngsmod->indps+1];
					astigy+=pm[ngsmod->indps+2];
				}
			}
			for(long iloc=0; iloc<nloc; iloc++){
				real xx=xloc[iloc]*xloc[iloc];
				real xy=xloc[iloc]*yloc[iloc];
				real yy=yloc[iloc]*yloc[iloc];
				p[iloc]+=gain*(pm[0]*xloc[iloc]
					+pm[1]*yloc[iloc]
					+focus*(xx+yy-MCC_fcp)
					+astigx*(xx-yy)
					+astigy*(xy));
			}
		} else if(idm+1==ndm&&ngsmod->indps){
			real scale2=-scale*gain;
			for(long iloc=0; iloc<nloc; iloc++){
				real xx=xloc[iloc]*xloc[iloc];
				real xy=xloc[iloc]*yloc[iloc];
				real yy=yloc[iloc]*yloc[iloc];
				p[iloc]+=scale2*(pm[ngsmod->indps]*(xx+yy-MCC_fcp)
					+pm[ngsmod->indps+1]*(xx-yy)
					+pm[ngsmod->indps+2]*(xy));
			}
		}
	}
}
/**
   DM modes for all the low order modes, defined on DM grid. It uses ngsmod_dm
   to define the modes. Piston is removed from each mode.

   @param[in] ngsmod The modes.
   @param[in] alocs The actuator grid of each DM.
   @return Newly allocated modal matrix on each DM (one column per mode). The caller frees it.
*/

dcell* ngsmod_mode(const ngsmod_t *ngsmod, const loccell *alocs){
	if(!ngsmod||!alocs){
		error("Invalid input: ngsmod and aloc are required.\n");
		return NULL;
	}
	int ndm=(int)NX(alocs);
	int nmod=ngsmod->nmod;
	dmat* M=dnew(nmod, 1);
	dcell* mod=dcellnew(ndm, 1);
	dcell* dmt=dcellnew(ndm, 1);
	loc_t*const* aloc=P(alocs);
	for(int idm=0; idm<ndm; idm++){
		P(dmt,idm)=dnew(aloc[idm]->nloc, 1);
		P(mod,idm)=dnew(aloc[idm]->nloc, nmod);
	}
	for(int imod=0; imod<nmod; imod++){
		dcellzero(dmt);
		P(M,imod)=1;
		ngsmod_dm(&dmt, ngsmod, alocs, M, 1.);
		P(M,imod)=0;
		for(int idm=0; idm<ndm; idm++){
			real piston=dsum(P(dmt,idm))/aloc[idm]->nloc;
			for(long iact=0; iact<aloc[idm]->nloc; iact++){
				P(P(mod,idm), iact, imod)=P(P(dmt,idm), iact)-piston;
			}
		}
	}
	dfree(M);
	dcellfree(dmt);
	return mod;
}

/**
   Invert GM while handling rank deficiency.

   It ignores those WFS whoes wfsmask is 0, and assumes the modes are ordered as
   below: T/T x, T/T y, PS1, PS2, PS3, Focus.

   @param[in] GM NGS mode to gradient interaction matrix for each WFS.
   @param[in] saneai Inverse of the gradient noise covariance (block diagonal).
   @param[in] wfsmask Mask of WFS to use. NULL means all WFS with valid GM.
   @param[in] ngsmod NGS mode configuration.
   @param[in,out] pMctrl Marks the controllable modes. Allocated if NULL, otherwise reset. May be NULL.
   @return Newly allocated reconstructor from gradients to NGS modes. The caller frees it.
*/
dcell* ngsmod_inv_gm(const dcell* GM, const dspcell* saneai, const lmat* wfsmask, const ngsmod_t *ngsmod, lmat** pMctrl){
	if(NY(GM)!=1){
		error("To be implemented\n");
	}
	dbg("Low order reconstruction uses wfs ");
	dcell* GM2=dcellnew(NX(GM), NY(GM));
	int nmod=0, ntt=0, nttf=0;
	for(int iwfs=0; iwfs<NX(GM); iwfs++){
		if((!wfsmask||P(wfsmask, iwfs))&&P(GM, iwfs)&&P(saneai, iwfs, iwfs)->px[0]>0){
			dbg(" %d", iwfs);
			P(GM2, iwfs)=ddup(P(GM, iwfs));
			nmod=(int)P(GM2, iwfs)->ny;
			long ng=P(GM2, iwfs)->nx;
			if(ng>=8){//TTF OIWFS
				nttf++;
			} else if(ng==2){
				ntt++;
			} else{
				error("Unknown WFS type: ng=%ld\n", ng);
			}
		}
	}
	dbg("\n");
	lmat* Mctrl=0;//indicate valid control modes
	if(pMctrl){
		if(!*pMctrl){
			*pMctrl=lnew(nmod, 1);
		} else{
			lset(*pMctrl, 0);
		}
		Mctrl=*pMctrl;
	} else{
		Mctrl=lnew(nmod, 1);
	}
	if(nttf>0||ntt>0){
		lset(Mctrl, 1);
	}
	if(nttf>0){
		if(nttf==1&&ntt==0&&nmod==6){
			if(ngsmod->indps){
				P(Mctrl, ngsmod->indps)=0;//disable PS1 magnification mode
			}
		}//else: all mode is valid
	} else if(ntt>0){//nttf==0;
		if(ngsmod->indfocus){
			P(Mctrl,ngsmod->indfocus)=0;//no focus control.
		}
		if(ngsmod->indastig){
			P(Mctrl,ngsmod->indastig)=0;//no astigmatism control.
			P(Mctrl,ngsmod->indastig+1)=0;//no astigmatism control.
		}
		if(ngsmod->indps){
			if(ntt<3){//1 or 2 TT OIWFS can not control all 3 PS modes, ignore PS1
				P(Mctrl,ngsmod->indps)=0;
			}
			if(ntt==1){//1 TT OIWFS can not control any PS mode.
				P(Mctrl,ngsmod->indps+1)=0;
				P(Mctrl,ngsmod->indps+2)=0;
			}
		}
	}

	for(int iwfs=0; iwfs<NX(GM); iwfs++){
		if(P(GM2, iwfs)){
			for(int imod=0; imod<nmod; imod++){
				if(!P(Mctrl, imod)){
					long ng=P(GM2, iwfs)->nx;
					memset(PCOL(P(GM2, iwfs), imod), 0, ng*sizeof(real));
				}
			}
		}
	}
	dcell* RM=dcellpinv(GM2, saneai);
	dcellfree(GM2);
	if(!pMctrl){
		lfree(Mctrl);
	}
	return RM;
}
/**
   used in performance evaluation on science opds. The outputs are overwritten (not accumulated).

   @param[out] pttr_out Variance of piston removed, tip/tilt, and piston/tip/tilt removed OPD. May be NULL.
   @param[out] pttrcoeff_out Piston, tip, and tilt coefficients. May be NULL.
   @param[out] ngsmod_out NGS mode coefficients (nmod elements, at most 8).
   @param[in] ngsmod NGS mode configuration.
   @param[in] loc The science aperture grid.
   @param[in] ampm The amplitude (weighting) on loc, normalized to sum to 1.
   @param[in] ipcc The piston term of imcc.
   @param[in] imcc Inverse of the piston/tip/tilt cross coupling on loc (loc_mcc_ptt()).
   @param[in] opd Science OPD defined on loc.
   @param[in] thetax Evaluation direction along x (radian).
   @param[in] thetay Evaluation direction along y (radian).
*/
void ngsmod_dot(real pttr_out[3], real pttrcoeff_out[3],
	real ngsmod_out[8], const ngsmod_t* ngsmod,
	const loc_t *loc, const dmat *ampm, real ipcc, const dmat *imcc, const real* opd, real thetax, real thetay){
	const real* restrict amp=P(ampm);
	const real* restrict locx=loc->locx;
	const real* restrict locy=loc->locy;
	double coeff[6]={0,0,0,0,0,0};//always use double to enhance precision of accumulation
	double tot=0; //use double for accumulation.
	const int nmod=ngsmod->nmod;
	if(nmod==2){
		for(int iloc=0; iloc<loc->nloc; iloc++){
			const real junk=amp[iloc]*opd[iloc];
			tot+=junk*opd[iloc];
			const real junkx=locx[iloc]*junk;
			const real junky=locy[iloc]*junk;
			coeff[0]+=junk;
			coeff[1]+=junkx;
			coeff[2]+=junky;
		}
	} else{
		for(int iloc=0; iloc<loc->nloc; iloc++){
			const real junk=amp[iloc]*opd[iloc];
			tot+=junk*opd[iloc];
			coeff[0]+=junk;//piston
			const real junkx=locx[iloc]*junk;
			const real junky=locy[iloc]*junk;
			coeff[1]+=junkx;//tip
			coeff[2]+=junky;//tilt
			coeff[3]+=locx[iloc]*junkx;//xx
			coeff[4]+=locy[iloc]*junky;//yy
			coeff[5]+=locx[iloc]*junky;//xy
		}
	}
#if CPU_SINGLE
	real coeff2[6]={(real)coeff[0], (real)coeff[1], (real)coeff[2], (real)coeff[3], (real)coeff[4], (real)coeff[5]};
#else
	#define coeff2 coeff
#endif
	ngsmod_dot_post(pttr_out, pttrcoeff_out, ngsmod_out, tot, coeff2, ngsmod, ipcc, imcc, thetax, thetay);
}
/**
   Separate post processing part so that GPU code can call it.

   @param[out] pttr_out Variance of piston removed, tip/tilt, and piston/tip/tilt removed OPD. May be NULL.
   @param[out] pttrcoeff_out Piston, tip, and tilt coefficients. May be NULL.
   @param[out] ngsmod_out NGS mode coefficients (nmod elements, at most 8).
   @param[in] tot Weighted sum of OPD squared.
   @param[in] coeff Weighted sum of OPD times 1, x, y, x*x, y*y, x*y.
   @param[in] ngsmod NGS mode configuration.
   @param[in] ipcc The piston term of imcc.
   @param[in] imcc Inverse of the piston/tip/tilt cross coupling of the science aperture (loc_mcc_ptt()).
   @param[in] thetax Evaluation direction along x (radian).
   @param[in] thetay Evaluation direction along y (radian).
   @return 0 if succeeded, 1 if any computed variance is significantly negative.
*/
int ngsmod_dot_post(real pttr_out[3], real pttrcoeff_out[3], real ngsmod_out[8],
	real tot, const real coeff[6], const ngsmod_t* ngsmod,
	real ipcc, const dmat *imcc, real thetax, real thetay){
	const real MCC_fcp=ngsmod->aper_fcp;
	const real hdm=ngsmod->hdm;
	const real scale=ngsmod->scale;
	const real scale1=1.-scale;
	int ans=0;
	if(pttrcoeff_out){
		memset(pttrcoeff_out, 0, sizeof(real)*3);
		dmulvec(pttrcoeff_out, imcc, coeff, 1);
	}
	if(pttr_out){
		/*compute TT removed wavefront variance as a side product */
		double pis=ipcc*coeff[0]*coeff[0];
		double ptt=dwdot(coeff, imcc, coeff);
		pttr_out[0]=tot-pis;/*PR */
		pttr_out[1]=ptt-pis;/*TT */
		pttr_out[2]=tot-ptt;/*PTTR */
		if(pttr_out[0]<0 || pttr_out[1]<0 || pttr_out[2]<0){
			if(pttr_out[0]<-1e-6 || pttr_out[1]<-1e-6 || pttr_out[2]<-1e-6){
				//allow round off error
				warning("tot=%g, pis=%g, ptt=%g\n", tot, pis, ptt);
				warning("coeff=%g,%g,%g,%g,%g,%g\n",
				coeff[0], coeff[1], coeff[2], coeff[3], coeff[4], coeff[5]);
				ans=1;
			}
			if(pttr_out[0]<0) pttr_out[0]=0;
			if(pttr_out[1]<0) pttr_out[1]=0;
			if(pttr_out[2]<0) pttr_out[2]=0;
		}
	}
	/*don't use +=. need locking */
	ngsmod_out[0]=coeff[1];
	ngsmod_out[1]=coeff[2];

	if(ngsmod->indps){
		if(ngsmod->ahst_focus){
			ngsmod_out[ngsmod->indps]=
				-2*scale*hdm*(thetax*coeff[1]+thetay*coeff[2]);
		} else{
			ngsmod_out[ngsmod->indps]=(scale1*(coeff[3]+coeff[4]-coeff[0]*MCC_fcp)
				-2*scale*hdm*(thetax*coeff[1]+thetay*coeff[2]));
		}
		if(ngsmod->ahst_focus==2){
			ngsmod_out[ngsmod->indps+1]=
				-2*scale*hdm*(thetax*coeff[1]-thetay*coeff[2]);
			ngsmod_out[ngsmod->indps+2]=
				-scale*hdm*(thetay*coeff[1]+thetax*coeff[2]);
		}else{
			ngsmod_out[ngsmod->indps+1]=scale1*(coeff[3]-coeff[4])
				-2*scale*hdm*(thetax*coeff[1]-thetay*coeff[2]);
			ngsmod_out[ngsmod->indps+2]=scale1*(coeff[5])
				-scale*hdm*(thetay*coeff[1]+thetax*coeff[2]);
		}
	}
	if(ngsmod->indastig){
		ngsmod_out[ngsmod->indastig]=(coeff[3]-coeff[4]);
		ngsmod_out[ngsmod->indastig+1]=(coeff[5]);
	}
	if(ngsmod->indfocus){
		ngsmod_out[ngsmod->indfocus]=(coeff[3]+coeff[4]-coeff[0]*MCC_fcp);
	}
	return ans;
}
/**
   Obtain OPD on loc for NGS mode vector.

   @param[in,out] iopd OPD to accumulate to.
   @param[in] loc Grid of iopd.
   @param[in] ngsmod NGS mode configuration.
   @param[in] thetax Direction along x (radian).
   @param[in] thetay Direction along y (radian).
   @param[in] mode NGS mode vector (nmod elements).
   @param[in] alpha Scaling factor.
*/

void ngsmod_opd(dmat* iopd, const loc_t* loc, const ngsmod_t* ngsmod,
	real thetax, real thetay, const real* mode, real alpha){
	const real* locx=loc->locx;
	const real* locy=loc->locy;
	const int nmod=ngsmod->nmod;
	if(nmod==2){//tip/tilt only
		for(int iloc=0; iloc<loc->nloc; iloc++){
			real tmp=locx[iloc]*mode[0]+locy[iloc]*mode[1];
			P(iopd,iloc)+=tmp*alpha;
		}
	} else{
		const real hdm=ngsmod->hdm;
		const real scale=ngsmod->scale;
		const real scale1=1.-scale;
		real focus=0, ps1=0, ps2=0, ps3=0, astigx=0, astigy=0;
		if(ngsmod->indfocus){
			focus=mode[ngsmod->indfocus];
		}
		if(ngsmod->indastig){
			astigx=mode[ngsmod->indastig];
			astigy=mode[ngsmod->indastig+1];
		}

		if(ngsmod->indps){
			ps1=mode[ngsmod->indps];
			ps2=mode[ngsmod->indps+1];
			ps3=mode[ngsmod->indps+2];

			if(!ngsmod->ahst_focus){
				focus+=ps1*scale1;
			}
			if(ngsmod->ahst_focus!=2){
				astigx+=ps2*scale1;
				astigy+=ps3*scale1;
			}
		}
		for(int iloc=0; iloc<loc->nloc; iloc++){
			real x=locx[iloc];
			real y=locy[iloc];
			real xy=x*y;
			real x2=x*x;
			real y2=y*y;
			real tmp=locx[iloc]*mode[0]
				+locy[iloc]*mode[1]
				+focus*(x2+y2)
				+ps1*(-2*scale*hdm*(thetax*x+thetay*y))
				+ps2*(-2*scale*hdm*(thetax*x-thetay*y))
				+ps3*(  -scale*hdm*(thetay*x+thetax*y))
				+astigx*(x2-y2)
				+astigy*(xy);
			P(iopd,iloc)+=tmp*alpha;
		}
	}
}
/**
   frees ngsmod_t

   @param[in] ngsmod The struct to free. May be NULL.
*/
void ngsmod_free(ngsmod_t* ngsmod){
	if(!ngsmod) return;
	cellfree(ngsmod->GM);
	cellfree(ngsmod->Rngs);
	cellfree(ngsmod->Pngs);
	cellfree(ngsmod->Pngs2);
	cellfree(ngsmod->Modes);
	cellfree(ngsmod->Modes2);
	dfree(ngsmod->MCC);
	dfree(ngsmod->MCCu);
	cellfree(ngsmod->MCCP);
	dfree(ngsmod->IMCC);
	dfree(ngsmod->IMCC_TT);
	dfree(ngsmod->IMCC_F);
	lfree(ngsmod->modvalid);
	lfree(ngsmod->Mbias);
	free(ngsmod);
}
