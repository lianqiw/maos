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
#include "segment_utils.h"
#include "plot_utils.h"
#include "powfs_utils.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
/**
   Mapping from segment piston, tip, and tilt to OPD on loc.

   @param[in] parms The parameter struct.
   @param[in] loc The grid.
   @return Newly allocated nloc*(3*nseg) sparse matrix; the caller frees it.
*/
static dsp *segment_mkh(const parms_t *parms, const loc_t *loc){
	dmat *segment=segment_rotate(parms->aper.segment, parms->aper.rot);
	dsp *hseg=segment_ptt_loc(segment, loc);
	dfree(segment);
	if(!hseg){
		error("aper.segment is invalid or does not overlap with the pupil.\n");
	}
	return hseg;
}
/**
   Setup the mapping from the segment piston, tip, and tilt to OPD on the
   science (aper->locs) and WFS (powfs[].loc) pupil grids, for random segment
   errors (aper.segment_rms) and segment control (recon.segment). The modes are
   defined in the pupil plane, so the same mapping applies to all directions.

   @param[in] parms The parameter struct.
   @param[in,out] aper The aperture struct. hseg is set.
   @param[in,out] powfs The powfs struct array. hseg is set. May be NULL.
*/
void segment_screen_setup(const parms_t *parms, aper_t *aper, powfs_t *powfs){
	if(!parms->aper.segment_rms&&!parms->recon.segment) return;
	aper->hseg=segment_mkh(parms, aper->locs);
	if(parms->aper.segment_rms){
		const dmat *rms=parms->aper.segment_rms;
		info("Simulating random errors of %ld segments: %g nm RMS piston, %g nrad RMS tip/tilt, %g s correlation time.\n",
			(long)NY(aper->hseg)/3, P(rms, 0)*1e9, PN(rms)>1?P(rms, 1)*1e9:0, parms->aper.segment_tau);
	}
	for(int ipowfs=0; powfs&&ipowfs<parms->npowfs; ipowfs++){
		if(parms->powfs[ipowfs].nwfs&&powfs[ipowfs].loc){
			powfs[ipowfs].hseg=segment_mkh(parms, powfs[ipowfs].loc);
		}
	}
	if(parms->save.setup){
		writebin(aper->hseg, "aper_hseg");
	}
}
/**
   Generate the random segment piston, tip, and tilt time series for the
   current seed and reset the segment control state. Each mode follows a first
   order autoregressive process with correlation time aper.segment_tau (static
   if 0, in which case only one time step is stored). The average segment piston
   is removed and the result has RMS of aper.segment_rms on average.

   @param[in,out] simu The simulation struct. segment_ts and segment_cmd are set.
*/
void segment_screen_seed(sim_t *simu){
	const parms_t *parms=simu->parms;
	const aper_t *aper=simu->aper;
	dfree(simu->segment_ts);
	dfree(simu->segment_cmd);
	dfree(simu->segment_cmd_add);
	if(!aper->hseg) return;
	const long nmod=NY(aper->hseg);
	if(parms->recon.segment){
		simu->segment_cmd=dnew(nmod, 1);
	}
	const dmat *rms=parms->aper.segment_rms;
	if(!rms) return;
	const real tau=parms->aper.segment_tau;
	const real rho=tau>0?exp(-parms->sim.dt/tau):1;
	const long nseg=nmod/3;
	rand_t rstat;
	seed_rand(&rstat, lrand(simu->misc_rand));
	simu->segment_ts=dnew(nmod, tau>0?parms->sim.end:1);
	ar1_ts(simu->segment_ts, 0, nseg, P(rms, 0), rho, 1, &rstat);
	if(PN(rms)>1){
		ar1_ts(simu->segment_ts, nseg, 2*nseg, P(rms, 1), rho, 0, &rstat);
	}
	if(parms->save.extra){
		writebin(simu->segment_ts, "extra/segment_ts_%d", simu->seed);
	}
}
/**
   Plot the simulated segment error, the segment control command, and the
   residual on the science aperture when plot.run is set. Only the displayed
   pages are computed.

   @param[in] simu The simulation struct.
   @param[in] isim Time step index.
*/
void segment_screen_plot(const sim_t *simu, int isim){
	const parms_t *parms=simu->parms;
	const aper_t *aper=simu->aper;
	if(!parms->plot.run||!aper->hseg) return;
	dmat *err=simu->segment_ts?drefcols(simu->segment_ts, NY(simu->segment_ts)==1?0:isim, 1):NULL;
	plot_mode_opd(parms, aper, aper->hseg, err, 1, NULL, 0, "Simulated Segment Error", "Segment Error");
	if(simu->segment_cmd){
		plot_mode_opd(parms, aper, aper->hseg, NULL, 0, simu->segment_cmd, 1, "Segment Control Command", "Segment Command");
		plot_mode_opd(parms, aper, aper->hseg, err, 1, simu->segment_cmd, -1, "Segment Residual", "Segment Residual");
	}
	dfree(err);
}
/**
   Whether the WFS of a powfs is used for segment control: high order
   Shack-Hartmann WFS used in reconstruction.

   @param[in] parms The parameter struct.
   @param[in] ipowfs The powfs index.
   @return 1 if used, 0 otherwise.
*/
int segment_use_powfs(const parms_t *parms, int ipowfs){
	const powfs_cfg_t *powfsi=&parms->powfs[ipowfs];
	return powfsi->nwfs&&!powfsi->lo&&!powfsi->skip&&powfsi->type==WFS_SH;
}
/**
   Segment control (recon.segment): the estimator and its state. Made by
   segment_new() for each seed.
*/
struct segment_t{
	dspcell *GS;          /**<Segment p/t/t modes to gradients of each reconstruction WFS used (NULL for others): geometric or
	                         physical optics (segment_mkg_phy()).*/
	dspcell *saneai;      /**<Noise weight of the gradients of each WFS in GS, without the subapertures below
	                         recon.segment_saat.*/
	spchol_t *RS;         /**<Cholesky factor of the normal matrix of the estimate.*/
	dmat *glb;            /**<Global piston, tip, tilt, and focus in segment mode space (3nseg*4).*/
	dmat *glbr;           /**<Projection to the global modes (4*3nseg). glb*glbr*m is the global component of m.*/
	real clip;            /**<Limit of the segment piston command (m, recon.segment_clip times the wavelength). 0: none.*/
	dcell *gacc;          /**<Accumulated pseudo open loop gradients of each reconstruction WFS.*/
	lmat *nacc;           /**<Number of accumulated gradients of each reconstruction WFS.*/
	dcell *hist;          /**<Time history of the RMS of the estimate and the command for plotting.*/
	int hist_isim;        /**<Last step recorded in hist.*/
};
/**
   The noise weight of the gradients of a reconstruction WFS for segment
   control: saneai of the reconstructor without the subapertures whose
   normalized area is below recon.segment_saat: at the pupil edge, the physical
   optics response of a partially illuminated subaperture to a segment step
   differs from the geometric model enough to make some segment modes unstable
   in closed loop.

   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct, for the subaperture areas.
   @param[in] recon The reconstructor, for saneai.
   @param[in] iwfsr The reconstruction WFS index.
   @return The weight (2nsa*2nsa).
*/
static dsp *segment_saneai(const parms_t *parms, const powfs_t *powfs, const recon_t *recon, int iwfsr){
	const int ipowfs=parms->wfsr[iwfsr].powfs;
	const long nsa=powfs[ipowfs].saloc->nloc;
	int jwfs=0;//index of the WFS in the powfs
	while(jwfs<parms->powfs[ipowfs].nwfsr&&P(parms->powfs[ipowfs].wfsr, jwfs)!=iwfsr) jwfs++;
	const dmat *saa=PR(powfs[ipowfs].saa, jwfs);
	dsp *W=dspdup(P(recon->saneai, iwfsr, iwfsr));
	const real saat=parms->recon.segment_saat;
	if(!(saat>0)||!saa||NX(W)!=2*nsa||PN(saa)!=nsa){
		return W;
	}
	dmat *keep=dnew(2*nsa, 1);
	long nrm=0;
	for(long isa=0; isa<nsa; isa++){
		const real v=P(saa, isa)>=saat?1:0;
		P(keep, isa)=P(keep, isa+nsa)=v;
		if(!v) nrm++;
	}
	dsp *D=dspnewdiag(2*nsa, P(keep), 1);
	dsp *DW=dspmulsp(D, W, "nn");
	dsp *out=dspmulsp(DW, D, "nn");
	dspfree(DW);
	dspfree(D);
	dspfree(W);
	dfree(keep);
	if(PN(powfs[ipowfs].saa)>1){//the subaperture area differs between the WFS
		dbg("recon.segment: %ld of %ld subapertures of wfs %d have normalized area below recon.segment_saat=%g and are not used.\n",
			nrm, nsa, iwfsr, saat);
	}else if(jwfs==0){//the same for all WFS of this type: print once
		dbg("recon.segment: %ld of %ld subapertures of each wfs of powfs %d have normalized area below recon.segment_saat=%g and are not used.\n",
			nrm, nsa, ipowfs, saat);
	}
	return out;
}
/**
   The physical optics interaction matrix of the segment modes of a
   reconstruction WFS (recon.segment_phy), used in place of GP*hseg for WFS with
   physical optics (powfs_mkg_phy()), with a step of recon.segment_phy times the
   shortest wavelength of the WFS.

   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
   @param[in] iwfsr The reconstruction WFS index.
   @return The interaction matrix (2nsa*3nseg), or NULL if the WFS does not use physical optics.
*/
static dsp *segment_mkg_phy(const parms_t *parms, const powfs_t *powfs, int iwfsr){
	const powfs_t *pw=&powfs[parms->wfsr[iwfsr].powfs];
	if(!(parms->recon.segment_phy>0)||!pw->hseg){
		return NULL;
	}
	return powfs_mkg_phy(parms, powfs, iwfsr, pw->hseg, parms->recon.segment_phy);
}
/**
   Make the segment control estimator. The pseudo open loop gradients of each
   high order Shack-Hartmann reconstruction WFS i are modeled as
   g_i=GS_i*m+GP_i*x_i+n_i, where m are the segment piston/tip/tilt modes
   shared by all WFS, GS_i is GP_i*hseg, or the physical optics interaction
   matrix of segment_mkg_phy() (recon.segment_phy), x_i is the turbulence phase along WFS i on the pupil grid
   ploc with the Laplacian (von Karman) prior used in tomography, and n_i is
   the noise with inverse covariance saneai (segment_saneai()). A
   Shack-Hartmann WFS alone cannot tell a segment step from a smooth wavefront;
   the turbulence prior assigns the smooth part to x_i and the step like part
   to m. The maximum a posteriori estimate of [m; x_1; x_2; ...], with the prior
   recon.segment_prior on m, solves a sparse linear system, which is factorized
   here. Without the prior, segment modes that the WFS cannot separate from
   turbulence random walk in closed loop. The projection to global piston, tip,
   tilt, and focus, which are controlled by other loops, is also computed.

   @param[in,out] seg The segment control struct. GS, saneai, RS, glb, and glbr are replaced.
   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
   @param[in] recon The reconstructor.
*/
static void segment_estimator(segment_t *seg, const parms_t *parms, const powfs_t *powfs, const recon_t *recon){
	TIC;tic;
	cellfree(seg->GS);
	cellfree(seg->saneai);
	chol_free(seg->RS);
	dfree(seg->glb);
	dfree(seg->glbr);
	loc_t *ploc=recon->ploc;
	dsp *hseg=segment_mkh(parms, ploc);
	const long nmod=NY(hseg);
	const long nploc=ploc->nloc;
	seg->GS=dspcellnew(parms->nwfsr, 1);
	seg->saneai=dspcellnew(parms->nwfsr, 1);
	int nuse=0;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(segment_use_powfs(parms, parms->wfsr[iwfsr].powfs)) nuse++;
	}
	//Normal matrix in blocks: segment modes first, followed by the phase of each used WFS.
	dspcell *NN=dspcellnew(1+nuse, 1+nuse);
	const real r0=recon->r0>0?recon->r0:parms->atmr.r0;//recon->r0 is only set for tomography
	if(!(r0>0)){
		error("recon.segment: r0 is not available.\n");
	}
	dsp *L=laplacian_loc(ploc, r0, 1);
	dspscale(L, sqrt(TOMOSCALE));//saneai is scaled by TOMOSCALE
	dsp *LL=dspmulsp(L, L, "tn");
	dspfree(L);
	int iuse=0;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(!segment_use_powfs(parms, parms->wfsr[iwfsr].powfs)) continue;
		iuse++;
		const dsp *GP=P(recon->GP, iwfsr);
		P(seg->saneai, iwfsr)=segment_saneai(parms, powfs, recon, iwfsr);
		const dsp *W=P(seg->saneai, iwfsr);
		P(seg->GS, iwfsr)=segment_mkg_phy(parms, powfs, iwfsr);
		if(!P(seg->GS, iwfsr)){//geometric
			P(seg->GS, iwfsr)=dspmulsp(GP, hseg, "nn");
		}
		const dsp *GS=P(seg->GS, iwfsr);
		dsp *WGS=dspmulsp(W, GS, "nn");
		dsp *WGP=dspmulsp(W, GP, "nn");
		dspmulsp_add(&P(NN, 0, 0), GS, WGS, "tn", 1);
		P(NN, 0, iuse)=dspmulsp(GS, WGP, "tn");
		P(NN, iuse, 0)=dsptrans(P(NN, 0, iuse));
		P(NN, iuse, iuse)=dspmulsp(GP, WGP, "tn");
		dspadd(&P(NN, iuse, iuse), 1, LL, 1);
		dspfree(WGS);
		dspfree(WGP);
	}
	dspfree(LL);
	if(!nuse){
		error("recon.segment requires a high order Shack-Hartmann WFS.\n");
	}
	{//prior of the segment modes (recon.segment_prior)
		dmat *prior=dnew(nmod, 1);
		const dmat *sp=parms->recon.segment_prior;
		for(long imod=0; imod<nmod; imod++){
			const real sigma=PR(sp, imod<nmod/3?0:1);
			P(prior, imod)=TOMOSCALE/(sigma*sigma);
		}
		dsp *pd=dspnewdiag(nmod, P(prior), 1);
		dspadd(&P(NN, 0, 0), 1, pd, 1);
		dspfree(pd);
		dfree(prior);
	}
	dsp *NNs=dspcell2sp(NN);
	dspcellfree(NN);
	{//regularize unobservable modes (e.g., global piston)
		dmat *dg=dspdiag(NNs);
		const real eps=1e-6*dsum(dg)/PN(dg);
		dfree(dg);
		dsp *NN2=dspaddI(NNs, eps);
		seg->RS=chol_factorize(NN2);
		dspfree(NN2);
	}
	dspfree(NNs);
	//Global modes in segment mode space: fit piston, tip, tilt, and focus on each segment.
	dmat *zg=dnew(nploc, 4);
	for(long iloc=0; iloc<nploc; iloc++){
		const real x=ploc->locx[iloc];
		const real y=ploc->locy[iloc];
		P(zg, iloc, 0)=1;
		P(zg, iloc, 1)=x;
		P(zg, iloc, 2)=y;
		P(zg, iloc, 3)=x*x+y*y;
	}
	dspmm(&seg->glb, hseg, zg, "tn", 1);
	dmat *wt=dnew(nmod, 1);//diagonal of hseg'*hseg. The p/t/t modes of a segment are orthogonal.
	for(long icol=0; icol<nmod; icol++){
		for(spint ip=hseg->pp[icol]; ip<hseg->pp[icol+1]; ip++){
			P(wt, icol)+=hseg->px[ip]*hseg->px[ip];
		}
	}
	for(long icol=0; icol<nmod; icol++){
		const real scale=P(wt, icol)>0?1./P(wt, icol):0;
		for(long iz=0; iz<4; iz++){
			P(seg->glb, icol, iz)*=scale;
		}
	}
	seg->glbr=dpinv(seg->glb, wt);
	if(parms->save.setup){
		writebin(hseg, "segment_hseg");
		writebin(seg->glb, "segment_glb");
	}
	dfree(wt);
	dfree(zg);
	dspfree(hseg);
	toc2("segment_estimator");
}
/**
   Make segment control for a seed (recon.segment): the estimator
   (segment_estimator()) and its state.

   @param[in] simu The simulation struct.
   @return The segment control struct, to be freed by segment_free(), or NULL without recon.segment.
*/
segment_t *segment_new(const sim_t *simu){
	const parms_t *parms=simu->parms;
	if(!parms->recon.segment||!simu->recon) return NULL;
	const powfs_t *powfs=simu->powfs;
	segment_t *seg=mycalloc(1, segment_t);
	if(parms->recon.segment_clip>0){
		real wvl=INFINITY;
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(segment_use_powfs(parms, ipowfs)){
				wvl=MIN(wvl, dmin(parms->powfs[ipowfs].wvl));
			}
		}
		seg->clip=parms->recon.segment_clip*wvl;
		info("Segment piston command is limited to +/-%g nm.\n", seg->clip*1e9);
	}
	seg->gacc=dcellnew(parms->nwfsr, 1);
	seg->nacc=lnew(parms->nwfsr, 1);
	segment_estimator(seg, parms, powfs, simu->recon);
	return seg;
}
/**
   Free the segment control struct.

   @param[in] seg The segment control struct. May be NULL.
*/
void segment_free(segment_t *seg){
	if(!seg) return;
	dspcellfree(seg->GS);
	dspcellfree(seg->saneai);
	chol_free(seg->RS);
	dfree(seg->glb);
	dfree(seg->glbr);
	dcellfree(seg->gacc);
	lfree(seg->nacc);
	dcellfree(seg->hist);
	free(seg);
}
/**
   Rebuild the segment control estimator when the reconstructor NEA is updated
   (sim_update_recon_nea()), which it uses for the WFS whose gradients are used.

   @param[in,out] simu The simulation struct.
*/
void segment_update(sim_t *simu){
	if(!simu->segment) return;
	segment_estimator(simu->segment, simu->parms, simu->powfs, simu->recon);
}
/**
   Segment control with pseudo open loop gradients of the high order WFS
   (recon.segment). Called by reconstruct() after the pseudo open loop
   gradients are computed. The gradients are accumulated at every WFS output step. Every recon.segment_nframe frames, the
   segment piston (and tip/tilt if recon.segment==2) is estimated from the
   averaged gradients (see segment_estimator()), global piston/tip/tilt/focus
   are removed, and the result times recon.segment_gain is handed to
   filter_cl() through simu->segment_cmd_add to update the segment actuator
   command simu->segment_cmd, as perfevl may run in parallel. setup_parms()
   enables pseudo open loop gradients (powfs[].psol) for all WFS used here.

   @param[in,out] simu The simulation struct.
*/
void segment_recon(sim_t *simu){
	const parms_t *parms=simu->parms;
	const recon_t *recon=simu->recon;
	segment_t *seg=simu->segment;
	const int isim=simu->reconisim;
	if(!seg||isim<parms->recon.segment_step) return;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(!P(seg->GS, iwfsr)) continue;
		const int ipowfs=parms->wfsr[iwfsr].powfs;
		if((isim+1)%parms->powfs[ipowfs].dtrat!=0) continue;
		const dmat *grad=P(simu->gradlastol, iwfsr);
		if(grad){
			dadd(&P(seg->gacc, iwfsr), 1, grad, 1);
			P(seg->nacc, iwfsr)++;
		}
	}
	if((isim+1-parms->recon.segment_step)%((int)parms->recon.segment_nframe*parms->sim.dtrat_hi)!=0) return;
	//right hand side in the same blocks as the normal matrix
	long nmod=0;
	long nrhs=0;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(P(seg->GS, iwfsr)){
			nmod=NY(P(seg->GS, iwfsr));
			nrhs+=NY(P(recon->GP, iwfsr));
		}
	}
	dmat *rhs=dnew(nmod+nrhs, 1);
	dmat *rhs0=dnew_do(nmod, 1, P(rhs), NULL);//view
	long offset=nmod;
	int ngrad=0;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(!P(seg->GS, iwfsr)) continue;
		const long nploc=NY(P(recon->GP, iwfsr));
		if(P(seg->nacc, iwfsr)){
			dmat *wg=NULL;
			dspmm(&wg, P(seg->saneai, iwfsr), P(seg->gacc, iwfsr), "nn", 1./P(seg->nacc, iwfsr));
			dspmm(&rhs0, P(seg->GS, iwfsr), wg, "tn", 1);
			dmat *rhsi=dnew_do(nploc, 1, P(rhs)+offset, NULL);//view
			dspmm(&rhsi, P(recon->GP, iwfsr), wg, "tn", 1);
			dfree(rhsi);
			dfree(wg);
			dzero(P(seg->gacc, iwfsr));
			P(seg->nacc, iwfsr)=0;
			ngrad++;
		}
		offset+=nploc;
	}
	dfree(rhs0);
	if(!ngrad){
		dfree(rhs);
		return;
	}
	dmat *sol=NULL;
	chol_solve(&sol, seg->RS, rhs);
	dfree(rhs);
	dmat *mseg=dsub(sol, 0, nmod, 0, 1);
	dfree(sol);
	dmat *mglb=NULL;
	dmm(&mglb, 0, seg->glbr, mseg, "nn", 1);
	dmm(&mseg, 1, seg->glb, mglb, "nn", -1);
	dfree(mglb);
	const long nseg=nmod/3;
	if(parms->recon.segment==1){//piston only
		for(long i=nseg; i<nmod; i++){
			P(mseg, i)=0;
		}
	}
	//segment_cmd is used by perfevl() which may run in parallel. filter_cl() adds segment_cmd_add to segment_cmd.
	pthread_mutex_lock(&simu->dmadd_mutex);
	dadd(&simu->segment_cmd_add, 1, mseg, parms->recon.segment_gain);
	dmat *rms=NULL;
	if(parms->plot.run){
		//RMS of the estimate, the command (including the pending update), and the simulated input of piston (nm) and tip/tilt (nrad)
		const int nline=parms->recon.segment==2?6:3;
		const dmat *ts=simu->segment_ts;
		const long its=ts&&NY(ts)>1?isim:0;
		rms=dnew(nline, 1);
		for(long i=0; i<nseg; i++){
			for(int im=0; im<nline/3; im++){
				for(int jm=im; jm<1+2*im; jm++){//piston: 0. tip/tilt: 1 and 2
					const long ind=i+jm*nseg;
					const real cmd=P(simu->segment_cmd, ind)+P(simu->segment_cmd_add, ind);
					const real in=ts?P(ts, ind, its):0;
					P(rms, 3*im)+=P(mseg, ind)*P(mseg, ind);
					P(rms, 3*im+1)+=cmd*cmd;
					P(rms, 3*im+2)+=in*in;
				}
			}
		}
		for(int im=0; im<nline; im++){
			P(rms, im)=sqrt(P(rms, im)/(nseg*(im<3?1:2)))*1e9;
		}
	}
	pthread_mutex_unlock(&simu->dmadd_mutex);
	if(rms){
		const char *const legend[]={"Piston Estimate", "Piston Command", "Piston Input", "Tip/Tilt Estimate", "Tip/Tilt Command", "Tip/Tilt Input"};
		plot_history(&seg->hist, &seg->hist_isim, rms, isim, parms, legend,
			"Segment Control", "RMS (nm or nrad)", "Segment");
		dfree(rms);
	}
	dfree(mseg);
}
/**
   Apply the pending segment control update to the command, and clip the
   segment piston command to +/- recon.segment_clip times the wavelength. Called by
   filter_cl() with dmadd_mutex locked, when perfevl and wfsgrad are done.

   @param[in,out] simu The simulation struct.
*/
void segment_cmd_update(sim_t *simu){
	if(!simu->segment_cmd_add) return;
	dadd(&simu->segment_cmd, 1, simu->segment_cmd_add, 1);
	const real clip=simu->segment?simu->segment->clip:0;
	if(clip>0){//piston only
		const long nseg=PN(simu->segment_cmd)/3;
		for(long iseg=0; iseg<nseg; iseg++){
			real *cmd=&P(simu->segment_cmd, iseg);
			if(*cmd>clip){
				*cmd=clip;
			}else if(*cmd<-clip){
				*cmd=-clip;
			}
		}
	}
	dfree(simu->segment_cmd_add);
#if USE_CUDA
	if(simu->parms->gpu.wfs||simu->parms->gpu.evl){
		gpu_segment_cmd2gpu(simu->segment_cmd);
	}
#endif
}
