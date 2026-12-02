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
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
/**
   The segment configuration with the pupil rotation (aper.rotdeg) added to the
   segment orientation.

   @param[in] parms The parameter struct.
   @return Newly allocated segment configuration; the caller frees it.
*/
static dmat *segment_config(const parms_t *parms){
	dmat *segment=ddup(parms->aper.segment);
	if(parms->aper.rot){
		const long n=PN(segment);
		if(n<7){
			dresize(segment, 7, 1);
			for(long i=n; i<6; i++){//fill optional values with their defaults
				P(segment, i)=(i==5)?1:0;
			}
			P(segment, 6)=0;
		}
		P(segment, 6)+=parms->aper.rot*180./M_PI;
	}
	return segment;
}
/**
   Mapping from segment piston, tip, and tilt to OPD on loc.

   @param[in] parms The parameter struct.
   @param[in] loc The grid.
   @return Newly allocated nloc*(3*nseg) sparse matrix; the caller frees it.
*/
static dsp *segment_mkh(const parms_t *parms, const loc_t *loc){
	dmat *segment=segment_config(parms);
	dsp *hseg=hexptt_loc(segment, loc);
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
	dcellfree(simu->segment_gacc);
	lfree(simu->segment_nacc);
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
	mode_ar1(simu->segment_ts, 0, nseg, P(rms, 0), 1, rho, &rstat);
	if(PN(rms)>1){
		mode_ar1(simu->segment_ts, nseg, 2*nseg, P(rms, 1), 0, rho, &rstat);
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
   Setup segment control (recon.segment). The pseudo open loop gradients of each
   high order Shack-Hartmann reconstruction WFS i are modeled as
   g_i=GP_i*(hseg*m+x_i)+n_i, where m are the segment piston/tip/tilt modes
   shared by all WFS, x_i is the turbulence phase along WFS i on the pupil grid
   ploc with the Laplacian (von Karman) prior used in tomography, and n_i is
   the noise with inverse covariance saneai. A Shack-Hartmann WFS alone cannot
   tell a segment step from a smooth wavefront; the turbulence prior assigns
   the smooth part to x_i and the step like part to m. The maximum a posteriori
   estimate of [m; x_1; x_2; ...], with the prior recon.segmentprior on m,
   solves a sparse linear system, which is factorized here. Without the prior,
   segment modes that the WFS cannot separate from turbulence random walk in
   closed loop. The projection to global piston, tip, tilt, and focus,
   which are controlled by other loops, is also computed.

   @param[in,out] recon The reconstruction struct. GSseg, RSseg, segglb and segglbr are set.
   @param[in] parms The parameter struct.
*/
void segment_setup_wrap(recon_t *recon, const parms_t *parms){
	if(!parms->recon.segment) return;
	TIC;tic;
	loc_t *ploc=recon->ploc;
	dsp *hseg=segment_mkh(parms, ploc);
	const long nmod=NY(hseg);
	const long nploc=ploc->nloc;
	recon->GSseg=dspcellnew(parms->nwfsr, 1);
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
	dsp *L=mklaplacian_loc(ploc, r0, 1);
	dspscale(L, sqrt(TOMOSCALE));//saneai is scaled by TOMOSCALE
	dsp *LL=dspmulsp(L, L, "tn");
	dspfree(L);
	int iuse=0;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(!segment_use_powfs(parms, parms->wfsr[iwfsr].powfs)) continue;
		iuse++;
		const dsp *GP=P(recon->GP, iwfsr);
		const dsp *W=P(recon->saneai, iwfsr, iwfsr);
		P(recon->GSseg, iwfsr)=dspmulsp(GP, hseg, "nn");
		const dsp *GS=P(recon->GSseg, iwfsr);
		dsp *WGS=dspmulsp(W, GS, "nn");
		dsp *WGP=dspmulsp(W, GP, "nn");
		dspmulsp2(&P(NN, 0, 0), GS, WGS, "tn", 1);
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
	{//prior of the segment modes (recon.segmentprior)
		dmat *prior=dnew(nmod, 1);
		const dmat *sp=parms->recon.segmentprior;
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
		recon->RSseg=chol_factorize(NN2);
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
	dspmm(&recon->segglb, hseg, zg, "tn", 1);
	dmat *wt=dnew(nmod, 1);//diagonal of hseg'*hseg. The p/t/t modes of a segment are orthogonal.
	for(long icol=0; icol<nmod; icol++){
		for(spint ip=hseg->pp[icol]; ip<hseg->pp[icol+1]; ip++){
			P(wt, icol)+=hseg->px[ip]*hseg->px[ip];
		}
	}
	for(long icol=0; icol<nmod; icol++){
		const real scale=P(wt, icol)>0?1./P(wt, icol):0;
		for(long iz=0; iz<4; iz++){
			P(recon->segglb, icol, iz)*=scale;
		}
	}
	recon->segglbr=dpinv(recon->segglb, wt);
	if(parms->save.setup){
		writebin(hseg, "segment_hseg");
		writebin(recon->segglb, "segment_glb");
	}
	dfree(wt);
	dfree(zg);
	dspfree(hseg);
	toc2("segment_setup_wrap");
}
/**
   Segment control with pseudo open loop gradients of the high order WFS
   (recon.segment). Called by reconstruct() after the pseudo open loop
   gradients are computed. The gradients are accumulated at every WFS output
   step. Every recon.segmentdtrat steps, the segment piston (and tip/tilt if
   recon.segment==2) is estimated from the averaged gradients (see
   segment_setup_wrap()), global piston/tip/tilt/focus are removed, and the
   result times recon.segmentgain is handed to filter_cl() through
   simu->segment_cmd_add to update the segment actuator command
   simu->segment_cmd, as perfevl may run in parallel. setup_parms() enables
   pseudo open loop gradients (powfs[].psol) for all WFS used here.

   @param[in,out] simu The simulation struct.
*/
void segment_recon(sim_t *simu){
	const parms_t *parms=simu->parms;
	const recon_t *recon=simu->recon;
	const int isim=simu->reconisim;
	if(!recon->RSseg||isim<parms->recon.segmentstep) return;
	if(!simu->segment_gacc){
		simu->segment_gacc=dcellnew(parms->nwfsr, 1);
		simu->segment_nacc=lnew(parms->nwfsr, 1);
	}
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(!P(recon->GSseg, iwfsr)) continue;
		const int ipowfs=parms->wfsr[iwfsr].powfs;
		if((isim+1)%parms->powfs[ipowfs].dtrat!=0) continue;
		const dmat *grad=P(simu->gradlastol, iwfsr);
		if(grad){
			dadd(&P(simu->segment_gacc, iwfsr), 1, grad, 1);
			P(simu->segment_nacc, iwfsr)++;
		}
	}
	if((isim+1-parms->recon.segmentstep)%parms->recon.segmentdtrat!=0) return;
	//right hand side in the same blocks as the normal matrix
	const long nmod=NY(P(recon->GSseg, 0)?P(recon->GSseg, 0):P(recon->GSseg, parms->nwfsr-1));
	long nrhs=0;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(P(recon->GSseg, iwfsr)) nrhs+=NY(P(recon->GP, iwfsr));
	}
	dmat *rhs=dnew(nmod+nrhs, 1);
	dmat *rhs0=dnew_do(nmod, 1, P(rhs), NULL);//view
	long offset=nmod;
	int ngrad=0;
	for(int iwfsr=0; iwfsr<parms->nwfsr; iwfsr++){
		if(!P(recon->GSseg, iwfsr)) continue;
		const long nploc=NY(P(recon->GP, iwfsr));
		if(P(simu->segment_nacc, iwfsr)){
			dmat *wg=NULL;
			dspmm(&wg, P(recon->saneai, iwfsr, iwfsr), P(simu->segment_gacc, iwfsr), "nn", 1./P(simu->segment_nacc, iwfsr));
			dspmm(&rhs0, P(recon->GSseg, iwfsr), wg, "tn", 1);
			dmat *rhsi=dnew_do(nploc, 1, P(rhs)+offset, NULL);//view
			dspmm(&rhsi, P(recon->GP, iwfsr), wg, "tn", 1);
			dfree(rhsi);
			dfree(wg);
			dzero(P(simu->segment_gacc, iwfsr));
			P(simu->segment_nacc, iwfsr)=0;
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
	chol_solve(&sol, recon->RSseg, rhs);
	dfree(rhs);
	dmat *mseg=dsub(sol, 0, nmod, 0, 1);
	dfree(sol);
	dmat *mglb=NULL;
	dmm(&mglb, 0, recon->segglbr, mseg, "nn", 1);
	dmm(&mseg, 1, recon->segglb, mglb, "nn", -1);
	dfree(mglb);
	const long nseg=nmod/3;
	if(parms->recon.segment==1){//piston only
		for(long i=nseg; i<nmod; i++){
			P(mseg, i)=0;
		}
	}
	//segment_cmd is used by perfevl() which may run in parallel. filter_cl() adds segment_cmd_add to segment_cmd.
	pthread_mutex_lock(&simu->dmadd_mutex);
	dadd(&simu->segment_cmd_add, 1, mseg, parms->recon.segmentgain);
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
		plot_history(&simu->segment_hist, &simu->segment_hist_isim, rms, isim, parms, legend,
			"Segment Control", "RMS (nm or nrad)", "Segment");
		dfree(rms);
	}
	dfree(mseg);
}
/**
   Apply the pending segment control update to the command. Called by
   filter_cl() with dmadd_mutex locked, when perfevl and wfsgrad are done.

   @param[in,out] simu The simulation struct.
*/
void segment_cmd_update(sim_t *simu){
	if(!simu->segment_cmd_add) return;
	dadd(&simu->segment_cmd, 1, simu->segment_cmd_add, 1);
	dfree(simu->segment_cmd_add);
#if USE_CUDA
	if(simu->parms->gpu.wfs||simu->parms->gpu.evl){
		gpu_segment_cmd2gpu(simu->segment_cmd);
	}
#endif
}
