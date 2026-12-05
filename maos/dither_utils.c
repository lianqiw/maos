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
#include "dither_utils.h"
#include "plot_utils.h"
#include "powfs.h"
#include "recon.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif

/**
   When dbg.gradoff_reset==2, accumulate simu->gradoff into simu->gradoffacc
   weighted by the number of steps since the last update, before gradoff is changed.

   @param[in,out] simu Simulation data.
   @param[in] ipowfs Unused.
*/
void gradoff_acc(sim_t* simu, int ipowfs){
	(void)ipowfs;
	if(simu->parms->dbg.gradoff_reset==2&&simu->gradoffisim0>0){//accumulate gradoff before updating it.
		int nsim=(simu->wfsisim-simu->gradoffisim);
		if(nsim){
			dcelladd(&simu->gradoffacc, 1, simu->gradoff, nsim);
			info("step %d: gradoff is accumulated with factor %d\n", simu->wfsisim, nsim);
		}
		simu->gradoffisim=simu->wfsisim;
	}
}
/**
   Measure the tip/tilt in gradients of a WFS with uplink tip/tilt control and accumulate it to the uplink drift control
   signal.

   @param[in,out] grad Gradients of the WFS. Tip/tilt is removed if remove is set.
   @param[in,out] simu Simulation data. simu->fsmerr_drift is updated.
   @param[in] gain Gain of the drift integrator. 0 to skip accumulation.
   @param[in] iwfs WFS index.
   @param[in] remove Whether to remove tip/tilt from grad.
*/
static void wfsgrad_tt_drift(dmat* grad, sim_t* simu, real gain, int iwfs, int remove){
	//gain can be set to 1 if the rate is slower than the main tip/tilt and focus control rate.
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int iwfsr=parms->recon.glao?ipowfs:iwfs;

	if(parms->powfs[ipowfs].trs){
		/* Update T/T drift signal to prevent matched filter from drifting*/
		dmat* tt=dnew(2, 1);
		const dmat* PTT=P(recon->PTT, iwfsr, iwfsr);
		dmm(&tt, 0, PTT, grad, "nn", 1);
		if(remove){
			dmat* TT=P(recon->TT, iwfsr, iwfsr);
			dmm(&grad, 1, TT, tt, "nn", -1);
		}
		//need to use integrator here and then use as offset
		if(gain){
			P(P(simu->fsmerr_drift, iwfs), 0)+=P(tt, 0)*gain;
			P(P(simu->fsmerr_drift, iwfs), 1)+=P(tt, 1)*gain;
			if(iwfs==P(parms->powfs[ipowfs].wfs, 0)){
				dbg("Step %5d: wfs %d uplink drift control error is (%.3f, %.3f) mas output is (%.3f, %.3f) mas.\n",
				simu->wfsisim, iwfs, P(tt, 0)*RAD2MAS, P(tt, 1)*RAD2MAS,
				P(P(simu->fsmerr_drift, iwfs), 0)*RAD2MAS, P(P(simu->fsmerr_drift, iwfs), 1)*RAD2MAS);
			}
		}
		dfree(tt);
	}
}
/**
   Measure the focus in gradients of an LGS WFS and accumulate it to the trombone drift averager.

   @param[in,out] grad Gradients of the WFS. Focus is removed if remove is set.
   @param[in,out] simu Simulation data. simu->zoomdrift and simu->zoomdrift_count are updated.
   @param[in] gain Gain applied to the focus. 0 to skip accumulation.
   @param[in] iwfs WFS index.
   @param[in] remove Whether to remove focus from grad.
*/
static void wfsgrad_focus_drift(dmat* grad, sim_t* simu, real gain, int iwfs, int remove){
	//gain can be set to 1 as zoomgain is applied at zoomint.
	const parms_t* parms=simu->parms;
	const int ipowfs=parms->wfs[iwfs].powfs;
	//Output focus error in ib to trombone error signal.
	if(parms->powfs[ipowfs].llt){
		//here we don't use RFlgsg which is noise weighted
		real focus=loc_remove_focus_grad(grad, simu->powfs[ipowfs].saloc, remove?1:0);
		if(gain){
			P(simu->zoomdrift, iwfs)+=gain*focus;//accumulate to the averager
			P(simu->zoomdrift_count, iwfs)++;
		}
	}
}

/**
   Controls gradient drift of individual subapertures due to dithering for matched filter.

   Two outer loops keep the matched filter reference from drifting:
   - Offset: the CoG of i0 plus gradoff is compared with the bootstrap
     reference (simu->gradoffdrift or powfs gradoff) and the difference is
     removed from simu->gradoff with gain powfs.dither_gdrift.
   - Angle: the CoG of i0 shifted along gx and gy by 0.1 pixel gives the
     direction of the derivatives in each subaperture. The average rotation
     from the x and y axes is fed back to the PLL phase as dither deltao.

   @param[in,out] simu Simulation data. simu->gradoff and the dither deltao are updated.
   @param[in] ipowfs WFS type index.
*/
static void wfsgrad_sa_drift(sim_t* simu, int ipowfs){
	const parms_t* parms=simu->parms;
	const powfs_t* powfs=simu->powfs;
	if(parms->powfs[ipowfs].dither_gdrift==0||simu->powfsstate[ipowfs].phytype_sim!=PTYPE_MF) return;
	dmat* goff=0;
	intstat_t* intstat=simu->powfs[ipowfs].intstat;
	const int isim=simu->wfsisim;
	gradoff_acc(simu, ipowfs);

	for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
		int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
		const long nsa=NX(intstat->i0);
		//outer loop to prevent i0 from drifting
		//Compute CoG of i0 + goff and drive it toward gradoff with low gain (0.1)
		if(1){
			dzero(goff);
			shwfs_grad_wrap(&goff, intstat->i0, parms, powfs, iwfs, PTYPE_COG);//force cog
			dadd(&goff, 1, P(simu->gradoff, iwfs), 1);
			if(simu->gradoffdrift&&P(simu->gradoffdrift, iwfs)){//cog boot strapped
				dadd(&goff, 1, P(simu->gradoffdrift, iwfs), -1);
			} else if(simu->powfs[ipowfs].gradoff){//cmf boot strapped, gradoff is cog of i0
				dadd(&goff, 1, P(simu->powfs[ipowfs].gradoff, jwfs), -1);
			}
			dadd(&P(simu->gradoff, iwfs), 1, goff, -parms->powfs[ipowfs].dither_gdrift);
			if(jwfs==0){
				dbg("Step %5d: powfs %d gradient drift control\n", simu->wfsisim, ipowfs);
			}
		}
		if(1){
			//outer loop to prevent gx/gy direction from drifting.
			//It computes CoG of shifted images (i0+gx/gy) and make sure the angle stays the same.
			//may not be necessary.
			dmat* i0sx=0, * i0sy=0;
			real theta=0;
			const real gyoff=M_PI*0.5;
			const real gshift=parms->powfs[ipowfs].pixtheta*0.1;
			const real cogthres=parms->powfs[ipowfs].cogthres;
			const real cogoff=parms->powfs[ipowfs].cogoff;

			for(long isa=0; isa<nsa; isa++){
				real g0[2], gx[2], gy[2];
				dcp(&i0sx, PR(intstat->i0, isa, jwfs));
				dcog(g0, i0sx, 0., 0., cogthres, cogoff, 0, NULL);
				dcp(&i0sy, PR(intstat->i0, isa, jwfs));
				dadd(&i0sx, 1, PR(intstat->gx, isa, jwfs), gshift);
				dadd(&i0sy, 1, PR(intstat->gy, isa, jwfs), gshift);
				dcog(gx, i0sx, 0., 0., cogthres, cogoff, 0, NULL);
				dcog(gy, i0sy, 0., 0., cogthres, cogoff, 0, NULL);

				//Works in both x/y and r/a coordinate.
				theta+=(atan2(gx[1]-g0[1], gx[0]-g0[0])+atan2(gy[1]-g0[1], gy[0]-g0[0])-gyoff);
			}
			theta*=0.5/nsa;
			simu->dither[iwfs]->deltao=-theta;
			dfree(i0sx);
			dfree(i0sy);
			if(jwfs==0){
				dbg("Step %5d: wfs %d angle drift control deltao is %g.\n", isim, iwfs, simu->dither[iwfs]->deltao);
			}
		}
	}
	dfree(goff);
	if(parms->save.gradoff||parms->save.dither){
		writebin(simu->gradoff, "extra/gradoff_%d_drift", isim);
	}
}
/**
   Collect statistics with dithering

   @param[in] parms Simulation parameters.
   @param[in,out] pd Dithering data. imb, and imx and imy for tip/tilt dithering, are accumulated.
   @param[in] ints Subaperture images of this step.
   @param[in] iwfs WFS index.
   @param[in] isim Simulation step index.
*/
void dither_acc_i0(const parms_t *parms, dither_t* pd, dcell *ints, int iwfs, int isim){
	const int ipowfs=parms->wfs[iwfs].powfs;
	dcelladd(&pd->imb, 1, ints, 1.);
	if(parms->powfs[ipowfs].dither==1){
		real cs, ss;
		dither_position(&cs, &ss, parms->powfs[ipowfs].alfsm, parms->powfs[ipowfs].dtrat,
			parms->powfs[ipowfs].dither_npoint, isim, pd->deltam);
		//accumulate for matched filter

		dcelladd(&pd->imx, 1, ints, cs);
		dcelladd(&pd->imy, 1, ints, ss);
	}
}
/**
   Accumulate dithering parameters
   - Every step: accumulate signal for phase detection.
   - At PLL output: determine input/output amplitude of dithering signal.
   - At Gain output:determine matched filter i0, gx, gy, or CoG gain.
   - Subtract t/t from gradients for non-comon-path (TT) dithering.

   @param[in,out] simu Simulation data.
   @param[in] iwfs WFS index.
*/
void dither_acc(sim_t* simu, int iwfs){
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	const powfs_t* powfs=simu->powfs;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int iwfsr=parms->recon.glao?ipowfs:iwfs;
	const int isim=simu->wfsisim;
	const int pllrat=parms->powfs[ipowfs].dither_pllrat;
	if(!parms->powfs[ipowfs].dither||isim<parms->powfs[ipowfs].dither_pllskip){
		return;
	}
	real cs, ss; //Current phase of tip/tilt dithering signal
	dither_t* pd=simu->dither[iwfs];
	if(parms->powfs[ipowfs].dither==1){ //T/T dithering.
		//Current dithering signal phase
		dither_position(&cs, &ss, parms->powfs[ipowfs].alfsm, parms->powfs[ipowfs].dtrat,
			parms->powfs[ipowfs].dither_npoint, isim, pd->deltam);

		/* Use delay locked loop to determine the phase of actual
		dithering signal (position of LGS spot averaged over a WFS
		integration period) using measured signal (WFS global
		tip/tilt). In actual system, the LGS uplink propagation
		needs to be accounted.
		*/
		real err;
		err=(-ss*(P(P(simu->fsmerr, iwfs), 0))
			+cs*(P(P(simu->fsmerr, iwfs), 1)))/(parms->powfs[ipowfs].dither_amp);
		pd->delta+=parms->powfs[ipowfs].dither_gpll*(err/pllrat);

		//For SHWFS CoG gaim update.
		if(parms->powfs[ipowfs].type==WFS_SH&&parms->powfs[ipowfs].phytype_sim2!=PTYPE_MF&&isim>=parms->powfs[ipowfs].dither_ogskip){
			const long nsa=powfs[ipowfs].saloc->nloc;
			if(!pd->ggm){
				pd->ggm=dnew(nsa*2, 1);
			}
			for(long isa=0; isa<nsa; isa++){
				P(pd->ggm, isa)+=cs*P(P(simu->gradcl, iwfs), isa);
				P(pd->ggm, isa+nsa)+=ss*P(P(simu->gradcl, iwfs), isa+nsa);
			}
		}
	} else if(parms->powfs[ipowfs].dither>1){ //DM dithering.

		const int idm=parms->idmground;
		//Input dither signal
		dmat *mr_in=drefcols(P(pd->mr, 0), isim, 1);
		dmm(&mr_in, 0, P(recon->dither_ra, iwfs, idm), P(simu->dmreal, idm), "nn", 1);
		dfree(mr_in);
		/*P(P(pd->mr, 0), isim)=P(tmp, 0);
		if(PN(tmp)>1){//2 mode dithering
			P(P(pd->mr,2),isim)=P(tmp,1);
		}*/

		dmat *mr_out=drefcols(P(pd->mr, 1), isim, 1);
		//Measured dither signal from gradients
		dmm(&mr_out, 0, P(recon->dither_rg, iwfs, iwfs), P(simu->gradcl, iwfs), "nn", 1);

		/*P(P(pd->mr, 1), isim)=P(mr_out, 0);
		if(PN(mr_out)>1){
			P(P(pd->mr, 3), isim)=P(mr_out, 1);
		}*/
		dfree(mr_out);
	}
	if(simu->wfsflags[ipowfs].pllout&&parms->powfs[ipowfs].dither>0){
		//Synchronous detection of dither signal amplitude in input (DM) and output (gradients).
		//The ratio between the two is used for (optical) gain adjustment.
		const int npoint=parms->powfs[ipowfs].dither_npoint;
		const int ncol=(pllrat-1)*parms->powfs[ipowfs].dtrat+1;
		if(parms->powfs[ipowfs].dither==1){//TT
			//dbg("deltam=%g is updated to %g+%g=%g\n", pd->deltam, pd->delta, pd->deltao, pd->delta+pd->deltao);
			pd->deltam=pd->delta+(pd->deltao*parms->powfs[ipowfs].dither_gdrift);//output PLL
			dmat* tmp=0;
			const int detrend=parms->powfs[ipowfs].llt?0:1;
			tmp=drefcols(P(simu->save->fsmcmds, iwfs), simu->wfsisim-ncol+1, ncol);
			pd->a2m=dither_amp_calc(NULL, tmp, parms->powfs[ipowfs].dtrat, npoint, detrend, 1);
			dfree(tmp);
			tmp=drefcols(P(simu->save->fsmerrs, iwfs), simu->wfsisim-ncol+1, ncol);
			pd->a2me=dither_amp_calc(NULL, tmp, parms->powfs[ipowfs].dtrat, npoint, detrend, 1);
			dfree(tmp);
		} else if(parms->powfs[ipowfs].dither>1){//DM
			dmat* tmp=0;
			int detrend=1;//1: default.
			tmp=drefcols(P(pd->mr, 0), simu->wfsisim-ncol+1, ncol);//DM
			pd->a2m=dither_amp_calc(&pd->a2mv, tmp, parms->powfs[ipowfs].dtrat, npoint, detrend, 0);
			dfree(tmp);
			tmp=drefcols(P(pd->mr, 1), simu->wfsisim-ncol+1, ncol);//Grad
			pd->a2me=dither_amp_calc(&pd->a2mev, tmp, parms->powfs[ipowfs].dtrat, npoint, detrend, 0);
			dfree(tmp);
			/*if(PN(pd->a2mv)>1){//multi-mode
				warning_once("Use the last dithering mode\n");
				pd->a2m=P(pd->a2mv, PN(pd->a2mv)-1);
				pd->a2me=P(pd->a2mev, PN(pd->a2mev)-1);
			}*/
			/*if(PN(pd->mr)>3){
				tmp=drefcols(P(pd->mr, 2), simu->wfsisim-ncol+1, ncol);//DM
				pd->a2m2=dither_amp_calc(tmp, parms->powfs[ipowfs].dtrat, npoint, detrend);
				dfree(tmp);
				tmp=drefcols(P(pd->mr, 3), simu->wfsisim-ncol+1, ncol);//Grad
				pd->a2me2=dither_amp_calc(tmp, parms->powfs[ipowfs].dtrat, npoint, detrend);
				dfree(tmp);
			}*/
		}

		/*
		//Print PLL phase. Moved to OG gain print out
		if(iwfs==P(parms->powfs[ipowfs].wfs, 0)){
			const real anglei=(2*M_PI/parms->powfs[ipowfs].dither_npoint);
			const real scale=parms->powfs[ipowfs].dither==1?(1./parms->powfs[ipowfs].dither_amp):1;
			if(pd->a2m2){
				info2("Step %5d wfs %d PLL: delay=%.2f frame, dither amplitude=(%.2fx %.2fx), estimate=(%.2fx, %.2fx)\n",
					isim, iwfs, pd->deltam/anglei, pd->a2m*scale, pd->a2m2*scale, pd->a2me*scale, pd->a2me2*scale);
			}else{
				info2("Step %5d wfs %d PLL: delay=%.2f frame, dither amplitude=%.2fx, estimate=%.2fx\n",
					isim, iwfs, pd->deltam/anglei, pd->a2m*scale, pd->a2me*scale);
			}
		}*/
		if(simu->resdither){
			int ic=simu->wfsflags[ipowfs].pllout-1;
			P(P(simu->resdither, iwfs), 0, ic)=pd->deltam;
			P(P(simu->resdither, iwfs), 1, ic)=pd->a2m;
			P(P(simu->resdither, iwfs), 2, ic)=pd->a2me;
			if(PN(pd->a2mv)>1){
				int nm=(int)PN(pd->a2mv);
				memcpy(&P(P(simu->resdither, iwfs), 4, ic), P(pd->a2mv), nm*sizeof(real));
				memcpy(&P(P(simu->resdither, iwfs), 4+nm, ic), P(pd->a2mev), nm*sizeof(real));
				/*P(P(simu->resdither, iwfs), 4, ic)=pd->a2m2;
				P(P(simu->resdither, iwfs), 5, ic)=pd->a2me2;*/
			}
		}
	}

	if(simu->wfsflags[ipowfs].ogacc){//Gain update statistics
		/*if(parms->dbg.gradoff_reset==2 && simu->gradoffisim0<=0
			&& parms->powfs[ipowfs].phytype_sim2==PTYPE_MF){//trigger accumulation of gradoff
			simu->gradoffisim0=simu->wfsisim;
			simu->gradoffisim=simu->wfsisim;
		}*/
		if(abs(parms->powfs[ipowfs].dither)==1){//TT Dither or i0 collection
			real scale1=1./pllrat;
			real amp=pd->a2m;
			real scale2=amp?(scale1*2./(amp)):0;
			if(pd->imb){//computer i0, gx, gy for matched filter
				dcellscale(pd->imb, scale1);
				//Accumulate data for matched filter
				dcelladd(&pd->i0, 1, pd->imb, 1);//imb was already scaled
				dcellzero(pd->imb);
				if(parms->powfs[ipowfs].dither==1){
					dcelladd(&pd->gx, 1, pd->imx, scale2);
					dcelladd(&pd->gy, 1, pd->imy, scale2);

					dcellzero(pd->imx);
					dcellzero(pd->imy);
				}
			} else if(pd->ggm&&parms->powfs[ipowfs].dither==1){//cog
				dadd(&pd->gg0, 1, pd->ggm, scale2);
				dzero(pd->ggm);
			}
		}
	}

	if(parms->powfs[ipowfs].dither==1){
		/* subtract estimated tip/tilt dithering signal to avoid perturbing the loop or dithering pattern.*/
		real amp=pd->a2me;
		real tt[2]={-cs*amp, -ss*amp};
		if(parms->powfs[ipowfs].trs){
			//info("fsmerr: %g %g %g %g\n", P(P(simu->fsmerr,iwfs),0), P(P(simu->fsmerr,iwfs),1), -tt[0], -tt[1]);
			if(!amp){//no estimate yet, do not close up FSM loop.
				P(P(simu->fsmerr, iwfs), 0)=0;
				P(P(simu->fsmerr, iwfs), 1)=0;
			} else{
				P(P(simu->fsmerr, iwfs), 0)+=tt[0];
				P(P(simu->fsmerr, iwfs), 1)+=tt[1];
			}
		}
		//also remove from gradient measurements.
		dmulvec(P(P(simu->gradcl, iwfs)), P(recon->TT, iwfsr, iwfsr), tt, 1);
	}
}

/**
   Plot the time history of the ratio of the measured to the applied dithering
   amplitude of each WFS of a powfs and, for CoG or pyramid WFS, the gradient
   gain updated from it.

   @param[in,out] simu Simulation data. dither_hist is updated.
   @param[in] ipowfs The powfs index.
*/
static void dither_plot(sim_t *simu, int ipowfs){
	const parms_t *parms=simu->parms;
	const int nwfs=parms->powfs[ipowfs].nwfs;
	const int has_gain=parms->powfs[ipowfs].phytype_sim2!=PTYPE_MF;
	const int nline=nwfs*(1+has_gain);
	if(!simu->dither_hist){
		simu->dither_hist=dccellnew(parms->npowfs, 1);
		simu->dither_hist_isim=mycalloc(parms->npowfs, int);
	}
	dmat *val=dnew(nline, 1);
	const char **legend=mycalloc(nline, const char *);
	char *names=mycalloc(32*nline, char);
	for(int jwfs=0; jwfs<nwfs; jwfs++){
		const int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
		const dither_t *pd=simu->dither[iwfs];
		for(int im=0; im<1+has_gain; im++){
			const int ind=jwfs*(1+has_gain)+im;
			if(im==0){
				P(val, ind)=pd->a2m?pd->a2me/pd->a2m:0;
			}else{
				const dmat *gs=P(simu->gradscale, iwfs);
				P(val, ind)=gs?dsum(gs)/PN(gs):parms->powfs[ipowfs].gradscale;
			}
			snprintf(names+32*ind, 32, "WFS %d %s", iwfs, im==0?"Ratio":"Gain");
			legend[ind]=names+32*ind;
		}
	}
	char fn[32];
	snprintf(fn, sizeof(fn), "Dither %d", ipowfs);
	plot_history(&P(simu->dither_hist, ipowfs), &simu->dither_hist_isim[ipowfs], val, simu->wfsisim, parms,
		(const char *const *)legend, "Dithering Measured/Applied Amplitude and Gain", "Ratio", fn);
	free(names);
	free(legend);
	dfree(val);
}
/**
   Request a reconstructor update (simu->tomo_update=2, see postproc_isim())
   after powfs.sanea of ipowfs is updated (powfsstate.nea_update is set), if
   the reconstructor uses this NEA (setup_recon_saneai()).

   @param[in,out] simu Simulation data.
   @param[in] ipowfs The powfs index.
*/
static void dither_recon_nea_update(sim_t *simu, int ipowfs){
	const parms_t *parms=simu->parms;
	if(simu->powfsstate[ipowfs].nea_update&&parms->powfs[ipowfs].skip!=3
		&&parms->powfs[ipowfs].nwfsr>0&&!parms->load.saneai){
		simu->tomo_update=2;
	}
}
/**
   Apply the statistics accumulated by dither_acc() at the end of each optical
   gain update cycle (wfsflags.ogout) of every dithering powfs.

   For matched filter (phytype_sim2=PTYPE_MF) or i0 collection (dither=-1):
   - Low pass filter (powfs.dither_glpf) the averaged images into intstat->i0
     (and gx, gy for tip/tilt dithering).
   - Adjust simu->gradoff according to dbg.gradoff_reset so that the change of
     the reference does not cause a jump of the measured gradient.
   - For LGS, feed the uplink tip/tilt and focus measured from i0 to the drift
     controllers, and with dither=-1 fit the sodium profile (sodium_fit_wrap())
     to regenerate i0, gx, gy (MF) or the gradient offset (CoG).
   - Regenerate the matched filter (mtch_wrap()) or the CoG references
     (cog_wrap()) and, when LGS focus is high pass filtered, absorb the focus
     step caused by the new reference into simu->lgsfocuslpf.
   - Request a reconstructor update (simu->tomo_update=2) when the NEA used by
     the reconstructor is updated (any WFS type, MVR or LSR).

   Otherwise (CoG or pyramid WFS), update the gradient scaling (optical gain)
   simu->gradscale either globally from the ratio of the applied to the
   measured dithering amplitude, or per gradient from pd->gg0, with the
   adjustment clipped to avoid divergence, and scale sanea by the square of the
   change of the average gain, as the noise of the scaled gradients scales so.
   If the reconstructor uses sanea (physical optics with powfs.phyusenea=0;
   not the pyramid WFS, which requires phyusenea=1), powfsstate.nea_update is
   set so that the next reconstructor update uses the scaled NEA; an update is
   not requested for this small change, as a rebuild is costly.

   The physical optics gradient type in use (simu->powfsstate.phytype_sim) is
   switched to powfs.phytype_sim2 after the first update; parms is not
   modified. The new i0, gx, gy are along x/y (not radgx) and the NEA is
   always computed from i0 (not phyusenea or neareconfile); powfsstate.nea_update
   makes the reconstructor use it when it is rebuilt (postproc_isim()). The
   setup-time intstat and sanea modified here are saved by powfs_runtime_save()
   and restored at the start of the next seed (sim_init()).

   @param[in,out] simu Simulation data.
*/
void dither_post(sim_t* simu){
	powfs_t* powfs=simu->powfs;//not const to set instat. //todo: move intstat to simu.
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	const int isim=simu->wfsisim;
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		if(!parms->powfs[ipowfs].dither || isim<parms->powfs[ipowfs].step || (isim+1)%parms->powfs[ipowfs].dtrat!=0) continue;
		const int nwfs=parms->powfs[ipowfs].nwfs;

		if(simu->wfsflags[ipowfs].ogout){//This is matched filter or cog update
			//keep the setup-time intstat and sanea modified below for the next seed.
			powfs_runtime_save(parms, powfs, ipowfs, simu->iseed);
			const long nsa=powfs[ipowfs].saloc->nloc;
			const real scale1=(real)parms->powfs[ipowfs].dither_pllrat/(real)parms->powfs[ipowfs].dither_ograt;
			int ptype2=parms->powfs[ipowfs].phytype_sim2;
			if(parms->powfs[ipowfs].dither==-1||(ptype2==PTYPE_MF)){
				if(parms->powfs[ipowfs].dither==-1){
					if(parms->powfs[ipowfs].llt){
						info2("Step %5d: Update sodium fit for powfs %d\n", isim, ipowfs);
					}else{
						info2("Step %5d: Update i0 processing for powfs %d\n", isim, ipowfs);
					}
				} else{
					info2("Step %5d: Update matched filter for powfs %d\n", isim, ipowfs);
				}
				//For matched filter
				if(!powfs[ipowfs].intstat){
					powfs[ipowfs].intstat=mycalloc(1, intstat_t);
				}
				intstat_t* intstat=powfs[ipowfs].intstat;
				int pixpsax=powfs[ipowfs].pixpsax;
				int pixpsay=powfs[ipowfs].pixpsay;
				if(!intstat->i0||NY(intstat->i0)!=nwfs){
					dcellfree(intstat->i0);
					intstat->i0=dcellnew_same(nsa, nwfs, pixpsax, pixpsay);
				}
				if(!intstat->gx||NY(intstat->gx)!=nwfs){
					dcellfree(intstat->gx);
					dcellfree(intstat->gy);
					intstat->gx=dcellnew_same(nsa, nwfs, pixpsax, pixpsay);
					intstat->gy=dcellnew_same(nsa, nwfs, pixpsax, pixpsay);
				}
				real g2=parms->powfs[ipowfs].dither_glpf;
				if(simu->wfsflags[ipowfs].ogout*g2<1){//not enough accumulations yet.
					g2=1./(simu->wfsflags[ipowfs].ogout);
				}
				gradoff_acc(simu, ipowfs);
				if(g2<1){
					info("Applying LPF with gain %.2f to i0/gx/gy update at update cycle %d\n", g2, simu->wfsflags[ipowfs].ogout);
				}
				for(int jwfs=0; jwfs<nwfs; jwfs++){
					int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
					dither_t* pd=simu->dither[iwfs];
					//Scale the output due to accumulation
					//TODO: remove the LPF which is not useful.
					//TODO: combine pd->i0 with intstat->i0
					//TODO: accumulate directly to intstat->i0 instead of to pd->imx
					for(long isa=0; isa<nsa; isa++){
						dadd(&P(intstat->i0, isa, jwfs), 1-g2, P(pd->i0, isa), scale1*g2);
						if(parms->powfs[ipowfs].dither==1){
							dadd(&P(intstat->gx, isa, jwfs), 1-g2, P(pd->gx, isa), scale1*g2);
							dadd(&P(intstat->gy, isa, jwfs), 1-g2, P(pd->gy, isa), scale1*g2);
						}
					}
					dcellzero(pd->i0);
					dcellzero(pd->gx);
					dcellzero(pd->gy);
					if(parms->powfs[ipowfs].dither==1){
						if(parms->dbg.gradoff_reset==0){
							if(jwfs==0) info("Step %5d: powfs%d reducing gradoff by grad of i0.\n", isim, ipowfs);
							dmat* goff=0;
							/*Compute the gradient of i0 using old gradient
							algorithm and subtract from the gradient offset to
							prevent sudden jump of gradient measurement.*/
							shwfs_grad_wrap(&goff, intstat->i0, parms, powfs, iwfs, simu->powfsstate[ipowfs].phytype_sim);
							dadd(&P(simu->gradoff, iwfs), 1, goff, -1);
							dfree(goff);
							if(parms->powfs[ipowfs].dither_glpf!=1){
								warning("when dbg.gradoff_reset is enabled, dither_glpf should be 1.\n");
							}
						} else if(parms->dbg.gradoff_reset==1){
							if(jwfs==0) info("Step %5d: powfs%d resetting gradoff to 0.\n", isim, ipowfs);
							dzero(P(simu->gradoff, iwfs));
						} else if(parms->dbg.gradoff_reset==2){
							if(jwfs==0) info("Step %5d: powfs%d reducing gradoff by its average.\n", isim, ipowfs);
							int nacc=simu->gradoffisim-simu->gradoffisim0;
							if(jwfs==0) info("Step %5d: powfs%d gradoffacc is scaled by 1/%d\n", isim, ipowfs, nacc);
							dscale(P(simu->gradoffacc, iwfs), 1./nacc);
							dadd(&P(simu->gradoff, iwfs), 1, P(simu->gradoffacc, iwfs), -1);
						}
					}
				}
				if(ptype2==PTYPE_MF&&parms->powfs[ipowfs].llt){
					//for LGS only. tip/tilt and focus drift control is needed for matched filter with either dithering or sodium fitting
					//2022-07-12: moved before the next block because sodium_fit_wrap() modifies intstat->i0 in place.
					//obsolete: use sodium fit for LGS instead. It works much better and avoids cog bootstrap problem and can work without TWFS.
					dmat *i0grad=0;
					for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
						int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
						shwfs_grad_wrap(&i0grad, intstat->i0, parms, powfs, iwfs, PTYPE_COG);
						if(parms->save.dither){
							writebin(i0grad, "extra/wfs%d_i0grad_%d", iwfs, isim);
						}
						wfsgrad_tt_drift(i0grad, simu, P(parms->sim.eplo, 0), iwfs, 0);
						wfsgrad_focus_drift(i0grad, simu, 1, iwfs, 0);
					}
					dfree(i0grad);
				}
				/*When LGS focus is used in reconstruction with a high pass filter
				  (sim.mffocus with finite sim.fcfocus), the change of the matched
				  filter reference below changes the measured LGS focus as a step,
				  which the HPF only removes slowly. Record the focus measured with
				  the current matched filter from the averaged images, and absorb
				  the change into lgsfocuslpf after the matched filter is updated.*/
				dcell* i0avg=NULL;//averaged images of each WFS before they are replaced.
				dmat* focus_old=NULL;
				if(ptype2==PTYPE_MF&&parms->powfs[ipowfs].llt&&simu->lgsfocuslpf&&intstat->mtche){
					i0avg=dcelldup(intstat->i0);
					focus_old=dnew(nwfs, 1);
					dmat* grad=NULL;
					dmat* focus=NULL;
					for(int jwfs=0; jwfs<nwfs; jwfs++){
						int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
						shwfs_grad_wrap(&grad, i0avg, parms, powfs, iwfs, PTYPE_MF);
						dmm(&focus, 0, P(recon->RFlgsg, iwfs, iwfs), grad, "nn", 1);
						P(focus_old, jwfs)=P(focus, 0);
					}
					dfree(grad);
					dfree(focus);
				}
				//i0 is collected
				if(parms->powfs[ipowfs].dither==-1){
					if(parms->powfs[ipowfs].llt){//LGS, require fiting sodium profile
						dmat* sodium=0;
						dcell* grad=0;
						//don't need gradient output for matched filter
						dcell** pgrad=(ptype2==PTYPE_COG)?&grad:NULL;
						dcell** pi0=(ptype2==PTYPE_MF)?&intstat->i0:NULL;
						dcell** pgx=(ptype2==PTYPE_MF)?&intstat->gx:NULL;
						dcell** pgy=(ptype2==PTYPE_MF)?&intstat->gy:NULL;
						//1 iteration of cog/mtch is necessary to get sodium profile, 3 iterations of mtche is necessary for gradient of i0
						int niter=parms->powfs[ipowfs].llt->na_fit_maxit?parms->powfs[ipowfs].llt->na_fit_maxit:(ptype2==PTYPE_MF?1:3);

						if(parms->save.dither){
							writebin(intstat->i0, "extra/powfs%d_i0i_%d", ipowfs, isim);
						}
						sodium_fit_wrap(&sodium, pgrad, pi0, pgx, pgy, intstat->i0, parms, powfs, ipowfs,
							recon->r0, recon->L0, niter, 1, isim);
						if(parms->save.extra){
							writebin(sodium, "extra/powfs%d_fit_sodium_%d", ipowfs, isim);
							if(grad) writebin(grad, "extra/powfs%d_fit_grad_%d", ipowfs, isim);
						}
						if(parms->save.dither){
							if(pi0) writebin(intstat->i0, "extra/powfs%d_i0o_%d", ipowfs, isim);
							if(pgx) writebin(intstat->gx, "extra/powfs%d_gxo_%d", ipowfs, isim);
							if(pgy) writebin(intstat->gy, "extra/powfs%d_gyo_%d", ipowfs, isim);
						}

						if(ptype2==PTYPE_COG){//project pgrad to TWFS corrected modes
							dcelladd(pgrad, 1, powfs[ipowfs].gradoff, -1);
							dbg("project pgrad to TWFS corrected modes\n");
							dcell *zm=0;
							dcellmm(&zm, recon->RRlgs, *pgrad, "nn", 1);
							dcellzero(*pgrad);
							dcellmm(pgrad, recon->GRlgs, zm, "nn", 1);
							if(parms->save.dither){
								writebin(zm, "extra/powfs%d_zm_%d", ipowfs, isim);
								writebin(*pgrad, "extra/powfs%d_fit_grad_proj_%d", ipowfs, isim);
							}
							dcellfree(zm);
						}

						for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
							int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
							if(ptype2==PTYPE_COG){
								if(jwfs==0) dbg("in cog mode, gradoff+=(g_ncpa-grad)\n");
								dadd(&P(simu->gradoff, iwfs), 1, P(grad, jwfs), -1);
								//prevent gradoff from accumulating tip/tilt or focus mode if any. no need to do drift control.
								wfsgrad_tt_drift(P(simu->gradoff, iwfs), simu, 0, iwfs, 1);
								wfsgrad_focus_drift(P(simu->gradoff, iwfs), simu, 0, iwfs, 1);
							} else if(ptype2==PTYPE_MF){
								if(jwfs==0) dbg("in cmf mode, gradoff is reset to 0, and ncpa is used to create i0 with new sodium profile\n");
								//since we are building ideal matched filter with
								//the correct gradoff and sodium profile. no need
								//to use gradient reference vector.
								dzero(P(simu->gradoff, iwfs));
							}
						}
						dcellfree(grad);
						dfree(sodium);
					}else{//NGS, just use i0
						if(ptype2==PTYPE_MF){
							if(simu->gradoff) {
								for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
									int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
									dzero(P(simu->gradoff, iwfs));
								}
							}
						}else{
							warning("Not handled: powfs%d: dither=-1, phytype_sim2=%d\n", ipowfs, ptype2);
						}
					}
				}

				//there is no need to reset trombone error signal
				if((parms->save.gradoff||parms->save.dither)&&parms->dbg.gradoff_reset!=1){
					writebin(simu->gradoff, "extra/gradoff_%d_dither", isim);
				}
				if(parms->dbg.gradoff_reset==2){
					dcellzero(simu->gradoffacc);
					simu->gradoffisim0=isim;
				}
				if(parms->powfs[ipowfs].dither==1&&(!simu->gradoffdrift||!P(simu->gradoffdrift, P(parms->powfs[ipowfs].wfs, 0)))){
					//Use gradoff before adjustment is not good. There are difference between i and i0.
					if(simu->powfsstate[ipowfs].phytype_sim==PTYPE_MF){
						info2("Step %5d: powfs%d set gradoffdrift to cog of initial i0\n", isim, ipowfs);
					} else{
						info2("Step %5d: powfs%d set gradoffdrift to cog of created i0 + gradoff\n", isim, ipowfs);
					}
					if(!simu->gradoffdrift){//indexed by iwfs
						simu->gradoffdrift=dcellnew(parms->nwfs, 1);
					}
					for(int jwfs=0; jwfs<nwfs; jwfs++){
						int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
						shwfs_grad_wrap(&P(simu->gradoffdrift, iwfs), powfs[ipowfs].intstat->i0, parms, powfs, iwfs, PTYPE_COG);
						if(simu->powfsstate[ipowfs].phytype_sim!=PTYPE_MF){
							dadd(&P(simu->gradoffdrift, iwfs), 1, P(simu->gradoff, iwfs), 1);//added on 2021-08-11
						}
					}
				}

				if(simu->powfsstate[ipowfs].phytype_sim!=ptype2){
					simu->powfsstate[ipowfs].phytype_sim=ptype2;
					info2("Step %5d: powfs %d changed to %s\n", isim, ipowfs,
						ptype2==PTYPE_MF?"matched filter":"CoG");
				}
				//Generating matched filter or CoG references, with NEA from i0.
				if(ptype2==PTYPE_MF){
					mtch_wrap(parms, powfs, ipowfs, 1);
				}else if(ptype2==PTYPE_COG){//CoG mask, pixel sum, and NEA from the new i0
					cog_wrap(parms, powfs, ipowfs, 1);
				}
				if(ptype2==PTYPE_MF||ptype2==PTYPE_COG){//the reconstructor uses the new sanea (setup_recon_saneai)
					simu->powfsstate[ipowfs].nea_update=1;
				}
#if USE_CUDA
				if(parms->gpu.wfs&&(ptype2==PTYPE_MF||ptype2==PTYPE_COG)){
					gpu_wfsgrad_update_ref(parms, powfs, ipowfs, ptype2);
				}
#endif
				if(focus_old){//see above
					dmat* grad=NULL;
					dmat* focus=NULL;
					for(int jwfs=0; jwfs<nwfs; jwfs++){
						int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
						shwfs_grad_wrap(&grad, i0avg, parms, powfs, iwfs, PTYPE_MF);
						dmm(&focus, 0, P(recon->RFlgsg, iwfs, iwfs), grad, "nn", 1);
						const real dfocus=P(focus, 0)-P(focus_old, jwfs);
						P(simu->lgsfocuslpf, iwfs)+=dfocus;
						if(jwfs==0||parms->save.dither){
							info2("Step %5d: wfs %d LGS focus changed by %g due to matched filter update; absorbed in its low pass filter.\n", isim, iwfs, dfocus);
						}
					}
					dfree(grad);
					dfree(focus);
				}
				dfree(focus_old);
				cellfree(i0avg);
				if(parms->save.dither>1){
					writebin(intstat->i0, "extra/powfs%d_i0_%d", ipowfs, isim);
					if(ptype2==PTYPE_MF){
						writebin(intstat->gx, "extra/powfs%d_gx_%d", ipowfs, isim);
						writebin(intstat->gy, "extra/powfs%d_gy_%d", ipowfs, isim);
						writebin(intstat->mtche, "extra/powfs%d_mtche_%d", ipowfs, isim);
						writebin(powfs[ipowfs].sanea, "extra/powfs%d_sanea_%d", ipowfs, isim);
					}
				}

				dither_recon_nea_update(simu, ipowfs);
				if(parms->powfs[ipowfs].dither_gdrift>0&&parms->powfs[ipowfs].dither==1){
					wfsgrad_sa_drift(simu, ipowfs);
				}
			} else {
				if(simu->powfsstate[ipowfs].phytype_sim!=ptype2){
					error("Does not support switching to CoG.\n");
				}
				//For CoG gain
				int sanea_scaled=0;
				for(int jwfs=0; jwfs<nwfs; jwfs++){
					int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
					dither_t* pd=simu->dither[iwfs];
					const int ogsingle=!pd->gg0||parms->powfs[ipowfs].dither_ogsingle;
					const long ng=ogsingle?1:(powfs[ipowfs].saloc->nloc*parms->powfs[ipowfs].ng);
					const int nd=(int)PN(pd->a2mv);
					if(!P(simu->gradscale, iwfs)){
						P(simu->gradscale, iwfs)=dnew(ng, 1);
						dset(P(simu->gradscale, iwfs), parms->powfs[ipowfs].gradscale);
					}
					if(nd>1 && !P(simu->gradscale2, iwfs)){
						P(simu->gradscale2, iwfs)=dnew(nd, 1);
						dset(P(simu->gradscale2, iwfs), 1);
					}
					real mgold=dsum(P(simu->gradscale, iwfs))/ng;
					real mgnew=0;//,mgnew2=0;
					const char* ogtype=0;
					//gg0 is output/input of dither dithersig.
					if(ogsingle){//single gain for all subapertures. For Pyramid WFS
						ogtype="globally";
						real gerr=pd->a2m/pd->a2me;
#define HIA_G_UPDATE 0
#if HIA_G_UPDATE //HIA method.
						real adj=parms->powfs[ipowfs].dither_gog*mgold*(gerr-1);
						if(fabs(adj)>0.1) adj*=0.1/fabs(adj);
						while(adj+mgold<0){//prevent negative value
							adj*=0.5;
						}
						dadds(P(simu->gradscale, iwfs), adj);
						mgnew=mgold+adj;
#else
						real adj=pow(gerr, parms->powfs[ipowfs].dither_gog);
						CLIP(adj, 0.7, 1.5);//0.5, 1.5 //clip the adjustment to prevent divergence.
						dscale(P(simu->gradscale, iwfs), adj);
						mgnew=mgold*adj;
#endif
						if(nd>1){//multi-mode dithering
							dmat *gs2=P(simu->gradscale2, iwfs);
							for(int id=0; id<nd; id++){
								const real g2err=P(pd->a2mv, id)/P(pd->a2mev, id);
								/**
								 * A low pass filter is used to update gs2
								 * instead of an integrator like gradscale
								 * because the gradient and a2mev is not
								 * affected by its value.
								*/
								const real g=parms->powfs[ipowfs].dither_gog;
#if HIA_G_UPDATE //HIA method.
									P(gs2, id)+=(g2err-P(gs2, id))*g;
#else
									P(gs2, id)*=pow(g2err/P(gs2, id), g);
#endif
							}
							//mgnew2=P(gs2, nd-1);
							//dshow(gs2, "gradscale2");
							//info2("Scale ratios are High: %g Low: %g\n", P(simu->gradscale2, iwfs), P(P(simu->gradscale, iwfs), 0));
						}

					} else{//separate gain for each gradient. For shwfs.
						ogtype="on average";
						dscale(pd->gg0, scale1); //Scale value at end of accumulation
						for(long ig=0; ig<ng; ig++){
							if(P(pd->gg0, ig)>0.01){//skip weakly determined subapertures.
#if HIA_G_UPDATE //HIA method.
								real adj=parms->powfs[ipowfs].dither_gog*mgold*(1.-P(pd->gg0, ig));
								while(adj+P(P(simu->gradscale, iwfs), ig)<0){
									adj*=0.5;
								}
								P(P(simu->gradscale, iwfs), ig)+=adj;
#else
								real adj=pow(P(pd->gg0, ig), -parms->powfs[ipowfs].dither_gog);
								if(adj>1.5) adj=1.5; else if(adj<0.5) adj=0.5;
								P(P(simu->gradscale, iwfs), ig)*=adj;
#endif
							}
						}
						mgnew=dsum(P(simu->gradscale, iwfs))/ng;
						dzero(pd->gg0);
					}
					/*if(mgnew2){
						info2("Step %5d: wfs %d estimate/dither=%.2f, updated CoG gain=(%5.2f, %5.2f) %s\n",
							isim, iwfs, pd->a2me/pd->a2m, mgnew, mgnew2, ogtype);
					}else*/{
						info2("Step %5d: wfs %d estimate/dither=%.2f, updated CoG gain=%5.2f %s\n",
							isim, iwfs, pd->a2me/pd->a2m, mgnew, ogtype);
					}
					if(simu->resdither){
						int ic=simu->wfsflags[ipowfs].pllout-1;
						P(P(simu->resdither, iwfs), 3, ic)=mgnew;
					}
					//adjust WFS measurement dither dithersig by gain adjustment. used for dither t/t removal from gradients.
					pd->a2me*=(mgnew/mgold);//Adjust for updated gain
					if(powfs[ipowfs].sanea&&jwfs<PN(powfs[ipowfs].sanea)){//sanea is per wfs or shared (by the first wfs)
						dscale(P(powfs[ipowfs].sanea, jwfs), pow(mgnew/mgold, 2));
						sanea_scaled=1;
					}
					if(parms->save.dither){
						writebin(P(simu->gradscale, iwfs), "extra/gradscale_wfs%d_%d", iwfs, isim);
						if(P(simu->gradscale2, iwfs)){
							writebin(P(simu->gradscale2, iwfs), "extra/gradscale2_wfs%d_%d", iwfs, isim);
						}
					}
				}
				if(sanea_scaled&&nea_from_powfs(parms, simu->powfsstate, ipowfs)){//the reconstructor uses sanea
					/*The scaled NEA is used at the next reconstructor update (e.g., a
					  matched filter update) and restored for the next seed. A
					  rebuild of the reconstructor for each optical gain update, a
					  small change, would be too costly.*/
					simu->powfsstate[ipowfs].nea_update=1;
				}
			}
		}
	}
	if(parms->plot.run){
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(parms->powfs[ipowfs].dither>0&&simu->wfsflags[ipowfs].pllout){
				dither_plot(simu, ipowfs);
			}
		}
	}
}
/**
   Fit i0 to sodium profile and replace i0, gx, gy with derived parameters

   @param[out] psodium sodium profile. May be NULL.
   @param[out] pgrad estimated actual gradient. May be NULL.
   @param[out] pi0 The output i0. May be NULL.
   @param[out] pgx The output gx. May be NULL.
   @param[out] pgy The output gy. May be NULL.
   @param[in] i0in The input sa intensities. may equal to *pi0
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
   @param[in] ipowfs WFS type index.
   @param[in] r0 Fried parameter (m).
   @param[in] L0 outer scale (m).
   @param[in] nrep Number of iterations. 1 for mtche, 3 for cog
   @param[in] use_cache cache intermediate results.
   @param[in] isim Simulation step, used to name the saved files (save.dither). -1 during setup.
*/
void sodium_fit_wrap(dmat** psodium, dcell** pgrad, dcell** pi0, dcell** pgx, dcell** pgy, const dcell* i0in,
	const parms_t* parms, powfs_t* powfs, int ipowfs, real r0, real L0, int nrep, int use_cache, int isim){
	//The cache is per powfs as the data depends on the powfs configuration.
	dccell* sepsf=use_cache?powfs[ipowfs].sodium_sepsf:NULL;
	if(!sepsf){
		cccell* otf=NULL, * lotf=NULL;
		//Include the same static aberrations as setup_shwfs_phygrad(), so that
		//the model images have the same spot size as the actual ones.
		dcell* opdbias=parms->powfs[ipowfs].ncpa_method==NCPA_I0?powfs[ipowfs].opdbias:0;
		otf=genseotf(powfs[ipowfs].pts, powfs[ipowfs].amp,
			opdbias, powfs[ipowfs].saa, parms->powfs[ipowfs].wvl, r0, L0,
			parms->powfs[ipowfs].embfac);
		if(parms->powfs[ipowfs].llt){
			lotf=genseotf(powfs[ipowfs].llt->pts, powfs[ipowfs].llt->amp,
				powfs[ipowfs].llt->opd, NULL, parms->powfs[ipowfs].wvl, r0, L0, 
				parms->powfs[ipowfs].embfac);
		}
		gensepsf(&sepsf, otf, lotf, powfs[ipowfs].saa,
			parms->powfs[ipowfs].wvl, powfs[ipowfs].notfx, powfs[ipowfs].notfy);
		cellfree(otf);
		cellfree(lotf);
		if(use_cache){
			powfs[ipowfs].sodium_sepsf=sepsf;
		}
		if(parms->save.dither){
			if(isim>=0){
				writebin(sepsf, "extra/powfs%d_sodium_sepsf_%d", ipowfs, isim);
			}else{
				writebin(sepsf, "powfs%d_sodium_sepsf_init", ipowfs);
			}
		}
	}

	char fnsave[64];
	if(isim>=0){
		snprintf(fnsave, sizeof(fnsave), "extra/powfs%d_sodium_%d", ipowfs, isim);
	}else{
		snprintf(fnsave, sizeof(fnsave), "powfs%d_sodium_init", ipowfs);
	}
	const sodium_fit_cfg_t cfg={
		.sepsf=sepsf,
		.dtf=powfs[ipowfs].dtf,
		.saloc=powfs[ipowfs].saloc,
		.srot=powfs[ipowfs].srot,
		.srsa=powfs[ipowfs].srsa,
		.saa=powfs[ipowfs].saa,
		.siglev=parms->powfs[ipowfs].siglevs,
		.wvlwts=parms->powfs[ipowfs].wvlwts,
		.gradoff=powfs[ipowfs].gradoff,
		.hs=parms->powfs[ipowfs].hs,
		.htel=parms->sim.htel,
		.za=parms->sim.za,
		.dh=parms->powfs[ipowfs].llt->na_fit_dh,
		.svdthres=parms->powfs[ipowfs].llt->na_fit_svdthres,
		.niter=nrep,
		.fnsave=parms->save.dither>1?fnsave:NULL,
	};
	if(use_cache&&!powfs[ipowfs].sodium_cache){
		powfs[ipowfs].sodium_cache=sodium_fit_cache_new();
	}
	sodium_fit(psodium, pgrad, pi0, pgx, pgy, i0in, &cfg, use_cache?powfs[ipowfs].sodium_cache:NULL);
	
	/*if(parms->save.setup){
		if(pi0) writebin(*pi0, "powfs%d_i0_fit", ipowfs);
		if(pgx) writebin(*pgx, "powfs%d_gx_fit", ipowfs);
		if(pgy) writebin(*pgy, "powfs%d_gy_fit", ipowfs);
		if(psodium) writebin(*psodium, "powfs%d_sodium_fit", ipowfs);
	}*/
	if(!use_cache){
		cellfree(sepsf);
	}
}
