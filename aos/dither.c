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
#include "dither.h"
/**
   Calculate expected averaged position of dithering signal during WFS integration. Called when (isim+1)%dtrat=0

   @param[out] cs The cosine of the dither angle, scaled to account for averaging.
   @param[out] ss The sine of the dither angle, scaled to account for averaging.
   @param[in] alfsm The additional latency due to uplink (in simulation steps).
   @param[in] dtrat The WFS sampling period in simulation steps.
   @param[in] npoint The number of WFS frames per dithering cycle.
   @param[in] isim The simulation step index.
   @param[in] deltam The dither phase offset (radian).
*/
void dither_position(real* cs, real* ss, int alfsm, int dtrat, int npoint, int isim, real deltam){
	//adjust for delay due to propagation, and computation delay if delay is not 2 frame.
	const int adjust=alfsm+1-dtrat;
	//adjust to get delay at beginning of integration
	const int adjust2=dtrat-1;
	const real anglei=(2*M_PI/npoint);
	const real angle0=M_PI*0.5;
	const real angle=angle0+((isim-adjust-adjust2)/dtrat)*anglei+deltam;
	const real angle2=angle0+((isim-adjust)/dtrat)*anglei+deltam;
	const real delay=(real)adjust/dtrat;
	const real beta=1+delay+floor(-delay);
	const real scale=1./(beta*beta+(1-beta)*(1-beta));
	//use average of two places during accumulation and scale
	*cs=(beta*cos(angle)+(1-beta)*cos(angle2))*scale;
	*ss=(beta*sin(angle)+(1-beta)*sin(angle2))*scale;
}
/**
   Demodulate the dithering signal to determine the amplitude. Remove trend (detrending) if detrend is set.

   @param[out] res The amplitude of each mode (nmod*1). Only used if not combine. Required if nmod>1. May be NULL.
   @param[in] signal The signal matrix. nmod*nsim, or a column vector for a single mode.
   @param[in] stride The columns of signal per WFS frame (1 if each column is a frame).
   @param[in] npoint The number of WFS frames per dithering cycle.
   @param[in] detrend Whether to detrend the signal.
   @param[in] combine Whether to combine the results. for tip/tilt only
   @return The calculated dither amplitude (of the first mode if not combine).
*/
real dither_amp_calc(dmat **res, const dmat *signal, long stride, long npoint, int detrend, int combine){
	long nmod=NY(signal)==1?1:NX(signal);
	long nframe=((NY(signal)==1?signal->nx:signal->ny)-1)/stride+1;//number of actual frames
	dmat *slope=dnew(nmod, 1);//for detrending
	long offset=(nframe/npoint-1)*npoint;//number of WFS frame separations between first and last cycle
	if(detrend&&offset){//detrending
		for(long imod=0; imod<nmod; imod++){
			for(long ip=0; ip<npoint; ip++){
				long i0=ip*stride*nmod+imod;
				long i1=(ip+offset)*stride*nmod+imod;
				P(slope,imod)+=P(signal, i1)-P(signal, i0);
			}
			P(slope,imod)/=(npoint*offset);
		}
		//dbg("slope=%g. npoint=%ld, nmod=%ld, nframe=%ld, offset=%ld\n", slope, npoint, nmod, nframe, offset);
	}
	real anglei=M_PI*2/npoint;
	real angle0=M_PI*0.5;//2023-05-29: bias added to work with npoint==2
	real ipv=0, qdv=0, a2m=0;
	if(combine){//tip and tilt dithering
		if(nmod!=2){
			error("combine only support nmod=2\n");
		}
		for(int iframe=0; iframe<nframe; iframe++){
			real angle=angle0+anglei*iframe;//position of dithering
			real cs=cos(angle);
			real ss=sin(angle);
			real ttx=P(signal, iframe*stride*nmod)-P(slope,0)*iframe;
			real tty=P(signal, iframe*stride*nmod+1)-P(slope,1)*iframe;
			ipv+=(ttx*cs+tty*ss);
			qdv+=(ttx*ss-tty*cs);
		}
		a2m=sqrt(ipv*ipv+qdv*qdv)/nframe;
		
	}else{//independent mode
		if(nmod>1&&!res){
			error("when there are more than 1 mode. res must be used to return the results\n");
		}
		if(res){
			dinit(res, nmod, 1);
		}
		dmat *ipq=dnew(2,nmod);
		for(int iframe=0; iframe<nframe; iframe++){
			real angle=angle0+anglei*iframe;//position of dithering
			real cs=cos(angle);
			real ss=sin(angle);
			for(int imod=0; imod<nmod; imod++){
				real mod=P(signal, iframe*stride*nmod+imod)-P(slope,imod)*iframe;
				P(ipq,0,imod)+=(mod*cs);//ipv
				P(ipq,1,imod)+=(mod*ss);//iqv
			}
		}
		for(int imod=0; imod<nmod; imod++){
			a2m=sqrt(P(ipq,0,imod)*P(ipq,0,imod)+P(ipq,1,imod)*P(ipq,1,imod))/nframe*2.;
			if(res) P(*res, imod)=a2m;
		}
		if(res){
			a2m=P(*res,0);//first mode
		}
		dfree(ipq);
	}
	dfree(slope);
	return a2m;
}
/**
   Add the images and/or gradients of a frame to the sums of the cycle.

   @param[in,out] acc The accumulation.
   @param[in] ints The image of each subaperture. May be NULL.
   @param[in] grad The gradients (x then y). Added weighted by cs (x) and ss (y). May be NULL.
   @param[in] tt 1: tip/tilt dithering: the images are also added weighted by cs and ss. 0: the images only (i0).
   @param[in] cs The cosine of the dithering phase of the frame (dither_position()).
   @param[in] ss The sine of the dithering phase of the frame.
*/
void dither_acc_add(dither_acc_t *acc, const dcell *ints, const dmat *grad, int tt, real cs, real ss){
	if(!acc) return;
	if(ints){
		dcelladd(&acc->imb, 1, ints, 1.);
		if(tt){
			dcelladd(&acc->imx, 1, ints, cs);
			dcelladd(&acc->imy, 1, ints, ss);
		}
	}
	if(grad){
		const long nsa=PN(grad)/2;
		if(!acc->ggm){
			acc->ggm=dnew(nsa*2, 1);
		}
		for(long isa=0; isa<nsa; isa++){
			P(acc->ggm, isa)+=cs*P(grad, isa);
			P(acc->ggm, isa+nsa)+=ss*P(grad, isa+nsa);
		}
	}
}
/**
   At the end of a cycle of the phase locked loop: add the sums of the cycle
   to i0 (scaled by scale1), gx and gy (scaled by scale2), or, without images,
   the weighted gradients to gg0 (scaled by scale2), and reset the sums.

   @param[in,out] acc The accumulation.
   @param[in] scale1 Scale of the images: 1/(number of frames of the cycle).
   @param[in] scale2 Scale of the weighted sums: 2/(number of frames of the
   cycle times the dithering amplitude (radian)), so that gx, gy are the
   derivatives of the images and gg0 the optical gain.
*/
void dither_acc_cycle(dither_acc_t *acc, real scale1, real scale2){
	if(!acc) return;
	if(acc->imb){
		dcellscale(acc->imb, scale1);
		dcelladd(&acc->i0, 1, acc->imb, 1);//imb was already scaled
		dcellzero(acc->imb);
		if(acc->imx){
			dcelladd(&acc->gx, 1, acc->imx, scale2);
			dcelladd(&acc->gy, 1, acc->imy, scale2);
			dcellzero(acc->imx);
			dcellzero(acc->imy);
		}
	}else if(acc->ggm){
		dadd(&acc->gg0, 1, acc->ggm, scale2);
		dzero(acc->ggm);
	}
}
/**
   Reset i0, gx, gy, and gg0 after the caller has used them.

   @param[in,out] acc The accumulation.
*/
void dither_acc_reset(dither_acc_t *acc){
	if(!acc) return;
	dcellzero(acc->i0);
	dcellzero(acc->gx);
	dcellzero(acc->gy);
	dzero(acc->gg0);
}
/**
   Free the arrays of the accumulation (not the struct).

   @param[in,out] acc The accumulation. May be NULL.
*/
void dither_acc_free(dither_acc_t *acc){
	if(!acc) return;
	cellfree(acc->imb);
	cellfree(acc->imx);
	cellfree(acc->imy);
	cellfree(acc->i0);
	cellfree(acc->gx);
	cellfree(acc->gy);
	dfree(acc->ggm);
	dfree(acc->gg0);
}
/**
   Step of the phase locked loop (PLL) that determines the phase offset of the
   measured tip/tilt dithering from that of the command, e.g., due to the
   latency: the error is the component of the measured tip/tilt perpendicular
   to the expected dithering position (cs, ss from dither_position() with the
   current estimate), normalized by the amplitude. Call it every WFS frame; at
   the end of each cycle of pllrat frames, the caller takes delta as the
   estimate (deltam of dither_position()).

   @param[in] delta The phase offset (radian), integrated so far.
   @param[in] tx, ty The measured tip/tilt of the frame (radian).
   @param[in] cs, ss The expected dithering position of the frame (dither_position()).
   @param[in] amp The dithering amplitude (radian).
   @param[in] gpll The gain of the PLL (1 corrects the error of a cycle in one cycle).
   @param[in] pllrat The number of frames per cycle.
   @return The updated delta.
*/
real dither_pll_add(real delta, real tx, real ty, real cs, real ss, real amp, real gpll, int pllrat){
	const real err=(-ss*tx+cs*ty)/amp;
	return delta+gpll*(err/pllrat);
}
/**
   Update the optical gain of the CoG gradients from tip/tilt dithering: the
   gradients are multiplied by gradscale, which is scaled by the ratio of the
   applied to the measured dithering to the power gog. With gg0 (the measured
   to the applied dithering of each gradient, dither_acc_t), each gradient is
   scaled by gg0^-gog clipped to [0.5, 1.5], skipping weakly determined ones
   (gg0<=0.01); otherwise, all by (a2m/a2me)^gog clipped to [0.7, 1.5] (e.g.,
   for the pyramid WFS). The clipping prevents divergence.

   @param[in,out] gradscale The gain of each gradient (or a single one).
   @param[in] gg0 The measured to the applied dithering of each gradient. NULL: use a2m and a2me.
   @param[in] a2m The amplitude of the applied dithering.
   @param[in] a2me The amplitude of the measured dithering.
   @param[in] gog The gain (power) of the update.
   @return The average gain after the update. The caller scales by its ratio to the
   average before what is proportional to the gradients, e.g., a2me and the NEA
   (squared).
*/
real dither_gain_update(dmat *gradscale, const dmat *gg0, real a2m, real a2me, real gog){
	if(!gradscale||(gg0&&PN(gg0)!=PN(gradscale))){
		error("gradscale is required and gg0 should have its size.\n");
	}
	const long ng=PN(gradscale);
	real mgnew;
	if(!gg0){
		const real mgold=dsum(gradscale)/ng;
		real adj=pow(a2m/a2me, gog);
		CLIP(adj, 0.7, 1.5);
		dscale(gradscale, adj);
		mgnew=mgold*adj;
	}else{
		for(long ig=0; ig<ng; ig++){
			if(P(gg0, ig)>0.01){
				real adj=pow(P(gg0, ig), -gog);
				if(adj>1.5) adj=1.5; else if(adj<0.5) adj=0.5;
				P(gradscale, ig)*=adj;
			}
		}
		mgnew=dsum(gradscale)/ng;
	}
	return mgnew;
}
/**
   Make the dithering loop.

   @param[in] cfg The configuration. Checked and copied.
   @return The dithering loop, freed by dither_free().
*/
dither_t *dither_new(const dither_cfg_t *cfg){
	if(!cfg||!cfg->mode||cfg->mode<-1){
		error("Invalid input: mode should be 1, >1, or -1\n");
	}
	if(cfg->pllrat<=0||cfg->ograt<=0){
		error("Invalid input: pllrat=%d and ograt=%d should be positive\n", cfg->pllrat, cfg->ograt);
	}
	if(cfg->mode>0&&cfg->npoint<=0){
		error("Invalid input: npoint=%d should be positive\n", cfg->npoint);
	}
	if(cfg->pllskip<0||cfg->ogskip<0){
		error("Invalid input: pllskip=%d and ogskip=%d should not be negative\n", cfg->pllskip, cfg->ogskip);
	}
	dither_t *dither=mycalloc(1, dither_t);
	dither->cfg=*cfg;
	dither_cfg_t *c=&dither->cfg;
	if(c->dtrat<=0) c->dtrat=1;
	if(c->glpf==0) c->glpf=1;
	if(c->mode==1){
		c->nmod=2;
	}else if(c->nmod<=0){
		c->nmod=1;
	}
	dither->ogstart=c->pllskip+c->ogskip*c->pllrat;
	dither->ognframe=c->ograt*c->pllrat;
	if(c->mode>0){
		dither->hcmd=dnew(c->nmod, c->pllrat);
		dither->hmeas=dnew(c->nmod, c->pllrat);
	}
	return dither;
}
/**
   Free the dithering loop.

   @param[in] dither The dithering loop. May be NULL.
*/
void dither_free(dither_t *dither){
	if(!dither) return;
	dither_acc_free(&dither->acc);
	dfree(dither->a2mv);
	dfree(dither->a2mev);
	dfree(dither->hcmd);
	dfree(dither->hmeas);
	free(dither);
}
/**
   Whether an event of the dithering loop happens at a step.

   @param[in] dither The dithering loop.
   @param[in] isim The simulation step (the end of a WFS frame).
   @param[in] event DITHER_PLLOUT, DITHER_OGACC, or DITHER_OGOUT.
   @return The count of the event (1 for the first), or 0 if it does not happen.
*/
int dither_due(const dither_t *dither, int isim, int event){
	const dither_cfg_t *c=&dither->cfg;
	if(event==DITHER_PLLOUT){
		const int pllcount=(isim+1)/c->dtrat-c->pllskip;
		return ((pllcount>0)&&(pllcount%c->pllrat)==0)?(pllcount/c->pllrat):0;
	}else{
		const int ogcount=(isim+1)/c->dtrat-dither->ogstart;
		const int rat=event==DITHER_OGACC?c->pllrat:dither->ognframe;
		return (ogcount>0&&(ogcount%rat)==0)?(ogcount/rat):0;
	}
}
/**
   The dithering command to apply at a step (e.g., the step after the current
   one, as the command takes effect at the next step), as the factors (cx, cy)
   of the dithering amplitude: the command is amp*(cx, cy) for tip/tilt
   dithering, or cx times the dithered mode shapes (which carry the amplitude)
   for DM modes.

   For tip/tilt dithering, (cx, cy) is a unit vector that advances by
   2*pi/(npoint*dtrat) every simulation step, delayed by alfsm (the PLL locks the
   measurement to it). For DM modes, cx is sin(pi/2+(isim/dtrat)*2*pi/npoint)
   and cy is 0.

   @param[out] cx The factor along x, or of the modes.
   @param[out] cy The factor along y.
   @param[in] dither The dithering loop.
   @param[in] isim The step of the command.
*/
void dither_cmd(real *cx, real *cy, const dither_t *dither, int isim){
	const dither_cfg_t *c=&dither->cfg;
	*cx=0;
	*cy=0;
	if(c->mode==1){
		//adjust delay due to propagation, and computation delay. 0.5 is for testing; the PLL locks to the delay.
		const real adjust=c->alfsm+1-c->dtrat+0.5;
		const real anglei=(2*M_PI/(c->npoint*c->dtrat));
		const real angle=(isim-adjust)*anglei;
		*cx=-cos(angle);
		*cy=-sin(angle);
	}else if(c->mode>1){
		//bias by pi/2 so that it works with npoint==2. Change the phase in dither_amp_calc() with it.
		const real anglei=M_PI*0.5+(isim/c->dtrat)*(2*M_PI/c->npoint);
		*cx=sin(anglei);
	}
}
/**
   The expected position of the tip/tilt dithering in the WFS frame ending at
   a step, with the phase offset of the PLL (dither_position()).

   @param[out] cs The cosine of the dithering position (0 if mode is not 1).
   @param[out] ss The sine of the dithering position.
   @param[in] dither The dithering loop.
   @param[in] isim The simulation step (the end of the WFS frame).
*/
void dither_pos(real *cs, real *ss, const dither_t *dither, int isim){
	const dither_cfg_t *c=&dither->cfg;
	if(c->mode==1){
		dither_position(cs, ss, (int)c->alfsm, c->dtrat, c->npoint, isim, dither->deltam);
	}else{
		*cs=0;
		*ss=0;
	}
}
/**
   Add the images of the WFS frame ending at a step to the accumulation (after
   ogskip cycles after pllskip), weighted by the dithering position for tip/tilt dithering
   (gx, gy). Call it before dither_step() of the frame.

   @param[in,out] dither The dithering loop.
   @param[in] ints The image of each subaperture.
   @param[in] isim The simulation step (the end of the WFS frame).
*/
void dither_acc_ints(dither_t *dither, const dcell *ints, int isim){
	if(!dither||isim<dither->ogstart*dither->cfg.dtrat) return;
	real cs=0, ss=0;
	dither_pos(&cs, &ss, dither, isim);
	dither_acc_add(&dither->acc, ints, NULL, dither->cfg.mode==1, cs, ss);
}
/**
   Step of the dithering loop at the end of a WFS frame (after pllskip frames):
   - Tip/tilt dithering: the PLL integrates the phase error of the measured
     tip/tilt, and the gradients are accumulated (after ogskip cycles) for the
     gain of each gradient (dither_gain()).
   - The applied and measured signals of the frame are kept for the amplitude
     estimates.
   - At the end of a PLL cycle (DITHER_PLLOUT), the phase offset in use
     (deltam) and the amplitudes of the applied (a2m, a2mv) and measured
     (a2me, a2mev) dithering are estimated from the signals of the cycle.
   - At the end of an accumulation cycle (DITHER_OGACC), the accumulated
     images (or gradients) of the cycle are added, scaled, to i0, gx, gy (or
     gg0).

   After it, dither_est() is the dithering in the measured tip/tilt to remove,
   and at DITHER_OGOUT, the caller updates the model with dither_i0() or the
   gain with dither_gain().

   @param[in,out] dither The dithering loop.
   @param[in] isim The simulation step (the end of the WFS frame).
   @param[in] cmd The applied dithering signal (nmod): the tip/tilt command (radian), or the amplitude of the dithered modes in the DM command. Not used with mode -1.
   @param[in] meas The measured dithering signal (nmod): the tip/tilt measured by the WFS, or the amplitude of the modes from its gradients. Not used with mode -1.
   @param[in] grad The gradients (x then y) for the gain of each gradient (tip/tilt dithering). May be NULL.
   @return The events of the step (DITHER_PLLOUT, DITHER_OGOUT bits).
*/
int dither_step(dither_t *dither, int isim, const dmat *cmd, const dmat *meas, const dmat *grad){
	const dither_cfg_t *c=&dither->cfg;
	if(isim<c->pllskip*c->dtrat) return 0;
	if(c->mode>0&&(!cmd||!meas||PN(cmd)!=c->nmod||PN(meas)!=c->nmod)){
		error("cmd and meas should have %d elements\n", c->nmod);
	}
	if(c->mode==1){
		dither_pos(&dither->cs, &dither->ss, dither, isim);
		/*The phase locked loop determines the phase of the actual dithering
		  (position of the spot averaged over a WFS frame) from the measured
		  tip/tilt.*/
		dither->delta=dither_pll_add(dither->delta, P(meas, 0), P(meas, 1), dither->cs, dither->ss,
			c->amp, c->gpll, c->pllrat);
		if(grad&&isim>=dither->ogstart*c->dtrat){
			dither_acc_add(&dither->acc, NULL, grad, 1, dither->cs, dither->ss);
		}
	}
	if(c->mode>0){//signals of the frame
		const long icol=((isim+1)/c->dtrat-c->pllskip-1)%c->pllrat;
		for(long im=0; im<c->nmod; im++){
			P(dither->hcmd, im, icol)=P(cmd, im);
			P(dither->hmeas, im, icol)=P(meas, im);
		}
	}
	int events=0;
	if(c->mode>0&&dither_due(dither, isim, DITHER_PLLOUT)){
		//Synchronous detection of the dithering amplitude in the applied and measured signals.
		events|=DITHER_PLLOUT;
		if(c->mode==1){
			dither->deltam=dither->delta+(dither->deltao*c->gdrift);
			dither->a2m=dither_amp_calc(NULL, dither->hcmd, 1, c->npoint, c->detrend, 1);
			if(c->dtrat>1){//the command rotates every step: the WFS measures its average over the frame.
				dither->a2m*=sin(M_PI/c->npoint)/(c->dtrat*sin(M_PI/(c->npoint*c->dtrat)));
			}
			dither->a2me=dither_amp_calc(NULL, dither->hmeas, 1, c->npoint, c->detrend, 1);
		}else{
			dither->a2m=dither_amp_calc(&dither->a2mv, dither->hcmd, 1, c->npoint, c->detrend, 0);
			dither->a2me=dither_amp_calc(&dither->a2mev, dither->hmeas, 1, c->npoint, c->detrend, 0);
		}
	}
	if(abs(c->mode)==1&&dither_due(dither, isim, DITHER_OGACC)){
		//i0, gx, gy (matched filter) or gg0 (gain of each gradient), averaged over the cycle
		const real scale1=1./c->pllrat;
		const real amp=dither->a2m;
		const real scale2=amp?(scale1*2./(amp)):0;
		if(dither->acc.imb||c->mode==1){
			dither_acc_cycle(&dither->acc, scale1, scale2);
		}
	}
	if(dither_due(dither, isim, DITHER_OGOUT)){
		events|=DITHER_OGOUT;
	}
	return events;
}
/**
   The estimate of the tip/tilt dithering in the measurement of the last frame
   (dither_step()), to remove from the measured tip/tilt and gradients: the
   measured amplitude a2me at the dithering position. 0 before the first
   estimate.

   @param[out] tx The tip/tilt dithering along x.
   @param[out] ty The tip/tilt dithering along y.
   @param[in] dither The dithering loop.
*/
void dither_est(real *tx, real *ty, const dither_t *dither){
	*tx=dither->cs*dither->a2me;
	*ty=dither->ss*dither->a2me;
}
/**
   At an update (DITHER_OGOUT), low pass filter the averaged images (and their
   derivatives along x and y for tip/tilt dithering) of the cycles since the
   last update into i0 (gx, gy), with gain glpf (1/n for the n-th update if
   larger, so that the first updates are averages), and reset the
   accumulation.

   @param[in,out] dither The dithering loop.
   @param[in,out] i0 The model image of each subaperture (nsa*ncol). The elements of column icol are allocated if NULL.
   @param[in,out] gx The derivative of the images along x (per radian), as i0. Only with tip/tilt dithering.
   @param[in,out] gy The derivative along y.
   @param[in] icol The column of i0, gx, gy of this WFS.
   @return The gain of the low pass filter used.
*/
real dither_i0(dither_t *dither, dcell *i0, dcell *gx, dcell *gy, int icol){
	const dither_cfg_t *c=&dither->cfg;
	dither_acc_t *acc=&dither->acc;
	if(!i0||!acc->i0||(c->mode==1&&(!gx||!gy||!acc->gx))){
		error("Invalid input: i0 (and gx, gy for tip/tilt dithering) and the accumulated images are required\n");
	}
	//The images were averaged in each cycle (dither_acc_cycle()): average the cycles.
	const real scale1=1./c->ograt;
	dither->nupdate++;
	real g2=c->glpf;
	if(dither->nupdate*g2<1){//not enough accumulations yet.
		g2=1./(dither->nupdate);
	}
	const long nsa=NX(i0);
	for(long isa=0; isa<nsa; isa++){
		dadd(&P(i0, isa, icol), 1-g2, P(acc->i0, isa), scale1*g2);
		if(c->mode==1){
			dadd(&P(gx, isa, icol), 1-g2, P(acc->gx, isa), scale1*g2);
			dadd(&P(gy, isa, icol), 1-g2, P(acc->gy, isa), scale1*g2);
		}
	}
	dcellzero(acc->i0);
	dcellzero(acc->gx);
	dcellzero(acc->gy);
	return g2;
}
/**
   At an update (DITHER_OGOUT), update the gain of the gradients from the tip/tilt
   or mode dithering (dither_gain_update()): per gradient from the accumulated
   gradients (gg0, averaged over the cycles since the last update), or, with
   ogsingle or without them, a single gain from the ratio of the applied to
   the measured amplitude. With several dithered modes (a2mv), each element of
   gradscale2 is scaled by (a2mv/a2mev/gradscale2)^gog. The measured amplitude
   a2me is scaled by the change of the average gain, as it is measured with the
   gradients.

   @param[in,out] dither The dithering loop.
   @param[in,out] gradscale The gain of each gradient (the size of gg0), or a single one (with ogsingle or without gg0).
   @param[in,out] gradscale2 The gain of each dithered mode (the size of a2mv), with several. May be NULL.
   @return The average gain after the update. Scale what is proportional to the gradients by its ratio to the average before.
*/
real dither_gain(dither_t *dither, dmat *gradscale, dmat *gradscale2){
	const dither_cfg_t *c=&dither->cfg;
	dither_acc_t *acc=&dither->acc;
	const int ogsingle=!acc->gg0||c->ogsingle;
	if(!gradscale||(!ogsingle&&PN(gradscale)!=PN(acc->gg0))){
		error("Invalid input: gradscale is required with the size of the accumulated gradients (or 1)\n");
	}
	const real scale1=1./c->ograt;
	const long ng=PN(gradscale);
	const int nd=(int)PN(dither->a2mv);
	const real mgold=dsum(gradscale)/ng;
	if(!ogsingle){
		dscale(acc->gg0, scale1); //average of the cycles
	}
	//gg0 is the measured to the applied dithering. A single gain for all gradients with ogsingle (e.g., pyramid WFS).
	const real mgnew=dither_gain_update(gradscale, ogsingle?NULL:acc->gg0, dither->a2m, dither->a2me, c->gog);
	if(ogsingle){
		if(nd>1&&gradscale2){//multi-mode dithering
			if(PN(gradscale2)!=nd){
				error("Invalid input: gradscale2 should have %d elements\n", nd);
			}
			for(int id=0; id<nd; id++){
				const real g2err=P(dither->a2mv, id)/P(dither->a2mev, id);
				/*A low pass filter is used to update gradscale2 instead of
				  an integrator like gradscale because the gradient and a2mev
				  are not affected by its value.*/
				P(gradscale2, id)*=pow(g2err/P(gradscale2, id), c->gog);
			}
		}
	}else{
		dzero(acc->gg0);
	}
	//the measured dithering amplitude is in the units of the gradients, used for the removal of the dithering.
	dither->a2me*=(mgnew/mgold);
	dither->nupdate++;
	return mgnew;
}
