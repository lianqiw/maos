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
   @param[in] dtrat skip columns due to wfs/sim dt ratio
   @param[in] npoint The number of WFS frames per dithering cycle.
   @param[in] detrend Whether to detrend the signal.
   @param[in] combine Whether to combine the results. for tip/tilt only
   @return The calculated dither amplitude (of the first mode if not combine).
*/
real dither_amp_calc(dmat **res, const dmat *signal, long dtrat, long npoint, int detrend, int combine){
	long nmod=NY(signal)==1?1:NX(signal);
	long nframe=((NY(signal)==1?signal->nx:signal->ny)-1)/dtrat+1;//number of actual frames
	dmat *slope=dnew(nmod, 1);//for detrending
	long offset=(nframe/npoint-1)*npoint;//number of WFS frame separations between first and last cycle
	if(detrend&&offset){//detrending
		for(long imod=0; imod<nmod; imod++){
			for(long ip=0; ip<npoint; ip++){
				long i0=ip*dtrat*nmod+imod;
				long i1=(ip+offset)*dtrat*nmod+imod;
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
			real ttx=P(signal, iframe*dtrat*nmod)-P(slope,0)*iframe;
			real tty=P(signal, iframe*dtrat*nmod+1)-P(slope,1)*iframe;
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
				real mod=P(signal, iframe*dtrat*nmod+imod)-P(slope,imod)*iframe;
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
