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
/*
  Tests of the dithering loop of aos/dither.h (dither_t): the timing of its
  events, the phase locked loop and the amplitude estimates, the model images
  and their derivatives from dithered spots, and the gradient gain update.
  The primitives are tested in cmocka_wfsutil.c.
*/
#include "../aos/aos.h"
#include "unittest.h"

/*A 2x1 vector.*/
static dmat *vec2(real x, real y){
	dmat *v=dnew(2, 1);
	P(v, 0)=x;
	P(v, 1)=y;
	return v;
}

/** dither_due() and dither_step(): the estimates every pllrat frames after
	pllskip frames, the accumulation cycles and the updates every ograt cycles
	after ogskip more cycles, with frames of dtrat steps. */
static void dither_events(void **state){
	(void)state;
	const int dtrat=2, pllskip=2, pllrat=5, ogskip=1, ograt=2;
	const int ogstart=pllskip+ogskip*pllrat, ognframe=ograt*pllrat;//in frames
	dither_t *d=dither_new(ADDR((dither_cfg_t){.mode=-1, .dtrat=dtrat, .pllskip=pllskip, .pllrat=pllrat,
		.ogskip=ogskip, .ograt=ograt}));
	int npll=0, nacc=0, nout=0;
	for(int isim=0; isim<120; isim++){
		const int frame=(isim+1)%dtrat==0;
		//the frames since the start (after pllskip or ogstart frames), ending at this step
		const int fpll=frame?MAX(0, (isim+1)/dtrat-pllskip):0;
		const int fog=frame?MAX(0, (isim+1)/dtrat-ogstart):0;
		const int pll=fpll&&fpll%pllrat==0;
		const int acc=fog&&fog%pllrat==0;
		const int out=fog&&fog%ognframe==0;
		npll+=pll; nacc+=acc; nout+=out;
		if(frame){
			assert_int_equal(dither_due(d, isim, DITHER_PLLOUT), pll?npll:0);
			assert_int_equal(dither_due(d, isim, DITHER_OGACC), acc?nacc:0);
			assert_int_equal(dither_due(d, isim, DITHER_OGOUT), out?nout:0);
			//i0 collection (mode -1) has no estimates
			assert_int_equal(dither_step(d, isim, NULL, NULL, NULL), out?DITHER_OGOUT:0);
		}
	}
	assert_int_equal(npll, 11);
	assert_int_equal(nout, 5);
	dither_free(d);
}

/** Tip/tilt dithering: the phase locked loop locks to the phase offset of the
	measured dithering, and the amplitudes of the command (dither_cmd()) and of
	the measurement are estimated; dither_est() is then the measured dithering. */
static void dither_pll_lock(void **state){
	(void)state;
	const real amp=1e-6, gain=0.7, offset=0.4;
	const int npoint=4, pllrat=40;
	dither_t *d=dither_new(ADDR((dither_cfg_t){.mode=1, .npoint=npoint, .amp=amp, .gpll=1, .pllrat=pllrat,
		.ograt=1}));
	const real anglei=2*M_PI/npoint;
	real tx=0, ty=0;
	for(int isim=0; isim<10*pllrat; isim++){
		real cx, cy;
		dither_cmd(&cx, &cy, d, isim);
		//the command has the amplitude and rotates by anglei every frame
		assert_float_equal(cx*cx+cy*cy, 1, 1e-12);
		//measured: gain*amp at the position of dither_position() with the offset
		const real angle=M_PI*0.5+isim*anglei+offset;
		tx=gain*amp*cos(angle);
		ty=gain*amp*sin(angle);
		dmat *cmd=vec2(amp*cx, amp*cy);
		dmat *meas=vec2(tx, ty);
		const int events=dither_step(d, isim, cmd, meas, NULL);
		assert_int_equal(events&DITHER_PLLOUT, (isim+1)%pllrat==0?DITHER_PLLOUT:0);
		dfree(cmd);
		dfree(meas);
	}
	assert_float_equal(d->deltam, offset, 1e-3);
	assert_float_equal(d->a2m, amp, 1e-12*amp);
	assert_float_equal(d->a2me, gain*amp, 1e-12*amp);
	real ex, ey;
	dither_est(&ex, &ey, d);
	assert_float_equal(ex, tx, 1e-3*amp);
	assert_float_equal(ey, ty, 1e-3*amp);
	dither_free(d);
}

/** Tip/tilt dithering with frames of dtrat steps: the command rotates every
	step by 2*pi/(npoint*dtrat), the WFS measures its average over each frame
	(with a gain and a delay), and the measured to applied amplitude ratio is
	the gain, as the applied amplitude is that of the average over a frame. */
static void dither_pll_dtrat(void **state){
	(void)state;
	const real amp=1e-6, gain=0.7;
	const int npoint=4, pllrat=20, dtrat=2, delay=1;
	dither_t *d=dither_new(ADDR((dither_cfg_t){.mode=1, .dtrat=dtrat, .npoint=npoint, .amp=amp, .gpll=1,
		.pllrat=pllrat, .ograt=1}));
	const int nstep=10*pllrat*dtrat;
	real *cx=mycalloc(nstep, real);
	real *cy=mycalloc(nstep, real);
	int nest=0;
	for(int isim=0; isim<nstep; isim++){
		dither_cmd(&cx[isim], &cy[isim], d, isim);
		if(isim>0){
			const real dang=atan2(cx[isim-1]*cy[isim]-cy[isim-1]*cx[isim], cx[isim-1]*cx[isim]+cy[isim-1]*cy[isim]);
			assert_float_equal(dang, 2*M_PI/(npoint*dtrat), CPU_SINGLE?1e-4:1e-12);
		}
		if((isim+1)%dtrat) continue;
		real tx=0, ty=0;//average of the command over the frame, delayed
		for(int is=isim+1-dtrat; is<=isim; is++){
			const int js=MAX(is-delay, 0);
			tx+=gain*amp*cx[js]/dtrat;
			ty+=gain*amp*cy[js]/dtrat;
		}
		dmat *cmd=vec2(amp*cx[isim], amp*cy[isim]);
		dmat *meas=vec2(tx, ty);
		if((dither_step(d, isim, cmd, meas, NULL)&DITHER_PLLOUT)&&isim>pllrat*dtrat){
			nest++;
			assert_float_equal(d->a2me/d->a2m, gain, 1e-6);
		}
		dfree(cmd);
		dfree(meas);
	}
	assert_int_equal(nest, 9);
	free(cx);
	free(cy);
	dither_free(d);
}

/** DM dithering: the amplitude of each dithered mode, with a linear trend
	removed (detrend), from the signals of a PLL cycle; the command factor of
	dither_cmd() follows the reference phase of the detection. */
static void dither_modes_amp(void **state){
	(void)state;
	const int npoint=4, pllrat=16, dtrat=2, nmod=2;
	const real amp[2]={2e-8, 5e-9};
	const real phase[2]={0.3, -1.2};
	dither_t *d=dither_new(ADDR((dither_cfg_t){.mode=2, .nmod=nmod, .dtrat=dtrat, .npoint=npoint, .pllrat=pllrat,
		.ograt=1, .detrend=1}));
	const real anglei=2*M_PI/npoint;
	dmat *cmd=dnew(nmod, 1);
	dmat *meas=dnew(nmod, 1);
	int nest=0;
	for(int isim=dtrat-1; isim<3*pllrat*dtrat; isim+=dtrat){
		const int iframe=isim/dtrat;
		real cx, cy;
		dither_cmd(&cx, &cy, d, isim);
		assert_float_equal(cx, sin(M_PI*0.5+iframe*anglei), CPU_SINGLE?1e-5:1e-12);//the phase is in real
		assert_float_equal(cy, 0, 0);
		for(int im=0; im<nmod; im++){
			P(cmd, im)=amp[im]*cx;
			P(meas, im)=0.5*amp[im]*sin(M_PI*0.5+iframe*anglei+phase[im])+1e-9*im*iframe;//with a trend
		}
		if(dither_step(d, isim, cmd, meas, NULL)&DITHER_PLLOUT){
			nest++;
			for(int im=0; im<nmod; im++){
				assert_float_equal(P(d->a2mv, im), amp[im], 1e-10*amp[im]);
				assert_float_equal(P(d->a2mev, im), 0.5*amp[im], 1e-10*amp[im]);
			}
			assert_float_equal(d->a2m, amp[0], 1e-10*amp[0]);
		}
	}
	assert_int_equal(nest, 3);
	dfree(cmd);
	dfree(meas);
	dither_free(d);
}

/*Gaussian spot of sigma (pixel) at (x0, y0) (pixel) from the center of an n*n image; its derivatives along x0 and y0 if gx, gy.*/
static void spot(dmat **img, dmat **gx, dmat **gy, long n, real x0, real y0, real sigma){
	dinit(img, n, n);
	if(gx) dinit(gx, n, n);
	if(gy) dinit(gy, n, n);
	for(long iy=0; iy<n; iy++){
		for(long ix=0; ix<n; ix++){
			const real x=ix-n*0.5+0.5-x0;
			const real y=iy-n*0.5+0.5-y0;
			const real v=exp(-(x*x+y*y)/(2*sigma*sigma));
			P(*img, ix, iy)=v;
			if(gx) P(*gx, ix, iy)=v*x/(sigma*sigma);
			if(gy) P(*gy, ix, iy)=v*y/(sigma*sigma);
		}
	}
}
/*Maximum difference of two cells relative to the maximum of the second.*/
static real cell_reldiff(const dcell *a, const dcell *b){
	real dmax=0, vmax=0;
	for(long i=0; i<PN(a); i++){
		for(long j=0; j<PN(P(a, i)); j++){
			dmax=MAX(dmax, fabs(P(P(a, i), j)-P(P(b, i), j)));
			vmax=MAX(vmax, fabs(P(P(b, i), j)));
		}
	}
	return dmax/vmax;
}

/** Matched filter model: the images of spots that move with the tip/tilt
	dithering give back the spot (i0) and its analytic derivatives (gx, gy) per
	unit of tip/tilt, averaged over the cycles of an update. */
static void dither_i0_spots(void **state){
	(void)state;
	const int npoint=4, pllrat=8, ograt=3, nframe=ograt*pllrat, nsa=2;
	const long n=16;
	const real amp=0.05, sigma=2;//pixel
	const real off[2]={0, 1.5};//spot position of each subaperture (pixel)
	//gpll=0: the phase of the measurement is that of dither_position() with deltam=0.
	dither_t *d=dither_new(ADDR((dither_cfg_t){.mode=1, .npoint=npoint, .amp=amp, .pllrat=pllrat, .ograt=ograt}));
	dcell *ints=dcellnew(nsa, 1);
	int done=0;
	for(int isim=0; isim<nframe && !done; isim++){
		real cs, ss;
		dither_pos(&cs, &ss, d, isim);
		for(int isa=0; isa<nsa; isa++){
			spot(&P(ints, isa), NULL, NULL, n, off[isa]+amp*cs, amp*ss, sigma);
		}
		dither_acc_ints(d, ints, isim);
		dmat *pos=vec2(amp*cs, amp*ss);
		const int events=dither_step(d, isim, pos, pos, NULL);
		dfree(pos);
		if(events&DITHER_OGOUT){
			assert_int_equal(isim, nframe-1);
			dcell *i0=dcellnew(nsa, 1), *gx=dcellnew(nsa, 1), *gy=dcellnew(nsa, 1);
			dcell *i0r=dcellnew(nsa, 1), *gxr=dcellnew(nsa, 1), *gyr=dcellnew(nsa, 1);
			for(int isa=0; isa<nsa; isa++){
				spot(&P(i0r, isa), &P(gxr, isa), &P(gyr, isa), n, off[isa], 0, sigma);
			}
			assert_float_equal(dither_i0(d, i0, gx, gy, 0), 1, 0);
			assert_true(cell_reldiff(i0, i0r)<1e-3);//second order: amp^2/(2 sigma^2)
			assert_true(cell_reldiff(gx, gxr)<1e-3);
			assert_true(cell_reldiff(gy, gyr)<1e-3);
			assert_int_equal(d->nupdate, 1);
			cellfree(i0); cellfree(gx); cellfree(gy);
			cellfree(i0r); cellfree(gxr); cellfree(gyr);
			done=1;
		}
	}
	assert_true(done);
	cellfree(ints);
	dither_free(d);
}

/** CoG gain: gradients with an optical gain give the gain of each gradient
	(gradscale, the inverse of the gain with gog=1) or a single one (ogsingle),
	and the measured amplitude is scaled with it. */
static void dither_gain_cog(void **state){
	(void)state;
	const int npoint=4, pllrat=8, ograt=2, nframe=ograt*pllrat, nsa=3;
	const real amp=1e-6;
	const real gain[3]={0.8, 0.9, 0.7};
	for(int single=0; single<2; single++){
		dither_t *d=dither_new(ADDR((dither_cfg_t){.mode=1, .npoint=npoint, .amp=amp, .pllrat=pllrat,
			.ograt=ograt, .gog=1, .ogsingle=single}));
		dmat *grad=dnew(2*nsa, 1);
		dmat *gradscale=dnew(single?1:2*nsa, 1);
		dset(gradscale, 1);
		real mgnew=0;
		for(int isim=0; isim<nframe; isim++){
			real cs, ss;
			dither_pos(&cs, &ss, d, isim);
			real mx=0, my=0;
			for(int isa=0; isa<nsa; isa++){
				P(grad, isa)=gain[isa]*amp*cs;
				P(grad, isa+nsa)=gain[isa]*amp*ss;
				mx+=P(grad, isa)/nsa;
				my+=P(grad, isa+nsa)/nsa;
			}
			dmat *cmd=vec2(amp*cs, amp*ss);
			dmat *meas=vec2(mx, my);
			if(dither_step(d, isim, cmd, meas, grad)&DITHER_OGOUT){
				mgnew=dither_gain(d, gradscale, NULL);
			}
			dfree(cmd);
			dfree(meas);
		}
		const real gmean=(gain[0]+gain[1]+gain[2])/nsa;
		if(single){
			assert_float_equal(P(gradscale, 0), 1./gmean, 1e-10);
			assert_float_equal(mgnew, 1./gmean, 1e-10);
		}else{
			for(int isa=0; isa<nsa; isa++){
				assert_float_equal(P(gradscale, isa), 1./gain[isa], 1e-10);
				assert_float_equal(P(gradscale, isa+nsa), 1./gain[isa], 1e-10);
			}
			assert_float_equal(mgnew, dsum(gradscale)/(2*nsa), 1e-12);
		}
		//a2me (gmean*amp) is scaled by the change of the average gain
		assert_float_equal(d->a2me, gmean*amp*mgnew, 1e-10*amp);
		dfree(grad);
		dfree(gradscale);
		dither_free(d);
	}
}
UNITTEST_MAIN(
	cmocka_unit_test(dither_events),
	cmocka_unit_test(dither_pll_lock),
	cmocka_unit_test(dither_pll_dtrat),
	cmocka_unit_test(dither_modes_amp),
	cmocka_unit_test(dither_i0_spots),
	cmocka_unit_test(dither_gain_cog)
)
