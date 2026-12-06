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
  Test the Shack-Hartmann WFS subaperture geometry and selection, geometric
  gradients, polar coordinate from the launch location, OTF size, pixel
  offsets, CoG, and pixel noise (lib/shwfs.c) and launched beams such as the
  laser launch telescope (lib/beam.c).
*/
#include "unittest.h"

/** Subaperture grid for different orders, central obscuration, and misregistration. */
static void shwfs_saloc_test(void **state){
	(void)state;
	const real dsa=0.5;
	loc_t *saloc=shwfs_saloc(1, dsa, 0, 0, 0);//one subaperture centered on the aperture
	assert_int_equal(saloc->nloc, 1);
	assert_float_equal(saloc->locx[0], -0.25, 1e-15);
	assert_float_equal(saloc->locy[0], -0.25, 1e-15);
	locfree(saloc);

	saloc=shwfs_saloc(2, dsa, 0, 0, 0);//2x2 (quadrant) subapertures
	assert_int_equal(saloc->nloc, 4);
	assert_float_equal(dmin(saloc->dmat), -dsa, 1e-15);
	assert_float_equal(dmax(saloc->dmat), 0, 1e-15);
	locfree(saloc);

	saloc=shwfs_saloc(4, dsa, 0, 0, 0);//all 4x4 overlap with the circular aperture
	assert_int_equal(saloc->nloc, 16);
	assert_float_equal(saloc->dx, dsa, 0);
	real sumx=0, sumy=0;
	for(long i=0; i<saloc->nloc; i++){
		sumx+=saloc->locx[i]+dsa*0.5;
		sumy+=saloc->locy[i]+dsa*0.5;
	}
	assert_float_equal(sumx, 0, 1e-12);//symmetric about the center
	assert_float_equal(sumy, 0, 1e-12);
	locfree(saloc);

	saloc=shwfs_saloc(4, dsa, 2, 0, 0);//the central 2x2 are within the obscuration
	assert_int_equal(saloc->nloc, 12);
	for(long i=0; i<saloc->nloc; i++){
		assert_true(fabs(saloc->locx[i]+dsa*0.5)>dsa||fabs(saloc->locy[i]+dsa*0.5)>dsa);
	}
	locfree(saloc);

	saloc=shwfs_saloc(4, dsa, 0, 0.25, 0.1);//misregistration keeps more subapertures
	assert_true(saloc->nloc>16);
	locfree(saloc);
}

/** Points in each subaperture with the sampling adjusted to divide the subaperture size. */
static void shwfs_pts_test(void **state){
	(void)state;
	const real dsa=0.5;
	loc_t *saloc=shwfs_saloc(2, dsa, 0, 0, 0);
	pts_t *pts=shwfs_pts(saloc, dsa, 1./64.);
	assert_int_equal(pts->nsa, 4);
	assert_int_equal(pts->nxsa, 32);
	assert_int_equal(pts->nysa, 32);
	assert_float_equal(pts->dx, 1./64., 1e-15);
	assert_float_equal(pts->dsa, dsa, 0);
	for(long i=0; i<pts->nsa; i++){
		assert_float_equal(pts->origx[i], saloc->locx[i]+pts->dx*0.5, 1e-15);
		assert_float_equal(pts->origy[i], saloc->locy[i]+pts->dx*0.5, 1e-15);
	}
	ptsfree(pts);
	pts=shwfs_pts(saloc, dsa, 0.03);//adjusted to dsa/16
	assert_int_equal(pts->nxsa, 16);
	assert_float_equal(pts->dx, dsa/16, 1e-15);
	ptsfree(pts);
	locfree(saloc);
}

/** The lenslet fill factor map keeps the requested fraction of light. */
static void shwfs_safill_test(void **state){
	(void)state;
	const int nxsa=16;
	dmat *ampi=shwfs_safill(nxsa, 1);
	assert_float_equal(dsum(ampi), nxsa*nxsa, 1e-12);
	assert_float_equal(dmin(ampi), 1, 0);
	dfree(ampi);
	ampi=shwfs_safill(nxsa, 0.8);//the outermost ring is partially transmitting
	assert_float_equal(dsum(ampi), nxsa*nxsa*0.8, 1e-10);
	assert_true(P(ampi, 0, 0)>0 && P(ampi, 0, 0)<1);
	assert_float_equal(P(ampi, 1, 1), 1, 0);
	dfree(ampi);
	ampi=shwfs_safill(nxsa, 0.5);//two rings are off and the third is partially transmitting
	assert_float_equal(dsum(ampi), nxsa*nxsa*0.5, 1e-10);
	assert_float_equal(P(ampi, 1, 0), 0, 0);
	assert_float_equal(P(ampi, 1, 1), 0, 0);
	assert_true(P(ampi, 2, 2)>0 && P(ampi, 2, 2)<1);
	assert_float_equal(P(ampi, nxsa/2, nxsa/2), 1, 0);
	assert_true(dmax(ampi)<=1);
	dfree(ampi);
}

/** Subaperture area and its maximum or minimum over WFS. */
static void shwfs_saa_test(void **state){
	(void)state;
	dmat *amp=dnew(8, 1);
	real val[8]={1, 1, 1, 1, 0, 1, 0, 1};
	for(int i=0; i<8; i++) P(amp, i)=val[i];
	dmat *saa=shwfs_saa(amp, 4);
	assert_int_equal(NX(saa), 2);
	assert_float_equal(P(saa, 0), 1, 1e-15);
	assert_float_equal(P(saa, 1), 0.5, 1e-15);

	dcell *saas=dcellnew(2, 1);
	P(saas, 0)=dref(saa);
	P(saas, 1)=dnew(2, 1);
	P(P(saas, 1), 0)=0.2;
	P(P(saas, 1), 1)=0.9;
	dmat *smax=shwfs_saa_max(saas, 1);
	dmat *smin=shwfs_saa_max(saas, -1);
	assert_float_equal(P(smax, 0), 1, 0);
	assert_float_equal(P(smax, 1), 0.9, 0);
	assert_float_equal(P(smin, 0), 0.2, 0);
	assert_float_equal(P(smin, 1), 0.5, 0);
	dfree(smax);
	dfree(smin);
	dcellfree(saas);
	saas=dcellnew(1, 1);
	P(saas, 0)=dref(saa);
	smax=shwfs_saa_max(saas, 1);//a reference for a single WFS
	assert_ptr_equal(P(smax), P(saa));
	dfree(smax);
	dcellfree(saas);
	assert_null(shwfs_saa_max(NULL, 1));
	dfree(saa);
	dfree(amp);
}

/** Isolated subapertures are turned off. */
static void shwfs_sa_isolated_test(void **state){
	(void)state;
	const real dsa=0.5;
	loc_t *saloc=shwfs_saloc(4, dsa, 0, 0, 0);//4x4
	pts_t *pts=shwfs_pts(saloc, dsa, dsa/4);
	dmat *saa=dnew(pts->nsa, 1);
	dset(saa, 1);
	shwfs_sa_isolated(pts, saa, 0.5);//all valid: unchanged
	assert_float_equal(dsum(saa), pts->nsa, 0);
	assert_null(pts->map);//the map is freed

	dzero(saa);
	P(saa, 5)=1;//a single valid subaperture
	shwfs_sa_isolated(pts, saa, 0.5);
	assert_float_equal(dsum(saa), 0, 0);

	dzero(saa);
	P(saa, 5)=1;//two neighbors have only one valid neighbor each
	P(saa, 6)=1;
	shwfs_sa_isolated(pts, saa, 0.5);
	assert_float_equal(dsum(saa), 0, 0);

	dzero(saa);//a 2x2 block: each has three valid neighbors
	P(saa, 5)=1; P(saa, 6)=1; P(saa, 9)=1; P(saa, 10)=1;
	shwfs_sa_isolated(pts, saa, 0.5);
	assert_float_equal(dsum(saa), 4, 0);
	dfree(saa);
	ptsfree(pts);
	locfree(saloc);

	saloc=shwfs_saloc(2, dsa, 0, 0, 0);//nothing is done with 4 or fewer subapertures
	pts=shwfs_pts(saloc, dsa, dsa/4);
	saa=dnew(pts->nsa, 1);
	P(saa, 0)=1;
	shwfs_sa_isolated(pts, saa, 0.5);
	assert_float_equal(dsum(saa), 1, 0);
	dfree(saa);
	ptsfree(pts);
	locfree(saloc);
}

/** The geometric gradients of a tilted OPD equal the tilt in every subaperture for both the average gradient and the zernike tilt. */
static void shwfs_grad_test(void **state){
	(void)state;
	const real dsa=0.5;
	const real tx=1e-6, ty=-2e-6;//tilt in radian
	loc_t *saloc=shwfs_saloc(4, dsa, 0, 0, 0);
	pts_t *pts=shwfs_pts(saloc, dsa, dsa/8);
	loc_t *loc=pts2loc(pts);
	const long nsa=pts->nsa;
	const long npsa=pts->nxsa*pts->nysa;
	dcell *amp=dcellnew(1, 1);
	P(amp, 0)=dnew(loc->nloc, 1);
	dset(P(amp, 0), 1);
	dcell *saa=dcellnew(1, 1);
	P(saa, 0)=shwfs_saa(P(amp, 0), npsa);
	dmat *opd=dnew(loc->nloc, 1);
	for(long i=0; i<loc->nloc; i++){
		P(opd, i)=tx*loc->locx[i]+ty*loc->locy[i];
	}
	dspcell *GS0=shwfs_mkg(loc, amp, saloc, saa, 0.3);
	assert_int_equal(NX(GS0), 1);
	dccell *saimcc=shwfs_saimcc(pts, amp);
	assert_int_equal(NX(saimcc), 1);
	assert_int_equal(NX(P(saimcc, 0)), nsa);
	for(int iz=0; iz<2; iz++){
		dmat *grad=NULL;
		shwfs_grad_geom(&grad, pts, opd, P(amp, 0), iz?NULL:P(GS0, 0), iz?P(saimcc, 0):NULL);
		assert_int_equal(NX(grad), nsa*2);
		for(long isa=0; isa<nsa; isa++){
			assert_float_equal(P(grad, isa), tx, 1e-12);
			assert_float_equal(P(grad, isa+nsa), ty, 1e-12);
		}
		shwfs_grad_geom(&grad, pts, opd, P(amp, 0), iz?NULL:P(GS0, 0), iz?P(saimcc, 0):NULL);//accumulates
		assert_float_equal(P(grad, 0), 2*tx, 1e-12);
		dfree(grad);
	}
	cellfree(saimcc);
	dspcellfree(GS0);
	dfree(opd);
	dcellfree(saa);
	dcellfree(amp);
	locfree(loc);
	ptsfree(pts);
	locfree(saloc);
}

/**
   beam_new(), beam_amp_gauss(), beam_set_amp(), and beam_tt(): the grid of the
   aperture, the clipped Gaussian amplitude, and the weighted tip/tilt;
   loc_add_focus_rms(), zernike_remove(), and loc_remove_pttf(): focus of a
   given RMS and the weighted removal of tip/tilt with or without focus.
*/
static void beam_test(void **state){
	(void)state;
	const real d=0.3, dsa=0.5, dx=1./64.;
	beam_t *beam=beam_new(d, dsa, dx);//as large as the WFS subaperture
	assert_int_equal(beam->pts->nsa, 1);
	assert_int_equal(beam->pts->nxsa, 32);
	assert_float_equal(beam->pts->origx[0], (dx-dsa)*0.5, 1e-15);
	assert_float_equal(beam->pts->origy[0], (dx-dsa)*0.5, 1e-15);
	assert_int_equal(beam->loc->nloc, 32*32);
	beam_free(beam);
	beam=beam_new(1, dsa, dx);//larger aperture
	assert_int_equal(beam->pts->nxsa, 64);
	beam_free(beam);

	beam=beam_new(d, dsa, dx);
	const long nxsa=beam->pts->nxsa;
	dmat *amp=beam_amp_gauss(beam, d*0.5, 0, 0);
	assert_int_equal(NX(amp), nxsa*nxsa);
	real sum2=ddot(amp, amp);
	assert_true(sum2>0.5 && sum2<1);//clipped part of a beam normalized to 1
	assert_float_equal(P(amp, 0), 0, 0);//corner is outside of the aperture
	assert_float_equal(P(amp, nxsa/2*nxsa+nxsa/2-1), P(amp, (nxsa/2-1)*nxsa+nxsa/2), 1e-15);//symmetric
	dmat *amp2=beam_amp_gauss(beam, d*0.5, 0.05, 0);//decentered beam is clipped more
	assert_true(ddot(amp2, amp2)<sum2);
	dfree(amp2);
	beam_set_amp(beam, amp);
	assert_non_null(beam->imcc);

	const loc_t *loc=beam->loc;
	dcell *opd=dcellnew(1, 1);
	P(opd, 0)=dnew(nxsa, nxsa);
	loc_add_focus_rms(P(opd, 0), loc, amp, 100e-9);
	real var=0, piston=0;
	long count=0;
	for(long i=0; i<loc->nloc; i++){
		if(P(amp, i)>0){
			count++;
			var+=P(P(opd, 0), i)*P(P(opd, 0), i);
			piston+=P(P(opd, 0), i);
		}
	}
	assert_float_equal(piston/count, 0, 1e-5*TEPS);
	assert_float_equal(sqrt(var/count), 100e-9, 1e-4*TEPS);//rms focus in m

	dmat *pttf=NULL, *proj=NULL;
	zernike_remove(opd, loc, d, amp, 4, &pttf, &proj);//focus is removed
	assert_int_equal(NY(pttf), 4);
	assert_int_equal(NX(proj), 4);
	real resmax=0;//residual within the beam
	for(long i=0; i<loc->nloc; i++){
		if(P(amp, i)>0 && fabs(P(P(opd, 0), i))>resmax) resmax=fabs(P(P(opd, 0), i));
	}
	assert_float_equal(resmax, 0, 1e-5*TEPS);
	dfree(pttf);
	dfree(proj);
	dzero(P(opd, 0));
	loc_add_focus_rms(P(opd, 0), loc, amp, 100e-9);
	zernike_remove(opd, loc, d, amp, 3, NULL, NULL);//focus is kept
	resmax=0;
	for(long i=0; i<loc->nloc; i++){
		if(P(amp, i)>0 && fabs(P(P(opd, 0), i))>resmax) resmax=fabs(P(P(opd, 0), i));
	}
	assert_true(resmax>1e-8);
	/*loc_remove_pttf: the same as zernike_remove without the modes*/
	for(int focus=0; focus<2; focus++){
		dcell *opd2=dcellnew(1, 1);
		P(opd2, 0)=dnew(nxsa, nxsa);
		for(long i=0; i<loc->nloc; i++){
			const real x=loc->locx[i], y=loc->locy[i];
			P(P(opd2, 0), i)=1e-7*(1+3*x-2*y+5*(x*x+y*y)+7*x*y+11*x*x*x);
		}
		dmat *ref=ddup(P(opd2, 0));
		const real tol=100*TEPS*dabsmax(ref);//rounding of the input, which is larger than the residual
		dcell *refc=dcellnew(1, 1); P(refc, 0)=ref;
		zernike_remove(refc, loc, d, amp, focus?4:3, NULL, NULL);
		loc_remove_pttf(P(opd2, 0), loc, amp, focus);
		for(long i=0; i<loc->nloc; i++){//zernike_remove() does not change the points outside of d.
			if(P(amp, i)>0) assert_float_equal(P(P(opd2, 0), i), P(ref, i), tol);
		}
		dcellfree(refc); dcellfree(opd2);
	}
	dcellfree(opd);
	/*beam_tt: tip/tilt of an OPD of pure tip/tilt*/
	dmat *tt=dnew(loc->nloc, 1);
	for(long i=0; i<loc->nloc; i++){
		P(tt, i)=1e-6+2e-6*loc->locx[i]-3e-6*loc->locy[i];
	}
	real ttx=0, tty=0;
	beam_tt(&ttx, &tty, beam, tt);
	assert_float_equal(ttx, 2e-6, 1e-4*2e-6);
	assert_float_equal(tty, -3e-6, 1e-4*3e-6);
	dfree(tt);
	dfree(amp);
	beam_free(beam);
}

/** CoG mask, gradient offset, and noise equivalent angle. */
static void shwfs_cog_test(void **state){
	(void)state;
	const long nsa=2, npix=8;
	dcell *i0=dcellnew_same(nsa, 1, npix, npix);
	for(long isa=0; isa<nsa; isa++){
		for(long iy=0; iy<npix; iy++){
			for(long ix=0; ix<npix; ix++){//a spot shifted by isa pixels along x
				real rx=ix-3.5-isa, ry=iy-3.5;
				P(P(i0, isa), ix, iy)=100*exp(-(rx*rx+ry*ry)/2);
			}
		}
	}
	dcell *mask=shwfs_cog_mask(i0, 50);
	assert_int_equal(NX(mask), nsa);
	assert_float_equal(dmax(P(mask, 0)), 1, 0);
	assert_float_equal(P(P(mask, 0), 0), P(P(i0, 0), 0)/50, 1e-15);
	
	const real pixtheta=1e-6;
	dmat *gradoff=dnew(nsa*2, 1);
	shwfs_det_t det={.pixthetax=pixtheta, .pixthetay=2*pixtheta};
	shwfs_cog_gradoff(gradoff, P(i0), NULL, nsa, 0, 0, &det);
	for(long isa=0; isa<nsa; isa++){
		real g[2];
		dcog(g, P(i0, isa), 0, 0, 0, 0, 0, NULL);
		assert_float_equal(P(gradoff, isa), g[0]*pixtheta, 1e-20);
		assert_float_equal(P(gradoff, isa+nsa), g[1]*2*pixtheta, 1e-20);
	}
	assert_float_equal(P(gradoff, nsa+0), 0, 1e-5*TEPS);//no shift along y
	assert_true(P(gradoff, 1)>P(gradoff, 0));//the second spot is shifted along x
	shwfs_cog_gradoff(gradoff, P(i0), P(mask), nsa, 0, 0, &det);//accumulates
	assert_true(P(gradoff, 1)>0);
	dfree(gradoff);

	rand_t rstat;
	seed_rand(&rstat, 1);
	shwfs_det_t ndet={.pixthetax=pixtheta, .pixthetay=pixtheta, .rne=3, .bkgrnd=10};
	dmat *nea=shwfs_cog_nea(P(i0), NULL, &ndet, 0, nsa, 0, 0, 200, &rstat);
	assert_int_equal(NX(nea), nsa);
	assert_int_equal(NY(nea), 3);
	assert_true(P(nea, 0, 0)>0 && P(nea, 0, 1)>0);
	dcell *srot=dcellnew(1, 1); P(srot, 0)=dnew(nsa, 1); dset(P(srot, 0), M_PI/2);
	ndet.srot=srot;
	seed_rand(&rstat, 1);//same noise, rotated by 90 degree: xx and yy are swapped
	dmat *nea2=shwfs_cog_nea(P(i0), NULL, &ndet, 0, nsa, 0, 0, 200, &rstat);
	dcellfree(srot);
	for(long isa=0; isa<nsa; isa++){
		assert_float_equal(P(nea2, isa, 0), P(nea, isa, 1), 1e-12*P(nea, isa, 1));
		assert_float_equal(P(nea2, isa, 1), P(nea, isa, 0), 1e-12*P(nea, isa, 0));
	}
	dfree(nea);
	dfree(nea2);
	dcellfree(mask);
	dcellfree(i0);
}

/** Subapertures below the area threshold (the maximum over the WFS) are removed and the rest keep their order. */
static void shwfs_sa_reduce_test(void **state){
	(void)state;
	const real dsa=0.5;
	loc_t *saloc=shwfs_saloc(4, dsa, 0, 0, 0);//4x4
	pts_t *pts=shwfs_pts(saloc, dsa, dsa/4);
	loc_t *loc=pts2loc(pts);
	const long nsa=saloc->nloc;
	const long npsa=pts->nxsa*pts->nysa;
	dcell *amp=dcellnew(2, 1);
	dcell *saa=dcellnew(2, 1);
	for(int jwfs=0; jwfs<2; jwfs++){
		P(amp, jwfs)=dnew(loc->nloc, 1);
		for(long i=0; i<loc->nloc; i++){
			P(P(amp, jwfs), i)=i+1000*jwfs;
		}
		P(saa, jwfs)=dnew(nsa, 1);
		dset(P(saa, jwfs), 1);
		P(P(saa, jwfs), 3)=0;//removed: zero in both
		P(P(saa, jwfs), 12)=0;
	}
	P(P(saa, 1), 0)=0;//kept: the maximum is 1
	loccell *loc_tel=(loccell *)cellnew(2, 1);
	P(loc_tel, 0)=locdup(loc);//loc_tel[1] is NULL
	loc_t *loc0=locdup(loc);
	loc_t *saloc0=locdup(saloc);
	dmat *origy0=dnew(nsa, 1);
	for(long isa=0; isa<nsa; isa++) P(origy0, isa)=pts->origy[isa];
	long count=shwfs_sa_reduce(pts, saloc, loc, amp, saa, loc_tel, 0.5);
	assert_int_equal(count, nsa-2);
	assert_int_equal(saloc->nloc, count);
	assert_int_equal(pts->nsa, count);
	assert_int_equal(loc->nloc, count*npsa);
	assert_int_equal(P(loc_tel, 0)->nloc, count*npsa);
	assert_null(P(loc_tel, 1));
	for(long isa=0; isa<count; isa++){
		const long jsa=isa+(isa>=3)+(isa>=11);//original index
		assert_float_equal(saloc->locx[isa], saloc0->locx[jsa], 0);
		assert_float_equal(pts->origy[isa], P(origy0, jsa), 0);
		for(long k=0; k<npsa; k++){
			assert_float_equal(P(P(amp, 1), isa*npsa+k), jsa*npsa+k+1000, 0);
			assert_float_equal(loc->locx[isa*npsa+k], loc0->locx[jsa*npsa+k], 0);
			assert_float_equal(P(loc_tel, 0)->locy[isa*npsa+k], loc0->locy[jsa*npsa+k], 0);
		}
	}
	assert_int_equal(NX(P(saa, 1)), count);
	assert_float_equal(P(P(saa, 1), 0), 0, 0);//the area of each WFS is kept
	assert_float_equal(P(P(saa, 0), 0), 1, 0);
	locfree(loc0); locfree(saloc0); dfree(origy0);
	cellfree(loc_tel); dcellfree(amp); dcellfree(saa);
	locfree(loc); ptsfree(pts); locfree(saloc);
}

/** Polar coordinate of the subapertures from a point and the selection along the direction to the center. */
static void shwfs_srot_test(void **state){
	(void)state;
	const real dsa=0.5;
	loc_t *saloc=shwfs_saloc(4, dsa, 0, 0, 0);
	const long nsa=saloc->nloc;
	dmat *saa=dnew(nsa, 1); dset(saa, 1);
	P(saa, 5)=0.5;
	const real oxs[]={0, 2, 0.1};
	const real oys[]={0, 0, -3};
	for(int ic=0; ic<3; ic++){
		const real ox=oxs[ic], oy=oys[ic];
		dmat *srot=NULL, *srsa=NULL;
		shwfs_srot(&srot, &srsa, saloc, dsa, ox, oy);
		for(long isa=0; isa<nsa; isa++){
			real dx=saloc->locx[isa]+dsa*0.5-ox;
			real dy=saloc->locy[isa]+dsa*0.5-oy;
			assert_float_equal(P(srot, isa), atan2(dy, dx), 1e-12);
			assert_float_equal(P(srsa, isa), sqrt(dx*dx+dy*dy), 1e-12);
		}
		const real dprint=0.5;
		lmat *sprint=shwfs_sprint(srot, srsa, saa, 0.9, dprint, ox, oy, dsa);
		const real desrot=ic==0?0:atan2(0-oy, 0-ox);//+0 for oy=0
		assert_int_equal(NX(sprint), (long)ceil(dmax(srsa)/dprint)+1);
		long nsel=0;
		for(long ind=0; ind<NX(sprint); ind++){
			//brute force: the subaperture at this distance closest to the direction
			long best=-1; real bestrot=INFINITY;
			for(long isa=0; isa<nsa; isa++){
				if((long)round(P(srsa, isa)/dprint)==ind&&P(saa, isa)>0.9&&fabs(P(srot, isa)-desrot)<bestrot){
					bestrot=fabs(P(srot, isa)-desrot);
					best=isa;
				}
			}
			assert_int_equal(P(sprint, ind), best);
			if(best>=0) nsel++;
		}
		assert_true(nsel>0);
		assert_true(P(sprint, 0)!=5||ic>0);
		lfree(sprint);
		dfree(srot); dfree(srsa);
	}
	dfree(saa);
	locfree(saloc);
}

/** OTF size and pixel offsets of a detector rotation or shift. */
static void shwfs_notf_pixoff_test(void **state){
	(void)state;
	/*OTF size: at least nxsa*embfac, covers the field of view, FFT friendly*/
	assert_int_equal(shwfs_notf(8, 0.5, 2, 1e-6, 4e-6), 16);
	long notf=shwfs_notf(8, 0.5, 2, 1e-6, 40.5e-6);//dtheta is 1e-6
	assert_true(notf>=41);
	assert_int_equal(nextfftsize(notf), notf);
	/*rotation*/
	const real dsa=0.5, pixtheta=1e-6, angle=1e-6;
	loc_t *saloc=shwfs_saloc(4, dsa, 0, 0, 0);
	const long nsa=saloc->nloc;
	dmat *pox=NULL, *poy=NULL;
	shwfs_pixoff_rot(&pox, &poy, saloc, dsa, angle, pixtheta, 0);
	for(long isa=0; isa<nsa; isa++){
		real cx=saloc->locx[isa]+dsa*0.5, cy=saloc->locy[isa]+dsa*0.5;
		assert_float_equal(P(pox, isa), (cx*cos(angle)-cy*sin(angle)-cx)/pixtheta, 1e-9);
		assert_float_equal(P(poy, isa), (cx*sin(angle)+cy*cos(angle)-cy)/pixtheta, 1e-9);
	}
	dmat *rox=NULL, *roy=NULL;//radial pixels: the magnitude along y
	shwfs_pixoff_rot(&rox, &roy, saloc, dsa, angle, pixtheta, 1);
	for(long isa=0; isa<nsa; isa++){
		assert_float_equal(P(rox, isa), 0, 0);
		assert_float_equal(P(roy, isa), sqrt(pow(P(pox, isa), 2)+pow(P(poy, isa), 2)), 1e-9);
	}
	/*shift: the same for all with x/y pixels, rotated into r/a with srot*/
	dmat *sox=NULL, *soy=NULL;
	shwfs_pixoff_shift(&sox, &soy, nsa, 0.3, -0.1, NULL);
	assert_float_equal(dmin(sox), 0.3, 0); assert_float_equal(dmax(sox), 0.3, 0);
	assert_float_equal(dmin(soy), -0.1, 0); assert_float_equal(dmax(soy), -0.1, 0);
	dmat *srot=dnew(nsa, 1); dset(srot, M_PI/2);
	shwfs_pixoff_shift(&sox, &soy, nsa, 0.3, 0, srot);//reuses the arrays
	assert_float_equal(P(sox, 0), 0, 1e-15);
	assert_float_equal(P(soy, 0), -0.3, 1e-15);
	dfree(srot); dfree(sox); dfree(soy); dfree(rox); dfree(roy); dfree(pox); dfree(poy);
	locfree(saloc);
}

/** Detector: fields from the configuration, OTF size, and the DTF of mkdtf(). */
static void shwfs_det_new_test(void **state){
	(void)state;
	const real dsa=0.5, pixtheta=1e-6;
	loc_t *saloc=shwfs_saloc(4, dsa, 0, 0, 0);
	pts_t *pts=shwfs_pts(saloc, dsa, dsa/8);
	dmat *wvl=dnew(2, 1); P(wvl, 0)=1e-6; P(wvl, 1)=0.8e-6;
	dmat *pixoffx=dnew(saloc->nloc, 1); dset(pixoffx, 0.2);
	shwfs_det_cfg_t cfg={.pts=pts, .wvl=wvl, .pixpsax=6, .pixpsay=4, .pixthetax=pixtheta, .pixthetay=pixtheta,
		.pixoffx=pixoffx, .pixblur=0.3, .rne=3, .bkgrnd=10, .bkgrndc=9};
	shwfs_det_t *det=shwfs_det_new(&cfg);
	assert_int_equal(det->pixpsax, 6);
	assert_int_equal(det->pixpsay, 4);
	assert_int_equal(det->embfac, 2);//default
	assert_float_equal(det->rne, 3, 0);
	assert_float_equal(det->bkgrndc, 9, 0);
	assert_ptr_equal(P(det->pixoffx), P(pixoffx));//referenced
	assert_null(det->pixoffy);
	assert_int_equal(det->notfx, shwfs_notf(pts->nxsa, dsa, 2, 0.8e-6, 6*pixtheta));
	assert_int_equal(det->notfy, det->notfx);
	dtf_t *dtf=mkdtf(wvl, dsa, 2, det->notfx, det->notfy, 6, 4, pixtheta, pixtheta, pixoffx, NULL, 0.3, NULL);
	for(int iwvl=0; iwvl<2; iwvl++){
		assert_float_equal(det->dtf[iwvl].wvl, P(wvl, iwvl), 0);
		dmat *a=P(det->dtf[iwvl].nominal, 0), *b=P(dtf[iwvl].nominal, 0);
		assert_int_equal(PN(a), PN(b));
		for(long i=0; i<PN(a); i++){
			assert_float_equal(P(a, i), P(b, i), 0);
		}
	}
	dtf_free(dtf);
	shwfs_det_free(det);
	cfg.notf=33;//rounded up to even
	det=shwfs_det_new(&cfg);
	assert_int_equal(det->notfx, 34);
	shwfs_det_free(det);
	dfree(pixoffx); dfree(wvl); ptsfree(pts); locfree(saloc);
}

/** CoG denominator with residual background, and noise added to pixel intensities. */
static void shwfs_cog_sum_noise_test(void **state){
	(void)state;
	const long nsa=2, npix=8;
	dcell *i0=dcellnew_same(nsa, 1, npix, npix);
	for(long isa=0; isa<nsa; isa++){
		for(long iy=0; iy<npix; iy++){
			for(long ix=0; ix<npix; ix++){
				real rx=ix-3.5-isa, ry=iy-3.5;
				P(P(i0, isa), ix, iy)=100*exp(-(rx*rx+ry*ry)/2);
			}
		}
	}
	real cogsum[2];
	shwfs_det_t det={.bkgrnd=5, .bkgrndc=5};
	shwfs_cog_sum(cogsum, P(i0), NULL, &det, 0, nsa, 0, 0);//background calibrated out
	for(long isa=0; isa<nsa; isa++){
		assert_float_equal(cogsum[isa], dsum(P(i0, isa)), 1e-10);
	}
	det.bkgrndc=0;
	shwfs_cog_sum(cogsum, P(i0), NULL, &det, 0, nsa, 0, 0);//residual background
	assert_float_equal(cogsum[0], dsum(P(i0, 0))+5*npix*npix, 1e-10);
	dcell *bk=dcellnew_same(nsa, 1, npix, npix);
	dcellset(bk, 1);
	det.bkgrnd=0; det.bkgrnd2=bk;
	shwfs_cog_sum(cogsum, P(i0), NULL, &det, 0, nsa, 0, 0);//background image
	det.bkgrnd2=NULL;
	assert_float_equal(cogsum[1], dsum(P(i0, 1))+npix*npix, 1e-10);
	dcell *mask=dcellnew_same(nsa, 1, npix, npix);
	dcellset(mask, 1);
	shwfs_cog_sum(cogsum, P(i0), P(mask), &det, 0, nsa, 1e9, 0);//threshold not used with a mask
	assert_float_equal(cogsum[0], dsum(P(i0, 0)), 1e-10);
	shwfs_cog_sum(cogsum, P(i0), NULL, &det, 0, nsa, 50, 0);//threshold
	assert_true(cogsum[0]<dsum(P(i0, 0)));
	/*noise: photon noise on 100+10 with 10 calibrated out averages to 100*/
	dcell *ints=dcellnew_same(nsa, 1, npix, npix);
	dcellset(ints, 100);
	rand_t rstat;
	seed_rand(&rstat, 1);
	shwfs_ints_noise(ints, &rstat, 10, 10, NULL, NULL, NULL, 0, 1);
	for(long isa=0; isa<nsa; isa++){
		assert_float_equal(dsum(P(ints, isa))/(npix*npix), 100, 4);
		assert_true(dmax(P(ints, isa))>dmin(P(ints, isa)));
	}
	dcellset(ints, 100);//background images: added and removed
	shwfs_ints_noise(ints, &rstat, 0, 0, P(bk), P(bk), NULL, 0, 1);
	assert_float_equal(dsum(P(ints, 1))/(npix*npix), 100, 4);
	dcellset(ints, 100);//read out noise only, without photons
	dcellset(i0, 0);
	shwfs_ints_noise(i0, &rstat, 0, 0, NULL, NULL, NULL, 3, 1);
	assert_float_equal(dsum(P(i0, 0))/(npix*npix), 0, 4.*3/npix);
	assert_true(dmax(P(i0, 0))>0);
	dcellfree(ints); dcellfree(mask); dcellfree(bk); dcellfree(i0);
}

UNITTEST_MAIN(
	cmocka_unit_test(shwfs_saloc_test),
	cmocka_unit_test(shwfs_pts_test),
	cmocka_unit_test(shwfs_safill_test),
	cmocka_unit_test(shwfs_saa_test),
	cmocka_unit_test(shwfs_sa_isolated_test),
	cmocka_unit_test(shwfs_grad_test),
	cmocka_unit_test(beam_test),
	cmocka_unit_test(shwfs_cog_test),
	cmocka_unit_test(shwfs_sa_reduce_test),
	cmocka_unit_test(shwfs_srot_test),
	cmocka_unit_test(shwfs_notf_pixoff_test),
	cmocka_unit_test(shwfs_det_new_test),
	cmocka_unit_test(shwfs_cog_sum_noise_test),
)
