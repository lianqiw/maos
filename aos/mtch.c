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
#include "mtch.h"

/**
   shift i0 along x or y without wraping into i0x1 (+sx/sy) and i0x2 (-sx/sy)

   @param[out] i0x1 Shifted image (+sx/sy) times scale. Only the overlapping region is written.
   @param[out] i0x2 Shifted image (-sx/sy) times scale. Only the overlapping region is written.
   @param[in] i0 The image.
   @param[in] scale Scaling factor.
   @param[in] sx Shift along x in pixels.
   @param[in] sy Shift along y in pixels.
*/
static void mki0sh(real* i0x1, real* i0x2, const dmat* i0, real scale, long sx, long sy){
	long nx=NX(i0);
	typedef real pcol[nx];
	pcol* i0x1p=(pcol*)i0x1;
	pcol* i0x2p=(pcol*)i0x2;
	for(long iy=0; iy<i0->ny-sy; iy++){
		for(long ix=0; ix<i0->nx-sx; ix++){
			i0x1p[iy+sy][ix+sx]=P(i0, ix, iy)*scale;
			i0x2p[iy][ix]=P(i0, ix+sx, iy+sy)*scale;
		}
	}
}


/**
   add two vectors: out=out*alpha+in*beta+theta

   @param[in,out] out The output vector. Not read if alpha is 0.
   @param[in] alpha Scaling of out.
   @param[in] in The input vector. Can be NULL.
   @param[in] N Length of the vectors.
   @param[in] beta Scaling of in.
   @param[in] theta Constant to add.
*/
void addvec(real* restrict out, real alpha, const real* restrict in, long N, real beta, real theta){

	if(fabs(alpha)<EPS){
		memset(out, 0, sizeof(real)*N);
		if(in){
			for(long i=0; i<N; i++){
				out[i]=in[i]*beta+theta;
			}
		} else{
			for(long i=0; i<N; i++){
				out[i]=theta;
			}
		}
	} else{
		if(in){
			for(long i=0; i<N; i++){
				out[i]=out[i]*alpha+in[i]*beta+theta;
			}
		} else{
			for(long i=0; i<N; i++){
				out[i]=out[i]*alpha+theta;
			}
		}
	}
}


/**
   Generating matched filter from averaged short exposure images.

   The image is linearized as I=i0+gx*tx+gy*ty+c*i0 (plus optional shifted
   copies of i0 by +/-1 pixel for the constraint). The model matrix
   i0g=[gx gy i0 (shifted i0)] is inverted with noise weighting
   1/(rne^2+bkgrnd+i0) (QE aware) by weighted pseudo inverse, and i0m selects
   (and for the constraint, combines) the rows that give tx and ty. The NEA is
   mtche*diag(noise variance)*mtche' of these two rows. If radgx and pixrot
   are set, the filter and NEA are rotated from r/a to x/y.

   The third row gives the intensity of an image relative to i0, 1+c, from the
   coefficients of i0 and its shifted copies. As the gradients estimated by the
   first two rows scale with the intensity, they are divided by it to normalize
   each subaperture (sigmatch=1). Being the noise weighted fit, it is less noisy
   than the sum of the pixels, which includes the read noise of the pixels
   without signal.

   @param[out] mtche The matched filter (3*npix): gradient along x, y, and the
   relative intensity. Allocated if NULL. Can be NULL to skip.
   @param[out] neaout The subaperture noise equivalent angle squared (2x2). Can be NULL to skip.
   @param[in] i0 Averaged subaperture image.
   @param[in] gx Derivative of i0 along x (r). If NULL, gx and gy are computed by FFT.
   @param[in] gy Derivative of i0 along y (a).
   @param[in] qe Non uniform quantum efficiency (optional).
   @param[in] dbkgrnd2 Background image (optional).
   @param[in] dbkgrnd2c Background calibration image (optional).
   @param[in] bkgrnd Global background per pixel.
   @param[in] bkgrndc Global background calibration per pixel.
   @param[in] rne Detector read noise.
   @param[in] pixthetax Size of pixel along x (radian).
   @param[in] pixthetay Size of pixel along y (radian).
   @param[in] pixrot Rotation (CCW, radian) of pixel island. 0 for cartesian.
   @param[in] radgx 1: gx/gy is along r/a coord. 0 for cartesian.
   @param[in] cr Constraint flag 0: disable, 1: both axis, 2: x only, 3: y only.
*/
void mtch(dmat** mtche, dmat** neaout, const dmat* i0, const dmat* gx, const dmat* gy, const dmat* qe,
	const dmat* dbkgrnd2, const dmat* dbkgrnd2c, real bkgrnd, real bkgrndc, real rne, real pixthetax, real pixthetay,
	real pixrot, int radgx, int cr){
	const real* bkgrnd2=dbkgrnd2?P(dbkgrnd2):0;
	const real* bkgrnd2c=dbkgrnd2c?P(dbkgrnd2c):0;
	const real bkgrnd_res=bkgrnd-bkgrndc;
	const real kpx=1./pixthetax;
	const real kpy=1./pixthetay;
	int nmod=3;
	int mtchcrx=0;
	int mtchcry=0;

	if(cr==MTCHCR_BOTH||cr==MTCHCR_X){
		mtchcrx=nmod;
		nmod+=2;
	}
	if(cr==MTCHCR_BOTH||cr==MTCHCR_Y){
		mtchcry=nmod;
		nmod+=2;
	}
	const long i0n=NX(i0)*NY(i0);
	dmat* i0m=dnew(2, nmod);
	dmat* i0g=dnew(i0n, nmod);
	dmat* wt=dnew(i0n, 1);
	/*Derivative is along r/a or x/y*/
	P(i0m, 0, 0)=1;
	P(i0m, 1, 1)=1;
	real theta=radgx?0:pixrot;
	if(mtchcrx){/*constrained x(radial) */
		P(i0m, 0, mtchcrx)=cos(theta);
		P(i0m, 1, mtchcrx)=sin(theta);
		P(i0m, 0, mtchcrx+1)=-P(i0m, 0, mtchcrx);
		P(i0m, 1, mtchcrx+1)=-P(i0m, 1, mtchcrx);
	}
	if(mtchcry){/*constrained y(azimuthal). */
		P(i0m, 0, mtchcry)=-sin(theta);
		P(i0m, 1, mtchcry)=cos(theta);
		P(i0m, 0, mtchcry+1)=-P(i0m, 0, mtchcry);
		P(i0m, 1, mtchcry+1)=-P(i0m, 1, mtchcry);
	}
	dmat* gx2=0, * gy2=0;
	if(!gx){
		warning_once("Compute derivative using FFT\n");
		gx=gx2=dfft_derivative(i0, theta); dscale(gx2, kpx);
		gy=gy2=dfft_derivative(i0, theta+M_PI/2); dscale(gy2, kpy);
	}
	addvec(PCOL(i0g, 0), 1, P(gx), i0n, 1, 0);
	addvec(PCOL(i0g, 1), 1, P(gy), i0n, 1, 0);
	/*The image and residual background are scaled together by kpx (or kpy).*/
	addvec(PCOL(i0g, 2), 1, P(i0), i0n, kpx, 0);
	addvec(PCOL(i0g, 2), 1, bkgrnd2, i0n, kpx, bkgrnd_res*kpx);
	addvec(PCOL(i0g, 2), 1, bkgrnd2c, i0n, -kpx, 0);/*subtract calibration */
	if(mtchcrx){
		mki0sh(PCOL(i0g, mtchcrx), PCOL(i0g, mtchcrx+1), i0, kpx, 1, 0);
		addvec(PCOL(i0g, mtchcrx), 1, bkgrnd2, i0n, kpx, bkgrnd_res*kpx);
		addvec(PCOL(i0g, mtchcrx), 1, bkgrnd2c, i0n, -kpx, 0);
		addvec(PCOL(i0g, mtchcrx+1), 1, bkgrnd2, i0n, kpx, bkgrnd_res*kpx);
		addvec(PCOL(i0g, mtchcrx+1), 1, bkgrnd2c, i0n, -kpx, 0);
	}
	if(mtchcry){
		mki0sh(PCOL(i0g, mtchcry), PCOL(i0g, mtchcry+1), i0, kpy, 0, 1);
		addvec(PCOL(i0g, mtchcry), 1, bkgrnd2, i0n, kpy, bkgrnd_res*kpy);
		addvec(PCOL(i0g, mtchcry), 1, bkgrnd2c, i0n, -kpy, 0);
		addvec(PCOL(i0g, mtchcry+1), 1, bkgrnd2, i0n, kpy, bkgrnd_res*kpy);
		addvec(PCOL(i0g, mtchcry+1), 1, bkgrnd2c, i0n, -kpy, 0);
	}

	/*adding rayleigh backscatter poisson noise. */
	real rne2=rne*rne;
	for(long i=0; i<i0n; i++){/*noise weighting. */
		real var;//noise variance (divided by qe)
		if(P(i0,i)<0){//ignore negative pixels.
			var=rne2;
		} else if(qe){
			var=rne2/(P(qe,i))+bkgrnd+P(i0,i)+(bkgrnd2?bkgrnd2[i]:0);
		} else{
			var=rne2+bkgrnd+P(i0,i)+(bkgrnd2?bkgrnd2[i]:0);
		}
		if(!(var>0)) var=1;//zero variance (rne=0 without signal) is replaced by 1 to avoid infinite weight.
		P(wt,i)=(qe&&P(i0,i)>=0)?P(qe,i)/var:1./var;
	}

	dmat* tmp=dpinv(i0g, wt);
	dmat* mtchg=0;//the two gradient rows
	dmm(&mtchg, 0, i0m, tmp, "nn", 1);
	if(mtche){//the relative intensity from the coefficients of i0 and its shifted copies
		if(!*mtche){
			*mtche=dnew(3, i0n);
		}else if(NX(*mtche)!=3||NY(*mtche)!=i0n){
			error("mtche is %ldx%ld, expect 3x%ld.\n", NX(*mtche), NY(*mtche), i0n);
		}
		for(long i=0; i<i0n; i++){
			real ii=P(tmp, 2, i)*kpx;
			if(mtchcrx) ii+=(P(tmp, mtchcrx, i)+P(tmp, mtchcrx+1, i))*kpx;
			if(mtchcry) ii+=(P(tmp, mtchcry, i)+P(tmp, mtchcry+1, i))*kpy;
			P(*mtche, 2, i)=ii;
		}
	}
	dfree(tmp);

	for(long i=0; i<i0n; i++){/*noise weighting. */
		P(wt,i)=1./P(wt,i);
	}
	dmat* nea2=dtmcc(mtchg, wt);

	if(radgx&&pixrot){
	//Rotate mtched filter to x/y
		drotvect(mtchg, pixrot);
		//Rotate NEA to (x/y)
		if(neaout) drotcov(neaout, nea2, pixrot);
	} else{//Already in x/y
		if(neaout) dcp(neaout, nea2);
	}
	dfree(nea2);
	if(mtche){
		for(long i=0; i<i0n; i++){
			P(*mtche, 0, i)=P(mtchg, 0, i);
			P(*mtche, 1, i)=P(mtchg, 1, i);
		}
	}
	dfree(mtchg);
	dfree(i0m);
	dfree(i0g);
	dfree(wt);
	dfree(gx2);
	dfree(gy2);
}
/**
   A simplified wrapper for mtch() without noise, background, or pixel size.

   @param[out] mtche The matched filter (3*npix, see mtch()). Allocated if NULL.
   @param[out] nea The noise equivalent angle squared. Can be NULL.
   @param[in] i0 Averaged subaperture image.
   @param[in] gx Derivative of i0 along x. If NULL, computed by FFT.
   @param[in] gy Derivative of i0 along y.
   @param[in] cr Constraint flag 0: disable, 1: both axis, 2: x only, 3: y only.
*/
void mtch_simple(dmat** mtche, dmat** nea, const dmat* i0, const dmat* gx, const dmat* gy, int cr){
	mtch(mtche, nea, i0, gx, gy, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, cr);
}

/**
   The routine used to generate matched filter from WFS mean short exposure
   pixel intensities. No subaperture is switched off: a dim one has a large NEA,
   which gives it a small weight in the reconstruction.

   @param[out] pmtche Matched filter (nsa*ni0, each 3*npix, see mtch()). Old content is freed and replaced. Can be NULL.
   @param[out] psanea Subaperture noise equivalent angle squared (nsa*3 for each ni0: xx, yy, xy). Old content is freed and replaced. Can be NULL.
   @param[out] pi0sum Sum of subaperture intensity. Old content is freed and replaced. Can be NULL.
   @param[out] pi0sumsum Sum of all subaperture intensity for each ni0. Old content is freed and replaced. Can be NULL.
   @param[in] i0s Subaperture intensities (nsa*ni0).
   @param[in] gxs Subaperture intensity gradients along x (radial). Can be NULL.
   @param[in] gys Subaperture intensity gradients along y (azimuthal). Can be NULL.
   @param[in] det The detector: quantum efficiency, background (levels and
   images), read out noise, pixel size, and pixel rotation (srot) of the subapertures.
   @param[in] radgx Leave gradients at radial direction.
   @param[in] mtchcr Constraint. -1: auto. See mtch() for other values.
   @param[in] sigratio Scale signal level to increase NEA. 0 is treated as 1.
*/
void mtch_cell(dcell** pmtche, dcell** psanea, dmat** pi0sum, dmat** pi0sumsum, const dcell* i0s, const dcell* gxs,
	const dcell* gys, const shwfs_det_t *det, int radgx, int mtchcr, real sigratio){
	if(!det) error("det is required.\n");
	const dmat* qe=det->qe;
	const dcell* bkgrnd2=det->bkgrnd2;
	const dcell* bkgrnd2c=det->bkgrnd2c;
	const real bkgrnd=det->bkgrnd;
	const real bkgrndc=det->bkgrndc;
	const real rne=det->rne;
	const real pixthetax=det->pixthetax;
	const real pixthetay=det->pixthetay;
	const dcell* pixrots=det->srot;
	int ni0=(int)NY(i0s);
	const long nsa=NX(i0s);
	if(psanea){
		dcellfree(*psanea);
		*psanea=dcellnew_same(ni0, 1, nsa, 3);
	}
	if(!sigratio) sigratio=1;
	dmat *i0sum=dcellsum_each(i0s);
	if(pi0sum){
		dfree(*pi0sum);
		*pi0sum=dref(i0sum);
	}

	if(pi0sumsum){
		dfree(*pi0sumsum);
		*pi0sumsum=dnew(ni0, 1);
	}

	const long npix=PN(i0s, 0, 0);
	if(pmtche){
		dcellfree(*pmtche);
		*pmtche=dcellnew_same(nsa, ni0, 3, npix);
	}
	real sigratior=1./sigratio;
	for(int ii0=0; ii0<ni0; ii0++){
		real i0sumsum=0;
		int ncrdisable=0;
		dmat* nea2=0;
		for(long isa=0; isa<nsa; isa++){
			real pixrot=pixrots?P(PR(pixrots, ii0, 0), isa):0;//pixel rotation
			int cr=mtchcr;
			if(cr==MTCHCR_AUTO){
				long fwhm=dfwhm_gauss(P(i0s, isa, ii0));
				if(fwhm>4){
					cr=MTCHCR_BOTH;
				} else{
					cr=MTCHCR_NONE;
					ncrdisable++;
				}
			}
			dmat* bkgrnd2i=bkgrnd2?PR(bkgrnd2, isa, ii0):NULL;
			dmat* bkgrnd2ci=bkgrnd2c?PR(bkgrnd2c, isa, ii0):NULL;

			mtch(pmtche?&P(*pmtche, isa, ii0):NULL, &nea2, P(i0s, isa, ii0),
				gxs?P(gxs, isa, ii0):0, gys?P(gys, isa, ii0):0, qe,
				bkgrnd2i, bkgrnd2ci, bkgrnd, bkgrndc, rne, pixthetax, pixthetay,
				pixrot, radgx, cr);
			if(fabs(sigratio-1)>1e-5){
				if(1){//new simplified scaling
					dcellscale(nea2, 1./sigratio);
				}else{
					dscale(P(i0s, isa, ii0), sigratio);
					if(gxs) dscale(P(gxs, isa, ii0), sigratio);
					if(gys) dscale(P(gys, isa, ii0), sigratio);
					mtch(NULL, &nea2, P(i0s, isa, ii0),
						gxs?P(gxs, isa, ii0):0, gys?P(gys, isa, ii0):0,
						qe, bkgrnd2i, bkgrnd2ci, bkgrnd, bkgrndc, rne, pixthetax, pixthetay,
						pixrot, radgx, cr);
					dscale(P(i0s, isa, ii0), sigratior);
					if(gxs) dscale(P(gxs, isa, ii0), sigratior);
					if(gys) dscale(P(gys, isa, ii0), sigratior);
				}
			}

			i0sumsum+=P(i0sum, isa, ii0);
			if(psanea){
				P(P(*psanea, ii0), isa, 0)=P(nea2, 0);
				P(P(*psanea, ii0), isa, 1)=P(nea2, 3);
				P(P(*psanea, ii0), isa, 2)=P(nea2, 1);
			}
		}/*isa  */
		dfree(nea2);

		if(mtchcr==MTCHCR_AUTO){
			info("Mtched filter contraint are disabled for %d subaps out of %ld.\n", ncrdisable, nsa);
		}
		if(pi0sumsum){
			P(*pi0sumsum, ii0)=i0sumsum;
		}
	}/*ii0 */
	dfree(i0sum);
}
