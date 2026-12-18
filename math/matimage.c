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
#include <float.h>
#include "mathdef.h"
#include "defs.h"/*Defines T, X, etc */
/**
   \file matimage.c
   Image and geometry operations: shapes, rotation, embedding, centroid and peak finding, Gaussian fitting, encircled energy.
*/
/**
   Generate a new gray pixel map based on bilinear influence functions used in
   mkw.  It creates slightly larger map than an filled circle to account for the
   sampling effect.  The Center and Radius cx,cy,r are in unit of meter, The
   sampling dx,dy specify spacing of the points in meter along x or y dimension.
   Each full point received value of 'val'

   @param[in,out] A The map to accumulate into.
   @param[in] cx Center x coordinate (m).
   @param[in] cy Center y coordinate (m).
   @param[in] dx Sampling along x (m).
   @param[in] dy Sampling along y (m).
   @param[in] r Radius (m).
   @param[in] val Value of fully covered points.
   @return 0 if succeeded, -1 if input is invalid.
*/
int X(circle)(X(mat)* A, R cx, R cy, R dx, R dy, R r, T val){
	if(!check_mat(A)||r<0){
		warning("Input is not valid\n");
		return -1;
	}
	const int nres=10;
	const R res=(R)(2./nres);
	const R res2=(R)(res*res);
	R resm=(R)((nres-1)*0.5);
	R r2=r*r;
	const R dmax=MAX(fabs(dx), fabs(dy));//margins below are in unit of pixel
	R r2l=r>1.5*dmax?((r-1.5*dmax)*(r-1.5*dmax)):0;
	R r2u=(r+2.5*dmax)*(r+2.5*dmax);
	for(int iy=0; iy<A->ny; iy++){
		R r2y=(iy*dy-cy)*(iy*dy-cy);
		for(int ix=0; ix<A->nx; ix++){
			R r2r=(ix*dx-cx)*(ix*dx-cx)+r2y;
			T val2=0;
			if(r2r<r2l){
				val2=val;
			} else if(r2r<r2u){
				T tot=0.;
				for(int jy=0; jy<nres; jy++){
					R iiy=iy+(jy-resm)*res;
					R rr2y=(iiy*dy-cy)*(iiy*dy-cy);
					R wty=1.-fabs(iy-iiy);//takes into account bilinear influence function
OMP_SIMD()
					for(int jx=0; jx<nres; jx++){
						R iix=ix+(jx-resm)*res;
						R rr2r=(iix*dx-cx)*(iix*dx-cx)+rr2y;
						R wtx=1.-fabs(ix-iix);
						if(rr2r<r2){
							tot+=res2*wty*wtx;
						}
					}
				}
				val2=tot*val;
			}
			P(A, ix, iy)+=val2;
		}
	}
	return 0;
}
/**
   Generate a new gray pixel map based on bilinear influence functions used in
   mkw.  It creates slightly larger map than an filled rectangle to account for
   the sampling effect. The rectangle is rotated by theta. The center and half
   width cx,cy,rx,ry are in unit of pixel. Each full point received value of
   'val', which is added to A.

   @param[in,out] A The map to accumulate into.
   @param[in] cx Center x coordinate (pixel).
   @param[in] cy Center y coordinate (pixel).
   @param[in] rx Half width along x before rotation (pixel).
   @param[in] ry Half width along y before rotation (pixel).
   @param[in] theta Rotation angle (radian).
   @param[in] val Value of fully covered points.
   @return 0 if succeeded, -1 if input is invalid.
*/
int X(rectangle)(X(mat) *A, R cx, R cy, R rx, R ry, R theta, T val){
	if(!check_mat(A)||rx<0||ry<0){
		warning("Input is not valid\n");
		return -1;
	}
	const int nres=12;//super-resolution. Even and not a multiple of 4 so that no sub-sample falls on integer or half-integer offsets.
	const R res=(R)(2./nres);
	const R res2=(R)(res*res);
	const R cnt=cos(theta);
	const R snt=sin(theta);
	
	//The bilinear influence function has support [-1,1]x[-1,1] in pixel
	//coordinate, which extends by up to ext along the rotated axes.
	const R ext=fabs(cnt)+fabs(snt);
	R resm=(R)((nres-1)*0.5);
	for(int iy=0; iy<A->ny; iy++){
		for(int ix=0; ix<A->nx; ix++){
			R xi0=ix-cx;
			R yi0=iy-cy;
			R xi=xi0*cnt+yi0*snt;
			R yi=-xi0*snt+yi0*cnt;
			T val2=0;
			if(fabs(xi)<=rx-ext&&fabs(yi)<=ry-ext){//support completely inside
				val2=val;				
			} else if(fabs(xi)<rx+ext&&fabs(yi)<ry+ext){//partially inside
				T tot=0.;
				for(int jy=0; jy<nres; jy++){
					OMP_SIMD()
					for(int jx=0; jx<nres; jx++){
						R xj0=ix+(jx-resm)*res-cx;
						R yj0=iy+(jy-resm)*res-cy;
						R xj=xj0*cnt+yj0*snt;
						R yj=-xj0*snt+yj0*cnt;
						R wtx=1.-fabs(xi0-xj0);
						R wty=1.-fabs(yi0-yj0);

						if(fabs(xj)<rx && fabs(yj)<ry){
							tot+=res2*wty*wtx;
						}
					}
				}
				val2=tot*val;
			}
			P(A, ix, iy)+=val2;
		}
	}
	return 0;
}
/**
   rotate the column vectors CCW, equivalent as rotate coordinate theta CW.
   A is nx2 while A(:,0) is x, A(:,1) is y.

   @param[in,out] A The nx2 matrix of vectors, rotated in place.
   @param[in] theta The rotation angle (radian).
*/
void X(rotvec)(X(mat)* A, const R theta){
	if(!check_mat(A)||A->ny!=2){
		warning("A is not valid");
		return;
	}
	const R ctheta=cos(theta);
	const R stheta=sin(theta);
	OMP_SIMD()
	for(long i=0; i<A->nx; i++){
		T tmp=P(A, i, 0)*ctheta-P(A, i, 1)*stheta;
		P(A, i, 1)=P(A, i, 0)*stheta+P(A, i, 1)*ctheta;
		P(A, i, 0)=tmp;
	}
}
/**
   rotate the row vectors CCW. same as rotate coordinate theta CW.
   A is 2xn A(0, :) is x, A(1, :) is y.

   @param[in,out] A The 2xn matrix of vectors, rotated in place.
   @param[in] theta The rotation angle (radian).
*/
void X(rotvect)(X(mat)* A, const R theta){
	if(!check_mat(A)||A->nx!=2){
		warning("A has wrong dimension. Canceled.\n");
		return;
	}
	const R ctheta=cos(theta);
	const R stheta=sin(theta);
	OMP_SIMD()
	for(long i=0; i<A->ny; i++){
		T tmp=P(A, 0, i)*ctheta-P(A, 1, i)*stheta;
		P(A, 1, i)=P(A, 0, i)*stheta+P(A, 1, i)*ctheta;
		P(A, 0, i)=tmp;
	}
}
/**
   rotate a 2x2 covariance matrix A by theta CCW
   (coordinate rotate -theta CCW) or from ra to xy
   coordinate.  R*A*R';

   @param[in,out] B0 The 2x2 output matrix. Allocated if NULL. Overwritten.
   @param[in] A The 2x2 input matrix.
   @param[in] theta The rotation angle (radian).
*/
void X(rotcov)(X(mat)** B0, const X(mat)* A, R theta){
	if(!check_mat(A)||!check(A->nx==2&&A->ny==2)){
		warning("A has wrong dimension\n");
		return;
	}
	if(X(init)(B0, 2, 2)) return;
	X(mat)* B=*B0;
	const T ctheta=cos(theta);
	const T stheta=sin(theta);
	X(mat)* tmp=X(new)(2, 2);
	/*first apply left R */
	P(tmp, 0, 0)=ctheta*P(A, 0, 0)-stheta*P(A, 1, 0);
	P(tmp, 0, 1)=ctheta*P(A, 0, 1)-stheta*P(A, 1, 1);
	P(tmp, 1, 0)=stheta*P(A, 0, 0)+ctheta*P(A, 1, 0);
	P(tmp, 1, 1)=stheta*P(A, 0, 1)+ctheta*P(A, 1, 1);
	/*then apply right R' */

	P(B, 0, 0)=ctheta*P(tmp, 0, 0)-stheta*P(tmp, 0, 1);
	P(B, 0, 1)=stheta*P(tmp, 0, 0)+ctheta*P(tmp, 0, 1);
	P(B, 1, 0)=ctheta*P(tmp, 1, 0)-stheta*P(tmp, 1, 1);
	P(B, 1, 1)=stheta*P(tmp, 1, 0)+ctheta*P(tmp, 1, 1);
	X(free)(tmp);
}
/**
   Compute the 2D cross-correlation of A and B, out(offx,offy)=sum(A(x,y)*B(x-offx,y-offy)), with zero
   offset at the center of out.

   @param[in,out] pout The correlation output with odd dimensions. Allocated as (2nx-1)x(2ny-1) if NULL. Overwritten.
   @param[in] A The first matrix.
   @param[in] B The second matrix. Must match A in size.
*/
void X(corr)(X(mat)** pout, const X(mat)* A, const X(mat)* B){
	if(!check_match(A, B)){
		warning("Empty matrix or mismatch\n");
		return;
	}
	if(!*pout){
		*pout=X(new)(A->nx*2-1, A->ny*2-1);
	} else{
		if(((*pout)->nx&1)!=1||((*pout)->ny&1)!=1){
			error("output dimension shall be odd\n");
			return;
		}
	}
	X(mat)* out=*pout;
	const long offx2=(out->nx-1)>>1;
	const long offy2=(out->ny-1)>>1;

	for(long offy=-offy2; offy<=offy2; offy++){
		long sy1, nny;
#define SHIFT_PEX(sy1, nny, ny, offy) if(offy>0){sy1=offy; nny=ny;}else{sy1=0;nny=ny+offy;}
		SHIFT_PEX(sy1, nny, A->ny, offy);
		for(long offx=-offx2; offx<=offx2; offx++){
			long sx1, nnx;
			SHIFT_PEX(sx1, nnx, A->nx, offx);
			T tmp=0;
			for(long iy1=sy1; iy1<nny; iy1++){
				OMP_SIMD_R(reduction(+:tmp))
				for(long ix1=sx1; ix1<nnx; ix1++){
					tmp+=P(A, ix1, iy1)*P(B, ix1-offx, iy1-offy);
				}
			}
			P(out, offx+offx2, offy+offy2)=tmp;
		}
	}
}
/**
   Compute the parabolic fit center using 3x3 points around the peak.

   @param[out] grad The peak location (x, y) relative to the center of corr (pixel).
   @param[in] corr The correlation map.
*/
void X(parabolic_peak_3x3)(R grad[2], const X(mat)* corr){
	R valmax=0;
	int jy=0, jx=0;
	//Find Peak location (jx, jy)
	for(int iy=1; iy<corr->ny-1; iy++){
		for(int ix=1; ix<corr->nx-1; ix++){
			if(REAL(P(corr, ix, iy))>valmax){
				jy=iy; jx=ix;
				valmax=REAL(P(corr, ix, iy));
			}
		}
	}
	if(!jx||!jy){//no positive peak (e.g., no flux) or corr is smaller than 3x3
		grad[0]=0; grad[1]=0;
		return;
	}
	//Calculate 1d sum of 3 row/columns.
	R vx[3], vy[3];
	for(long iy=0; iy<3; iy++){
		vy[iy]=0; vx[iy]=0;
		for(long ix=0; ix<3; ix++){
			vy[iy]+=REAL(P(corr, ix+jx-1, iy+jy-1));
			vx[iy]+=REAL(P(corr, iy+jx-1, ix+jy-1));
		}
	}
	//Parabolic fit.
	R px[2], py[2];
	px[0]=(vx[0]+vx[2])*0.5-vx[1];
	py[0]=(vy[0]+vy[2])*0.5-vy[1];
	px[1]=(vx[2]-vx[0])*0.5;
	py[1]=(vy[2]-vy[0])*0.5;
	//Center
	grad[0]=px[0]==0?0:(-px[1]/(2*px[0])+jx-(corr->nx-1)*0.5);
	grad[1]=py[0]==0?0:(-py[1]/(2*py[0])+jy-(corr->ny-1)*0.5);
}
/**
   Compute thresholded center of gravity. The threshold
   is absolute value. bkgrnd is removed from i0 when
   computing cog.  offset is the offset of the reference
   point (cog=0) from the physical center.
   all length are given in terms of pixel. grad is set to 0 if
   the sum is not above thres.

   The moments are taken about the physical center, so that when flux replaces
   the sum of the included pixels, the result is only scaled by sum/flux and
   no offset is introduced by pixels excluded by the threshold or mask.

   @param[out] grad The computed CoG (x, y) (pixel).
   @param[in] im The image.
   @param[in] offsetx Offset of the reference point along x (pixel).
   @param[in] offsety Offset of the reference point along y (pixel).
   @param[in] thres The absolute threshold applied to the background removed image. Ignored if mask is set.
   @param[in] bkgrnd The background to remove from each pixel.
   @param[in] flux If nonzero, used instead of the sum of the image as the denominator to linearize CoG.
   @param[in] mask Optional weighting mask. Can be NULL.
   @return The sum of the included (thresholded or masked) pixels after background removal.
*/
R X(cog)(R grad[2], const X(mat)* im, R offsetx, R offsety, R thres, R bkgrnd, R flux, const X(mat) *mask){
	R sum=0, sumx=0, sumy=0;
	R iI;
	const R cx=(R)(im->nx-1)*0.5;
	const R cy=(R)(im->ny-1)*0.5;
	if(mask){
		if(thres){
			thres=0;
			warning_once("X(cog): threshold is ignored when mask is given\n");
		}
		for(long iy=0; iy<im->ny; iy++){
			OMP_SIMD_R(reduction(+:sum, sumx, sumy))
			for(long ix=0; ix<im->nx; ix++){
				iI=(REAL(P(im, ix, iy))-bkgrnd)*REAL(P(mask, ix, iy));
				sum+=iI;
				sumx+=iI*(ix-cx);
				sumy+=iI*(iy-cy);
			}
		}
	}else{
		for(long iy=0; iy<im->ny; iy++){
			OMP_SIMD_R(reduction(+:sum, sumx, sumy))
			for(long ix=0; ix<im->nx; ix++){
				iI=REAL(P(im, ix, iy))-bkgrnd;
				if(iI>thres){
					sum+=iI;
					sumx+=iI*(ix-cx);
					sumy+=iI*(iy-cy);
				}
			}
		}
	}
	const R sum0=sum;
	if(flux){//linerize CoG by overriding sum
		sum=flux;
	}
	if(sum>thres){
		grad[0]=sumx/sum-offsetx;
		grad[1]=sumy/sum-offsety;
	} else{
		grad[0]=0;
		grad[1]=0;
	}
	return sum0;
}
/**
   Shift the image in A by a (sub)pixel amount using fft. The shift is
   circular.

   @param[in,out] A The image, shifted in place.
   @param[in] sx Shift along x (pixel).
   @param[in] sy Shift along y (pixel).
*/
void X(shift_fft)(X(mat)* A, R sx, R sy){
	if(!A) return;
	XC(mat)* B=XC(new)(A->nx, A->ny);
#ifdef COMP_COMPLEX
	XC(cp)(&B, A);
#else
	XC(cp_real)(&B, A);
#endif
	R scale=1./(A->nx*A->ny);
	XC(fftshift)(B);
	XC(fft2)(B, -1);
	XC(tilt)(B, sx, sy, 0);
	XC(fft2)(B, 1);
	XC(fftshift)(B);
	XC(scale)(B, scale);
#ifdef COMP_COMPLEX
	XC(cp)(&A, B);
#else
	XC(real_to)(&A, 0, B, 1);
#endif
	XC(free)(B);
}
/**
   Shift the image in A to center on physical
   center+[offsetx,offsety] using cog and fft.

   @param[in,out] A The image, shifted in place.
   @param[in] offsetx Target offset along x (pixel).
   @param[in] offsety Target offset along y (pixel).
*/
void X(shift2center)(X(mat)* A, R offsetx, R offsety){
	R grad[2];
	R Amax=X(max)(A);
	X(cog)(grad, A, offsetx, offsety, Amax*0.1, Amax*0.2, 0, NULL);
	if(fabs(grad[0])>0.1||fabs(grad[1])>0.1){
		X(shift_fft)(A, -grad[0], -grad[1]);
	}
}
/**
   Blend B into center of A with width of overlap. The center
   (size is B->nx-overlap, B->ny-overlap) of A is replaced by
   center of B. The overlapping area is blended.

   @param[in,out] A The destination matrix.
   @param[in] B The matrix to blend in. Not modified.
   @param[in] overlap Width of the overlapping area (pixel). Less than 2 replaces without blending.
*/
void X(blend)(X(mat)* restrict A, X(mat)* restrict B, int overlap){
	const long ninx=B->nx;
	const long niny=B->ny;
	const long noutx=A->nx;
	const long nouty=A->ny;
	const long skipx=(noutx-ninx)/2;
	const long skipy=(nouty-niny)/2;
	long ixstart=0, ixlen=ninx;
	long iystart=0, iylen=niny;

	if(skipx<0){
		ixstart=-skipx;
		ixlen+=2*skipx;
	}
	if(skipy<0){
		iystart=-skipy;
		iylen+=2*skipy;
	}
	X(mat)* pA=A;
	X(mat)* pB=B;
	R wty, wtx;
	if(overlap<2) overlap=0;//no blending: the weights are (overlap-1) based
	for(long iy=0; iy<iylen; iy++){
		T* restrict outi=&P(pA, ixstart+skipx, iystart+skipy+iy);
		T* restrict ini=&P(pB, ixstart, iystart+iy);
		if(iy<overlap){
			wty=(R)iy/(R)(overlap-1);
		} else if(iylen-iy-1<overlap){
			wty=(R)(iylen-iy-1)/(R)(overlap-1);
		} else{
			wty=1;
		}
		OMP_SIMD()
		for(long ix=0; ix<ixlen; ix++){
			if(ix<overlap){
				wtx=(R)ix/(R)(overlap-1);
			} else if(ixlen-ix-1<overlap){
				wtx=(R)(ixlen-ix-1)/(R)(overlap-1);
			} else{
				wtx=1;
			}
			outi[ix]=outi[ix]*(1-wtx*wty)+ini[ix]*wtx*wty;
		}
	}
}
#define EMBED_OP(out, in, theta, OPin)\
const long ninx=in->nx;\
const long niny=in->ny;\
const long noutx=out->nx;\
const long nouty=out->ny;\
const long ninx2=ninx/2;\
const long noutx2=noutx/2;\
const long niny2=niny/2;\
const long nouty2=nouty/2;\
X(zero)(out);\
if(theta==0){/*no rotation.*/ \
	long skipx, ixstart, ixend, skipy, iystart, iyend;\
	skipx=noutx2-ninx2;/*skip in output array*/\
	if(ninx>noutx){/*reduce*/\
		ixstart=-skipx;/*start in intput array*/\
		ixend=ixstart+noutx;/*ninx+skipx;*/\
	} else{\
		ixstart=0, ixend=ninx;\
	}\
	skipy=nouty2-niny2;\
	if(niny>nouty){\
		iystart=-skipy;\
		iyend=iystart+nouty;\
	} else{\
		iystart=0, iyend=niny;\
	}\
	for(long iy=iystart; iy<iyend; iy++){\
		for(long ix=ixstart; ix<ixend; ix++){\
			P(out, ix+skipx, iy+skipy)=OPin(P(in, ix, iy));\
		}\
	}\
} else{\
	const R ctheta=cos(theta);\
	const R stheta=sin(theta);\
	long ix2, iy2;\
	for(long iy=0; iy<nouty; iy++){\
		R y=(R)(iy-nouty2);\
		for(long ix=0; ix<noutx; ix++){\
			R x=(R)(ix-noutx2);\
			R x2=x*ctheta+y*stheta+ninx2;\
			R y2=-x*stheta+y*ctheta+niny2;\
			if(x2>=0&&x2<=ninx-1&&y2>=0&&y2<=niny-1){\
				ix2=ifloor(x2);\
				iy2=ifloor(y2);\
				x2=x2-ix2;\
				y2=y2-iy2;\
				P(out, ix, iy)=OPin(\
					+P(in, ix2, iy2)*((1.-x2)*(1.-y2))\
						+(x2>0?(P(in, ix2+1, iy2)*(x2*(1.-y2))):0)\
					+(y2>0?(P(in, ix2, iy2+1)*((1.-x2)*y2)\
						+(x2>0?P(in, ix2+1, iy2+1)*(x2*y2):0)):0));\
			}\
		}\
	}\
}
/**
   Embed a ninx*niny matrix in into out with optional rotation by theta CCW
   (output points are rotated by theta -CCW) around the fft center. Used to rotate the PSF
   from x-y to radial-azimuthal coordinate in radial format CCD. out may be bigger
   or smaller than in.

   @param[out] out The output matrix. Zeroed first.
   @param[in] in The input matrix.
   @param[in] theta The rotation angle (radian).
*/
void X(embed)(X(mat)* restrict out, const X(mat)* restrict in, const R theta){
	EMBED_OP(out, in, theta, );
}
/**
   Embed a real ninx*niny matrix in into out with optional rotation by -theta CCW
   (coordinate rotate theta CCW) around the fft center. Used to rotate the PSF
   from x-y to radial-azimuthal coordinate in radial format CCD. out may be bigger or smaller than in.

   @param[out] out The output matrix. Zeroed first.
   @param[in] in The real input matrix.
   @param[in] theta The rotation angle (radian).
*/
void X(embedd)(X(mat)* restrict out, const XR(mat)* restrict in, const R theta){
	EMBED_OP(out, in, theta, )
}
/**
   Calculate number of pixels having values larger than or equal to half of
   maximum and convert to diameter.

   For more accurate calculation of Gaussian beams, use the 2*sqrt(2*log(2))*X(gauss_sigma).

   @param[in] A The image.
   @return The FWHM diameter (pixel), or 0 if A is NULL.
*/
R X(fwhm)(X(mat)* A){
	if(!A) return 0;
	R hm=0.5*X(max)(A);
	long n=0;
	OMP_SIMD_R(reduction(+:n))
	for(long ix=0; ix<A->nx*A->ny; ix++){
		if(REAL(P(A, ix))>=hm){
			n++;
		}
	}
	return sqrt(n*4/M_PI);
}
/**
   Fit a 2D Gaussian function by computing the first and second moments of A. All outputs are set to 0
   if the sum of A is 0.

   @param[out] mr Equivalent sigma, (det(C))^(1/4) where C is the second moment matrix (pixel). Can be NULL.
   @param[out] ma Sigma along the major axis (pixel). Can be NULL.
   @param[out] mb Sigma along the minor axis (pixel). Can be NULL.
   @param[out] angle Angle of the major axis (radian). Can be NULL.
   @param[out] amp Peak amplitude of the fitted Gaussian. Can be NULL, but is required if img is set.
   @param[in,out] img Returns the fitted Gaussian image. Allocated if NULL. Can be NULL to skip.
   @param[in] A The irradiance (intensity).
   @param[in] thres The threshold relative to peak for computing the second moments.
*/
void X(gauss_fit)(R* mr, R* ma, R* mb, R* angle, R* amp, X(mat)**img, const X(mat)*A, R thres){
	long ny=NY(A);
	long nx=NX(A);

	R sum=0, sumx=0, sumy=0, Amax=0;
	for(long iy=0; iy<ny; iy++){
		for(long ix=0; ix<nx; ix++){
			R Ai=REAL(P(A, ix, iy));
			sum+=Ai;
			sumx+=Ai*ix;
			sumy+=Ai*iy;
			if(Amax<Ai) Amax=Ai;
		}
	}
	if(!sum){
		if(mr) *mr=0;
		if(ma) *ma=0;
		if(mb) *mb=0;
		if(angle) *angle=0;
		if(amp) *amp=0;
		return;
	}
	thres*=Amax;
	sumx/=sum;
	sumy/=sum;
	R sumx2=0, sumy2=0, sumxy=0;
	for(long iy=0; iy<ny; iy++){
		R y=(R)iy-sumy;
		OMP_SIMD_R(reduction(+:sumx2, sumy2, sumxy))
		for(long ix=0; ix<nx; ix++){
			R x=(R)ix-sumx;
			R Ai=REAL(P(A, ix, iy));
			if (Ai>thres){
				sumx2+=Ai*x*x;
				sumy2+=Ai*y*y;
				sumxy+=Ai*x*y;
			}
		}
	}
	sumx2/=sum;
	sumy2/=sum;
	sumxy/=sum;
	R tmp=sqrt((sumx2-sumy2)*(sumx2-sumy2)+4*(sumxy*sumxy));
	//equivalent radius with same area is sqrt(ma*mb)
	const R det=sumx2*sumy2-sumxy*sumxy;
	if(mr) *mr=pow(det, 0.25);
	if(ma) *ma=sqrt(0.5*(sumx2+sumy2+tmp));
	if(mb) *mb=sqrt(0.5*(sumx2+sumy2-tmp));
	if(angle) *angle=0.5*atan2(2*sumxy,(sumx2-sumy2));
	const R amp0=sum/(2.*M_PI*sqrt(det));
	if(amp) *amp=amp0;
	if(img){
		if(X(init)(img, nx, ny)) return;
		// inverse covariance
        R inv00 =  sumy2 / det;
        R inv11 =  sumx2 / det;
        R inv01 = -sumxy / det;

        for(long iy=0; iy<ny; iy++){
            R y = (iy - sumy);
            for(long ix=0; ix<nx; ix++){
                R x = (ix - sumx);
                R Q = inv00*x*x + 2*inv01*x*y + inv11*y*y;
                P(*img, ix, iy) = amp0 * exp(-0.5 * Q);
            }
        }

	}
}
/**
   Determine the sigma_r of 2d gauss function using X(gauss_fit).

   @param[in] A The image.
   @param[in] thres The threshold relative to peak.
   @return The equivalent sigma (pixel).
*/
R X(gauss_sigma)(const X(mat)*A, R thres){
	R mr;
	X(gauss_fit)(&mr, 0, 0, 0, 0, NULL, A, thres);
	return mr;
}
/**
   Use gauss fit to compute fwhm.

   @param[in] A The image.
   @return The FWHM (pixel) as 2*sqrt(2*log(2)) times the equivalent sigma.
*/
R X(fwhm_gauss)(const X(mat)* A){
	return X(gauss_sigma)(A, 0.01)*2*1.17741;
}
#ifndef COMP_COMPLEX
struct enc_t{
	X(mat)* enc; /**<Output*/
	const X(mat)* dvec;/**<Radius wanted*/
	X(mat)* phat; /**<processed image.*/
	int type;
};
/**
   Thread worker for X(enc). Computes the result for a range of entries of dvec.

   @param[in,out] pdata The thread data with range of dvec indices and struct enc_t, whose enc is accumulated into.
   @return Always NULL.
*/
static void* X(enc_thread)(thread_t* pdata){
	struct enc_t* data=(struct enc_t*)pdata->data;
	const X(mat)* dvec=data->dvec;
	X(mat)* restrict enc=data->enc;
	const X(mat)* restrict ppsf=data->phat;
	int type=data->type;
	const R* restrict dr=P(dvec);
	const long ncomp2=data->phat->nx;
	const long ncomp=ncomp2/2;
	const R dk=1./ncomp2;
	const R pi2=2*M_PI;
	if(type==0 || type==2){
		X(mat)* ksinc=X(new)(PN(dvec), ncomp2);
		/*Cache the data. */
		for(long iy=0; iy<ncomp2; iy++){
			R ky=(iy<ncomp?iy:iy-ncomp2)*dk;
			OMP_SIMD()
			for(long ir=pdata->start; ir<pdata->end; ir++){
				P(ksinc, ir, iy)=sinc(ky*dr[ir])*dr[ir];
			}
		}
		for(long iy=0; iy<ppsf->ny; iy++){//ny is 1 for slit
			for(long ix=0; ix<ncomp2; ix++){
				OMP_SIMD()
				for(long ir=pdata->start; ir<pdata->end; ir++){
					R s=type==2?P(ksinc, ir, ix):P(ksinc, ir, iy)*P(ksinc, ir, ix);
					P(enc, ir)+=s*P(ppsf, ix, iy);
				}
			}
		}
		X(free)(ksinc);
	} else{
		for(long iy=0; iy<ncomp2; iy++){
			R ky=(iy<ncomp?iy:iy-ncomp2)*dk;
			for(long ix=0; ix<ncomp2; ix++){
				R kx=(ix<ncomp?ix:ix-ncomp2)*dk;
				switch(type){
				case -1: {/*azimuthal average. dr is radius */
					R k=sqrt(kx*kx+ky*ky);
					//OMP_SIMD()
					for(long ir=pdata->start; ir<pdata->end; ir++){
						R s=j0(k*pi2*dr[ir]);
						P(enc, ir)+=s*P(ppsf, ix, iy);
					}
				} break;
				case 0:/*Ensquared energy in a pixel*/
					break;
				case 1: {/*Encircled energy. dr is diameter */
					R k=sqrt(kx*kx+ky*ky);
					for(long ir=pdata->start; ir<pdata->end; ir++){
						const R r=dr[ir]*0.5;
						const R tmp=k*pi2*r;
						R s=j1(tmp)*r/k;
						if(!ix&&!iy) s=M_PI*r*r;/*special case when k=0. J1(x)/x=1/2 when x=0. */
						P(enc, ir)+=s*P(ppsf, ix, iy);
					}
				} break;
				case 2:/*Enslitted energe in a slit. */
					break;
				default:
					error("Not implemented\n");
					return NULL;
				}
			}
		}
	}
	return NULL;
}
/**
   Compute the enclosed energy or azimuthal average of a.

   The integral of the PSF over an aperture centered on the array center is computed in the Fourier domain as
   sum over k of OTF(k) times the Fourier transform of the aperture: for a square of side d,
   d*sinc(kx*d)*d*sinc(ky*d); for a slit of width d along y, d*sinc(kx*d) with the PSF summed along y first; for a
   circle of diameter d, r*J1(2*pi*k*r)/k with r=d/2; and for the azimuthal average at radius r, J0(2*pi*k*r).
   The PSF is cropped if larger than needed, embedded into an array twice as large to avoid wrapping, and
   fftshifted so that its center is at the origin before the FFT. The entries of dvec are distributed over
   threads.

   @param[in] psf The input array.
   @param[in] dvec The diameter for enclosed energy, or radius for azimuthal average.
   @param[in] type The type. -1: azimuthal average, 0: within a square, 1: within a circle, 2: within a slit.
   @param[in] nthread Number of CPU threads to use. NTHREAD if not positive.
   @return The result for each entry of dvec. Newly allocated; the caller frees it.
*/
X(mat)* X(enc)(const X(mat)* psf, const X(mat)* dvec, int type, int nthread){
	if(type<-1||type>2){
		error("Usage: type= \n-1: azimuthal average, \n0: within a square, \n1: within a circle, \n2: within a slit\n");
		return NULL;
	}
	if(nthread<=0) nthread=NTHREAD;	
	const R xmax=ceil(X(max)(dvec))+1;
	long ncomp=nextfftsize((type>=0?xmax/2:xmax)*2);
	X(mat)* psfy=NULL;
	if(type==2){//the slit is along y and only the profile along x matters. Sum along y first as cropping y loses energy.
		psfy=X(new)(psf->nx, 1);
		for(long iy=0; iy<psf->ny; iy++){
			for(long ix=0; ix<psf->nx; ix++){
				P(psfy, ix)+=P(psf, ix, iy);
			}
		}
		psf=psfy;
	}
	const long ncomp_max=MAX(psf->nx, psf->ny);
	X(mat)* psfc;
	if(ncomp_max>ncomp){//reduce the size of array
		psfc=X(new)(ncomp, type==2?1:ncomp);
		X(embed)(psfc, psf, 0);
		//info("1ncomp=%ld, %ld, nref=%d, %d, %p %p\n", ncomp, ncomp_max, mem_nref(psf->mem), mem_nref(psfc->mem), P(psf), P(psfc));
	} else{
		psfc=X(ref)(psf);
		//info("2ncomp=%ld, %ld, nref=%d\n", ncomp, ncomp_max, mem_nref(psf->mem));
		ncomp=ncomp_max;
	}
	X(free)(psfy);
	long ncomp2=ncomp*2;//to avoid wrapping
	XC(mat)* psf2=XC(new)(ncomp2, type==2?1:ncomp2);
	XC(embedd)(psf2, psfc, 0);
	X(free)(psfc);
	XC(fftshift)(psf2);
	if(type==2){
		XC(fft2partial)(psf2, 0, -1);
	}else{
		XC(fft2)(psf2, -1);
	}
	X(mat)* phat=NULL;
	XC(real_to)(&phat, 0, psf2, (type==2)?(1./ncomp2):(1./ncomp2/ncomp2));
	XC(free)(psf2);
	X(mat)* enc=X(new)(PN(dvec), 1);
	struct enc_t data={enc, dvec, phat, type};
	thread_t* tdata=thread_prep(0, PN(dvec), nthread, X(enc_thread), &data);
	CALL_THREAD(tdata, 0);
	free(tdata);
	X(free)(phat);
	return enc;
}
/**
   Fit 3 points around the peak of a 1-d profile.

   @param[in] corr The 1-d profile.
   @return Peak location (in pixels) relative to the center.
*/
R X(parabolic_peak_1d)(const X(mat)* corr){
	if(corr->nx<3) return 0;
	R valmax=-INFINITY;
	int jx=1;
	for(int ix=1; ix<corr->nx-1; ix++){
		if(P(corr, ix)>valmax){
			jx=ix;
			valmax=P(corr, ix);
		}
	}
	//Parabolic fit.
	R px[2];
	px[0]=(P(corr, jx+1)+P(corr, jx-1))*0.5-P(corr, jx);
	px[1]=(P(corr, jx+1)-P(corr, jx-1))*0.5;
	return px[0]==0?0:(-px[1]/(2*px[0])+jx-(corr->nx-1)*0.5);
}
/**
   First sum along 1 dimension, then fit 3 points around the peak. More robust than X(parabolic_peak_3x3).

   @param[out] grad Peak location along x and y (in pixels) relative to the center.
   @param[in] corr The 2-d correlation.
   @param[in] nbox Size of the central box to use. Use the full array if not positive or too large.
*/
void X(parabolic_peak_sum)(R grad[2], const X(mat)* corr, int nbox){
	const long nx=NX(corr);
	const long ny=NY(corr);
	if(nbox<=0||nbox>nx) nbox=(int)nx;
	if(nbox<=0||nbox>ny) nbox=(int)ny;
	X(mat)* corrx=X(new)(nbox, 1);
	X(mat)* corry=X(new)(nbox, 1);
	const long offx=(nx-nbox)/2;
	const long offy=(ny-nbox)/2;
	for(int iy=0; iy<nbox; iy++){
		for(int ix=0; ix<nbox; ix++){
			P(corrx, ix)+=P(corr, ix+offx, iy+offy);
			P(corry, iy)+=P(corr, ix+offx, iy+offy);
		}
	}
	grad[0]=X(parabolic_peak_1d)(corrx);
	grad[1]=X(parabolic_peak_1d)(corry);
	X(free)(corrx);
	X(free)(corry);
}
#endif //!defined(COMP_COMPLEX)
/**
   Compute the derivative of a periodic image with respect to a shift of the image along direction theta, i.e.,
   d/ds i0(x-s*cos(theta), y-s*sin(theta)) at s=0, which is the negative of the spatial gradient along theta.
   Used as the gradient of the image with respect to the spot position (e.g., for matched filters).

   The image is Fourier transformed (FFTW forward, zero frequency at the corner), multiplied by -i*k where
   k=kx*cos(theta)+ky*sin(theta) is the angular frequency in radian per pixel (indices at and above n/2 are
   negative frequencies), and inverse transformed with 1/(nx*ny) scaling. For real input only the real part
   is returned.

   @param[in] i0 The image, treated as periodic.
   @param[in] theta Direction of the shift (radian). 0 for x, pi/2 for y.
   @return Newly allocated derivative per pixel of shift, the same size as i0; the caller frees it.
*/
X(mat)* X(fft_derivative)(const X(mat)* i0, R theta){
	XC(mat)* otf=0;
#ifdef COMP_COMPLEX
	XC(cp)(&otf, i0);
#else
	XC(cp_real)(&otf, i0);
#endif
	XC(fft2)(otf, -1);
	const R sx=cos(theta)*2.*M_PI/NX(i0);
	const R sy=sin(theta)*2.*M_PI/NY(i0);
	long ny2=NY(i0)/2;
	long nx2=NX(i0)/2;
	for(long iy=0; iy<NY(i0); iy++){
		for(long ix=0; ix<NX(i0); ix++){
			const R k=(ix<nx2?ix:(ix-NX(i0)))*sx+(iy<ny2?iy:(iy-NY(i0)))*sy;
			P(otf, ix, iy)*=(RC)(-I*(RD)k);//-i*k is exact in either precision
		}
	}
	XC(fft2)(otf, 1);
	const R scale=1./(PN(i0));
#ifdef COMP_COMPLEX
	XC(scale)(otf, scale);
	return otf;
#else
	X(mat)* gx=0;
	XC(real_to)(&gx, 0, otf, scale);
	XC(free)(otf);
	return gx;
#endif
}
/**
   Rotate a or multiple 2d array ccw by angle

   @param[in,out] A_ Matrix or cell array of matrices, rotated in place.
   @param[in] theta Rotation angle (radian).
*/
void X(maprot)(anyarray A_, real theta){
	const cell* A=A_.c; 
	if(!A|| !theta) return;
	if(iscell(A)){
		for(int i=0; i<PN(A); i++){
			X(maprot)(P(A,i),theta);
		}
	}else if(ismat(A)){
		X(mat)*Am=X(mat_cast)(A);
		X(mat)*B=X(dup)(Am);
		X(zero)(Am);
		X(embed)(Am, B, theta);
		X(free)(B);
	}else{
		error("Invalid usage\n");
	}
}
