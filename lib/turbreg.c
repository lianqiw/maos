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
#include "turbreg.h"
#include "turbulence.h"
#include "fractal.h"

/**
   Make the inverse turbulence PSD of each layer for invpsd_new(): the von
   Karman PSD of r0*wt^(-3/5) on the FFT grid of xloc->map, scaled by
   1/(nx*ny)^2 for the FFT pair.

   @param[in] xloc The grid of each layer. Its map is created if not yet.
   @param[in] r0 Fried parameter (m) of all the layers.
   @param[in] L0 Outer scale (m).
   @param[in] wt Weight of each layer.
   @return The inverse PSD of each layer, nlayer*1. Newly allocated.
*/
dcell *invpsd_layers(loccell *xloc, real r0, real L0, const dmat *wt){
	const long npsr=PN(xloc);
	if(!wt||PN(wt)!=npsr){
		error("wt should have %ld elements.\n", npsr);
	}
	dcell *invpsd=dcellnew(npsr, 1);
	for(long ips=0; ips<npsr; ips++){
		loc_t *loc=P(xloc, ips);
		if(!loc->map) loc_create_map(loc);
		long nx=loc->map->nx;
		long ny=loc->map->ny;
		real r0i=r0*pow(P(wt, ips), -3./5.);
		P(invpsd, ips)=turbpsd(nx, ny, loc->dx, r0i, L0, 0, -1);
		dscale(P(invpsd, ips), pow((real)(nx*ny), -2));
	}
	return invpsd;
}
/**
   Make the inverse PSD regularization.

   @param[in] xloc The grid of each layer. Kept by pointer; its map and stat are created if not yet.
   @param[in] invpsd The inverse PSD of each layer on the FFT grid of
   xloc->map, e.g., from invpsd_layers(), including any scaling. Referenced, not copied.
   @param[in] square Each xloc is the full square grid of its map (no embedding needed).
   @return The regularization. Free with invpsd_free().
*/
invpsd_t *invpsd_new(loccell *xloc, const dcell *invpsd, int square){
	const long npsr=PN(xloc);
	if(!invpsd||PN(invpsd)!=npsr){
		error("invpsd should have %ld layers.\n", npsr);
	}
	invpsd_t *A=mycalloc(1, invpsd_t);
	A->xloc=xloc;
	A->square=square;
	A->invpsd=(dcell*)cellref(invpsd);
	A->fftxopd=ccellnew(npsr, 1);
	for(long ips=0; ips<npsr; ips++){
		loc_t *loc=P(xloc, ips);
		if(!loc->map) loc_create_map(loc);
		if(!square&&!loc->stat) loc_create_stat(loc);
		const long nx=loc->map->nx, ny=loc->map->ny;
		if(NX(P(invpsd, ips))!=nx||NY(P(invpsd, ips))!=ny){
			error("invpsd of layer %ld is %ldx%ld, but its map is %ldx%ld.\n", ips, NX(P(invpsd, ips)), NY(P(invpsd, ips)), nx, ny);
		}
		if(square&&loc->nloc!=nx*ny){
			error("Layer %ld is not the full square grid of its map.\n", ips);
		}
		P(A->fftxopd, ips)=cnew(nx, ny);
	}
	return A;
}
/**
   Copy of A for another thread: the data is shared and the work arrays are its own.

   @param[in] A The regularization.
   @return The copy. Free with invpsd_free().
*/
invpsd_t *invpsd_dup(const invpsd_t *A){
	if(!A) return NULL;
	return invpsd_new(A->xloc, A->invpsd, A->square);
}
/**
   Free the inverse PSD regularization.

   @param[in] A The regularization. May be NULL.
*/
void invpsd_free(invpsd_t *A){
	if(!A) return;
	dcellfree(A->invpsd);
	ccellfree(A->fftxopd);
	free(A);
}
/**
   Make the fractal regularization.

   @param[in] xloc The grid of each layer. Kept by pointer; its map and stat are created if not yet.
   @param[in] r0 Fried parameter (m) of all the layers. Layer i has r0*wt_i^(-3/5).
   @param[in] L0 Outer scale (m).
   @param[in] wt Weight of each layer. Copied.
   @param[in] scale Scaling of the result.
   @param[in] ninit Size of the initial screen made from the covariance. At least 2.
   @return The regularization. Free with fractal_free().
*/
fractal_t *fractal_new(loccell *xloc, real r0, real L0, const dmat *wt, real scale, long ninit){
	const long npsr=PN(xloc);
	if(!wt||PN(wt)!=npsr){
		error("wt should have %ld elements.\n", npsr);
	}
	if(ninit<2){
		error("ninit=%ld should be at least 2.\n", ninit);
	}
	fractal_t *A=mycalloc(1, fractal_t);
	A->xloc=xloc;
	A->wt=ddup(wt);
	A->r0=r0;
	A->L0=L0;
	A->scale=scale;
	A->ninit=ninit;
	A->xopd=dcellnew(npsr, 1);
	for(long ips=0; ips<npsr; ips++){
		loc_t *loc=P(xloc, ips);
		if(!loc->map) loc_create_map(loc);
		if(!loc->stat) loc_create_stat(loc);
		//The fractal operator needs a square of (ninit-1)*2^k+1 points.
		const long nmax=MAX(loc->map->nx, loc->map->ny);
		long nn=ninit;
		while(nn<nmax) nn=(nn-1)*2+1;
		P(A->xopd, ips)=dnew(nn, nn);
	}
	return A;
}
/**
   Copy of A for another thread: the parameters are the same and the work arrays are its own.

   @param[in] A The regularization.
   @return The copy. Free with fractal_free().
*/
fractal_t *fractal_dup(const fractal_t *A){
	if(!A) return NULL;
	return fractal_new(A->xloc, A->r0, A->L0, A->wt, A->scale, A->ninit);
}
/**
   Free the fractal regularization.

   @param[in] A The regularization. May be NULL.
*/
void fractal_free(fractal_t *A){
	if(!A) return;
	dcellfree(A->xopd);
	dfree(A->wt);
	free(A);
}
/**
   Apply the inverse turbulence PSD to xin in the Fourier domain, scaled by alpha, and add to xout.
   Not thread safe for the same A: A holds the work space. Use invpsd_dup() for each thread.

   @param[in,out] xout The output; accumulated into. Allocated (zero) like xin if NULL.
   @param[in] A The invpsd_t struct. Its fftxopd is used as work space.
   @param[in] xin The input.
   @param[in] alpha Scaling factor.
   @param[in] xb Block index. If -1, do all blocks.
   @param[in] yb Block index. Do nothing if xb != yb, since we apply to diagonal only.
*/
void invpsd_apply(dcell** xout, const void* A, const dcell* xin, real alpha, int xb, int yb){
	if(xb!=yb) return;
	const invpsd_t* extra=(const invpsd_t*)A;
	dcell* invpsd=extra->invpsd;
	ccell* fftxopd=extra->fftxopd;
	int ips1, ips2;
	if(xb<0){/*do all cells */
		ips1=0;
		ips2=(int)(NX(xin)*NY(xin));
	} else{/*do the specified cell */
		ips1=xb;
		ips2=xb+1;
	}
	if(!*xout){
		*xout=dcellnew_like(xin);
	}
	for(int ips=ips1; ips<ips2; ips++){
		if(!P(*xout, ips)) P(*xout, ips)=dnew(NX(P(xin, ips)), NY(P(xin, ips)));
	}
	for(int ips=ips1; ips<ips2; ips++){
		long nx=P(fftxopd, ips)->nx;
		long ny=P(fftxopd, ips)->ny;
		if(extra->square){
			dmat* xini=dref_reshape(P(xin, ips), nx, ny);
			ccp_real(&P(fftxopd, ips), xini);
			dfree(xini);
		} else{
			czero(P(fftxopd, ips));
			cembed_locstat(&P(fftxopd, ips), 0, P(extra->xloc, ips), P(P(xin, ips)), alpha, 0);
		}
		cfft2(P(fftxopd, ips), -1);
		ccwmd(P(fftxopd, ips), P(invpsd, ips));
		cfft2(P(fftxopd, ips), 1);
		if(extra->square){
			dmat* xouti=NULL;
			xouti=dref_reshape(P(*xout, ips), nx, ny);
			creal_to(&xouti, 1, P(fftxopd, ips), alpha);
			dfree(xouti);
		} else{
			cembed_locstat(&P(fftxopd, ips), 1, P(extra->xloc, ips), P(P(*xout, ips)), 1, 1);
		}
	}
}

/**
   Apply the fractal regularization to xin, scaled by alpha, and add to xout.
   Not thread safe for the same A: A holds the work space. Use fractal_dup() for each thread.

   @param[in,out] xout The output; accumulated into. Allocated (zero) like xin if NULL.
   @param[in] A The fractal_t struct. Its xopd is used as work space.
   @param[in] xin The input.
   @param[in] alpha Scaling factor.
   @param[in] xb Block index. If -1, do all blocks.
   @param[in] yb Block index. Do nothing if xb != yb, since we apply to diagonal only.
*/
void fractal_apply(dcell** xout, const void* A, const dcell* xin, real alpha, int xb, int yb){
	if(xb!=yb) return;
	const fractal_t* extra=(const fractal_t*)A;
	int ips1, ips2;
	if(xb<0){/*do all cells */
		ips1=0;
		ips2=(int)(NX(xin)*NY(xin));
	} else{/*do the specified cell */
		ips1=xb;
		ips2=xb+1;
	}
	if(!*xout){
		*xout=dcellnew_like(xin);
	}
	for(int ips=ips1; ips<ips2; ips++){
		if(!P(*xout, ips)) P(*xout, ips)=dnew(NX(P(xin, ips)), NY(P(xin, ips)));
	}
	for(int ips=ips1; ips<ips2; ips++){
		dzero(P(extra->xopd, ips));
		real r0i=extra->r0*pow(P(extra->wt, ips), -3./5.);
		dembed_locstat(&P(extra->xopd, ips), 0, P(extra->xloc, ips), P(P(xin, ips)),
			alpha*extra->scale, 0);
		fractal_inv(P(extra->xopd, ips),
			P(extra->xloc, ips)->dx, r0i, extra->L0, extra->ninit);
		fractal_inv_trans(P(extra->xopd, ips),
			P(extra->xloc, ips)->dx, r0i, extra->L0, extra->ninit);
		dembed_locstat(&P(extra->xopd, ips), 1, P(extra->xloc, ips), P(P(*xout, ips)), 1, 1);
	}
}
