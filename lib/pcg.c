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
#include "pcg.h"

/**
   solve A*x=b using (preconditioned) conjugate gradient method

   A is a symmetric positive definite (SPD) matrix (possibly sparse plus low
   rank terms) that is only accessed through Amul. The input x is the first
   guess if it is not NULL and warm==1.

   Standard PCG iteration: r=b-A*x, z=M^-1*r, p=z; then for each step
   ak=(r'z)/(p'Ap), x+=ak*p, r-=ak*Ap, z=M^-1*r, bk=(r'z)_new/(r'z)_old,
   p=z+bk*p. The residual r is recomputed from scratch every 500 iterations
   (restart) to limit round off accumulation. The iteration stops early when
   r'z drops below the machine precision times its initial value (converged to
   round off; iterating further diverges) or when ak is not finite (zero right
   hand side).

   @param[in,out] px The output vector. Input for warm restart. Allocated if NULL.
   @param[in] Amul The function that applies y=y+A*x*alpha: (*Amul)(&y,A,x,alpha).
   @param[in] A Contain info about the left hand side matrix A.
   @param[in] Mmul The precond func that applies y=M^-1*x. NULL to disable preconditioning.
   @param[in] M Contains info about preconditioner matrix M.
   @param[in] b The right hand side vector to solve.
   @param[in] warm Use warm restart (use the value contained in px).
   @param[in] maxiter Max number of iterations.
   @return Final residual |b-A*x|/|b|, or 0 if ak is not finite.
*/
real pcg(dcell** px, cgfun_t Amul, const void* A, prefun_t Mmul, const void* M, const dcell* b, int warm, int maxiter){

	dcell* r0=NULL, * x0=NULL, * z0=NULL;
	if(!*px){
		*px=dcellnew_like(b);
	} else if(!warm){
		dcellzero(*px);
	}
	x0=*px;
	real r0z1=0, r0z2, r0zmin=0;
	dcell* p0=NULL;
	dcell* Ap=NULL;
	real ak, bk;
	real r0z0=dcelldot(b, b);/*|b| */
	real res[maxiter+1];
	res[maxiter]=0;
	dbg2("CPU %sCG %d:", M?"P":"", maxiter);

	for(int k=0; k<maxiter; k++){
		if(k%500==0){ /*initial or restart every 500 steps, as on GPU*/
			/*computes r0=b-A*x0 */
			dcellcp(&r0, b);/*r0=b; */
			(*Amul)(&r0, A, x0, -1);/*r0=r0+(-1)*A*x0 */
			if(Mmul){
				(*Mmul)(&z0, M, r0);
			} else{
				z0=r0;
			}
			dcellcp(&p0, z0);
			r0z1=dcelldot(r0, z0);
			if(k==0) r0zmin=r0z1*(sizeof(real)==sizeof(float)?FLT_EPSILON:DBL_EPSILON);
		}
		if(LOG_LEVEL>1){
			if(Mmul){
				res[k]=sqrt(dcelldot(r0, r0)/r0z0);
			} else{
				res[k]=sqrt(r0z1/r0z0);
			}
		}

		dbg2(" %.5f", res[k]);

		if(Ap) dcellzero(Ap);
		(*Amul)(&Ap, A, p0, 1);
		ak=r0z1/dcelldot(p0, Ap);
		if(!isfinite(ak)){//0/0 when b and x0 are zero or after exact convergence
			ak=0;
			goto end;
		}
		dcelladd(&x0, 1, p0, ak);/*x0=x0+ak*p0 */
		dcelladd(&r0, 1, Ap, -ak);/*r0=r0-ak*Ap */
		if(k+1==maxiter){//final residual
			res[maxiter]=sqrt(dcelldot(r0, r0)/r0z0);
			break;
		}
		if(Mmul){
			(*Mmul)(&z0, M, r0);
		} else{
			z0=r0;
		}
		r0z2=dcelldot(r0, z0);/*r0z2=r0'*r0 */
		if(r0z2<r0zmin){//converged to round off
			res[maxiter]=sqrt(dcelldot(r0, r0)/r0z0);
			dbg2(" converged at %d", k+1);
			break;
		}
		bk=r0z2/r0z1;
		dcelladd(&p0, bk, z0, 1.);/*p0=bk*pi+r0 */
		r0z1=r0z2;
	}
	dbg2(" ==> %.5f\n", res[maxiter]);
end:
	dcellfree(r0);
	if(Mmul){
		dcellfree(z0);
	}
	dcellfree(Ap);
	dcellfree(p0);
	return res[maxiter];
}
