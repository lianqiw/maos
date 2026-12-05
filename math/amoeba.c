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
#include "defs.h"
#include "mathdef.h"
#define NRANSI
#define NR_END 1
#define FREE_ARG char*
#ifdef COMP_COMPLEX
#error "Do not use for complex numbers"
#endif
/**
   2-D mininum search using downhill simplex method.
 */

/* (C) Copr. 1986-92 Numerical Recipes Software ?421.1-9. */

/**
   Extrapolates by a factor fac through the face of the simplex across from the
   high point, tries it, and replaces the high point if the new point is better.

   @param[in,out] p Vertices of the simplex, (ndim+1) rows of ndim values.
   @param[in,out] y Function values at the vertices.
   @param[in,out] psum Sum of the vertices along each dimension.
   @param[in] ndim Number of dimensions.
   @param[in] funk The function to minimize.
   @param[in] data Data passed to funk.
   @param[in] ihi Index of the highest point.
   @param[in] fac Extrapolation factor.
   @return Function value at the trial point.
*/
static T amotry(T** p, T y[], T psum[], int ndim,
	T(*funk)(const T[], void* data), void* data, int ihi, T fac){
	T fac1, fac2, ytry;
	fac1=(1.0-fac)/ndim;
	fac2=fac1-fac;
	T ptry[ndim];
	ptry[0]=0;//avoids gcc11 maybe unitialized error
	for(int j=0;j<ndim;j++){
		ptry[j]=psum[j]*fac1-p[ihi][j]*fac2;
	}
	ytry=funk(ptry, data);
	if(ytry<y[ihi]){
		y[ihi]=ytry;
		for(int j=0;j<ndim;j++){
			psum[j]+=ptry[j]-p[ihi][j];
			p[ihi][j]=ptry[j];
		}
	}
	return ytry;
}

#define GET_PSUM					\
    for (j=0;j<ndim;j++) {				\
		for (sum=0.0,i=0;i<mpts;i++) sum += p[i][j];	\
		psum[j]=sum;					\
    }
#define SWAP(a,b) {swap=(a);(a)=(b);(b)=swap;}

/**
   Multidimensional minimization of the function funk(x) where x[0..ndim-1] is a
   vector in ndim dimensions, by the downhill simplex method of Nelder and
   Mead.

   The matrix p[0..ndim] [0..ndim-1] is input. Its ndim+1 rows are
   ndim-dimensional vectors which are the vertices of the starting simplex. Also
   input is the vector y[0..ndim], whose components must be preinitialized to
   the values of funk evaluated at the ndim+1 vertices (rows) of p; and ftol the
   absolute convergence tolerance to be achieved in the function value.

   On output, p and y will have been reset to ndim+1 new points all within ftol
   of a minimum function value, with the best point in p[0] and y[0], and nfunk
   gives the number of function evaluations taken.

   @param[in,out] p Vertices of the simplex.
   @param[in,out] y Function values at the vertices.
   @param[in] ndim Number of dimensions.
   @param[in] ftol Absolute convergence tolerance of the function value.
   @param[in] funk The function to minimize.
   @param[in] data Data passed to funk.
   @param[in,out] nfunk On input, maximum number of function evaluations (5000 if not positive). On output,
   number of function evaluations taken.
*/
static void amoeba(T** p, T y[], int ndim, T ftol,
	T(*funk)(const T[], void* data), void* data, int* nfunk){
	int i, ihi, ilo, inhi, j, mpts=ndim+1;
	T rtol, sum, swap, ysave, ytry;
	int nmax=*nfunk; if(nmax<=0) nmax=5000;
	*nfunk=0;
	T psum[ndim];
	GET_PSUM;
	for(;;){
		ilo=0;
		ihi=y[0]>y[1]?(inhi=1, 0):(inhi=0, 1);
		for(i=0;i<mpts;i++){
			if(y[i]<=y[ilo]){
				ilo=i;
			}
			if(y[i]>y[ihi]){
				inhi=ihi;
				ihi=i;
			} else if(y[i]>y[inhi]&&i!=ihi){
				inhi=i;
			}
		}
		/* We use ftol as absolute instead of relative tolerance. relative tol does not work near zero.*/
		/*rtol=2.0*fabs(y[ihi]-y[ilo])/(fabs(y[ihi])+fabs(y[ilo]));*/
		rtol=2.0*fabs(y[ihi]-y[ilo]);
		if(rtol<ftol){//solution found at ilo.
			SWAP(y[0], y[ilo]);
			for(i=0;i<ndim;i++){
				SWAP(p[0][i], p[ilo][i]);
			}
			break;
		}
		if(*nfunk>=nmax){
			warning("NMAX exceeded\n");
			SWAP(y[0], y[ilo]);
			for(i=0;i<ndim;i++){
				SWAP(p[0][i], p[ilo][i]);
			}
			break;
		}
		*nfunk+=2;
		ytry=amotry(p, y, psum, ndim, funk, data, ihi, -1.0);
		if(ytry<=y[ilo])
			ytry=amotry(p, y, psum, ndim, funk, data, ihi, 2.0);
		else if(ytry>=y[inhi]){
			ysave=y[ihi];
			ytry=amotry(p, y, psum, ndim, funk, data, ihi, 0.5);
			if(ytry>=ysave){
				for(i=0;i<mpts;i++){
					if(i!=ilo){
						for(j=0;j<ndim;j++)
							p[i][j]=psum[j]=0.5*(p[i][j]+p[ilo][j]);
						y[i]=(*funk)(psum, data);
					}
				}
				*nfunk+=ndim;
				GET_PSUM;
			}
		} else --(*nfunk);
	}
}
#undef SWAP
#undef GET_PSUM
#undef NRANSI
/**
   Search minimum along multiple dimenstions using the downhill simplex method. The initial simplex is
   created by perturbing each dimension of x by 5%.

   @param[in,out] x Initial (warm restart) values on input and the minimum location on output. Entries
   should be nonzero: a zero entry is not perturbed, so that dimension is not searched.
   @param[in] nmod Number of dimensions.
   @param[in] ftol Absolute convergence tolerance of the function value.
   @param[in] nmax Maximum number of function evaluations (5000 if not positive).
   @param[in] fun The function to minimize.
   @param[in] info Data passed to fun.
   @return Number of function evaluations taken. 0 if x or info is NULL.
*/
int X(minsearch)(T* x, int nmod, T ftol, int nmax, X(minsearch_fun) fun, void* info){
	if(!x||!info) return 0;
	T pinit[nmod+1][nmod];
	T* pinit2[nmod+1];
	T yinit[nmod+1];
	for(int j=0; j<nmod; j++){
		if(x[j]==0){
			warning("x[%d]=0 may create unexpected result.\n", j);
		}
	}
	for(int i=0; i<nmod+1; i++){
		pinit2[i]=pinit[i];
		for(int j=0; j<nmod; j++){
			pinit[i][j]=x[j];
		}
		if(i<nmod){
			pinit[i][i]*=1.05;//5% perturbation (was 15%, 2017-07-19)
		}
		yinit[i]=fun(pinit[i], info);
		if(isinf(yinit[i])){
			warning("yinit[%d]=%g\n", i, yinit[i]);
		}
	}
	int ncall=nmax>0?nmax:0;
	amoeba(pinit2, yinit, nmod, ftol, fun, info, &ncall);
	for(int j=0; j<nmod; j++){
		x[j]=pinit[0][j];
	}
	return ncall;
}
