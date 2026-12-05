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
#include "mathdef.h"
#include "defs.h"/*Defines T, X, etc */
/**
   \file matinterp.c
   Interpolation, splines, polynomials, grids, and integration.
*/
/**
   Evaluate the polynomial with coefficients coeff (descending order, as from
   X(polyfit)) at x.

   @param[in] x input vector
   @param[in] coeff the coefficient from X(polyfit)
   @param[in] separate if set, separately for each order
   @return Newly allocated column vector, or one column per term if separate is set. The caller frees it.
*/
X(mat)* X(polyval)(const X(mat) *x, const X(mat) *coeff, const int separate){
	int mul=separate?1:0;//column multiplier
	long nmod=separate?PN(coeff):1;
	X(mat) *out=X(new)(PN(x), nmod);
	for(long iy=0; iy<PN(coeff); iy++){
		long icol=iy*mul;
		T pc=P(coeff,iy); //coefficient
		R po=(R)(PN(coeff)-1-iy);//descending order
		for(long ix=0; ix<PN(x); ix++){
			//not optimized for speed.
			P(out, ix, icol)+=(po==0?(T)1:POW(P(x,ix),po))*pc;//cpow(0,0) is not 1
		}
	}
	return out;
}
/**
   Create log spaced vector.

   @param[in] emin log10 of the first value.
   @param[in] emax log10 of the last value.
   @param[in] n Number of values.
   @return The nx1 vector 10.^linspace(emin, emax, n) (10^emin if n is 1). Newly allocated; the caller frees it.
*/
X(mat)* X(logspace)(R emin, R emax, long n){
	X(mat)* out=X(new)(n, 1);
	R esep=n>1?(emax-emin)/(n-1):0;
	//OMP_SIMD()
	for(long i=0; i<n; i++){
		P(out, i)=pow(10, emin+esep*i);
	}
	return out;
}
/**
   Create linearly spaced vector.

   @param[in] min The first value.
   @param[in] dx The spacing.
   @param[in] n Number of values.
   @return The nx1 vector min+dx*(0:n-1). Newly allocated; the caller frees it.
*/
X(mat)* X(linspace)(R min, R dx, long n){
	X(mat)* out=X(new)(n, 1);
	OMP_SIMD()
	for(long i=0; i<n; i++){
		P(out, i)=min+dx*i;
	}
	return out;
}
#ifdef COMP_COMPLEX
#define RLIT(A) ((R)(A)) /*C++ has no operators between double and complex<float>*/
#else
#define RLIT(A) (A)
#endif
/**
   Check whether xin is linearly spaced. Only the first two values and the last value are checked.

   @param[in] xin The vector of coordinates. May be increasing or decreasing.
   @return The spacing (negative for decreasing) if linearly spaced, 0 otherwise.
*/
static R X(islinear)(const XR(mat)* xin){
	if(!xin||xin->nx<2) return 0;
	long nmax=xin->nx;
	long nmax1=nmax-1;
	R xminl=(P(xin, 0));
	R xmaxl=(P(xin, nmax-1));
	R xsep=(xmaxl-xminl)/(R)(nmax1);
	if(!(xsep!=0) || !(fabs(xsep+xminl-P(xin, 1))<=fabs(xsep)*1.e-3)){
		return 0;
	} else{
		return xsep;
	}
}
/**
   Check whether xin is logarithmically spaced. Only the first two values and the last value are checked.

   @param[in] xin The vector of coordinates. May be increasing or decreasing.
   @return The spacing in log10 (negative for decreasing) if logarithmically spaced, 0 otherwise.
*/
static R X(islog)(const XR(mat)* xin){
	if(!xin||xin->nx<2) return 0;
	long nmax=xin->nx;
	long nmax1=nmax-1;
	R xminl=log10(P(xin, 0));
	R x1=log10(P(xin, 1));
	R xmaxl=log10(P(xin, nmax1));
	R xsep=(xmaxl-xminl)/(R)(nmax1);
	if(!(xsep!=0) || isinf(xsep) || !(fabs(xsep+xminl-x1)<=fabs(xsep)*1.e-3)){
		return 0;
	} else{
		return xsep;
	}
}
/**
   Select the function values for the interp1 routines.

   @param[in] xin The coordinate in the first column, optionally followed by function values.
   @param[in] yin_ The function values, with the same number of rows as xin. Can be NULL.
   @return yin_ if it is not NULL; otherwise a reference to columns 2 and later of xin, which the caller
   frees (real types only). NULL if yin_ is NULL and xin has one column, or if the number of rows does not match.
*/
static X(mat)* X(interp_check_y)(const XR(mat)* xin, const X(mat)* yin_){
	X(mat)*yin=NULL;
	if(!yin_){
#ifdef COMP_COMPLEX
		(void)xin;
		error("yin is required for complex values.\n");
		return NULL;
#else
		if(NY(xin)>1){
			yin=X(refcols)(xin, 1, NY(xin)-1);
		}else{
			error("yin is NULL and xin has only one column.\n");
			return NULL;
		}
#endif
	}else if(yin_->nx!=xin->nx){
		error("xin and yin must have the same nx.\n");
		return NULL;
	}else{
		yin=(X(mat)*)yin_;
	}
	return yin;
}
/**
   Interpolate using linear interp. xin is the coordinate of yin. xnew is the
   coordinate of the output.

   @param[in] xin The linearly spaced (increasing or decreasing) coordinate in the first column. If yin_ is
   NULL (real types only), the other columns are the function values.
   @param[in] yin_ The function values with the same number of rows as xin. Each column is a function. Can be NULL.
   @param[in] xnew The new coordinates. Only the first column is used.
   @param[in] ydefault The value for points outside of xin. If NaN, the nearest end value is used.
   @return The interpolated values, xnew->nx by the number of functions. Newly allocated; the caller frees it. NULL if input is invalid.
*/
X(mat)* X(interp1linear)(const XR(mat)* xin, const X(mat)* yin_, const XR(mat)* xnew, T ydefault){
	if(!xin||!xnew||NX(xin)<2) return NULL;
	if(!X(islinear)(xin)){
		error("xin is not linearly spaced\n");
		return NULL;
	}
	X(mat)* yin=X(interp_check_y)(xin, yin_);
	if(!yin) return NULL;
	long nmax=xin->nx;
	long nmax1=nmax-1;
	R xminl=(P(xin, 0));
	R xmaxl=(P(xin, nmax-1));
	R xsep=(xmaxl-xminl)/(R)(nmax1);
	R xsep1=1./xsep;
	X(mat)* ynew=X(new)(xnew->nx, yin->ny);
	for(long iy=0; iy<ynew->ny; iy++){
		for(long ix=0; ix<ynew->nx; ix++){
			R xx=((P(xnew, ix))-xminl)*xsep1;
			long xxm=ifloor(xx);
			if(xxm==nmax1 && xx-nmax1<=1e-6*nmax1) xxm=nmax1-1;//the last grid point is within range
			if(xxm<0){
				P(ynew, ix, iy)=isnan(REAL(ydefault))?P(yin, 0, iy):ydefault;
			} else if(xxm>=nmax1){
				P(ynew, ix, iy)=isnan(REAL(ydefault))?P(yin, nmax1, iy):ydefault;
			} else{
				R xxw=xx-xxm;
				P(ynew, ix, iy)=xxw*P(yin, xxm+1, iy)+RLIT(1.-xxw)*P(yin, xxm, iy);
			}
		}
	}
	if(yin!=yin_){
		X(free)(yin);
	}
	return ynew;
}
/**
   Interpolate using log(xin) and log(xnew)
   xin is the coordinate of yin. xnew is the coordinate of the output.

   @param[in] xin The logarithmically spaced (increasing or decreasing) coordinate in the first column. If yin_
   is NULL (real types only), the other columns are the function values.
   @param[in] yin_ The function values with the same number of rows as xin. Each column is a function. Can be NULL.
   @param[in] xnew The new coordinates. Only the first column is used.
   @param[in] ydefault The value for points outside of xin. If NaN, the nearest end value is used.
   @return The interpolated values, xnew->nx by the number of functions. Newly allocated; the caller frees it. NULL if input is invalid.
*/
X(mat)* X(interp1log)(const XR(mat)* xin, const X(mat)* yin_, const XR(mat)* xnew, T ydefault){
	if(!xin||!xnew||NX(xin)<2) return NULL;
	if(!X(islog)(xin)){
		error("xin is not logrithmically spaced\n");
		return NULL;
	}
	X(mat)* yin=X(interp_check_y)(xin, yin_);
	if(!yin) return NULL;
	long nmax=xin->nx;
	long nmax1=nmax-1;
	R xminl=log10(P(xin, 0));
	R xmaxl=log10(P(xin, nmax-1));
	R xsep=(xmaxl-xminl)/(R)(nmax1);
	R xsep1=1./xsep;
	X(mat)* ynew=X(new)(xnew->nx, yin->ny);
	for(long iy=0; iy<ynew->ny; iy++){
		for(long ix=0; ix<ynew->nx; ix++){
			R xx=(log10(P(xnew, ix))-xminl)*xsep1;
			long xxm=ifloor(xx);
			if(xxm==nmax1 && xx-nmax1<=1e-6*nmax1) xxm=nmax1-1;//the last grid point is within range
			if(xxm<0){
				P(ynew, ix, iy)=isnan(REAL(ydefault))?P(yin, 0, iy):ydefault;
			} else if(xxm>=nmax1){
				P(ynew, ix, iy)=isnan(REAL(ydefault))?P(yin, nmax1, iy):ydefault;
			} else{
				R xxw=xx-xxm;
				P(ynew, ix, iy)=xxw*P(yin, xxm+1, iy)+RLIT(1.-xxw)*P(yin, xxm, iy);
			}
		}
	}
	if(yin!=yin_){
		X(free)(yin);
	}
	return ynew;
}
/**
   Interpolation of 1d array. Uses X(interp1linear) or X(interp1log) if xin is linearly or logarithmically
   spaced, otherwise searches the bin for each point.

   @param[in] xin The coordinate in the first column. If yin_ is NULL (real types only), the other columns are the function values.
   @param[in] yin_ The function values with the same number of rows as xin. Each column is a function. Can be NULL.
   @param[in] xnew The new coordinates. Only the first column is used.
   @param[in] ydefault The value for points outside of xin. If NaN, values are extrapolated (linear or log spacing uses the end values instead).
   @return The interpolated values, xnew->nx by the number of functions. Newly allocated; the caller frees it. NULL if input is invalid.
*/
X(mat)* X(interp1)(const XR(mat)* xin, const X(mat)* yin_, const XR(mat)* xnew, T ydefault){
	if(!xin||!xnew||NX(xin)<2) return NULL;
	X(mat)* restrict ynew=NULL;
	X(mat)* yin=X(interp_check_y)(xin, yin_);
	if(!yin) return NULL;
	if(X(islinear)(xin)){
		ynew=X(interp1linear)(xin, yin, xnew, ydefault);
	} else if(X(islog)(xin)){
		ynew=X(interp1log)(xin, yin, xnew, ydefault);
	} else{//arbitrary spacing
		ynew=X(new)(xnew->nx, yin->ny);
		const long nend=xin->nx-1;
		long curpos=0;
		for(long ix=0; ix<ynew->nx; ix++){
			const R xn=P(xnew, ix);
			int found=0;
			for(curpos=0; curpos<nend; curpos++){//works for increasing or decreasing xin
				if((xn-P(xin, curpos))*(xn-P(xin, curpos+1))<=0){
					found=1;
					break;
				}
			}
			if(!found){//extrapolate using the first or last interval, whichever end is nearer
				curpos=(fabs(xn-P(xin, 0))<fabs(xn-P(xin, nend)))?0:(nend-1);
			}
			if(found||isnan(REAL(ydefault))){
				R xx=((P(xnew, ix))-P(xin, curpos))/(P(xin, curpos+1)-P(xin, curpos));
				for(long iy=0; iy<ynew->ny; iy++){
					P(ynew, ix, iy)=xx*P(yin, curpos+1, iy)+RLIT(1.-xx)*P(yin, curpos, iy);
				}
			} else{
				for(long iy=0; iy<ynew->ny; iy++){
					P(ynew, ix, iy)=ydefault;
				}
			}
		}
	}
	if(yin!=yin_){
		X(free)(yin);
	}
	return ynew;
}
#ifndef COMP_COMPLEX
/**
   For each entry in A, call repeatly to collect its histogram, centered at
   center, spaced by spacing, for n bins in total. center is at bin n/2.

   @param[in,out] out The n by numel(A) histogram, accumulated into. Allocated if NULL.
   @param[in] A The values. Each element has its own histogram column.
   @param[in] center The value at the center bin n/2.
   @param[in] spacing The bin spacing.
   @param[in] n Number of bins. Values outside are put in the end bins.
*/
void X(histfill)(X(mat)** out, const X(mat)* A, R center, R spacing, int n){
	if(!A||!P(A)) return;
	long nn=A->nx*A->ny;
	if(X(init)(out, n, nn)) return;
	X(mat)* Op=*out;
	const T* restrict Ap=P(A);
	const R spacingi=1./spacing;
	const int noff=n/2;
	const int n1=n-1;
	for(long i=0; i<A->nx*A->ny; i++){
		int ind=(int)round(REAL(Ap[i]-center)*spacingi)+noff;
		if(ind<0) ind=0;
		if(ind>n1) ind=n1;
		P(Op, ind, i)++;
	}
}
#endif //!defined(COMP_COMPLEX)
/**
   1D Cubic spline interpolation preparation.
   if x has only 1 column: x is the coordinate. y is the function value.
   if x has two columns: first column is the coordinate, y is null.

   It is up to the user to make sure that the coordinate is increasingly ordered
   and evenly spaced.

   If the values of a function f(x) and its derivative are known at x=0 and x=1
   (normalized coordinate), then the function can be interpolated on the
   interval [0,1] using a third degree polynomial. This is called cubic
   interpolation. The formula of this polynomial can be easily derived.

   \verbatim
   A third degree polynomial and its derivative:
      f(x)  = a*x^3 + b*x^2 + c*x + d
      f'(x) = 3a*x^2 + 2b*x + c

   The coefficients can be derived from the value and derivatives:
      a =  2f(0) - 2f(1) + f'(0) + f'(1)
      b = -3f(0) + 3f(1) - 2f'(0) - f'(1)
      c =  f'(0)
      d =  f(0)

   The derivatives can be computed as
      f'(0) = (f(1) - f(-1))/2
      f'(1) = (f(2) - f(0))/2

   so we have the formula
      a = -0.5f(-1) + 1.5f(0) - 1.5f(1) + 0.5f(2)
      b =      f(-1) - 2.5f(0) +   2f(1) - 0.5f(2)
      c = -0.5f(-1)            + 0.5f(1)
      d =              f(0)

   For the boundary points, replace f'(0) = (f(1) - f(-1))/2 by
   f'(0) = f(1) - f(0). Other types of boundaries are handled in the same way.
   \endverbatim

   See www.paulinternet.nl/?page=bicubicx

   @param[in] x The coordinate vector, or (real types only) two columns of coordinate and function value.
   @param[in] y The function value. Must be NULL if x has two columns.
   @return The 4xnx coefficients (a, b, c, d) of each interval. Newly allocated; the caller frees it.
*/
X(mat)* X(spline_prep)(XR(mat)* x, X(mat)* y){
	R* px;
	T* py;
	if(!x) return NULL;
	const long nx=x->nx;
	px=P(x);
	switch(x->ny){
	case 1:
		py=(y&&PN(y)==nx)?P(y):NULL;
		break;
#ifndef COMP_COMPLEX
	case 2:
		assert(y==NULL);
		py=P(x)+nx;
		break;
#endif
	default:
		py=NULL;
	}
	if(!py||nx<2){
		error("Invalid input\n");
		return NULL;
	}
	X(mat)* coeff=X(new)(4, nx);
	R xsep=(px[nx-1]-px[0])/(nx-1);
	R thres=fabs(xsep)*1.e-5;
	X(mat)* pc=coeff;
	T ypriv, ynext;
	for(long ix=0; ix<nx-1; ix++){
		if(fabs(px[ix+1]-px[ix]-xsep)>thres){
			error("The coordinate is not evenly spaced\n");
			X(free)(coeff);
			return NULL;
		}
		if(UNLIKELY(ix==0)){
			ypriv=RLIT(2)*py[ix]-py[ix+1];
		} else{
			ypriv=py[ix-1];
		}
		if(UNLIKELY(ix==nx-2)){
			ynext=RLIT(2)*py[ix+1]-py[ix];
		} else{
			ynext=py[ix+2];
		}
		P(pc, 0, ix)=-RLIT(0.5)*ypriv+RLIT(1.5)*py[ix]-RLIT(1.5)*py[ix+1]+RLIT(0.5)*ynext;/*a */
		P(pc, 1, ix)=ypriv-RLIT(2.5)*py[ix]+RLIT(2.0)*py[ix+1]-RLIT(0.5)*ynext;/*b */
		P(pc, 2, ix)=-RLIT(0.5)*ypriv+RLIT(0.5)*py[ix+1];/*c */
		P(pc, 3, ix)=py[ix];/*d */
		/*
		  For any point within this bin, with normalized coordinate t (0<t<1);
		  y(t)=a*pow(t,3)+b*pow(t,2)+c*t+d;
		*/
	}
	return coeff;
}
/**
   Evaluate the cubic spline represented by 4xnx matrix coeff, at location array xnew.

   @param[in] coeff The 4xnx coefficients from X(spline_prep).
   @param[in] x The original coordinate vector.
   @param[in] xnew The coordinate to evaluate at.
   @return The values at xnew with the shape of xnew. Newly allocated; the caller frees it.
*/
X(mat)* X(spline_eval)(X(mat)* coeff, XR(mat)* x, XR(mat)* xnew){
	assert(coeff->nx==4);
	const long nx=coeff->ny;
	X(mat)* pc=coeff;
	R xmin=P(x, 0);
	R xsep1=(R)(nx-1)/(P(x, nx-1)-xmin);
	X(mat)* restrict out=X(new)(xnew->nx, xnew->ny);
	OMP_SIMD()
	for(long ix=0; ix<xnew->nx*xnew->ny; ix++){
		R xn=(P(xnew, ix)-xmin)*xsep1;
		long xnf=floor(xn);
		if(xnf<0) xnf=0;
		if(xnf>nx-2) xnf=nx-2;
		xn=xn-xnf;
		R xn2=xn*xn;
		R xn3=xn2*xn;
		P(out, ix)=P(pc, 0, xnf)*xn3+P(pc, 1, xnf)*xn2+P(pc, 2, xnf)*xn+P(pc, 3, xnf);
	}
	return out;
}
/**
   Do 1D cubic spline all at once by calling X(spline_prep) and X(spline_eval).

   @param[in] x The coordinate vector, or (real types only) two columns of coordinate and function value.
   @param[in] y The function value. Must be NULL if x has two columns.
   @param[in] xnew The coordinate to evaluate at.
   @return The values at xnew. Newly allocated; the caller frees it.
*/
X(mat)* X(spline)(XR(mat)* x, X(mat)* y, XR(mat)* xnew){
	X(mat)* coeff=X(spline_prep)(x, y);
	X(mat)* out=X(spline_eval)(coeff, x, xnew);
	X(free)(coeff);
	return out;
}
/**
   Trapzoidal integration of each column of y. If x is NULL, unit spacing is assumed.

   @param[in] x The abscissa (one column or one per column of y). Can be NULL.
   @param[in] y The function values.
   @return The sum of integrations over all columns.
*/
T X(trapz)(const X(mat)* restrict x, const X(mat)* restrict y){
	if(!y) return 0;
	if(x&&x->nx!=y->nx){
		error("First dimension of x must match y\n");
		return 0;
	}
	T out=0;
	for(long icol=0; icol<y->ny; icol++){
		T* restrict py=PCOL(y, icol);
		T* restrict px=0;
		if(x){
			if(x->ny==y->ny){
				px=PCOL(x, icol);
			} else{
				px=P(x);
			}
		}
		T ans=0;
		if(px){
			OMP_SIMD_R(reduction(+:ans))
			for(long i=0; i<y->nx-1; i++){
			//notice use of abs here.
				ans+=ABS(px[i+1]-px[i])*(py[i+1]+py[i]);
			}
		} else{
			OMP_SIMD_R(reduction(+:ans))
			for(long i=0; i<y->nx; i++){
				ans+=py[i];
			}
			ans=(ans*2.-py[0]-py[y->nx-1]);
		}
		out+=ans*0.5;
	}
	return out;
}
/**
   2D cubic spline interpolation preparation. x is the x coordinate vector of
   the 2-d grid. y is the y coordinate vector of the 2-d grid. z is defined on the
   2-d grid.  It is upto the user to make sure that the coordinate is increasingly
   ordered and evenly spaced .

   The boundaries are handled in the same way is X(spline). i.e. replace
   \f[f^\prime(0)=(f(1)-f(-1))/2\f] by
   \f[f^\prime(0)=(f(1)-f(0))\f]
   Otehr type of boundaries are handled in the same way.

   @param[in] x The x coordinate vector.
   @param[in] y The y coordinate vector.
   @param[in] z The function values of size numel(x) by numel(y).
   @return The nx by ny cell of 4x4 coefficients. The last row and column are empty. Newly allocated; the caller frees it.
*/
X(cell)* X(bspline_prep)(X(mat)* x, X(mat)* y, X(mat)* z){
	const long nx=x->nx;
	const long ny=y->nx;
	assert(x->ny==1&&y->ny==1&&z->nx==nx&&z->ny==ny);
	X(cell)* coeff=X(cellnew)(nx, ny);
	X(cell)* pc=coeff;

	X(mat)* p=z;
	T p00, p01, p02, p03, p10, p11, p12, p13, p20, p21, p22, p23, p30, p31, p32, p33;
	for(long iy=0; iy<ny-1; iy++){
		for(long ix=0; ix<nx-1; ix++){
			if(iy==0){
				if(ix==0){
					p00=2.*(2.*P(p, ix, iy)-P(p, ix+1, iy))-(2.*P(p, ix, iy+1)-P(p, ix+1, iy+1));/*from a */
				} else{
					p00=2.*P(p, ix-1, iy)-P(p, ix-1, iy+1);/*from b */
				}
				p01=2.*P(p, ix, iy)-P(p, ix, iy+1);
				p02=2.*P(p, ix+1, iy)-P(p, ix+1, iy+1);
				if(ix==nx-2){
					p03=2.*(P(p, ix+1, iy)*2.-P(p, ix, iy))-(P(p, ix+1, iy+1)*2.-P(p, ix, iy+1));/*from n */
				} else{
					p03=2.*P(p, ix+2, iy)-P(p, ix+2, iy+1);/*from m */
				}
			} else{
				if(ix==0){
					p00=2.*P(p, ix, iy-1)-P(p, ix+1, iy-1);/*a from b */
				} else{
					p00=P(p, ix-1, iy-1);/*b */
				}
				p01=P(p, ix, iy-1);
				p02=P(p, ix+1, iy-1);
				if(ix==nx-2){
					p03=P(p, ix+1, iy-1)*2.-P(p, ix, iy-1);/*n from m */
				} else{
					p03=P(p, ix+2, iy-1);/*m */
				}
			}
			if(ix==0){
				p10=P(p, ix, iy)*2.-P(p, ix+1, iy);/*from c */
			} else{
				p10=P(p, ix-1, iy);/*c */
			}
			p11=P(p, ix, iy);
			p12=P(p, ix+1, iy);
			if(ix==nx-2){
				p13=P(p, ix+1, iy)*2.-P(p, ix, iy);/*from d */
			} else{
				p13=P(p, ix+2, iy);/*d */
			}
			if(ix==0){
				p20=P(p, ix, iy+1)*2.-P(p, ix+1, iy+1);/*from e */
			} else{
				p20=P(p, ix-1, iy+1);/*e */
			}
			p21=P(p, ix, iy+1);
			p22=P(p, ix+1, iy+1);
			if(ix==nx-2){
				p23=P(p, ix+1, iy+1)*2.-P(p, ix, iy+1);/*from f */
			} else{
				p23=P(p, ix+2, iy+1);/*f */
			}
			if(iy==ny-2){
				if(ix==0){
					p30=2.*(P(p, ix, iy+1)*2.-P(p, ix+1, iy+1))-(P(p, ix, iy)*2.-P(p, ix+1, iy));/*from h */
				} else{
					p30=2.*P(p, ix-1, iy+1)-P(p, ix-1, iy);/*from g */
				}
				p31=2.*P(p, ix, iy+1)-P(p, ix, iy);
				p32=2.*P(p, ix+1, iy+1)-P(p, ix+1, iy);
				if(ix==nx-2){
					p33=2.*(2.*P(p, ix+1, iy+1)-P(p, ix, iy+1))-(2.*P(p, ix+1, iy)-P(p, ix, iy));/*from j */
				} else{
					p33=2.*P(p, ix+2, iy+1)-P(p, ix+2, iy);/*from i */
				}
			} else{
				if(ix==0){
					p30=P(p, ix, iy+2)*2.-P(p, ix+1, iy+2);/*h from g */
				} else{
					p30=P(p, ix-1, iy+2);/*g */
				}
				p31=P(p, ix, iy+2);
				p32=P(p, ix+1, iy+2);
				if(ix==nx-2){
					p33=2.*P(p, ix+1, iy+2)-P(p, ix, iy+2);/*j from i */
				} else{
					p33=P(p, ix+2, iy+2);/*i */
				}
			}
			P(pc, ix, iy)=X(new)(4, 4);
			X(mat*) ppc=P(pc, ix, iy);
			P(ppc, 0, 0)=p11;
			P(ppc, 1, 0)=-.5*p10+.5*p12;
			P(ppc, 2, 0)=p10-2.5*p11+2.*p12-.5*p13;
			P(ppc, 3, 0)=-.5*p10+1.5*p11-1.5*p12+.5*p13;
			P(ppc, 0, 1)=-.5*p01+.5*p21;
			P(ppc, 1, 1)=.25*p00-.25*p02-.25*p20+.25*p22;
			P(ppc, 2, 1)=-.5*p00+1.25*p01-p02+.25*p03+.5*p20-1.25*p21+p22-.25*p23;
			P(ppc, 3, 1)=.25*p00-.75*p01+.75*p02-.25*p03-.25*p20+.75*p21-.75*p22+.25*p23;
			P(ppc, 0, 2)=p01-2.5*p11+2.*p21-.5*p31;
			P(ppc, 1, 2)=-.5*p00+.5*p02+1.25*p10-1.25*p12-p20+p22+.25*p30-.25*p32;
			P(ppc, 2, 2)=p00-2.5*p01+2.*p02-.5*p03-2.5*p10+6.25*p11-5.*p12+1.25*p13+2.*p20-5.*p21+4.*p22-p23-.5*p30+1.25*p31-p32+.25*p33;
			P(ppc, 3, 2)=-.5*p00+1.5*p01-1.5*p02+.5*p03+1.25*p10-3.75*p11+3.75*p12-1.25*p13-p20+3.*p21-3.*p22+p23+.25*p30-.75*p31+.75*p32-.25*p33;
			P(ppc, 0, 3)=-.5*p01+1.5*p11-1.5*p21+.5*p31;
			P(ppc, 1, 3)=.25*p00-.25*p02-.75*p10+.75*p12+.75*p20-.75*p22-.25*p30+.25*p32;
			P(ppc, 2, 3)=-.5*p00+1.25*p01-p02+.25*p03+1.5*p10-3.75*p11+3.*p12-.75*p13-1.5*p20+3.75*p21-3.*p22+.75*p23+.5*p30-1.25*p31+p32-.25*p33;
			P(ppc, 3, 3)=.25*p00-.75*p01+.75*p02-.25*p03-.75*p10+2.25*p11-2.25*p12+.75*p13+.75*p20-2.25*p21+2.25*p22-.75*p23-.25*p30+.75*p31-.75*p32+.25*p33;

		}
	}
	return coeff;
}
/**
   Evaluate 2D cubic spline at location defined 2-d arrays by xnew, ynew.

   @param[in] coeff The coefficients from X(bspline_prep).
   @param[in] x The x coordinate vector of the grid.
   @param[in] y The y coordinate vector of the grid.
   @param[in] xnew The x coordinate of the new points.
   @param[in] ynew The y coordinate of the new points. Must match xnew in size.
   @return The values with the shape of xnew. Newly allocated; the caller frees it.
*/
X(mat)* X(bspline_eval)(X(cell)* coeff, X(mat)* x, X(mat)* y, X(mat)* xnew, X(mat)* ynew){
	const long nx=x->nx;
	const long ny=y->nx;
	T xmin=P(x, 0);
	T ymin=P(y, 0);
	T xsep1=(R)(nx-1)/(P(x, nx-1)-xmin);
	T ysep1=(R)(ny-1)/(P(y, ny-1)-ymin);
	assert(xnew->nx==ynew->nx&&xnew->ny==ynew->ny);
	X(mat)* zz=X(new)(xnew->nx, xnew->ny);
	X(cell)* pc=coeff;
	for(long ix=0; ix<xnew->nx*xnew->ny; ix++){
		R xm=REAL((P(xnew, ix)-xmin)*xsep1);
		long xmf=floor(xm);
		if(xmf<0) xmf=0;
		if(xmf>nx-2) xmf=nx-2;
		xm=xm-xmf;

		R ym=REAL((P(ynew, ix)-ymin)*ysep1);
		long ymf=floor(ym);
		if(ymf<0) ymf=0;
		if(ymf>ny-2) ymf=ny-2;
		ym=ym-ymf;

		T xm2=xm*xm;
		T xm3=xm2*xm;
		T ym2=ym*ym;
		T ym3=ym2*ym;
		X(mat*)ppc=P(pc, xmf, ymf);
		P(zz, ix)=P(ppc, 0, 0)+P(ppc, 1, 0)*xm+P(ppc, 2, 0)*xm2+P(ppc, 3, 0)*xm3+
			P(ppc, 0, 1)*ym+P(ppc, 1, 1)*ym*xm+P(ppc, 2, 1)*ym*xm2+P(ppc, 3, 1)*ym*xm3+
			P(ppc, 0, 2)*ym2+P(ppc, 1, 2)*ym2*xm+P(ppc, 2, 2)*ym2*xm2+P(ppc, 3, 2)*ym2*xm3+
			P(ppc, 0, 3)*ym3+P(ppc, 1, 3)*ym3*xm+P(ppc, 2, 3)*ym3*xm2+P(ppc, 3, 3)*ym3*xm3;

	}
	return zz;
}
#ifndef COMP_COMPLEX
/**
   Determine the polynomial coefficients that transforms 2-d coordinate (of a grid) in to out.

   The terms x^xo*y^yo are enumerated by increasing order, and the coefficients of the x and y outputs are
   the least squares solutions obtained with the pseudo inverse (X(pinv)) of the matrix of the terms
   evaluated at the input points.

   @param[in] in input grid. n*2
   @param[in] out distorted grid, n*2
   @param[in] maxorder Maximum order. Positive to limit the total power of x and y; negative to limit the power of each.
   @return Newly allocated nmod*4 array with the power of x, power of y, coefficient for x, and coefficient for y
   of each term. The caller frees it.
*/
X(mat)* X(poly2fit)(const X(mat)* in, const X(mat)* out, int maxorder){
	if(!(NX(in)==NX(out)&&NY(in)==2&&NY(out)==2)){
		error("poly2fit: in and out mismatch\n");
		return 0;
	}
	const int limitmax=maxorder>0?1:0;
	maxorder=abs(maxorder);
	const int nmod=(maxorder+1)*(maxorder*(limitmax?1:2)+2)/2;
	X(mat)* coeff=X(new)(nmod, 4);
	int ic=0;
	for(int order=0; order<=maxorder; order++){
		int xmax=limitmax?order:maxorder;
		for(int xo=0; xo<=xmax; xo++){
			int yo=order+(limitmax?(-xo):0);
			P(coeff, ic, 0)=xo;//order of x
			P(coeff, ic, 1)=yo;//order of y.
			ic++;
		}
	}
	if(ic!=nmod){
		error("incorrect calculation %d vs %d\n", ic, nmod);
	}
	X(mat)* M=X(new)(NX(in), nmod);
	for(long ip=0; ip<NX(in); ip++){
		const T x=P(in, ip, 0);
		const T y=P(in, ip, 1);
		for(ic=0; ic<nmod; ic++){
			const int xo=(int)P(coeff, ic, 0);
			const int yo=(int)P(coeff, ic, 1);
			P(M, ip, ic)=POW(x, xo)*POW(y, yo);
		}
	}

	X(mat)* MI=X(pinv)(M, 0);
	X(mulvec)(PCOL(coeff, 2), MI, PCOL(out, 0), 1);//x
	X(mulvec)(PCOL(coeff, 3), MI, PCOL(out, 1), 1);//y

	X(free)(M);
	X(free)(MI);
	return coeff;
}
#endif //!defined(COMP_COMPLEX)
/**
   Determine the polynomial coefficients that transforms vector in to out.
   Both column and row vectors are allowed.

   Least squares fit: with M the Vandermonde matrix (columns x.^maxorder, ..., x, 1 from X(polyval) with
   separate set), the coefficients are inv(M'*M)*M'*y using a Cholesky based inverse (normal equations), which
   becomes ill conditioned for high orders or large |x|.

   @param[in] x input vector
   @param[in] y output
   @param[in] maxorder maximum order to fit
   @return Newly allocated coefficients in descending order (for X(polyval)). The caller frees it.
*/
X(mat) *X(polyfit)(const XR(mat) *x, const X(mat) *y, const int maxorder){
	if(!(PN(x)==PN(y) && (NX(x)==1 || NY(x)==1) && (NX(y)==1 || NY(y)==1))){
		error("polyfit: in and out must be vector\n");
		return NULL;
	}
	X(mat) *xx=NULL;
#ifdef COMP_COMPLEX
	X(cp_real)(&xx, x);
#else
	xx=X(ref)(x);
#endif
	X(mat) *coeff=X(new)(maxorder+1,1);
	X(set)(coeff, 1);
	X(mat) *mod=X(polyval)(xx, coeff, 1);
	X(mat) *my=0;//M^T * y
	X(mat) *mm=0;//M^T * M
	X(mat) *yc=X(ref_reshape)(y, PN(y), 1);//column vector
	X(mm)(&my, 1, mod, yc, "tn", 1);
	X(free)(yc);
	X(mm)(&mm, 1, mod, mod, "tn", 1);
	X(invspd_inplace)(mm);
	X(zero)(coeff);
	X(mm)(&coeff, 1, mm, my, "nn", 1);
	X(free)(xx);
	X(free)(mod);
	X(free)(my);
	X(free)(mm);
	return coeff;
}
