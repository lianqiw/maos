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
#ifndef AOS_MATH_MATINTERP_H
#define AOS_MATH_MATINTERP_H
#ifndef AOS_LIB_TYPE
#error "Don't include this file directly"
#endif
/**
   \file matinterp.h
   Interpolation, splines, polynomials, grids, and integration.
*/
/*all types*/
#define AOS_MATINTERP_DEF(X,XR,T,R)\
    X(mat)* X(polyval)(const X(mat) *x, const X(mat) *coeff, int separate) CHECK_UNUSED_RESULT;\
    X(mat)* X(logspace)(R emin, R emax, long n) CHECK_UNUSED_RESULT;\
    X(mat)* X(linspace)(R min, R dx, long n) CHECK_UNUSED_RESULT;\
    T X(trapz)(const X(mat)*x, const X(mat)*y);\
    X(cell) *X(bspline_prep)(X(mat)*x, X(mat)*y, X(mat) *z) CHECK_UNUSED_RESULT;\
    X(mat) *X(bspline_eval)(X(cell)*coeff, X(mat) *x, X(mat) *y, X(mat) *xnew, X(mat) *ynew) CHECK_UNUSED_RESULT;\
    X(mat)* X(polyfit)(const XR(mat) *x, const X(mat) *y, int maxorder) CHECK_UNUSED_RESULT;\
    X(mat)* X(interp1)(const XR(mat) *xin, const X(mat) *yin, const XR(mat) *xnew, T y0) CHECK_UNUSED_RESULT;\
    X(mat)* X(interp1linear)(const XR(mat) *xin, const X(mat) *yin, const XR(mat) *xnew, T y0) CHECK_UNUSED_RESULT;\
    X(mat)* X(interp1log)(const XR(mat) *xin, const X(mat) *yin, const XR(mat) *xnew, T y0) CHECK_UNUSED_RESULT;\
    X(mat) *X(spline_prep)(XR(mat) *x, X(mat) *y) CHECK_UNUSED_RESULT;\
    X(mat)* X(spline_eval)(X(mat) *coeff, XR(mat)* x, XR(mat)*xnew) CHECK_UNUSED_RESULT;\
    X(mat)* X(spline)(XR(mat) *x,X(mat) *y,XR(mat) *xnew) CHECK_UNUSED_RESULT;

/*real types only*/
#define AOS_RMATINTERP_DEF(X,XR,T,R)\
    X(mat)* X(poly2fit)(const X(mat) *in, const X(mat) *out, int maxorder) CHECK_UNUSED_RESULT;\
    void X(histfill)(X(mat) **out, const X(mat)* A, R center, R spacing, int n);

#endif
