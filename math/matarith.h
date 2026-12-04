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
#ifndef AOS_MATH_MATARITH_H
#define AOS_MATH_MATARITH_H
#ifndef AOS_LIB_TYPE
#error "Don't include this file directly"
#endif
#include "random.h"
/**
   \file matarith.h
   Element-wise arithmetic, scaling, norms, and conversions between real and complex arrays.
*/
/*all types*/
#define AOS_MATARITH_DEF(X,XR,T,R)\
    void X(normalize_sum)(X(mat) *A, T sum);\
    void X(normalize_sumabs)(X(mat) *A, R sum);\
    int X(hasnan)(const X(mat)*A);\
    R X(norm)(const X(mat) *in) CHECK_UNUSED_RESULT;\
    R X(std)(const X(mat) *in) CHECK_UNUSED_RESULT;\
    void X(randu)(X(mat) *A, const T mean, rand_t *rstat);\
    void X(randn)(X(mat) *A, const T sigma, rand_t *rstat);\
    void X(scale)(X(mat) *A, R w);\
    T X(dot)(const X(mat)*A, const X(mat) *B);\
    T X(wdot)(const T *a, const X(mat) *w, const T *b) CHECK_UNUSED_RESULT;\
    void X(cwm)(X(mat) *A, const X(mat) *B);\
    void X(cwmcol)(X(mat) *restrict A, const X(mat) *restrict B);\
    void X(cwmrow)(X(mat) *restrict A, const X(mat) *restrict B);\
    void X(cwdiv)(X(mat) *B, const X(mat) *A, T value);\
    T X(reldiff)(const X(mat) *A, const X(mat) *B) CHECK_UNUSED_RESULT;\
    int X(clip)(X(mat) *A, R min, R max);\
    void X(muldiag)(X(mat) *A, const XR(mat) *s);\
    void X(cwpow)(X(mat) *A, R power);\
    void X(cwexp)(X(mat) *A, R alpha);\
    void X(cwpow_thres)(X(mat) *A, R power, R thres);\
    void X(addI)(X(mat) *A, T val);\
    void X(add)(X(mat) **B0, T bc,const X(mat) *A, const T ac);\
    void X(add_relax)(X(mat) **B0, T bc,const X(mat) *A, const T ac);\
    void X(addcol)(X(mat) *B, long icol, T bc, const X(mat) *A, const T ac);\
    void X(adds)(X(mat*)A, const T ac);\
    void X(cwlog10)(X(mat) *A);\
    void X(cwlog)(X(mat) *A);

/*real types only*/
#define AOS_RMATARITH_DEF(X,XR,T,R)\
    typedef T (*X(minsearch_fun))(const T *x, void *info); int X(minsearch)(T *x, int nmod, T ftol, int nmax, X(minsearch_fun) fun, void *info);\
    void X(bessik)(T x, T xnu, T *ri, T *rk, T *rip, T *rkp);

/*complex types only*/
#define AOS_CMATARITH_DEF(X,XR,T,R)\
    void X(cwmc)(X(mat) *restrict A, const X(mat) *restrict B);\
    void X(cwmd)(X(mat) *restrict A, const XR(mat) *restrict B);\
    void X(abs_inplace)(X(mat) *A);\
    void X(abs2_inplace)(X(mat) *A, R scale);\
    void X(cp_real)(X(mat)**restrict A, const XR(mat) *restrict B);\
    void X(real_to)(XR(mat)**restrict A0, R alpha,const X(mat) *restrict B, R beta);\
    void X(imag_to)(XR(mat)**restrict A0, R alpha,const X(mat) *restrict B, R beta);\
    void X(abs2_to)(XR(mat)**restrict A0, R alpha,const X(mat) *restrict B, R beta);\
    void X(arg_to)(XR(mat)**restrict A0, R alpha,const X(mat) *restrict B, R beta);

#endif
