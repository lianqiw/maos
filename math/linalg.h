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
#ifndef AOS_MATH_LINALG_H
#define AOS_MATH_LINALG_H
#ifndef AOS_LIB_TYPE
#error "Don't include this file directly"
#endif
/**
   \file linalg.h
   Linear algebra: matrix multiplication, inverse, pseudo-inverse, SVD, Cholesky, mode cross coupling.
*/
/*all types*/
#define AOS_LINALG_DEF(X,XR,T,R)\
    void X(mulvec)(T *restrict y, const X(mat) * restrict A, const T *restrict x, const T alpha);\
    void X(mm)(X(mat)**C0, const T beta, const X(mat) *A, const X(mat) *B, const char trans[2], const T alpha);\
    void X(mm3)(X(mat) **pout, T beta, const X(mat) *A, const X(mat) *B, const X(mat) *C, const char trans[4], T alpha);\
    void X(invspd_inplace)(X(mat) *A);\
    X(mat)* X(invspd)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    void X(inv_inplace)(X(mat)*A);\
    X(mat)* X(inv)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    X(mat) *X(chol)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    X(mat) *X(mcc)(const X(mat) *A, const X(mat) *wt) CHECK_UNUSED_RESULT;\
    X(mat) *X(imcc)(const X(mat) *A, const X(mat) *wt) CHECK_UNUSED_RESULT;\
    X(mat) *X(tmcc)(const X(mat) *A, const X(mat) *wt) CHECK_UNUSED_RESULT;\
    X(mat) *X(pinv_thres)(const X(mat) *A, const_anyarray W, R thres1, R thres2) CHECK_UNUSED_RESULT;\
    X(mat) *X(pinv)(const X(mat) *A, const_anyarray W) CHECK_UNUSED_RESULT;\
    void X(mulvec3)(T *y, const X(mat) *A, const T *x);\
    void X(gramschmidt)(X(mat) *Mod, R *amp);\
    void X(svd)(X(mat) **U, XR(mat) **Sdiag, X(mat) **VT, const X(mat) *A);\
    void X(svd_cache)(X(mat) **U, XR(mat) **Sdiag, X(mat) **VT, const X(mat) *A);\
    void X(svd_pow_thres)(X(mat) *A, R power, R thres1, R thres2);\
    void X(svd_pow)(X(mat) *A, R power);\
    void X(expm)(X(mat) **out, R alpha, const X(mat) *A, R beta);

#endif
