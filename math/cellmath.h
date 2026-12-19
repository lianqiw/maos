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
#ifndef AOS_MATH_CELLMATH_H
#define AOS_MATH_CELLMATH_H
#ifndef AOS_LIB_TYPE
#error "Don't include this file directly"
#endif
/**
   \file cellmath.h
   Arithmetic and linear algebra of cell arrays (which may hold dense or sparse arrays).
*/
/*all types*/
#define AOS_CELLMATH_DEF(X,XR,T,R)\
    void X(cellzero)(X(cell) *dc);\
    void X(cellcp)(X(cell)** out0, const X(cell)*in);\
    R X(cellnorm)(const X(cell) *in);\
    void X(cellscale)(anyarray A, R w);\
    T X(celldot)(const X(cell)*A, const X(cell)*B);\
    void X(cellcwm)(X(cell) *B, const X(cell) *A);\
    X(cell)* X(cellinvspd)(X(cell) *A) CHECK_UNUSED_RESULT;\
    X(cell)* X(cellinv)(X(cell) *A) CHECK_UNUSED_RESULT;\
    X(cell)* X(cellinvspd_each)(X(cell) *A) CHECK_UNUSED_RESULT;\
    X(cell)* X(cellpinv_thres)(const X(cell) *A, const_anyarray W, R thres1, R thres2) CHECK_UNUSED_RESULT;\
    X(cell)* X(cellpinv)(const X(cell) *A, const_anyarray W) CHECK_UNUSED_RESULT;\
    void X(cellsvd_pow_thres)(X(cell) *A, R power, R thres1, R thres2);\
    void X(cellsvd_pow)(X(cell) *A, R power);\
    void X(cellcwpow)(X(cell)*A, R power);\
    void X(celldropzero)(X(cell) *B, R thres);\
    R X(cellreldiff)(const X(cell) *A, const X(cell) *B);\
    int X(cellclip)(X(cell) *Ac, R min, R max);\
    void X(cellmm)(panyarray C0, const_anyarray A, const_anyarray B, const char trans[2], const R alpha);\
    void X(mm_cell)(X(mat)** C0, const cell* A, const X(mat)* B, const char trans[2], const R alpha);\
    X(cell)* X(cellmm_new)(const X(cell)* A, const X(cell)* B, const char trans[2]);\
    void X(celladd)(panyarray pA, R ac, const_anyarray B, R bc);\
    void X(celladdI)(anyarray A, T alpha);\
    X(mat) *X(cell2m)(const_anyarray A) CHECK_UNUSED_RESULT;

#endif
