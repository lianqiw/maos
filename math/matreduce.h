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
#ifndef AOS_MATH_MATREDUCE_H
#define AOS_MATH_MATREDUCE_H
#ifndef AOS_LIB_TYPE
#error "Don't include this file directly"
#endif
/**
   \file matreduce.h
   Reductions of arrays: sum, mean, trace, minimum and maximum, sorting.
*/
/*all types*/
#define AOS_MATREDUCE_DEF(X,T,R)\
    T X(vecsum)(const T*restrict p, long np) CHECK_UNUSED_RESULT;\
    T X(sum)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    T X(mean)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    T X(trace)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    void X(vecmaxmin)(const T *restrict p, long N, R *max, R *min);\
    T X(vecdot)(const T *restrict p1, const T *restrict p2, const R *restrict p3, long n);\
    void X(vecnormalize_sum)(T *restrict p, long nloc, T norm);\
    void X(vecnormalize_sumabs)(T *restrict p, long nloc, T norm);\
    R X(vecabsmax)(const T *restrict p, long n) CHECK_UNUSED_RESULT;\
    void X(maxmin)(const X(mat) *A, R* max, R* min);\
    R X(max)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    R X(absmax)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    R X(min)(const X(mat) *A) CHECK_UNUSED_RESULT;\
    R X(sumabs)(const X(mat) *in) CHECK_UNUSED_RESULT;\
    R X(sumsq)(const X(mat) *in) CHECK_UNUSED_RESULT;\
    R X(sumdiffsq)(const X(mat)*A, const X(mat)*B) CHECK_UNUSED_RESULT;\
    T X(cellsum)(const X(cell) *A);\
    X(mat)* X(cellsum_each)(const X(cell) *A);

/*real types only*/
#define AOS_RMATREDUCE_DEF(X,T,R)\
    void X(sort)(X(mat) *A, int ascend);\
    X(mat) *X(unique)(const X(mat) *input, int ascend) CHECK_UNUSED_RESULT;

#endif
