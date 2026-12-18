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
#ifndef AOS_MATH_MATIMAGE_H
#define AOS_MATH_MATIMAGE_H
#ifndef AOS_LIB_TYPE
#error "Don't include this file directly"
#endif
/**
   \file matimage.h
   Image and geometry operations: shapes, rotation, embedding, centroid and peak finding, Gaussian fitting, encircled energy.
*/
/*all types*/
#define AOS_MATIMAGE_DEF(X,XR,T,R)\
    int X(circle)(X(mat) *A, R cx, R cy, R dx, R dy, R r, T val);\
    int X(rectangle)(X(mat) *A, R cx, R cy, R rx, R ry, R theta, T val);\
    void X(rotvec)(X(mat) *A, const R theta);\
    void X(rotvect)(X(mat) *A, const R theta);\
    void X(rotcov)(X(mat) **B0, const X(mat) *A, R theta);\
    void X(corr)(X(mat) **corr, const X(mat) *A, const X(mat) *B);\
    void X(parabolic_peak_3x3)(R grad[2], const X(mat) *corr);\
    R X(cog)(R grad[2], const X(mat) *i0,R offsetx, R offsety, R thres, R bkgrnd, R flux, const X(mat) *mask);\
    void X(shift_fft)(X(mat) *A, R sx, R sy);\
    void X(shift2center)(X(mat) *A, R offsetx, R offsety);\
    void X(embed)(X(mat) *restrict A, const X(mat) *restrict B, const R theta);\
    void X(embedd)(X(mat) *restrict A, const XR(mat) *restrict B, const R theta);\
    R X(fwhm)(X(mat) *A);\
    void X(gauss_fit)(R*mr, R*ma, R*mb, R*theta, R*amp, X(mat)**img, const X(mat)*A, R thres);\
    R X(gauss_sigma)(const X(mat)*A, R thres);\
    R X(fwhm_gauss)(const X(mat) *A);\
    void X(maprot)(anyarray A_, real theta);\
    X(mat)* X(fft_derivative)(const X(mat) *i0, R theta) CHECK_UNUSED_RESULT;\
    void X(blend)(X(mat) *restrict A, X(mat) *restrict B, int overlap);

/*real types only*/
#define AOS_RMATIMAGE_DEF(X,XR,T,R)\
    R X(parabolic_peak_1d)(const X(mat) *corr);\
    void X(parabolic_peak_sum)(R grad[2], const X(mat) *corr, int nbox);\
    X(mat) *X(enc)(const X(mat) *A, const X(mat) *dvec, int type, int nthread) CHECK_UNUSED_RESULT;

#endif
