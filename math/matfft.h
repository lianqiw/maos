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
#ifndef AOS_MATH_MATFFT_H
#define AOS_MATH_MATFFT_H
#ifndef AOS_LIB_TYPE
#error "Don't include this file directly"
#endif
typedef struct fft_t fft_t;
/**
   \file matfft.h
   Layout of FFT arrays (fftshift, corners, tilt). See AOS_FFT_DEF for the FFT.
*/
/*all types*/
#define AOS_MATFFT_DEF(X,XR,T,R)\
    void X(fftshift)(X(mat) *A);\
    int X(cpcorner2center)(X(mat) *A, const X(mat)*B);\
    int X(shift)(X(mat)** B0, const X(mat)* A, int sx, int sy);

/*complex types only*/
#define AOS_CMATFFT_DEF(X,XR,T,R)\
    void X(embed_wvf)(X(mat) *restrict A, const R *opd, const R *amp, const long nopdx, const long nopdy, const R wvl, const R theta);\
    void X(cpcorner)(X(mat) *A, const X(mat) *restrict B, CEMBED flag);\
    void X(tilt_to)(X(mat) *otf, X(mat) *otfin, R sx, R sy, int peak_corner);\
    void X(tilt)(X(mat) *otf, R sx, R sy, int peak_corner);

/*FFT (complex types; the XR functions are for the real type)*/
#define AOS_FFT_DEF(X, XR)						\
    void X(fft_free_plan)(struct fft_t *fft);			\
    void X(fft2)(X(mat) *A, int dir);				\
    void X(fft2i)(X(mat) *A, int dir);				\
    void X(fft2s)(X(mat) *A, int dir);				\
    void X(fft2partial)(X(mat) *A, long ncomp, int dir);		\
    int X(fft2sub)(X(mat) *A, long iy0, long ny1, long ncomp, int dir);	\
    X(mat) *X(ffttreat)(X(mat) *A);				\
    void XR(fft_free_plan)(struct fft_t *fft);			\
    void XR(cell_fft2)(XR(cell) *dc, int dir);			\
    void XR(fft1plan_r2hc)(XR(mat) *out, int dir);		\
    void XR(fft1)(XR(mat) *A, int dir);

#endif
