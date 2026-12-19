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
#ifndef AOS_MATH_GPU_EXT_H
#define AOS_MATH_GPU_EXT_H
#include "type.h"
/**
   \file gpu_ext.h

   GPU versions of svd, svd_pow, gemm, and fft2 that the math routines use for
   large arrays. They return 0 if done, and nonzero if not (then the CPU
   computes). gpu_ext.c has weak placeholders that return -1; the functions of
   cuda/math/gpu_math.cu replace them when linked, and work only after
   gpu_ext_enable() (in the same file, so that calling it links them). They
   have C linkage also in C++, so that the C++ math (CC=g++) and the CUDA code,
   whose complex types differ (std::complex and double2), use the same symbols.
*/
#ifdef __cplusplus
extern "C"{
#endif
#define AOS_GPU_EXT_DECL(X, R, T)\
	int gpu_##X##svd(X##mat **U, R##mat **S, X##mat **Vt, const X##mat *A);\
	int gpu_##X##svd_pow(X##mat *A, real power, real thres1, real thres2);\
	int gpu_##X##gemm(X##mat **C, T beta, const X##mat *A, const X##mat *B, const char trans[2], T alpha);
AOS_GPU_EXT_DECL(d, d, real)
AOS_GPU_EXT_DECL(c, d, comp)
AOS_GPU_EXT_DECL(s, s, float)
AOS_GPU_EXT_DECL(z, s, fcomplex)
int gpu_cfft2(cmat *A, int dir);
int gpu_zfft2(zmat *A, int dir);
#ifdef __cplusplus
}
#endif
#endif
