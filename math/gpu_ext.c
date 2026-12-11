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
#include "gpu_ext.h"
/*
  Weak placeholders of the GPU routines of gpu_ext.h, in their own object file
  so that they are not inlined into the callers. They return -1 (not done).
  The functions of cuda/math/gpu_math.cu replace them when linked.
*/
#define AOS_GPU_EXT_WEAK(X, R, T)\
__attribute__((weak)) int gpu_##X##svd(X##mat **U, R##mat **S, X##mat **Vt, const X##mat *A){\
	(void)U; (void)S; (void)Vt; (void)A;\
	return -1;\
}\
__attribute__((weak)) int gpu_##X##svd_pow(X##mat *A, real power, real thres1, real thres2){\
	(void)A; (void)power; (void)thres1; (void)thres2;\
	return -1;\
}\
__attribute__((weak)) int gpu_##X##gemm(X##mat **C, T beta, const X##mat *A, const X##mat *B, const char trans[2], T alpha){\
	(void)C; (void)beta; (void)A; (void)B; (void)trans; (void)alpha;\
	return -1;\
}
AOS_GPU_EXT_WEAK(d, d, real)
AOS_GPU_EXT_WEAK(c, d, comp)
AOS_GPU_EXT_WEAK(s, s, float)
AOS_GPU_EXT_WEAK(z, s, fcomplex)
__attribute__((weak)) int gpu_cfft2(cmat *A, int dir){
	(void)A; (void)dir;
	return -1;
}
__attribute__((weak)) int gpu_zfft2(zmat *A, int dir){
	(void)A; (void)dir;
	return -1;
}
