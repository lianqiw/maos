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
/**
 * \file gpu_math.cu
 * 
 * Wraps cuda routines for CPU data type.
 * */
#include "cublas.h"
#include "utils.h"
#include "gpu_math.h"
#include "../../math/gpu_ext.h"
/*Whether the functions below are used by the math routines (gpu_ext_enable()).*/
static int gpu_ext_on=0;
#if CUDA_VERSION>10000
/**
 * Compute svd
 * */
#define GPU_SVD(X,R,TG)\
int gpu_##X##svd(X##mat **U_, R##mat **S_, X##mat **Vt_, const X##mat *A_){\
	if(!gpu_ext_on) return -1;\
	int cuda_dedup_save=cuda_dedup; cuda_dedup=0;\
	NumArray<TG, Gpu> U, Vt, A;\
	NumArray<Real, Gpu> S;\
	stream_t stream;\
	cp2gpu(A, A_, stream);\
	cusvd(U, S, Vt, A, stream);\
	cp2cpu(U_, U, stream);\
	cp2cpu(S_, S, stream);\
	cp2cpu(Vt_, Vt, stream);\
	cuda_dedup=cuda_dedup_save;\
	return 0;\
}
GPU_SVD(d, d, Real);
GPU_SVD(c, d, Comp);
GPU_SVD(s, s, Real);
GPU_SVD(z, s, Comp);

/**
 * Invert matrix (pow=-1) or raise power of a matrix with svd.
 * */
#define GPU_SVD_POW(X,TG, RG)\
int gpu_##X##svd_pow(X##mat *A_, real pow, real thres1, real thres2){\
	if(!gpu_ext_on) return -1;\
	int cuda_dedup_save=cuda_dedup; cuda_dedup=0;\
	NumArray<TG, Gpu> A;\
	stream_t stream;\
	cp2gpu(A, A_, stream);\
	cusvd_pow(A, (RG)pow, (RG)thres1, (RG)thres2, stream);\
	cp2cpu(&A_, A, stream);\
	cuda_dedup=cuda_dedup_save;\
	return 0;\
}
GPU_SVD_POW(d, Real, Real)
GPU_SVD_POW(c, Comp, Real)
GPU_SVD_POW(s, Real, Real)
GPU_SVD_POW(z, Comp, Real)

/**
 * matrix multplication in gpu
 */
#define GPU_GEMM(X,TC,TG)\
int gpu_##X##gemm(X##mat **C_, TC beta, const X##mat *A_, const X##mat *B_, const char trans[2], TC alpha){\
	if(!gpu_ext_on) return -1;\
	int cuda_dedup_save=cuda_dedup; cuda_dedup=0;\
	NumArray<TG, Gpu>A, B, C;\
	stream_t stream;\
	cp2gpu(A, A_, stream);\
	cp2gpu(B, B_, stream);\
	if(*C_) cp2gpu(C, *C_, stream);\
	TG beta2, alpha2;\
	type_convert(&beta2, &beta, 1);\
	type_convert(&alpha2, &alpha, 1);\
	cugemm(C, beta2, A, B, trans, alpha2, stream);\
	cp2cpu(C_, C, stream);\
	cuda_dedup=cuda_dedup_save;\
	return 0;\
}
GPU_GEMM(d, real, Real);
GPU_GEMM(c, dcomplex, Comp);
GPU_GEMM(s, float, Real);
GPU_GEMM(z, fcomplex, Comp);

#define GPU_FFT(X, TG, FFT_T)\
int gpu_##X##fft2(X##mat *A_, int direction){\
	if(!gpu_ext_on) return -1;\
	int cuda_dedup_save=cuda_dedup; cuda_dedup=0;\
	NumArray<TG, Gpu>A;\
	stream_t stream;\
	cp2gpu(A, A_, stream);\
	cufftHandle plan;\
	DO(cufftPlan2d(&plan, A.Ny(), A.Nx(), FFT_T));/*row major: x (fastest) is last*/\
	CUFFT(plan, A(), direction==-1?CUFFT_FORWARD:CUFFT_INVERSE);/*as FFTW: -1 is forward*/\
	cp2cpu(&A_, A, stream);\
	cufftDestroy(plan);\
	cuda_dedup=cuda_dedup_save;\
	return 0;\
}
GPU_FFT(c, Comp, CUFFT_C2C);
GPU_FFT(z, Comp, CUFFT_C2C);

#endif
/**
   Enable or disable the GPU versions of svd, svd_pow, gemm (d, c, s, z) and
   fft2 (c, z) above, which the math routines call for large arrays (see
   math/gpu_ext.h). They are defined in this file so that calling this function
   links them (they replace the weak placeholders of math/gpu_ext.c). Not
   enabled for CUDA_ARCH<600.

   @param[in] enable 1 to enable, 0 to disable.
   @return Whether they are used: a GPU is available (and CUDA_VERSION>10000).
*/
int gpu_ext_enable(int enable){
	int ngpu=0;
	if(cudaGetDeviceCount(&ngpu)!=cudaSuccess) ngpu=0;
#if CUDA_ARCH >=600 && CUDA_VERSION>10000
	gpu_ext_on=enable&&ngpu>0;
	if(gpu_ext_on) dbg("Using GPU for fft2, svd, svd_pow and gemm of large arrays.\n");
#else
	(void)enable;
	dbg("GPU is not used for fft2, svd, svd_pow and gemm of large arrays because the GPU architecture or CUDA is too old.\n");
#endif
	return gpu_ext_on;
}
