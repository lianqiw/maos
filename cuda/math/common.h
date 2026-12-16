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
#ifndef AOS_CUDA_COMMON_H
#define AOS_CUDA_COMMON_H
#define AOS_CUDA_H //prevents numtype.h from defining complex number operations
/**
 * Notice that multiple routines uses stream=0 as default parameter to be used during preparation. When stream==0, all other stream operation should be blocked to ensure data integrity. So
 * 		1. CUDA_API_PER_THREAD_DEFAULT_STREAM should not be defined
 * 		2. stream should be created with default behavior, not unblocking.
 * */

//#define CUDA_API_PER_THREAD_DEFAULT_STREAM 1 #DO NOT Enable
#ifdef HAVE_CONFIG_H
#include "config.h"
#endif
#define DISABLE_CUSPARSE_DEPRECATED
#include <cuda.h>
#include <cuda_runtime_api.h>
#include <cublas_v2.h>
#include <cusparse_v2.h>
#include <cufft.h>
#include <cuComplex.h>
#include <cuda_profiler_api.h>
#include <cusolverDn.h>
#if CPU_SINGLE==0
	typedef double2 dcomplex;
#else
	typedef float2 dcomplex;
#endif
typedef float2 fcomplex;
#include "gpu_math.h"
#define NG1D 128
#define NG2D 8
#define WRAP_SIZE 32
#define REDUCE_WRAP 8
#define DIM_REDUCE (WRAP_SIZE*REDUCE_WRAP)
/*The maximum number of blocks of the deterministic reductions, whose partial sums are added in a
  fixed order: a constant, not from the device, so that the results do not depend on the GPU.*/
#define NREDUCE 1024
/*The transposed ray tracing (map2map_do) and the gradient operator transpose
  (gpu_gpt_do in cuda/aos/tomo.cu) accumulate with atomicAdd when 1. When 0
  (default), each output point is summed by one thread in a fixed order, so the
  result does not change between runs. Set with -DCUDA_ATOMIC_TRANSPOSE=1.*/
#ifndef CUDA_ATOMIC_TRANSPOSE
#define CUDA_ATOMIC_TRANSPOSE 0
#endif
#if CUDA_DOUBLE
typedef double2 Comp;
typedef double  Real;
//typedef dmat rmat;
#define CUSP(A) cusparseD##A
#define CUBL(A) cublasD##A
#define CUDA_R CUDA_R_64F
#define X(A) d##A
#define XC(A) c##A
#define Z(A) A
#define FFT_T_C2C CUFFT_Z2Z
#define FFT_T_C2R CUFFT_Z2D
#define FFT_T_R2C CUFFT_D2Z
#define FFT_C2C cufftExecZ2Z
#define FFT_C2R cufftExecZ2D
#define FFT_R2C cufftExecD2Z
#define MCU_REAL M_DBL
#define MCU_COMP M_CMP
#else
typedef float2 Comp;
typedef float Real;
//typedef smat rmat;
#define CUSP(A) cusparseS##A
#define CUBL(A) cublasS##A
#define CUDA_R CUDA_R_32F
#define X(A) s##A
#define XC(A) z##A
#define Z(A) A##f
#define FFT_T_C2C CUFFT_C2C
#define FFT_T_C2R CUFFT_C2R
#define FFT_T_R2C CUFFT_R2C
#define FFT_C2C cufftExecC2C
#define FFT_C2R cufftExecC2R
#define FFT_R2C cufftExecR2C
#define MCU_REAL M_FLT
#define MCU_COMP M_ZMP
#endif
#if defined (DLONG) && 0
#define CUSPARSE_INDEX CUSPARSE_INDEX_64I
typedef spint Spint;
#else
#define CUSPARSE_INDEX CUSPARSE_INDEX_32I //CUDA < 10.0 can only use integer indices
typedef int Spint;
#endif
#undef EPS
#if CUDA_DOUBLE && !CPU_SINGLE
#define EPS 1.e-16
#else
#define EPS 1.e-6
#endif
typedef Real Real2[2];

/**
   Index of the current GPU in error messages: its CUDA index (a weak
   placeholder in runtime.cu), or, when cuda/sim/cudata.cu is linked (maos), its
   nvidia-smi index once maos has selected its GPUs.
*/
int current_gpu();
#define TO_IMPLEMENT error("Please implement")
/**
   Complex multiplication of single precision numbers.

   @param[in] a First operand.
   @param[in] b Second operand.
   @return a*b.
*/
static inline __host__ __device__ float2 operator*(const float2& a, const float2& b){
	return cuCmulf(a, b);
}
/**
   Complex addition of single precision numbers.

   @param[in] a First operand.
   @param[in] b Second operand.
   @return a+b.
*/
static inline __host__ __device__ float2 operator+(const float2& a, const float2& b){
	return cuCaddf(a, b);
}
/**
   In place complex multiplication: a*=b.

   @param[in,out] a Complex number to multiply.
   @param[in] b Complex multiplier.
   @return Reference to a.
*/
static inline __host__ __device__ float2& operator*=(float2& a, const float2& b){
	a=cuCmulf(a, b);
	return a;
}
/**
   Scale a single precision complex number by a real number.

   @param[in] a Complex number.
   @param[in] b Real scaling factor.
   @return a*b.
*/
static inline __host__ __device__ float2 operator*(const float2& a, const float b){
	float2 tmp;
	tmp.x=a.x*b;
	tmp.y=a.y*b;
	return tmp;
}
/**
   In place scaling of a single precision complex number by a real number.

   @param[in,out] a Complex number to scale.
   @param[in] b Real scaling factor.
   @return Reference to a.
*/
static inline __host__ __device__ float2& operator*=(float2& a, const float b){
	a.x*=b;
	a.y*=b;
	return a;
}
/**
   Complex multiplication of double precision numbers.

   @param[in] a First operand.
   @param[in] b Second operand.
   @return a*b.
*/
static inline __host__ __device__ double2 operator*(const double2& a, const double2& b){
	return cuCmul(a, b);
}
/**
   Complex addition of double precision numbers.

   @param[in] a First operand.
   @param[in] b Second operand.
   @return a+b.
*/
static inline __host__ __device__ double2 operator+(const double2& a, const double2& b){
	return cuCadd(a, b);
}
/**
   In place complex multiplication: a*=b.

   @param[in,out] a Complex number to multiply.
   @param[in] b Complex multiplier.
   @return Reference to a.
*/
static inline __host__ __device__ double2& operator*=(double2& a, const double2& b){
	a=cuCmul(a, b);
	return a;
}
/**
   Scale a double precision complex number by a real number.

   @param[in] a Complex number.
   @param[in] b Real scaling factor.
   @return a*b.
*/
static inline __host__ __device__ double2 operator*(const double2& a, const double b){
	double2 tmp;
	tmp.x=a.x*b;
	tmp.y=a.y*b;
	return tmp;
}
/**
   In place scaling of a double precision complex number by a real number.

   @param[in,out] a Complex number to scale.
   @param[in] b Real scaling factor.
   @return Reference to a.
*/
static inline __host__ __device__ double2& operator*=(double2& a, const double b){
	a.x*=b;
	a.y*=b;
	return a;
}
/**
   Convert a number of type N to type M. Specializations below handle
   conversion between complex precisions and from real to complex (imaginary
   part set to 0).

   @param[out] out Converted value.
   @param[in] in Value to convert.
*/
template<typename M, typename N>
__device__ __host__ void type_convert(M& out, const N in){
	out=static_cast<M>(in);
}
template<>
__device__ __host__ inline void type_convert<float2, double2>(float2& out, const double2 in){
	out.x=static_cast<float>(in.x);
	out.y=static_cast<float>(in.y);
}
template<>
__device__ __host__ inline void type_convert<double2, float2>(double2 &out, const float2 in){
	out.x=static_cast<double>(in.x);
	out.y=static_cast<double>(in.y);
}
template<>
__device__ __host__ inline void type_convert<float2, float>(float2& out, const float in){
	out.x=in;
	out.y=0;
}
template<>
__device__ __host__ inline void type_convert<float2, double>(float2 &out, const double in){
	out.x=in;
	out.y=0;
}
template<>
__device__ __host__ inline void type_convert<double2, float>(double2 &out, const float in){
	out.x=in;
	out.y=0;
}
template<>
__device__ __host__ inline void type_convert<double2, double>(double2 &out, const double in){
	out.x=in;
	out.y=0;
}
extern int NULL_STREAM;
#define CUDA_CHECK_ERROR DO(cudaGetLastError())
#define DO(A...) ({int _ans=(int)(A); if(_ans!=0&& _ans!=cudaErrorNotReady){print_backtrace(); error("GPU %d error %d, %s\n", current_gpu(), _ans, cudaGetErrorString((cudaError_t)_ans));}})
#define DORELAX(A...) ({int _ans=(int)(A); static int _counter=0; if(_ans!=0&& _ans!=cudaErrorNotReady){_counter++; if(_counter>5) error("GPU %d error %d, %s\n", current_gpu(), _ans, cudaGetErrorString((cudaError_t)_ans));else warning("GPU %d error %d, %s\n", current_gpu(), _ans, cudaGetErrorString((cudaError_t)_ans));}})
#define adpind(A,i) ((A)->nx>1?(A)->p[i]:(A)->p[0])

/*Grid of an element-wise kernel (a grid-stride loop) over nsa elements with nb
  threads per block: one thread per element. Not capped (as by NG1D before):
  ray tracing of 10^6 points ran 2-5 times slower with 128 blocks. The result
  does not depend on it, unlike the number of partial sums of REDUCE().*/
#define DIM(nsa,nb) (int)(((long)(nsa)+(nb)-1)/(nb)),(int)MIN((nsa),(nb))
/*
  Indices of the thread in kernels: kernels use these instead of the CUDA
  built-in variables (threadIdx, blockIdx, blockDim, gridDim), so that a port
  to another GPU API replaces only these. Unsigned as the built-in ones.
*/
#ifdef __CUDACC__
__device__ static __forceinline__ unsigned int tid_x(){ return threadIdx.x; }/**<Thread index in the block along x*/
__device__ static __forceinline__ unsigned int tid_y(){ return threadIdx.y; }/**<Thread index in the block along y*/
__device__ static __forceinline__ unsigned int tid_z(){ return threadIdx.z; }/**<Thread index in the block along z*/
__device__ static __forceinline__ unsigned int bid_x(){ return blockIdx.x; }/**<Block index along x*/
__device__ static __forceinline__ unsigned int bid_y(){ return blockIdx.y; }/**<Block index along y*/
__device__ static __forceinline__ unsigned int bid_z(){ return blockIdx.z; }/**<Block index along z*/
__device__ static __forceinline__ unsigned int bdim_x(){ return blockDim.x; }/**<Block size along x*/
__device__ static __forceinline__ unsigned int bdim_y(){ return blockDim.y; }/**<Block size along y*/
__device__ static __forceinline__ unsigned int bdim_z(){ return blockDim.z; }/**<Block size along z*/
__device__ static __forceinline__ unsigned int gdim_x(){ return gridDim.x; }/**<Number of blocks along x*/
__device__ static __forceinline__ unsigned int gdim_y(){ return gridDim.y; }/**<Number of blocks along y*/
__device__ static __forceinline__ unsigned int gdim_z(){ return gridDim.z; }/**<Number of blocks along z*/
#endif
#define REDUCE(nsa) MIN((nsa+DIM_REDUCE-1)/DIM_REDUCE,NG1D), DIM_REDUCE
//Launch kernel configured to handled nz nx*ny array indexing, 
#define DIM3(nx,ny,nb,nz) dim3(MIN((nx+nb-1)/(nb),NG2D),MIN((ny+nb-1)/(nb),NG2D),nz),dim3(MIN(nx,nb),MIN(ny,nb))
#define DIM2(nx,ny,nb) DIM3(nx,ny,nb,1)

#if TIMING == 1
#define ctoc(A)						\
    if(itoc==ntoc) error("please enlarge ntoc");	\
    cudaEventCreate(&events[itoc]);			\
    nametoc[itoc]=A;					\
    cudaEventRecord(events[itoc], stream);		\
    itoc++;					

#define ctoc_init(nin)				\
    const int ntoc=nin;				\
    cudaEvent_t events[ntoc]={0};		\
    const char *nametoc[ntoc]={0};		\
    int itoc=0;					\
    ctoc("init");				\

#define ctoc_final(A...)						\
    CUDA_SYNC_STREAM;							\
    float ms;								\
    char msg[1024];							\
    int ct=snprintf(msg, sizeof(msg), A);				\
    ct+=snprintf(msg+ct, sizeof(msg)-ct, ":");				\
    for(int ii=1; ii<itoc; ii++){					\
	DO(cudaEventElapsedTime(&ms, events[ii-1], events[ii]));	\
	ct+=snprintf(msg+ct,sizeof(msg)-ct," %s %.1f,",nametoc[ii],ms); \
    }									\
    DO(cudaEventElapsedTime(&ms, events[0], events[itoc-1]));		\
    info("%s Tot %.1f ms\n", msg, ms);					\
    for(int ii=0; ii<itoc; ii++){					\
	DO(cudaEventDestroy(events[ii]));				\
	events[ii]=0;							\
    }

#else
#define ctoc(A)
#define ctoc_init(A)
#define ctoc_final(A...)
#endif

/**
   Type of the partial sums and accumulations of the reductions (sum, inner
   products, piston/tip/tilt): double, also in single precision, so that the
   results do not depend on the order of the partial sums more than needed. A
   GPU without double precision would make it float (with compensated
   summation).
*/
typedef double Acc;
#include "runtime.h"
#include "fft.h"
#endif
