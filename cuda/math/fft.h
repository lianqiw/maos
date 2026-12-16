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
#ifndef AOS_CUDA_FFT_H
#define AOS_CUDA_FFT_H
/**
   \file fft.h
   FFT plans and their execution (cufft).
*/
#include "common.h"
/*
  Notice that the CUDA FFT 4.0 is not thread safe!. Our FFT is a work around of
  the problem by using mutex locking to makesure only 1 thread is calling FFT. */
#if CUDA_VERSION < 4010
extern pthread_mutex_t cufft_mutex;
#define LOCK_CUFFT LOCK(cufft_mutex)
#define UNLOCK_CUFFT UNLOCK(cufft_mutex)
#else /*cufft>=4.1 is thread safe. no need lock.*/
#define LOCK_CUFFT
#define UNLOCK_CUFFT
#endif

extern const char* cufft_str[];
/**
   Execute a complex to complex cufft plan from in to out in direction dir.
   The call is serialized with LOCK_CUFFT. Errors out on failure.

   @param[in] plan cufft plan.
   @param[in] in Input array on device.
   @param[out] out Output array on device. May equal in for in place transform.
   @param[in] dir Direction: CUFFT_FORWARD (-1) or CUFFT_INVERSE (1).
*/
static inline void CUFFT2(cufftHandle plan, Comp* in, Comp* out, int dir){
	LOCK_CUFFT;
	int _ans=FFT_C2C(plan, in, out, dir);
	UNLOCK_CUFFT;
	if(_ans){
		error("cufft failed: %s\n", cufft_str[_ans]);
	}
}
/**
   Execute a real to complex cufft plan. The call is serialized with
   LOCK_CUFFT. Errors out on failure.

   @param[in] plan cufft plan.
   @param[in] in Real input array on device.
   @param[out] out Complex output array on device.
*/
static inline void CUFFTR2C(cufftHandle plan, const Real* in, Comp* out){
	LOCK_CUFFT;
	int _ans=FFT_R2C(plan, (Real*)in, out);
	UNLOCK_CUFFT;
	if(_ans){
		error("cufft failed: %s\n", cufft_str[_ans]);
	}
}
/**
   Execute a complex to real cufft plan. The call is serialized with
   LOCK_CUFFT. Errors out on failure.

   @param[in] plan cufft plan.
   @param[in] in Complex input array on device.
   @param[out] out Real output array on device.
*/
static inline void CUFFTC2R(cufftHandle plan, const Comp* in, Real* out){
	LOCK_CUFFT;
	int _ans=FFT_C2R(plan, (Comp*)in, out);
	UNLOCK_CUFFT;
	if(_ans){
		error("cufft failed: %s\n", cufft_str[_ans]);
	}
}
#define CUFFT(plan,in,dir) CUFFT2(plan,in,in,dir)
/*FFT plans: made, bound to a stream, and freed only here (executed by CUFFT2(),
  CUFFT(), CUFFTR2C(), CUFFTC2R()).*/
typedef cufftHandle cuplan_t;/**<An FFT plan*/
/**Complex 2D FFT plan of an n0*n1 array (n0 is the slowest), in stream.*/
static inline cuplan_t cu_fft_plan2d(int n0, int n1, cudaStream_t stream){
	cufftHandle p;
	DO(cufftPlan2d(&p, n0, n1, FFT_T_C2C));
	DO(cufftSetStream(p, stream));
	return p;
}
/**Complex 2D FFT plan of nbatch contiguous n[0]*n[1] arrays (n[0] is the slowest), in stream.*/
static inline cuplan_t cu_fft_plan_many(int* n, int nbatch, cudaStream_t stream){
	cufftHandle p;
	DO(cufftPlanMany(&p, 2, n, NULL, 1, 0, NULL, 1, 0, FFT_T_C2C, nbatch));
	DO(cufftSetStream(p, stream));
	return p;
}
/**
   Real to complex (forward) or complex to real (inverse) 2D FFT plan of nbatch
   n[0]*n[1] arrays (n[0] is the slowest) spaced n[0]*n[1] elements apart. The
   stream is set by cu_fft_stream().
*/
static inline cuplan_t cu_fft_plan_real(int* n, int nbatch, int forward){
	cufftHandle p;
	int nembed[2]={n[0]*n[1], n[1]};
	DO(cufftPlanMany(&p, 2, n, nembed, 1, n[0]*n[1], nembed, 1, n[0]*n[1], forward?FFT_T_R2C:FFT_T_C2R, nbatch));
	return p;
}
/**Run plan p in stream.*/
static inline void cu_fft_stream(cuplan_t p, cudaStream_t stream){ DO(cufftSetStream(p, stream)); }
/**Free plan p (if set).*/
static inline void cu_fft_free(cuplan_t p){ if(p) cufftDestroy(p); }
#endif
