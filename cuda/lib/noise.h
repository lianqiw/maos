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
#ifndef AOS_CUDA_LIB_NOISE_H
#define AOS_CUDA_LIB_NOISE_H
#include "../math/cumath.h"
#include "cpu.h"
/**
   \file cuda/lib/noise.h
   Noise of WFS measurements in GPU.
*/
#define RAND_THREAD 32 //how many subapertures per block
struct curandStateXORWOW;
/**
   Random number generators for the noise of a WFS (one state per thread, a
   thread for up to RAND_THREAD subapertures), with photon, background, and
   read out noise of subaperture images, and Gaussian noise of gradients.
*/
class cunoise_t{
	struct curandStateXORWOW* rstat; /**<Random number generator state of each thread*/
	int nblock;                      /**<Number of blocks*/
	int nthread;                     /**<Number of threads per block*/
	long nalloc;                     /**<Number of allocated states*/
	cunoise_t(const cunoise_t&)=delete;
	cunoise_t& operator=(const cunoise_t&)=delete;
public:
	cunoise_t():rstat(0), nblock(0), nthread(0), nalloc(0){}
	~cunoise_t();
	/**Whether the generators are seeded.*/
	operator bool() const{ return rstat!=NULL; }
	void seed(int nsa, int seed);
	void clear();
	void ints(Real* ints, int nsa, int npix, Real bkgrnd, Real bkgrndc, const Real* bkgrnd2, const Real* bkgrnd2c,
		const Real* qe, Real rne, cudaStream_t stream);
	void grad(Real* grad, const Real* nea, int nsa, cudaStream_t stream);
};
#endif
