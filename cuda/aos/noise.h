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
   \file cuda/aos/noise.h
   Noise of WFS measurements in GPU.
*/
/**
   Random numbers for the noise of a WFS, with photon, background, and read out
   noise of subaperture images, and Gaussian noise of gradients. The generator
   is counter based (Philox): each pixel or subaperture of each call draws from
   its own sequence, numbered by the call count and the index, so the result
   does not depend on the number of threads, and no state is stored in GPU.
*/
class cunoise_t{
	unsigned long long rseed; /**<The seed*/
	unsigned long long count; /**<Number of calls since seeded, which numbers the sequences*/
	int seeded;               /**<Whether seeded*/
public:
	cunoise_t():rseed(0), count(0), seeded(0){}
	/**Whether the generators are seeded.*/
	operator bool() const{ return seeded; }
	void seed(int nsa, int seed);
	void clear();
	void ints(Real* ints, int nsa, int npix, Real bkgrnd, Real bkgrndc, const Real* bkgrnd2, const Real* bkgrnd2c,
		const Real* qe, Real rne, cudaStream_t stream);
	void grad(Real* grad, const Real* nea, int nsa, cudaStream_t stream);
};
#endif
