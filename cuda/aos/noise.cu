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
#include <curand_kernel.h>
#include "noise.h"

typedef curandStatePhilox4_32_10_t rstate_t;
/**
   The generator of sequence i of call count: Philox sequences are independent
   and reached in constant time.
*/
__device__ static inline void rand_init(rstate_t* rstat, unsigned long long seed, unsigned long long count, long i){
	curand_init(seed, (count<<32)+(unsigned long long)i, 0, rstat);
}
/**
   Add Gaussian noise to geometric gradients with the NEA (Cholesky factor
   with xx, yy, xy terms) of each subaperture, one thread per subaperture.

   @param[in,out] g Gradients, x then y, noise added in place.
   @param[in] nea NEA standard deviation, 3*nsa (xx, yy, xy).
   @param[in] nsa Number of subapertures.
   @param[in] seed The seed.
   @param[in] count Call count.
*/
static __global__ void
add_geom_noise_do(Real* restrict g, const Real* restrict nea, int nsa, unsigned long long seed, unsigned long long count){
	for(int i=tid_x()+bid_x()*bdim_x(); i<nsa; i+=bdim_x()*gdim_x()){
		rstate_t lstat;
		rand_init(&lstat, seed, count, i);
		Real n1=curand_normal(&lstat);
		Real n2=curand_normal(&lstat);
		g[i]+=n1*nea[i];
		g[i+nsa]+=n2*nea[i+nsa]+n1*nea[i+nsa*2];/*cross term. */
	}
}

/**
   Draw a Poisson random number with mean xm. Uses a normal approximation for xm>200.

   @param[in,out] rstat Random number generator state.
   @param[in] xm Mean.
   @return The random number.
*/
__device__ static Real curandp(rstate_t* rstat, Real xm){
	Real g, t, xmu;
	int x=0, xu;
	if(xm>200){
		x=(int)round(xm+curand_normal(rstat)*sqrt(xm));
	} else{
		while(xm>0){
			xmu=xm>12.f?12.f:xm;
			xm-=xmu;
			g=__expf(-xmu);
			xu=-1;
			t=1.f;
			while(t>g){
				xu++;
				t*=curand_uniform(rstat);
			}
			x+=xu;
		}
	}
	return x;
}

/**
   Add noise to pix images: photon (Poisson) noise of signal plus background,
   and Gaussian read out noise, then subtract the background correction. One
   thread per pixel.

   @param[in,out] ints Subaperture images, pixpsa per subaperture, noise added in place.
   @param[in] npix Number of pixels of all subapertures.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] bkgrnd Background per pixel.
   @param[in] bkgrndc Background correction per pixel.
   @param[in] bkgrnd2 Additional background per pixel (all pixels), or NULL.
   @param[in] bkgrnd2c Additional background correction per pixel, or NULL.
   @param[in] qe Quantum efficiency per pixel of a subaperture, or NULL.
   @param[in] rne Read out noise standard deviation.
   @param[in] seed The seed.
   @param[in] count Call count.
*/
__global__ static void addnoise_do(Real* restrict ints, long npix, int pixpsa, Real bkgrnd, Real bkgrndc,
	const Real* restrict bkgrnd2, const Real* restrict bkgrnd2c, const Real* restrict qe, Real rne,
	unsigned long long seed, unsigned long long count){
	for(long i=tid_x()+(long)bid_x()*bdim_x(); i<npix; i+=(long)bdim_x()*gdim_x()){
		rstate_t lstat;
		rand_init(&lstat, seed, count, i);
		const int ipix=i%pixpsa;
		Real tot=(ints[i]+bkgrnd+(bkgrnd2?bkgrnd2[i]:0));
		Real corr=bkgrnd2c?(bkgrnd2c[i]+bkgrndc):bkgrndc;
		if(qe){
			ints[i]=(curandp(&lstat, tot*qe[ipix])+rne*curand_normal(&lstat))/qe[ipix]-corr;
		} else{
			ints[i]=curandp(&lstat, tot)+rne*curand_normal(&lstat)-corr;
		}
	}
}

/**
   Stop adding noise until seeded again.
*/
void cunoise_t::clear(){
	seeded=0;
}
/**
   Seed the generators.

   @param[in] nsa Number of subapertures (unused: the generators have no state).
   @param[in] seed The seed.
*/
void cunoise_t::seed(int nsa, int seed){
	(void)nsa;
	rseed=(unsigned long long)(unsigned int)seed;
	count=0;
	seeded=1;
}
/**
   Add photon (Poisson) noise of the signal plus background and Gaussian read
   out noise to subaperture images, then subtract the background correction
   (see addnoise_do()).

   @param[in,out] ints Images, npix per subaperture.
   @param[in] nsa Number of subapertures.
   @param[in] npix Number of pixels per subaperture.
   @param[in] bkgrnd Background per pixel.
   @param[in] bkgrndc Background correction per pixel.
   @param[in] bkgrnd2 Background image (npix per subaperture), or NULL.
   @param[in] bkgrnd2c Background image correction, or NULL.
   @param[in] qe Quantum efficiency of each pixel, or NULL.
   @param[in] rne Read out noise standard deviation.
   @param[in] stream CUDA stream.
*/
void cunoise_t::ints(Real* ints, int nsa, int npix, Real bkgrnd, Real bkgrndc, const Real* bkgrnd2, const Real* bkgrnd2c,
	const Real* qe, Real rne, cudaStream_t stream){
	if(!seeded) error("The noise is not seeded\n");
	const long ntot=(long)nsa*npix;
	addnoise_do<<<DIM(ntot, 256), 0, stream>>>(ints, ntot, npix, bkgrnd, bkgrndc, bkgrnd2, bkgrnd2c, qe, rne, rseed, count++);
}
/**
   Add Gaussian noise to gradients with the NEA of each subaperture (see
   add_geom_noise_do()).

   @param[in,out] grad Gradients, x then y.
   @param[in] nea NEA (Cholesky factor) of each subaperture, xx, yy, xy.
   @param[in] nsa Number of subapertures.
   @param[in] stream CUDA stream.
*/
void cunoise_t::grad(Real* grad, const Real* nea, int nsa, cudaStream_t stream){
	if(!seeded) error("The noise is not seeded\n");
	add_geom_noise_do<<<DIM(nsa, 256), 0, stream>>>(grad, nea, nsa, rseed, count++);
}
