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

/**
   Initialize the random number generator state of each thread.

   @param[out] rstat Random number generator state, one per thread.
   @param[in] seed Seed.
*/
__global__ static void setup_rand(curandState* rstat, int seed){
	int id=threadIdx.x+blockIdx.x*blockDim.x;
	curand_init(seed, id, 0, &rstat[id]);
}

/**
   Add Gaussian noise to geometric gradients with the NEA (Cholesky factor
   with xx, yy, xy terms) of each subaperture.
   Notice that both blocks and threads are partitioning isa

   @param[in,out] g Gradients, x then y, noise added in place.
   @param[in] nea NEA standard deviation, 3*nsa (xx, yy, xy).
   @param[in] nsa Number of subapertures.
   @param[in,out] rstat Random number generator state, one per thread.
*/
static __global__ void
add_geom_noise_do(Real* restrict g, const Real* restrict nea, int nsa, curandState* restrict rstat){
	const int id=threadIdx.x+blockIdx.x*blockDim.x;
	curandState lstat=rstat[id];
	const int nstep=blockDim.x*gridDim.x;
	for(int i=id; i<nsa; i+=nstep){
		Real n1=curand_normal(&lstat);
		Real n2=curand_normal(&lstat);
		g[i]+=n1*nea[i];
		g[i+nsa]+=n2*nea[i+nsa]+n1*nea[i+nsa*2];/*cross term. */
	}
	rstat[id]=lstat;
}

/**
   Draw a Poisson random number with mean xm. Uses a normal approximation for xm>200.

   @param[in,out] rstat Random number generator state.
   @param[in] xm Mean.
   @return The random number.
*/
__device__ static Real curandp(curandState* rstat, Real xm){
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
   and Gaussian read out noise, then subtract the background correction.

   @param[in,out] ints0 Subaperture images, pixpsa per subaperture, noise added in place.
   @param[in] nsa Number of subapertures.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] bkgrnd Background per pixel.
   @param[in] bkgrndc Background correction per pixel.
   @param[in] bkgrnd2s Additional background per pixel, or NULL.
   @param[in] bkgrnd2cs Additional background correction per pixel, or NULL.
   @param[in] qe Quantum efficiency per pixel, or NULL.
   @param[in] rne Read out noise standard deviation.
   @param[in,out] rstat Random number generator state, one per thread.
*/
__global__ static void addnoise_do(Real* restrict ints0, int nsa, int pixpsa, Real bkgrnd, Real bkgrndc,
	const Real* restrict bkgrnd2s, const Real* restrict bkgrnd2cs, const Real* restrict qe, Real rne, curandState* rstat){
	const int id=threadIdx.x+blockIdx.x*blockDim.x;
	const int nstep=blockDim.x*gridDim.x;
	curandState lstat=rstat[id];
	for(int isa=id; isa<nsa; isa+=nstep){
		Real* restrict ints=ints0+isa*pixpsa;
		const Real* restrict bkgrnd2=bkgrnd2s?(bkgrnd2s+isa*pixpsa):NULL;
		const Real* restrict bkgrnd2c=bkgrnd2cs?(bkgrnd2cs+isa*pixpsa):NULL;
		for(int ipix=0; ipix<pixpsa; ipix++){
			Real tot=(ints[ipix]+bkgrnd+(bkgrnd2?bkgrnd2[ipix]:0));
			Real corr=bkgrnd2c?(bkgrnd2c[ipix]+bkgrndc):bkgrndc;
			if(qe){
				ints[ipix]=(curandp(&lstat, tot*qe[ipix])+rne*curand_normal(&lstat))/qe[ipix]-corr;
			} else{
				ints[ipix]=curandp(&lstat, tot)+rne*curand_normal(&lstat)-corr;
			}
		}
	}
	rstat[id]=lstat;
}

/**
   Free the generator states.
*/
cunoise_t::~cunoise_t(){
	if(rstat) cudaFree(rstat);
}
/**
   Free the generator states (no noise until seeded again).
*/
void cunoise_t::clear(){
	if(rstat) cudaFree(rstat);
	rstat=NULL;
	nalloc=0;
}
/**
   Seed the generators for nsa subapertures in the current GPU. The states are
   allocated once and reused when seeded again.

   @param[in] nsa Number of subapertures.
   @param[in] seed The seed.
*/
void cunoise_t::seed(int nsa, int seed){
	if(nsa<RAND_THREAD){
		nthread=nsa;//number of threads
		nblock=1;//number of blocks
	} else{
		nthread=RAND_THREAD;
		nblock=(nsa+RAND_THREAD-1)/RAND_THREAD;
	}
	if(!rstat||nalloc<(long)nthread*nblock){
		if(rstat) cudaFree(rstat);
		nalloc=(long)nthread*nblock;
		DO(cudaMalloc(&rstat, nalloc*sizeof(curandState)));
	}
	setup_rand<<<nblock, nthread>>>(rstat, seed);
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
	if(!rstat) error("The noise is not seeded\n");
	addnoise_do<<<nblock, nthread, 0, stream>>>(ints, nsa, npix, bkgrnd, bkgrndc, bkgrnd2, bkgrnd2c, qe, rne, rstat);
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
	if(!rstat) error("The noise is not seeded\n");
	add_geom_noise_do<<<nblock, nthread, 0, stream>>>(grad, nea, nsa, rstat);
}
