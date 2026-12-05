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
#define TIMING 0
#include <curand_kernel.h>
#include "../math/cumath.h"
#include "accphi.h"
#include "wfs.h"
#include "cudata.h"
#if !USE_CPP
extern "C"
{
#endif
#include "../../maos/sim.h"
#include "../../maos/dither_utils.h"
#include "../../maos/powfs_utils.h"
#if !USE_CPP
}
#endif

extern const char* dirskysim;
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
   Compute ztilt over a square subaperture. One thread block per subaperture.
   Requires 3*blockDim.x*blockDim.y Real shared memory.

   @param[in,out] g Gradients, x then y, accumulated into.
   @param[in] opd OPD of all subapertures, nx*nx per subaperture.
   @param[in] nsa Number of subapertures.
   @param[in] dx Sampling of OPD (m).
   @param[in] nx Number of OPD points along each side of a subaperture.
   @param[in] imcc Inverse of piston/tip/tilt mode covariance, 3x3 per subaperture.
   @param[in] orig Origin (lower left corner) of each subaperture.
   @param[in] amp Amplitude, same layout as opd.
   @param[in] alpha Scaling factor.
*/
static __global__ void
cuztilt_do(Real* restrict g, Real* restrict opd, const int nsa, const Real dx, const int nx, Real* imcc,
	const Real(*orig)[2], const Real* restrict amp, Real alpha){
	extern __shared__ Real a0[];
	int idx=threadIdx.x+threadIdx.y*blockDim.x;
	Real* a[3];
	for(int i=0; i<3; i++){
		a[i]=a0+blockDim.x*blockDim.y*i;
		a[i][idx]=0;
	}
	const int isa=blockIdx.x;
	const int skip=isa*nx*nx;
	const Real ox=orig[isa][0];
	const Real oy=orig[isa][1];
	for(int iy=threadIdx.y; iy<nx; iy+=blockDim.y){
		const int skip2=skip+iy*nx;
		const Real y=iy*dx+oy;
		for(int ix=threadIdx.x; ix<nx; ix+=blockDim.x){
			const int ind=skip2+ix;
			const Real tmp=amp[ind]*opd[ind];
			a[0][idx]+=tmp;
			a[1][idx]+=tmp*(dx*ix+ox);
			a[2][idx]+=tmp*y;
		}
	}
	for(int step=(blockDim.x*blockDim.y)>>1;step>0;step>>=1){
		__syncthreads();
		if(idx<step){
			for(int i=0; i<3; i++){
				a[i][idx]+=a[i][idx+step];
			}
		}
	}
	__syncthreads();
	if(threadIdx.x<2&&threadIdx.y==0){
		Real(*restrict A)[3]=(Real(*)[3])(imcc+isa*9);
		atomicAdd(&g[isa+threadIdx.x*nsa],
			alpha*(+a[0][0]*A[0][threadIdx.x+1]
				   +a[1][0]*A[1][threadIdx.x+1]
				   +a[2][0]*A[2][threadIdx.x+1]));

	}
}
/**
   Compute z-tilt gradients over each of the nsa square subapertures of nx*nx
   points and add alpha times the result to g. Launches cuztilt_do on stream.

   @param[in,out] g Gradients, x then y, accumulated into.
   @param[in] opd OPD of all subapertures, nx*nx per subaperture.
   @param[in] nsa Number of subapertures.
   @param[in] dx Sampling of OPD (m).
   @param[in] nx Number of OPD points along each side of a subaperture.
   @param[in] imcc Inverse of piston/tip/tilt mode covariance, 3x3 per subaperture.
   @param[in] orig Origin (lower left corner) of each subaperture.
   @param[in] amp Amplitude, same layout as opd.
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
*/
void cuztilt(Real* restrict g, Real* restrict opd, const int nsa, const Real dx, const int nx, Real* imcc,
	const Real(*orig)[2], const Real* restrict amp, Real alpha, cudaStream_t stream){
	const int tx=32;
	cuztilt_do<<<nsa, dim3(tx, tx), tx* tx*3*sizeof(Real), stream>>>
		(g, opd, nsa, dx, nx, imcc, orig, amp, alpha);
}
/**
   Apply matched filter. One thread block per subaperture. Requires
   3*blockDim.x Real shared memory. \todo this implementation relies on shared variable. It
   is probably causing competition.

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] mtches Matched filter, 2 values (x, y) per pixel.
   @param[in] ints Subaperture images, pixpsa per subaperture.
   @param[in] sigmatch Signal level normalization: 0: none, 1: per subaperture
   by i0sum, 2: global by scale.
   @param[in] i0sum Sum of i0 per subaperture. Used if sigmatch is 1.
   @param[in] scale Global scaling factor. Used if sigmatch is 2.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] nsa Total number of subapertures (stride between x and y).
*/
__global__ static void
mtche_do(Real* restrict grad, Real(*mtches)[2], const Real* restrict ints,
	int sigmatch, const Real* restrict i0sum, Real scale, int pixpsa, int nsa){
	extern __shared__ Real g0[];
	Real* g[3];
	for(int i=0; i<3; i++){
		g[i]=g0+blockDim.x*i;
		g[i][threadIdx.x]=0;
	}
	int isa=blockIdx.x;
	ints+=isa*pixpsa;
	const Real(* const restrict mtche)[2]=mtches+pixpsa*isa;

	for(int ipix=threadIdx.x; ipix<pixpsa; ipix+=blockDim.x){
		g[0][threadIdx.x]+=mtche[ipix][0]*ints[ipix];
		g[1][threadIdx.x]+=mtche[ipix][1]*ints[ipix];
		g[2][threadIdx.x]+=ints[ipix];
	}
	for(int step=(blockDim.x)>>1;step>0;step>>=1){
		__syncthreads();
		if(threadIdx.x<step){
			for(int i=0; i<3; i++){
				g[i][threadIdx.x]+=g[i][threadIdx.x+step];
			}
		}
	}
	__syncthreads();
	if(threadIdx.x<2){
		if(sigmatch==1){/*normalize gradients according to siglev.*/
			Real scale_isa=i0sum[isa]/g[2][0];
			if(!(scale_isa<10 && scale_isa > 0)) scale_isa=1;
			g[threadIdx.x][0]*=scale_isa;
		} else if(sigmatch==2){/*normalize gradients according to subaperture averaged siglev.*/
			g[threadIdx.x][0]*=scale;
		}//else: do not normalize
		grad[isa+nsa*threadIdx.x]=g[threadIdx.x][0];
	}
}

/**
   Apply matched filter by launching mtche_do in batches of msa subapertures.

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] mtches Matched filter, 2 values (x, y) per pixel.
   @param[in] ints Subaperture images, pixpsa per subaperture.
   @param[in] sigmatch Signal level normalization: 0: none, 1: per subaperture
   by i0sum, 2: global by scale.
   @param[in] i0sum Sum of i0 per subaperture. Used if sigmatch is 1.
   @param[in] scale Global scaling factor. Used if sigmatch is 2.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] nsa Total number of subapertures (stride between x and y).
   @param[in] msa Maximum number of subapertures per kernel launch.
   @param[in] stream CUDA stream.
*/
static void
mtche(Real* restrict grad, Real(*mtches)[2], const Real* restrict ints, int sigmatch, const Real* restrict i0sum,
	Real scale, int pixpsa, int nsa, int msa, cudaStream_t stream){
	for(int isa=0; isa<nsa; isa+=msa){
		int ksa=MIN(msa, nsa-isa);
		mtche_do<<<ksa, 16, 16*3*sizeof(Real), stream>>>
			(grad+isa, mtches+pixpsa*isa, ints+pixpsa*isa, sigmatch, i0sum?i0sum+isa:0, scale, pixpsa, nsa);
	}
}
/**
   Apply windowed CoG. One thread block per subaperture. /todo: replace atomicAdd by reduction.

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] ints Subaperture images, nx*ny per subaperture.
   @param[in] scale1 Common scaling of the denominator. Used if scale2 is set.
   @param[in] scale2 If not NULL, the denominator is replaced by scale1*scale2[isa].
   @param[in] nx Number of pixels along x.
   @param[in] ny Number of pixels along y.
   @param[in] pixthetax Pixel size along x (rad).
   @param[in] pixthetay Pixel size along y (rad).
   @param[in] nsa Number of subapertures.
   @param[in] cogmask Pixel weighting mask, nx*ny per subaperture.
   @param[in] bkgrnd Background to subtract from each pixel.
   @param[in] srot If not NULL, rotation angle of each subaperture (radial pixels).
*/
__global__ static void
wcog_do(Real* grad, const Real* restrict ints, Real scale1, Real* scale2, 
	int nx, int ny, Real pixthetax, Real pixthetay, int nsa, Real* cogmask, Real bkgrnd, Real* srot){
	__shared__ Real sum[3];
	if(threadIdx.x==0&&threadIdx.y==0){//blockDim.x may be less than 3 (quad cell)
		sum[0]=sum[1]=sum[2]=0.f;
	}
	__syncthreads();
	int isa=blockIdx.x;
	ints+=isa*nx*ny;
	cogmask+=isa*nx*ny;
	const Real cx=(nx-1)*0.5f;//moments about the center: replacing sum[0] by scale only scales the result.
	const Real cy=(ny-1)*0.5f;
	//loop can be replaced if block dimension matches nx, ny exactly.
	for(int iy=threadIdx.y; iy<ny; iy+=blockDim.y){
		for(int ix=threadIdx.x; ix<nx; ix+=blockDim.x){
			Real im=(ints[ix+iy*nx]-bkgrnd)*cogmask[ix+iy*nx];
			atomicAdd(&sum[0], im);
			atomicAdd(&sum[1], im*(ix-cx));
			atomicAdd(&sum[2], im*(iy-cy));
		}
	}
	__syncthreads();
	if(threadIdx.x==0&&threadIdx.y==0){
		if(scale2){
			Real sum2=scale1*scale2[isa];
			sum[0]=sum2; //replace intensity by constant.
		}
		if(sum[0]>0){
			Real gx=sum[1]/sum[0]*pixthetax;
			Real gy=sum[2]/sum[0]*pixthetay;
			if(srot){
				Real s, c;
				Z(sincos)(srot[isa], &s, &c);
				Real tmp=gx*c-gy*s;
				gy=gx*s+gy*c;
				gx=tmp;
			}
			grad[isa]=gx;
			grad[isa+nsa]=gy;
		} else{
			grad[isa]=0;
			grad[isa+nsa]=0;
		}
	}
}
/**
   Accumulate the sum of the pixels that are included in CoG (above the threshold
   or weighted by the mask, after background subtraction) of all subapertures.
   One thread block per subaperture.

   @param[in,out] res Result in device memory, accumulated into.
   @param[in] ints Subaperture images, nx*ny per subaperture.
   @param[in] nxy Number of pixels per subaperture.
   @param[in] cogmask Pixel weighting mask, nxy per subaperture. If set, thres is ignored.
   @param[in] thres Pixels not exceeding thres after background subtraction are excluded.
   @param[in] bkgrnd Background to subtract from each pixel.
*/
__global__ static void
cogsum_do(Real* res, const Real* restrict ints, int nxy, const Real* cogmask, Real thres, Real bkgrnd){
	__shared__ Real sum;
	if(threadIdx.x==0&&threadIdx.y==0) sum=0.f;
	__syncthreads();
	ints+=blockIdx.x*nxy;
	if(cogmask) cogmask+=blockIdx.x*nxy;
	for(int i=threadIdx.x+threadIdx.y*blockDim.x; i<nxy; i+=blockDim.x*blockDim.y){
		Real im=ints[i]-bkgrnd;
		if(cogmask){
			atomicAdd(&sum, im*cogmask[i]);
		}else if(im>thres){
			atomicAdd(&sum, im);
		}
	}
	__syncthreads();
	if(threadIdx.x==0&&threadIdx.y==0){
		atomicAdd(res, sum);
	}
}
/**
   Apply thresholded CoG. One thread block per subaperture. /todo: replace atomicAdd by reduction.

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] ints Subaperture images, nx*ny per subaperture.
   @param[in] scale1 Common scaling of the denominator. Used if scale2 is set.
   @param[in] scale2 If not NULL, the denominator is replaced by scale1*scale2[isa].
   @param[in] nx Number of pixels along x.
   @param[in] ny Number of pixels along y.
   @param[in] pixthetax Pixel size along x (rad).
   @param[in] pixthetay Pixel size along y (rad).
   @param[in] nsa Number of subapertures.
   @param[in] thres Pixels not exceeding thres after background subtraction are excluded.
   @param[in] bkgrnd Background to subtract from each pixel.
   @param[in] srot If not NULL, rotation angle of each subaperture (radial pixels).
*/
__global__ static void
tcog_do(Real* grad, const Real* restrict ints, Real scale1, Real* scale2, 
	int nx, int ny, Real pixthetax, Real pixthetay, int nsa, Real thres, Real bkgrnd, Real* srot){
	__shared__ Real sum[3];
	if(threadIdx.x==0&&threadIdx.y==0){//blockDim.x may be less than 3 (quad cell)
		sum[0]=sum[1]=sum[2]=0.f;
	}
	__syncthreads();
	int isa=blockIdx.x;
	ints+=isa*nx*ny;
	const Real cx=(nx-1)*0.5f;//moments about the center: replacing sum[0] by scale only scales the result.
	const Real cy=(ny-1)*0.5f;
	//loop can be replaced if block dimension matches nx, ny exactly.
	for(int iy=threadIdx.y; iy<ny; iy+=blockDim.y){
		for(int ix=threadIdx.x; ix<nx; ix+=blockDim.x){
			Real im=ints[ix+iy*nx]-bkgrnd;
			if(im>thres){
				atomicAdd(&sum[0], im);
				atomicAdd(&sum[1], im*(ix-cx));
				atomicAdd(&sum[2], im*(iy-cy));
			}
		}
	}
	__syncthreads();
	if(threadIdx.x==0&&threadIdx.y==0){
		if(scale2){
			Real sum2=scale1*scale2[isa];
			sum[0]=sum2; //replace intensity by constant.
		}
		if(sum[0]>thres){
			Real gx=sum[1]/sum[0]*pixthetax;
			Real gy=sum[2]/sum[0]*pixthetay;
			if(srot){
				Real s, c;
				Z(sincos)(srot[isa], &s, &c);
				Real tmp=gx*c-gy*s;
				gy=gx*s+gy*c;
				gx=tmp;
			}
			grad[isa]=gx;
			grad[isa+nsa]=gy;
		} else{
			grad[isa]=0;
			grad[isa+nsa]=0;
		}
	}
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
   Apply field stop to the OPD: propagate to the focal plane, multiply by the
   field stop mask, propagate back, and replace opd by the unwrapped phase.

   @param[in,out] opd OPD, replaced by the field stop filtered OPD.
   @param[in] amp Amplitude.
   @param[in] embed Index of OPD points in the nembed*nembed FFT grid.
   @param[in] nembed Size of the FFT grid.
   @param[in] fieldstop Field stop mask in the focal plane.
   @param[in] wvl Wavelength (m).
   @param[in] fftplan FFT plan for nembed*nembed.
   @param[in] stream CUDA stream.
*/
static void
cu_fieldstop(curmat& opd, curmat& amp, int* embed, int nembed,
	curmat& fieldstop, Real wvl, cufftHandle fftplan, cudaStream_t stream){
	cucmat wvf(nembed, nembed);
	embed_wvf_do<<<DIM(opd.Nx(), 256), 0, stream>>>(wvf, opd, amp, embed, opd.Nx(), wvl);
	CUFFT(fftplan, wvf, CUFFT_FORWARD);
	cwm_do<<<DIM(wvf.N(), 256), 0, stream>>>(wvf(), fieldstop(), wvf.N());
	CUFFT(fftplan, wvf, CUFFT_INVERSE);
	unwrap_phase_do<<<DIM(opd.Nx(), 256), 0, stream>>>(wvf, opd, embed, opd.Nx(), wvl);
}

/**
   Accumulate subaperture images for dither: imb+=ints, imx+=ints*cd,
   imy+=ints*sd.

   @param[in,out] imb Per subaperture accumulated images.
   @param[in,out] imx Per subaperture accumulated images weighted by cd.
   @param[in,out] imy Per subaperture accumulated images weighted by sd.
   @param[in] pints Per subaperture images.
   @param[in] cd Cosine of the dither phase times amplitude.
   @param[in] sd Sine of the dither phase times amplitude.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
dither_acc_do(Real* restrict* imb, Real* restrict* imx, Real* restrict* imy,
	Real* restrict const* pints, Real cd, Real sd, int pixpsa, int nsa){
	for(int isa=blockIdx.x; isa<nsa; isa+=gridDim.x){
		const Real* ints=pints[isa];
		Real* restrict acc_ints=imb[isa];
		Real* restrict acc_intsx=imx[isa];
		Real* restrict acc_intsy=imy[isa];
		for(int ipix=threadIdx.x; ipix<pixpsa; ipix+=blockDim.x){
			acc_ints[ipix]+=ints[ipix];
			acc_intsx[ipix]+=ints[ipix]*cd;
			acc_intsy[ipix]+=ints[ipix]*sd;
		}
	}
}
/**
   Allocate accumulation arrays for dithering: imb, and imx, imy if xy is set,
   each with nsa subapertures of pixpsax*pixpsay pixels.

   @param[in] nsa Number of subapertures.
   @param[in] pixpsax Number of pixels along x per subaperture.
   @param[in] pixpsay Number of pixels along y per subaperture.
   @param[in] xy Whether to also allocate imx and imy.
*/
Dither_t::Dither_t(int nsa, int pixpsax, int pixpsay, int xy):imc(0){
	imb=curcell(nsa, 1, pixpsax, pixpsay);
	if(xy){
		imx=curcell(nsa, 1, pixpsax, pixpsay);
		imy=curcell(nsa, 1, pixpsax, pixpsay);
	}
}

/**
   Accumulate for matched filter updating. Every npll calls, the accumulated
   images are copied to dither and zeroed.

   @param[in,out] dither CPU dither data. imb, imx, imy are set every npll calls.
   @param[in] ints Subaperture images.
   @param[in] cs Cosine of the dither phase times amplitude.
   @param[in] ss Sine of the dither phase times amplitude.
   @param[in] npll Number of calls to accumulate before output.
   @param[in] stream CUDA stream.
*/
void Dither_t::acc(dither_t* dither, curcell& ints, Real cs, Real ss, int npll, cudaStream_t stream){
	const int nsa=ints.N();
	const int pixpsa=ints[0].N();
	dither_acc_do<<<nsa, MIN(pixpsa, 256), 0, stream>>>
		(imb.pm, imx.pm, imy.pm, ints.pm, cs, ss, pixpsa, nsa);
	imc++;
	if(imc%npll==0){
		//dbg("Dither::acc: output imb, imx, imy\n");
		cp2cpu(&dither->imb, imb, stream);
		cp2cpu(&dither->imx, imx, stream);
		cp2cpu(&dither->imy, imy, stream);
		cuzero(imb);
		cuzero(imx);
		cuzero(imy);
	}
}

/**
   Accumulate for matched filter updating, only the images (no dither
   modulation). Every npll calls, imb is copied to dither and zeroed.

   @param[in,out] dither CPU dither data. imb is set every npll calls.
   @param[in] ints Subaperture images.
   @param[in] npll Number of calls to accumulate before output.
   @param[in] stream CUDA stream.
*/
void Dither_t::acc_i0(dither_t *dither, curcell &ints, int npll, cudaStream_t stream){
	curcelladd(imb, 1, ints, 1, stream);
	imc++;
	if(imc%npll==0){
		//dbg("Dither::acc: output imb, imx, imy\n");
		cp2cpu(&dither->imb, imb, stream);
		cuzero(imb);
	}
}
/*
//The following does not work as memcpy is not allowed in callback.
struct wfsgrad_callback_t{
	sim_t *simu;
	int iwfs;
	int op;//operation
};
static void wfsgrad_callback(cudaStream_t stream, cudaError_t status, void *data_){
	struct wfsgrad_callback_t* data=(struct wfsgrad_callback_t*)data_;
	sim_t *simu=data->simu;
	Array<cuwfs_t>& cuwfs=cuglobal->wfs;
	const parms_t *parms=simu->parms;
	const int iwfs=data->iwfs;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int isim=simu->wfsisim;
	const int do_phy=(parms->powfs[ipowfs].usephy&&isim>=parms->powfs[ipowfs].phystep);
	const int dtrat=parms->powfs[ipowfs].dtrat;
	const int dtrat_output=((isim+1)%dtrat==0);
	const int phytype=simu->powfsstate[ipowfs].phytype_sim;
	info("wfsgrad_callback runs with op=%d, iwfs=%d\n", data->op, data->iwfs);
	CUDA_CHECK_ERROR;
	switch(data->op){
		case 1:{
			cp2cpu(&simu->ints->p[iwfs], cuwfs[iwfs].ints);
			shwfs_grad_wrap(&simu->gradcl->p[iwfs], simu->ints->p[iwfs],
				parms, simu->powfs, iwfs, phytype);
		}break;
		case 2:{
			if(dtrat_output){
				if(do_phy){
					if(phytype<3||parms->powfs[ipowfs].type==WFS_PY){
						cp2cpu(&simu->gradcl->p[iwfs], cuwfs[iwfs].gradcalc);
					}
					if(parms->save.gradgeom->p[iwfs]){//also do geom grad during phy grad sims
						zfarr_push(simu->save->gradgeom[iwfs], simu->wfsisim, cuwfs[iwfs].gradacc);
					}
					if(parms->plot.run&&draw_current("Ints", NULL)){// && parms->powfs[ipowfs].lo){
						cp2cpu(&simu->ints->p[iwfs], cuwfs[iwfs].ints);
					}
				} else{
					cp2cpu(&simu->gradcl->p[iwfs], cuwfs[iwfs].gradacc);
				}
			}
		}break;
		default:
			error("Invalid op=%d\n", data->op);
	}
	free(data);
}*/
/**
   Zero the gradients of subapertures whose normalized area is below saat.

   @param[in,out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] saa Normalized subaperture area.
   @param[in] saat Threshold of the normalized area.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
zero_vignetted_do(Real* grad, const Real* saa, Real saat, int nsa){
	for(int isa=blockIdx.x*blockDim.x+threadIdx.x; isa<nsa; isa+=blockDim.x*gridDim.x){
		if(saa[isa]<saat){
			grad[isa]=0;
			grad[isa+nsa]=0;
		}
	}
}
/**
   Calculate SHWFS gradients from subaperture images using matched filter or
   CoG according to phytype_sim. Other types are handled by the CPU version,
   with output in simu->gradcl. Gradients of subapertures with saa<saat are zero.

   @param[out] gradcalc Gradients.
   @param[in] ints Subaperture images.
   @param[in] cuwfs GPU WFS data.
   @param[in] cupowfs GPU WFS type data.
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
   @param[in,out] simu Simulation data. ints and gradcl are updated for the CPU version.
   @param[in] iwfs WFS index.
   @param[in] ipowfs WFS type index.
   @param[in] stream CUDA stream.
*/
static void shwfs_grad_gpu(curmat& gradcalc, const curcell& ints, Array<cuwfs_t>& cuwfs, Array<cupowfs_t>& cupowfs,
	const parms_t* parms, const powfs_t* powfs, sim_t* simu, int iwfs, int ipowfs, stream_t& stream){
	const int nsa=powfs[ipowfs].saloc->nloc;
	const int wfsind=parms->powfs[ipowfs].wfsind->p[iwfs];
	CUDA_CHECK_ERROR;
	//gradcalc.Zero(stream);//(no need, mtche, tcog_do does not accumulate.)
	const int totpix=powfs[ipowfs].pixpsax*powfs[ipowfs].pixpsay;
	//static int last_phytype=-1;
	const Real cogthres=parms->powfs[ipowfs].cogthres;
	const Real cogoff=parms->powfs[ipowfs].cogoff;
	switch(simu->powfsstate[ipowfs].phytype_sim){
	case 0:
		break; //no-op
	case PTYPE_MF://Matched filter
	{
		Real sigratio=parms->powfs[ipowfs].sigmatch==2?(cuwfs[iwfs].i0sumsum/cursum(ints.M(), stream)):0;
		mtche(gradcalc, (Real(*)[2])(cuwfs[iwfs].mtche()), ints.M(),
			parms->powfs[ipowfs].sigmatch, cuwfs[iwfs].i0sum(), sigratio,
			totpix, nsa, cuwfs[iwfs].msa, stream);
	}
	break;
	case PTYPE_COG:
	{//CoG
		Real pixthetax=(Real)parms->powfs[ipowfs].radpixtheta;
		Real pixthetay=(Real)parms->powfs[ipowfs].pixtheta;
		int pixpsax=powfs[ipowfs].pixpsax;
		int pixpsay=powfs[ipowfs].pixpsay;
		Real scale1=0;
		Real* scale2=0;
		Real* cogmask=cuwfs[iwfs].cogmask();
		//the kernels loop over pixels: limit the block to 32x32 (1024) threads.
		const dim3 cogthread(MIN(pixpsax, 32), MIN(pixpsay, 32));
		switch(parms->powfs[ipowfs].sigmatch){
		case 0://No signal level match. Use sum(i0) as denominator. Linear.
			if(cuwfs[iwfs].i0sum){
				scale1=1.f;
				scale2=cuwfs[iwfs].i0sum();
			}else{//use the expected signal level as in CPU code.
				scale1=parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat;
				scale2=cupowfs[ipowfs].saa.R(wfsind)();
			}
			break;
		case 1://Use instantaneous intensity of each sa
			break;
		case 2:{//Use averaged instantaneous intensity of pixels included in CoG.
			Real cogsum;
			curmat res(1, 1);
			cogsum_do<<<nsa, cogthread, 0, stream>>>
				(res, ints[0], pixpsax*pixpsay, cogmask, cogthres, cogoff);
			DO(cudaMemcpyAsync(&cogsum, res(), sizeof(Real), D2H, stream));
			CUDA_SYNC_STREAM;
			scale1=cogsum/PR(powfs[ipowfs].saasum, wfsind);
			scale2=cupowfs[ipowfs].saa.R(wfsind)();
		}
			break;
		default:
			error("Invalid sigmatch\n");
		}
		Real* srot=parms->powfs[ipowfs].radpix?cuwfs[iwfs].srot():NULL;
		if(cogmask){
			wcog_do<<<nsa, cogthread, 0, stream>>>
			(gradcalc, ints[0], scale1, scale2,
				pixpsax, pixpsay, pixthetax, pixthetay, nsa,
				cogmask, cogoff, srot);
		}else{
			tcog_do<<<nsa, cogthread, 0, stream>>>
			(gradcalc, ints[0], scale1, scale2,
				pixpsax, pixpsay, pixthetax, pixthetay, nsa,
				cogthres, cogoff, srot);
		}
	}
	break;
	default://Use CPU version
		cp2cpu(&simu->ints->p[iwfs], ints, stream);//this already syncs stream.
		info_once("Calling shwfs_grad CPU version for phytype %d\n", simu->powfsstate[ipowfs].phytype_sim);
		shwfs_grad_wrap(&simu->gradcl->p[iwfs], simu->ints->p[iwfs],
			parms, powfs, iwfs, simu->powfsstate[ipowfs].phytype_sim);
	}
	const int phytype=simu->powfsstate[ipowfs].phytype_sim;
	if((phytype==PTYPE_MF||phytype==PTYPE_COG)&&parms->powfs[ipowfs].saat>0){
		//vignetted subapertures are not measured (as in the CPU version shwfs_grad)
		zero_vignetted_do<<<DIM(nsa, 256), 0, stream>>>
			(gradcalc, cupowfs[ipowfs].saa.R(wfsind)(), parms->powfs[ipowfs].saat, nsa);
	}
	CUDA_CHECK_ERROR;
}
/**
   Ray tracing and gradient computation for WFS. \todo Expand to do gradients in GPU without transfering
   data back to CPU.

   @param[in] info Thread data. info->data is sim_t. WFS info->start to info->end are processed.
   @return Always NULL.
*/
void *gpu_wfsgrad_queue(thread_t* info){
	sim_t* simu=(sim_t*)info->data;
	const parms_t *parms=simu->parms;
	const powfs_t *powfs=simu->powfs;
	const recon_t *recon=simu->recon;
	const int CL=parms->sim.closeloop;
	const int isim=simu->wfsisim;
	for(int iwfs=info->start; iwfs<info->end; iwfs++){
		const int ipowfs=parms->wfs[iwfs].powfs;
		if(isim<parms->powfs[ipowfs].step) continue;
		gpu_set(cuglobal->wfsgpu[iwfs]);
		Array<cupowfs_t>& cupowfs=cudata->powfs;
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		/*output */
		/*The following are truly constants for this powfs */
		const int imoao=parms->powfs[ipowfs].moao;
		const int nsa=powfs[ipowfs].saloc->nloc;
		const int wfsind=parms->powfs[ipowfs].wfsind->p[iwfs];
		const int dtrat=parms->powfs[ipowfs].dtrat;
		const int save_gradgeom=parms->save.gradgeom->p[iwfs];
		const int save_opd=parms->save.wfsopd->p[iwfs];
		const int save_ints=parms->save.ints->p[iwfs];
		const int noisy=parms->powfs[ipowfs].noisy;
		/*The following depends on isim */
		const int dtrat_output=((isim+1)%dtrat==0);
		//usephy is always true with dither is set
		const int do_phy=(parms->powfs[ipowfs].usephy&&isim>=parms->powfs[ipowfs].phystep);
		const int do_pistatout=parms->powfs[ipowfs].pistatout&&isim>=parms->powfs[ipowfs].pistatstart;
		const int do_geom=!do_phy||save_gradgeom||do_pistatout;
		const Real thetax=parms->wfs[iwfs].thetax;
		const Real thetay=parms->wfs[iwfs].thetay;
		const Real misregx=parms->powfs[ipowfs].type==WFS_SH?parms->wfs[iwfs].misregx:0;
		const Real misregy=parms->powfs[ipowfs].type==WFS_SH?parms->wfs[iwfs].misregy:0;
		Real2* loc=cupowfs[ipowfs].loc();
		/*Out to host for now. \todo : keep grad in device when do reconstruction on device. */
		stream_t& stream=cuwfs[iwfs].stream;
		curmat phiout=cuwfs[iwfs].phiout;
		curmat gradacc=cuwfs[iwfs].gradacc;
		curmat gradcalc=cuwfs[iwfs].gradcalc;
		curmat gradref;
		ctoc_init(30);
		if(isim%dtrat==0){
			cuzero(cuwfs[iwfs].ints, stream);
			cuzero(cuwfs[iwfs].gradacc, stream);
		}
		const int nhs=parms->powfs[ipowfs].llt?parms->powfs[ipowfs].llt->nhs:1;//number of sublayer
		const Real dhs=parms->powfs[ipowfs].llt?parms->powfs[ipowfs].llt->dhs/nhs:0;//spacing of sublayer
		for(int ihs=0; ihs<nhs; ihs++){
			const Real hs=(nhs>1?(ihs-(nhs-1)*0.5):0)*dhs+parms->wfs[iwfs].hs;
			const Real hc=nhs>1?(parms->wfs[iwfs].hc*(1.-hs/parms->wfs[iwfs].hs)):0;//effective hc
			if(cuwfs[iwfs].opdadd){ /*copy to phiout. */
				Copy(phiout, cuwfs[iwfs].opdadd, stream);
			} else{
				cuzero(phiout, stream);
			}
			if(simu->atm&&((!parms->sim.idealwfs&&!parms->powfs[ipowfs].lo)
							||(!parms->sim.wfsalias&&parms->powfs[ipowfs].lo))){
				atm2loc(phiout, cuwfs[iwfs].loc_tel, hs, hc, thetax, thetay, 
					misregx, misregy, parms->sim.dt, isim, 1, stream);
			}
			if(!parms->powfs[ipowfs].lo&&(parms->sim.idealwfs||parms->sim.wfsalias)){
				Real alpha=parms->sim.idealwfs?1:-1;
				if(parms->sim.idealwfs==2||parms->sim.wfsalias==2){
					dmat* opd=dnew(phiout.Nx(), 1);
					add2cpu(&opd, 0, phiout, 1, stream, 0);
					wfs_ideal_atm(simu, opd, iwfs, alpha);
					cp2gpu(phiout, opd);
					dfree(opd);
				} else{
					mapcell2loc(phiout, cuwfs[iwfs].loc_dm, cudata->dmproj, 
						hs, hc, thetax, thetay, misregx, misregy, alpha, stream);
				}
			}
			if(simu->telws){
				Real tt=simu->telws->p[isim];
				Real angle=simu->winddir?simu->winddir->p[0]:0;
				curaddptt(phiout, loc, 0, tt*cosf(angle), tt*sinf(angle), stream);
			}
			if(cupowfs[ipowfs].hpetal){//random petal piston
				gpu_mode_screen_add(phiout, cupowfs[ipowfs].hpetal, cudata->petal_ts, isim, 1, stream);
			}
			if(cupowfs[ipowfs].hseg){//random segment errors minus segment control
				gpu_mode_screen_add(phiout, cupowfs[ipowfs].hseg, cudata->segment_ts, isim, 1, stream);
				gpu_mode_screen_add(phiout, cupowfs[ipowfs].hseg, cudata->segment_cmd, isim, -1, stream);
			}
			if(save_opd){
				zfarr_push_scale(simu->save->wfsopdol[iwfs], isim, phiout, 1, stream);
			}
			if(CL){
				if(simu->telfocusreal){
					Real focus=-(Real)P(P(simu->telfocusreal,0),0);
					if(Z(fabs)(focus)>1e-20){
						const int nloc=cupowfs[ipowfs].loc.Nloc();
						add_focus_do<<<DIM(nloc, 256), 0, stream>>>(phiout, loc, nloc, focus, 0, 0);
					}
				}
				if(parms->powfs[ipowfs].llt){
					Real focus=(Real)wfsfocusadj(simu, iwfs);
					if(fabs(focus)>1e-20){
						const int nloc=cupowfs[ipowfs].loc.Nloc();
						add_focus_do<<<DIM(nloc, 256), 0, stream>>>(phiout, loc, nloc, focus, 0, 0);
					}
				}
				mapcell2loc(phiout, cuwfs[iwfs].loc_dm, cudata->dmreal,
					hs, hc, thetax, thetay, misregx, misregy, -1, stream);
				Real ttx=0, tty=0;
				if(simu->ttmreal){
					ttx+=simu->ttmreal->p[0];
					tty+=simu->ttmreal->p[1];
				}
				if(simu->fsmreal&&PN(simu->fsmreal, iwfs)&&!parms->powfs[ipowfs].llt){
					ttx+=simu->fsmreal->p[iwfs]->p[0];
					tty+=simu->fsmreal->p[iwfs]->p[1];
				}
				if(ttx||tty){
					curaddptt(phiout, loc, 0, -ttx, -tty, stream);
				}
			}

			if(parms->tomo.ahst_idealngs==1&&parms->powfs[ipowfs].skip){//same as CPU
				const real* cleNGSm=simu->cleNGSm->p+isim*recon->ngsmod->nmod;
				ngsmod2loc(phiout, cupowfs[ipowfs].loc(), recon->ngsmod, cleNGSm,
					parms->wfs[iwfs].thetax, parms->wfs[iwfs].thetay,
					-1, stream);
			}
			if(imoao>-1){
				mapcell2loc(phiout, cuwfs[iwfs].loc_dm, cudata->dm_wfs[iwfs], 
					INFINITY, hc, 0, 0, 0, 0, -1, stream);
			}

			if(cupowfs[ipowfs].fieldstop){
				if(parms->powfs[ipowfs].nwvl>1){
					error("Implement broadband case\n");
				}
				cu_fieldstop(phiout, cuwfs[iwfs].amp, cupowfs[ipowfs].embed[0], cupowfs[ipowfs].nembed[0],
					cupowfs[ipowfs].fieldstop.R(0,wfsind), parms->powfs[ipowfs].wvl->p[0], cuwfs[iwfs].plan_fs, stream);
			}
			if(save_opd){
				zfarr_push_scale(simu->save->wfsopd[iwfs], isim, phiout, 1, stream);
			}
			if(parms->plot.run){
				const dmat* amp=PR(powfs[ipowfs].amp, wfsind);
				draw_opdamp_gpu("Opdwfs", powfs[ipowfs].loc, phiout, stream, amp, 0,
					"WFS OPD", "x (m)", "y (m)", "WFS %2d", iwfs);
			}
			ctoc("opd");
			if(parms->powfs[ipowfs].type==WFS_PY){
				if(nhs>1) error("Please implement\n");
				CUDA_CHECK_ERROR;
				pywfs_ints(cuwfs[iwfs].ints[0], phiout, cuwfs[iwfs], parms->wfs[iwfs].sigsim);
				ctoc("pywfs");
				CUDA_CHECK_ERROR;
			} else{
				if(do_geom){
					real ratio;
					if(do_pistatout&&(dtrat>1||nhs>1)){//compute each
						gradref=gradcalc;
						cuzero(gradcalc, stream);
						ratio=1;
					} else{
						gradref=gradacc;
						ratio=1.f/(dtrat*nhs);
					}

					if(parms->powfs[ipowfs].gtype_sim==GTYPE_Z){
						cuztilt(gradref, phiout,
							cupowfs[ipowfs].pts.Nloc(),
							cupowfs[ipowfs].pts.Dxsa(),
							cupowfs[ipowfs].pts.Nxsa(), cuwfs[iwfs].imcc,
							cupowfs[ipowfs].pts(), cuwfs[iwfs].amp, ratio, stream);
					} else{
						cuspmul(gradref, cuwfs[iwfs].GS0, phiout, 1, 'n', ratio, stream);
					}
					if(gradacc()!=gradref()){
						Add(gradacc, (Real)1, gradref, (Real)1.f/(dtrat*nhs), stream);
					}
				}
				if(parms->powfs[ipowfs].psfout){
					zfarr_push_scale(simu->save->ztiltout[iwfs], isim, gradacc, 1, stream);
				}
				if(do_phy||parms->powfs[ipowfs].psfout||do_pistatout){/*physical optics */
					if(nhs>1) error("Please implement\n");
					CUDA_CHECK_ERROR;
					wfsints(simu, phiout, gradref, iwfs, isim);
					CUDA_CHECK_ERROR;
					ctoc("shwfs");
				}/*do phy */
			}
			if(powfs[ipowfs].llt&&!do_phy&&do_geom){
				/*In geometric optics, the uplink tip/tilt shifts the spot as in
				  physical optics. Same as the CPU code in wfsgrad_iwfs(). gradacc
				  is already scaled by 1/(dtrat*nhs).*/
				dmat* lltopd=wfsgrad_lltopd(simu, iwfs, isim, hs);
				if(save_opd){
					zfarr_push(simu->save->wfslltopd[iwfs], isim, lltopd);
				}
				real ttx=0, tty=0;
				beam_tt(&ttx, &tty, powfs[ipowfs].llt, lltopd);
				const dmat* saa=PR(powfs[ipowfs].saa, wfsind);
				const real scale=1./(dtrat*nhs);
				dmat* gtt=dnew(nsa*2, 1);
				for(long isa=0; isa<nsa; isa++){
					if(P(saa, isa)<parms->powfs[ipowfs].saat) continue;//vignetted subapertures are not measured
					P(gtt, isa)=-ttx*scale;
					P(gtt, isa+nsa)=-tty*scale;
				}
				curmat cgtt;
				cp2gpu(cgtt, gtt, stream);
				Add(gradacc, (Real)1, cgtt, (Real)1, stream);
				CUDA_SYNC_STREAM;
				dfree(gtt);
			}
			if(dtrat_output && (ihs+1)==nhs){
				Real rne=0, bkgrnd=0;
				if(do_phy){
					curcell &ints=cuwfs[iwfs].ints;	/*signal level was already multiplied in ints. */
					const int totpix=(powfs[ipowfs].pywfs)?powfs[ipowfs].pywfs->cfg->nside:(ints[0].N());//PyWFs and SHWFS
					if(save_ints){
						zfarr_push_scale(simu->save->intsnf[iwfs], isim, ints, 1, stream);
					}
					if(noisy){
						if(parms->save.gradnf->p[iwfs]){
							if(parms->powfs[ipowfs].type==WFS_PY){//PWFS
								pywfs_grad(gradcalc, cuwfs[iwfs].ints[0], cupowfs[ipowfs].saa.R(wfsind),
									cuwfs[iwfs].isum, cupowfs[ipowfs].pyoff, powfs[ipowfs].pywfs, stream);
							} else{
								shwfs_grad_gpu(gradcalc, cuwfs[iwfs].ints, cuwfs, cupowfs, parms, powfs, simu, iwfs, ipowfs, stream);
							}
							if(simu->powfsstate[ipowfs].phytype_sim<3){
								zfarr_push_scale(simu->save->gradnf[iwfs], isim, gradcalc, 1, stream);
							} else{//CPU version
								zfarr_push(simu->save->gradnf[iwfs], isim, simu->gradcl->p[iwfs]);
							}
						}
						rne=parms->powfs[ipowfs].rne;
						bkgrnd=parms->powfs[ipowfs].bkgrnd*dtrat;
						addnoise_do<<<cuwfs[iwfs].custatb, cuwfs[iwfs].custatt, 0, stream>>>
							(ints[0], nsa, totpix, bkgrnd, bkgrnd*parms->powfs[ipowfs].bkgrndc,
								cuwfs[iwfs].bkgrnd2(), cuwfs[iwfs].bkgrnd2c(),
								cuwfs[iwfs].qe, rne, cuwfs[iwfs].custat);
						ctoc("noise");
						if(save_ints){
							zfarr_push_scale(simu->save->intsny[iwfs], isim, ints, 1, stream);
						}
					}
					if(parms->powfs[ipowfs].i0save){
						curcelladd(cuwfs[iwfs].intsout, 1, ints, 1, stream);
					}
					if(abs(parms->powfs[ipowfs].dither)==1
						&&isim>=parms->powfs[ipowfs].dither_ogskip
						&&parms->powfs[ipowfs].type==WFS_SH
						&&(parms->powfs[ipowfs].dither==-1||parms->powfs[ipowfs].phytype_sim2==PTYPE_MF)){
						int npll=parms->powfs[ipowfs].dither_pllrat;
						if(parms->powfs[ipowfs].dither==1){
							real cs=0, ss=0;
							dither_position(&cs, &ss, parms->powfs[ipowfs].alfsm, parms->powfs[ipowfs].dtrat,
								parms->powfs[ipowfs].dither_npoint, isim, simu->dither[iwfs]->deltam);
							cuwfs[iwfs].dither.acc(simu->dither[iwfs], ints, cs, ss, npll, stream);
						}else{//just accumulate i0
							cuwfs[iwfs].dither.acc_i0(simu->dither[iwfs], ints, npll, stream);
						}
						ctoc("dither");
					}

					if(parms->powfs[ipowfs].type==WFS_PY){
						pywfs_grad(gradcalc, cuwfs[iwfs].ints[0], cupowfs[ipowfs].saa.R(wfsind),
							cuwfs[iwfs].isum, cupowfs[ipowfs].pyoff, powfs[ipowfs].pywfs, stream);
						//cuwrite(gradcalc, stream, "gradcalc"); exit(0);
					} else{
						shwfs_grad_gpu(gradcalc, cuwfs[iwfs].ints, cuwfs, cupowfs, parms, powfs, simu, iwfs, ipowfs, stream);
					}
					ctoc("grad");

				} else{//geometric
					if(noisy){
						if(parms->save.gradnf->p[iwfs]){
							zfarr_push_scale(simu->save->gradnf[iwfs], isim, gradacc, 1, stream);
						}
						if(!parms->powfs[ipowfs].usephy){//do not add noise for presimulation to physical optics
							add_geom_noise_do<<<cuwfs[iwfs].custatb, cuwfs[iwfs].custatt, 0, stream>>>
								(gradacc, cuwfs[iwfs].neasim, nsa, cuwfs[iwfs].custat);
							ctoc("geom_noise");
						}
					}
				}
			}/*dtrat_output */
			ctoc_final("wfs %d", iwfs);
			CUDA_CHECK_ERROR;
		}//for ihs
	}//for iwfs
	return NULL;
}

/**
   Wait for the WFS iwfs stream to finish and, at the output step, copy
   gradients (and intensities when needed) to CPU (simu->gradcl, simu->ints).

   @param[in,out] simu Simulation data.
   @param[in] iwfs WFS index.
*/
void gpu_wfsgrad_sync(sim_t* simu, int iwfs){
	const parms_t* parms=simu->parms;
	gpu_set(cuglobal->wfsgpu[iwfs]);
	Array<cuwfs_t>& cuwfs=cuglobal->wfs;
	stream_t& stream=cuwfs[iwfs].stream;
	CUDA_SYNC_STREAM;
	const int isim=simu->wfsisim;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int dtrat=parms->powfs[ipowfs].dtrat;
	const int dtrat_output=((isim+1)%dtrat==0);
	if(dtrat_output){
		const int save_gradgeom=parms->save.gradgeom->p[iwfs];
		const int do_phy=(parms->powfs[ipowfs].usephy&&isim>=parms->powfs[ipowfs].phystep);
		if(do_phy){
			if(simu->powfsstate[ipowfs].phytype_sim<3){//3 is handled in cpu.
				cp2cpu(&simu->gradcl->p[iwfs], cuwfs[iwfs].gradcalc, stream);
			}
			if(save_gradgeom){//also do geom grad during phy grad sims
				zfarr_push_scale(simu->save->gradgeom[iwfs], isim, cuwfs[iwfs].gradacc, 1, stream);
			}
			if((parms->plot.run&&draw_current("Ints", NULL))
			||(parms->powfs[ipowfs].lo && parms->recon.petal)){// && parms->powfs[ipowfs].lo){
				cp2cpu(&simu->ints->p[iwfs], cuwfs[iwfs].ints, stream);
			}
		} else{
			cp2cpu(&simu->gradcl->p[iwfs], cuwfs[iwfs].gradacc, stream);
		}
	}
}
/**
   Save the time-averaged PSF of each subaperture (pistat) for WFS with
   pistatout set. Saved to dirskysim for sky coverage when sim.skysim is set.

   @param[in] simu Simulation data.
*/
void gpu_save_pistat(sim_t* simu){
	const parms_t* parms=simu->parms;
	const int isim=simu->wfsisim;
	for(int iwfs=0; iwfs<simu->parms->nwfs; iwfs++){
		gpu_set(cuglobal->wfsgpu[iwfs]);
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		const int ipowfs=simu->parms->wfs[iwfs].powfs;
		stream_t& stream=cuwfs[iwfs].stream;
		if(parms->powfs[ipowfs].pistatout){
			int nstep=(isim+1-parms->powfs[ipowfs].pistatstart);
			if(nstep>0){
				curcell tmp=cuwfs[iwfs].pistatout;
				curcellscale(tmp, 1.f/(Real)nstep, stream);
				if(parms->sim.skysim){
					cuwrite(tmp, stream, "%s/pistat/pistat_seed%d_powfs%d_sa%d_x%g_y%g.bin",
						dirskysim, simu->seed, ipowfs,
						parms->powfs[ipowfs].order,
						parms->wfs[iwfs].thetax*206265,
						parms->wfs[iwfs].thetay*206265);
				} else{
					cuwrite(tmp, stream, "pistat_seed%d_wfs%d.bin", simu->seed, iwfs);
				}
				curcellscale(tmp, nstep, stream);
			}
		}

		if(parms->powfs[ipowfs].i0save){
			const int dtrat=parms->powfs[ipowfs].dtrat;
			const int nstep=(isim+1-parms->powfs[ipowfs].phystep)/dtrat;
			if(nstep>0){
				curcell tmp=cuwfs[iwfs].intsout;
				curcellscale(tmp, 1.f/(Real)nstep, stream);
				cuwrite(tmp, stream, "ints_%d_wfs%d.bin", simu->seed, iwfs);
				curcellscale(tmp, nstep, stream);
			}
		}
	}
}
