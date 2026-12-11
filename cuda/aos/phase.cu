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
#include "phase.h"
/**
   Embed amp*exp(i*phi) (or amp if phi is NULL) of size nx1*ny1 into the field
   of row length nx at offset (ox, oy). The field outside is not changed.
*/
__global__ static void gs_embed_do(Comp *wvf, int nx, const Real *phi, const Real *amp, int nx1, int ny1, int ox, int oy){
	const int n=nx1*ny1;
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<n; i+=blockDim.x*gridDim.x){
		const int ix=i%nx1;
		const int iy=i/nx1;
		Comp *out=wvf+(ix+ox)+(long)(iy+oy)*nx;
		if(phi){
			Real s, c;
			Z(sincos)(phi[i], &s, &c);
			out->x=amp[i]*c;
			out->y=amp[i]*s;
		}else{
			out->x=amp[i];
			out->y=0;
		}
	}
}
/**
   Replace the amplitude of the field by amp while keeping its phase, as
   gs_setamp() of aos/phase.c. If amp is of size nx1*ny1 (at offset (ox, oy) in
   the field of row length nx), the field outside it is set to 0.
*/
__global__ static void gs_setamp_do(Comp *wvf, const Real *amp, int nx, int ny, int nx1, int ny1, int ox, int oy){
	const int n=nx*ny;
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<n; i+=blockDim.x*gridDim.x){
		Real ampi;
		if(nx1==nx&&ny1==ny){
			ampi=amp[i];
		}else{
			const int ix=i%nx-ox;
			const int iy=i/nx-oy;
			ampi=(ix>=0&&ix<nx1&&iy>=0&&iy<ny1)?amp[ix+iy*nx1]:0;
		}
		const Real a=Z(hypot)(wvf[i].x, wvf[i].y);
		if(a>0){
			const Real s=ampi/a;
			wvf[i].x*=s;
			wvf[i].y*=s;
		}else{
			wvf[i].x=ampi;
			wvf[i].y=0;
		}
	}
}
/**
   The phase of the field in the region of size nx1*ny1 at offset (ox, oy).
*/
__global__ static void gs_arg_do(Real *phi, const Comp *wvf, int nx, int nx1, int ny1, int ox, int oy){
	const int n=nx1*ny1;
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<n; i+=blockDim.x*gridDim.x){
		const Comp v=wvf[(i%nx1+ox)+(long)(i/nx1+oy)*nx];
		phi[i]=Z(atan2)(v.y, v.x);
	}
}
/**
   a+=alpha*b.
*/
__global__ static void gs_add_do(Real *a, const Real *b, Real alpha, int n){
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<n; i+=blockDim.x*gridDim.x){
		a[i]+=alpha*b[i];
	}
}
/**
   Copy the pupil amplitude and modes to the current GPU and make the work
   arrays and the FFT plan.

   @param[in] amp1_ Pupil amplitude map.
   @param[in] mode_ Modal matrix (nx1*ny1 by nmod), or NULL to fix the pupil amplitude instead.
   @param[in] rmod_ Modal reconstructor (nmod by nx1*ny1). Required with mode_.
   @param[in] fembed Embedding factor of amp1_ for the FFT.
*/
cugs_t::cugs_t(const dmat *amp1_, const dmat *mode_, const dmat *rmod_, real fembed)
	:igpu(0), nx1(0), ny1(0), nx(0), ny(0), ox(0), oy(0), plan(0){
	DO(cudaGetDevice(&igpu));
	if(!amp1_||(mode_&&(!rmod_||NX(mode_)!=PN(amp1_)||NY(rmod_)!=PN(amp1_)||NX(rmod_)!=NY(mode_)))){
		error("Invalid input: amp1=%p, mode=%p, rmod=%p\n", amp1_, mode_, rmod_);
	}
	nx1=NX(amp1_);
	ny1=NY(amp1_);
	nx=(long)round(nx1*fembed);
	ny=(long)round(ny1*fembed);
	ox=nx/2-nx1/2;
	oy=ny/2-ny1/2;
	cp2gpu(amp1, amp1_);
	if(mode_){
		cp2gpu(mode, mode_);
		cp2gpu(rmod, rmod_);
		mv=curmat(NX(rmod_), 1);
	}
	amp2=curmat(nx, ny);
	wvf=cucmat(nx, ny);
	phi=curmat(nx1*ny1, 1);
	DO(cufftPlan2d(&plan, ny, nx, FFT_T_C2C));//row major: x (fastest) is last
	DO(cufftSetStream(plan, stream));
}
/**
   Destroy the FFT plan. Call with the device of the data current.
*/
cugs_t::~cugs_t(){
	if(plan) cufftDestroy(plan);
}
/**
   Estimate the pupil phase from the focal plane amplitude, as
   gerchberg_saxton() with the amplitude and modes of the constructor.

   @param[out] pphi1 The final pupil phase estimate (radian), nx1*ny1. Can be NULL.
   @param[out] mphi1 The phase update in modes, of the last iteration. Can be NULL.
   @param[in] amp2_ Focal plane amplitude, with peak in center.
   @param[in] phi1b The initial pupil phase estimate (radian), nx1*ny1. Can be NULL.
   @param[in] nrep Number of iterations.
*/
void cugs_t::solve(dmat **pphi1, dmat **mphi1, const dmat *amp2_, const dmat *phi1b, int nrep){
	if(!amp2_){
		error("amp2 must be set\n");
	}
	if(phi1b&&PN(phi1b)!=nx1*ny1){
		error("phi1b has wrong size %ld, expect %ld\n", PN(phi1b), nx1*ny1);
	}
	{//embed and shift the focal plane amplitude, as gerchberg_saxton()
		dmat *amp2e=dnew(nx, ny);
		dembed(amp2e, amp2_, 0);
		dfftshift(amp2e);
		if(P(amp2e, 0)>1||P(amp2e, 0)<0.1){
			warning("Amplitude at the focal plane is %g, outside of range [0.1,1]\n", P(amp2e, 0));
		}
		cp2gpu(amp2, amp2e, stream);
		dfree(amp2e);
	}
	const int n1=(int)(nx1*ny1);
	if(phi1b){
		cp2gpu(phib, phi1b, stream);
	}
	wvf.Zero(stream);
	gs_embed_do<<<DIM(n1, 256), 0, stream>>>(wvf(), nx, phi1b?phib():NULL, amp1(), nx1, ny1, ox, oy);
	for(int irep=0; irep<nrep; irep++){
		CUFFT(plan, wvf(), CUFFT_FORWARD);//to image plane
		gs_setamp_do<<<DIM(nx*ny, 256), 0, stream>>>(wvf(), amp2(), nx, ny, nx, ny, 0, 0);
		CUFFT(plan, wvf(), CUFFT_INVERSE);//to pupil plane
		if(mode||(irep+1)==nrep){
			gs_arg_do<<<DIM(n1, 256), 0, stream>>>(phi(), wvf(), nx, nx1, ny1, ox, oy);
		}
		if(mode){
			if(phi1b) gs_add_do<<<DIM(n1, 256), 0, stream>>>(phi(), phib(), -1, n1);//remove the initial phase
			cugemm(mv, (Real)0, rmod, phi, "nn", (Real)1, stream);
			cugemm(phi, (Real)0, mode, mv, "nn", (Real)1, stream);
			if(phi1b) gs_add_do<<<DIM(n1, 256), 0, stream>>>(phi(), phib(), 1, n1);//add back the initial phase
			wvf.Zero(stream);
			gs_embed_do<<<DIM(n1, 256), 0, stream>>>(wvf(), nx, phi(), amp1(), nx1, ny1, ox, oy);
		}else{
			gs_setamp_do<<<DIM(nx*ny, 256), 0, stream>>>(wvf(), amp1(), nx, ny, nx1, ny1, ox, oy);
		}
	}
	if(pphi1){
		dmat *tmp=NULL;
		cp2cpu(&tmp, phi, stream);
		dinit(pphi1, nx1, ny1);
		memcpy(P(*pphi1), P(tmp), sizeof(real)*nx1*ny1);
		dfree(tmp);
	}
	if(mphi1){
		if(mode){
			cp2cpu(mphi1, mv, stream);
		}else{
			dinit(mphi1, 0, 1);
		}
	}
	CUDA_SYNC_STREAM;
}
/**
   Copy the pupil amplitude and modes of Gerchberg-Saxton phase retrieval to a
   GPU (aos/phase_gpu.h). maos links this file as it makes the handles, so the
   functions here replace the weak placeholders of gpu_gs_solve() and
   gpu_gs_free() in aos/gpu_ext.c.

   @param[in] amp1 Pupil amplitude map.
   @param[in] mode Modal matrix, or NULL.
   @param[in] rmod Modal reconstructor, used with mode.
   @param[in] fembed Embedding factor of amp1 for the FFT.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if the input is invalid.
*/
gpu_gs_t *gpu_gs_new(const dmat *amp1, const dmat *mode, const dmat *rmod, real fembed, int igpu){
	int ngpu=0;
	if(cudaGetDeviceCount(&ngpu)!=cudaSuccess) ngpu=0;
	if(!amp1||igpu<0||igpu>=ngpu){
		warning("Invalid input: amp1=%p, igpu=%d (%d GPUs available)\n", amp1, igpu, ngpu);
		return NULL;
	}
	cudevice_scope_t scope(igpu);
	return new gpu_gs_t(amp1, mode, rmod, fembed);
}
/**
   Gerchberg-Saxton phase retrieval in GPU, as gerchberg_saxton().

   @param[out] pphi1 The final pupil phase estimate (radian). Can be NULL.
   @param[out] mphi1 The phase update in modes. Can be NULL.
   @param[in] gs The handle.
   @param[in] amp2 Focal plane amplitude, with peak in center.
   @param[in] phi1b The initial pupil phase estimate (radian). Can be NULL.
   @param[in] nrep Number of iterations.
   @return 0 if done, nonzero if gs is NULL.
*/
int gpu_gs_solve(dmat **pphi1, dmat **mphi1, gpu_gs_t *gs, const dmat *amp2, const dmat *phi1b, int nrep){
	if(!gs) return -1;
	cudevice_scope_t scope(gs->Igpu());
	gs->solve(pphi1, mphi1, amp2, phi1b, nrep);
	return 0;
}
/**
   Free a handle of gpu_gs_new().

   @param[in] gs The handle. May be NULL.
*/
void gpu_gs_free(gpu_gs_t *gs){
	if(!gs) return;
	cudevice_scope_t scope(gs->Igpu());
	delete gs;
}
