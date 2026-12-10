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
#ifdef HAVE_CONFIG_H
#include "config.h"
#endif
#include "../math/cumath.h"
#include "../math/prop_map.h"

/**
   \file gpu_test.cu
   Tests of the GPU math (cuda/math) without the CPU routines of aos: the
   reduction (sum_wrap) and the ray tracing between maps (map2map_do), whose
   transpose must be the adjoint of the forward operation. Returns 77
   (skipped) if no GPU is available. "sum" or "prop" runs only that test.
*/

/**
   Sum of N ones with sum_wrap(), which must be N, and its throughput.

   @return 0 if passed, otherwise 1.
*/
static int test_sum(){
	const int N=1<<22;
	smat* As=snew(N, 1);
	sset(As, 1);
	curmat Ap;
	cp2gpu(Ap, As);
	Real* res_gpu;
	DO(cudaMalloc(&res_gpu, sizeof(Real)));
	DO(cudaMemset(res_gpu, 0, sizeof(Real)));
	cudaStream_t stream;
	STREAM_NEW(stream);
	TIC;tic;
	sum_wrap(res_gpu, Ap, N, stream);
	Real res=0;
	DO(cudaMemcpyAsync(&res, res_gpu, sizeof(Real), D2H, stream));
	CUDA_SYNC_STREAM;
	real tim=toc3;
	info("sum_wrap of %d ones: %g (%.2f GB/s)\n", N, (double)res, N*sizeof(Real)/tim/1e9);
	cudaFree(res_gpu);
	STREAM_DONE(stream);
	sfree(As);
	return fabs(res-N)<1e-6*N?0:1;
}
/**
   A grid of nx*nx points at sampling dx, centered, at height ht.
*/
static cugrid_t mkgrid(long nx, Real dx, Real ht){
	cugrid_t grid;
	grid.nx=grid.ny=nx;
	grid.dx=grid.dy=dx;
	grid.ox=grid.oy=-(nx/2)*dx;
	grid.ht=ht;
	return grid;
}
/**
   Fill a GPU array with random numbers.
*/
static void fill_random(curmat& out, rand_t* rstat){
	smat* tmp=snew(out.Nx(), out.Ny());
	srandn(tmp, 1, rstat);
	cp2gpu(out, tmp);
	sfree(tmp);
}
/**
   Inner product of two GPU arrays of the same size, computed in CPU.
*/
static real inner(const curmat& a, const curmat& b){
	smat* ac=NULL, * bc=NULL;
	cp2cpu(&ac, a);
	cp2cpu(&bc, b);
	real res=sdot(ac, bc);
	sfree(ac); sfree(bc);
	return res;
}
/**
   Ray tracing from a grid at a height (like a DM or a layer) to a pupil grid
   along a direction (map2map), with linear and cubic interpolation: the
   transpose ray tracing (backward(), a gather or, for matched sampling, the
   reverse interpolation) must be the adjoint of the forward one,
   <y, H x> = <H' y, x>. The cases cover an input that covers the output, one
   that does not (points beyond its edge are clamped or the cubic stencil cut),
   and matched sampling with and without clamped points.

   @return Number of failures.
*/
static int test_prop(){
	rand_t rstat;
	seed_rand(&rstat, 1);
	int nfail=0;
	stream_t stream;
	const struct{
		long nin; Real dxin; long nout; Real dxout; const char* name;
	} cases[]={
		{30, 0.5, 100, 0.1, "covered"},
		{18, 0.5, 100, 0.1, "edge"},
		{95, 0.1, 100, 0.1, "matched edge"},
		{104, 0.1, 100, 0.1, "matched"},
	};
	for(unsigned int ic=0; ic<sizeof(cases)/sizeof(cases[0]); ic++){
		for(int icubic=0; icubic<3; icubic++){//linear, cubic with iac 0.3 and 0.223 (negative weights)
			cugridcell gin(1, 1);
			gin[0]=mkgrid(cases[ic].nin, cases[ic].dxin, 1000);
			if(icubic) gin[0].cubic_cc=iac2cc(icubic==1?0.3:0.223);
			const cugrid_t gout=mkgrid(cases[ic].nout, cases[ic].dxout, 0);
			dir_t dir;
			dir.thetax=0.13/1000;//displacement of 0.13 m at the height of the grid
			dir.thetay=-0.07/1000;
			map2map h;
			h.init_l2d(gout, &dir, 1, gin);
			curcell x(1, 1, gin[0].nx, gin[0].ny), hty(1, 1, gin[0].nx, gin[0].ny);
			curcell y(1, 1, gout.nx, gout.ny), hx(1, 1, gout.nx, gout.ny);
			fill_random(x[0], &rstat);
			fill_random(y[0], &rstat);
			h.forward(hx.pm, x.pm, 1, NULL, stream);//hx=H*x
			h.backward(y.pm, hty.pm, 1, NULL, stream);//hty=H'*y
			CUDA_SYNC_STREAM;
			const real a=inner(y[0], hx[0]), b=inner(hty[0], x[0]);
			const real err=fabs(a-b)/fabs(a);
			info("map2map %s %s: <y,Hx>=%g <H'y,x>=%g, relative difference %.2e\n", cases[ic].name,
				icubic?(icubic==1?"cubic 0.3":"cubic 0.223"):"linear", a, b, err);
			if(!(err<1e-5)||a==0) nfail++;
		}
	}
	return nfail;
}
/**
   Run the tests.

   @param[in] argc Number of command line arguments.
   @param[in] argv Command line arguments: optional test name ("sum" or "prop").
   @return 0 if all passed, 77 if no GPU is available, otherwise 1.
*/
int main(int argc, char** argv){
	int ngpu=0;
	if(cudaGetDeviceCount(&ngpu)!=cudaSuccess||ngpu==0){
		info("No GPU is available. Skipped.\n");
		return 77;
	}
	const char* cmd=argc>1?argv[1]:NULL;
	int nfail=0;
	if(!cmd||!strcmp(cmd, "sum")) nfail+=test_sum();
	if(!cmd||!strcmp(cmd, "prop")) nfail+=test_prop();
	return nfail?1:0;
}
