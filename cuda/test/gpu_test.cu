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

/**
   \file gpu_test.cu
   Tests of the GPU math (cuda/math) without the CPU routines of aos: the
   reduction (sum_wrap) and the sparse products (cuspmul) with the work
   buffer of each stream (the ray tracing between maps is tested in
   test/cmocka_gpu_recon). Returns 77 (skipped) if no GPU is available. "sum"
   or "spmul" runs only that test.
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
	DO(cu_malloc((void**)&res_gpu, sizeof(Real)));
	cu_zero(res_gpu, 1, 0);
	cudaStream_t stream;
	STREAM_NEW(stream);
	TIC;tic;
	sum_wrap(res_gpu, Ap, N, stream);
	Real res=0;
	cu_d2h(&res, res_gpu, 1, stream);
	CUDA_SYNC_STREAM;
	real tim=toc3;
	info("sum_wrap of %d ones: %g (%.2f GB/s)\n", N, (double)res, N*sizeof(Real)/tim/1e9);
	cu_free(res_gpu);
	STREAM_DONE(stream);
	sfree(As);
	return fabs(res-N)<1e-6*N?0:1;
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
   A random sparse matrix of nx*ny with nc nonzeros per column (CSC).
*/
static dsp* sprand(long nx, long ny, long nc, rand_t* rstat){
	dsp* A=dspnew(nx, ny, ny*nc);
	for(long iy=0; iy<=ny; iy++) A->pp[iy]=iy*nc;
	for(long iy=0; iy<ny; iy++){
		for(long ic=0; ic<nc; ic++){
			A->pi[iy*nc+ic]=(spint)((ic*nx)/nc+(long)(randu(rstat)*(nx/nc)));//sorted, distinct
			A->px[iy*nc+ic]=randn(rstat);
		}
	}
	return A;
}
/**
   Whether two GPU arrays are bitwise identical.
*/
static int same(const curmat& a, const curmat& b){
	smat* ac=NULL, * bc=NULL;
	cp2cpu(&ac, a);
	cp2cpu(&bc, b);
	int ans=ac->nx==bc->nx&&!memcmp(ac->p, bc->p, sizeof(float)*ac->nx);
	sfree(ac); sfree(bc);
	return ans;
}
/**
   Sparse products (cuspmul()) take their work buffer from the stream
   (stream_t::sparse_buffer()): one matrix multiplied concurrently in two
   streams, and two matrices interleaved in one stream (sharing its buffer),
   forward and transposed, must give the results of products done one at a
   time in their own stream.

   @return Number of failures.
*/
static int test_spmul(){
	rand_t rstat;
	seed_rand(&rstat, 1);
	const long nx=7041, ny=5000, nc=40;
	dsp* Ac=sprand(nx, ny, nc, &rstat);
	dsp* Bc=sprand(nx, ny, nc/2, &rstat);
	cusp A(Ac, SP_CSR|SP_CSC), B(Bc, SP_CSR|SP_CSC);
	curmat x(ny, 1), xt(nx, 1);
	fill_random(x, &rstat);
	fill_random(xt, &rstat);
	stream_t s0, s1, s2;
	//references, one product at a time
	curmat ra(nx, 1), rb(nx, 1), rat(ny, 1), rbt(ny, 1);
	cuspmul(ra, A, x, 1, 'n', 1, s0); s0.sync();
	cuspmul(rb, B, x, 1, 'n', 1, s0); s0.sync();
	cuspmul(rat, A, xt, 1, 't', 1, s0); s0.sync();
	cuspmul(rbt, B, xt, 1, 't', 1, s0); s0.sync();
	curmat ref4(nx, 1), ref4t(ny, 1);//four products of a quarter, as below, in one stream
	for(int k=0; k<4; k++){
		cuspmul(ref4, A, x, 1, 'n', 0.25, s0);
		cuspmul(ref4t, A, xt, 1, 't', 0.25, s0);
	}
	s0.sync();
	int nfail=0;
	const int nrep=200;
	curmat y1(nx, 1), y2(nx, 1), y1t(ny, 1), y2t(ny, 1);
	int nbad1=0, nbad2=0;
	for(int irep=0; irep<nrep; irep++){
		//A in s1 and s2 concurrently
		y1.Zero(s1); y2.Zero(s2); y1t.Zero(s1); y2t.Zero(s2);
		for(int k=0; k<4; k++){
			cuspmul(y1, A, x, 1, 'n', 0.25, s1);
			cuspmul(y2, A, x, 1, 'n', 0.25, s2);
			cuspmul(y1t, A, xt, 1, 't', 0.25, s1);
			cuspmul(y2t, A, xt, 1, 't', 0.25, s2);
		}
		s1.sync(); s2.sync();
		if(!same(y1, ref4)||!same(y2, ref4)||!same(y1t, ref4t)||!same(y2t, ref4t)) nbad1++;
		//A and B interleaved in s1
		y1.Zero(s1); y2.Zero(s1); y1t.Zero(s1); y2t.Zero(s1);
		cuspmul(y1, A, x, 1, 'n', 1, s1);
		cuspmul(y2, B, x, 1, 'n', 1, s1);
		cuspmul(y1t, A, xt, 1, 't', 1, s1);
		cuspmul(y2t, B, xt, 1, 't', 1, s1);
		s1.sync();
		if(!same(y1, ra)||!same(y2, rb)||!same(y1t, rat)||!same(y2t, rbt)) nbad2++;
	}
	info("cuspmul: %d of %d differ with one matrix in two streams, %d of %d with two matrices in one stream\n",
		nbad1, nrep, nbad2, nrep);
	nfail=(nbad1>0)+(nbad2>0);
	dspfree(Ac); dspfree(Bc);
	return nfail;
}
/**
   Run the tests.

   @param[in] argc Number of command line arguments.
   @param[in] argv Command line arguments: optional test name ("sum" or "spmul").
   @return 0 if all passed, 77 if no GPU is available, otherwise 1.
*/
int main(int argc, char** argv){
	if(!cu_device_count()){
		info("No GPU is available. Skipped.\n");
		return 77;
	}
	const char* cmd=argc>1?argv[1]:NULL;
	int nfail=0;
	if(!cmd||!strcmp(cmd, "sum")) nfail+=test_sum();
	if(!cmd||!strcmp(cmd, "spmul")) nfail+=test_spmul();
	return nfail?1:0;
}
