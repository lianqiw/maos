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

#include "fdpcg.h"
#define FDPCG_NOSTORE (1<<30) /*flag in perm: load but do not store (entries are below 2^29, see fdpcg_perm())*/


/**
   Copy or update the inverse block matrix Mbinv of the Fourier domain
   preconditioner to GPU. Only the first (non-redundant) half of the blocks is
   copied since the second half is the conjugate of the first.

   @param[in] fdpcg CPU FDPCG data. Its Mbinv dimension is temporarily reduced
   during the copy and then restored.
*/
void cufdpcg_t::update(fdpcg_t* fdpcg){
	//copy or update Mb. 
	//temporary cut size to half to avoid copying duplicate data.
	//The second half of data is a replicate/conjugate of the first half.
	int nxsave=fdpcg->Mbinv->nx;
	fdpcg->Mbinv->nx=nb;
	int m_nxsave=0;
	if(fdpcg->Mbinv->m){
		m_nxsave=fdpcg->Mbinv->m->nx;
		fdpcg->Mbinv->m->nx=nb*fdpcg->bs*fdpcg->bs;
	}
	cp2gpu(Mb, fdpcg->Mbinv);
	fdpcg->Mbinv->nx=nxsave;
	if(fdpcg->Mbinv->m){
		fdpcg->Mbinv->m->nx=m_nxsave;
	}
}
/**
   Set up the GPU Fourier domain preconditioner from CPU fdpcg_t: copy the
   block matrix and permutation vector and create batched R2C/C2R FFT plans
   for layers grouped by grid size.

   @param[in] fdpcg CPU FDPCG data. If NULL, an empty object is created.
   @param[in] npsr_ Number of layers.
   @param[in] xnx_ Size of the grid of each layer along x.
   @param[in] xny_ Size of the grid of each layer along y.
*/
cufdpcg_t::cufdpcg_t(fdpcg_t* fdpcg, int npsr_, const long* xnx_, const long* xny_)
	:npsr(npsr_), xnx(npsr_, 1), xny(npsr_, 1), fftnc(0), fftips(), nb(0), bs(0), nby(0), nbz(0), scale(0){
	for(int ips=0; ips<npsr; ips++){
		xnx[ips]=xnx_[ips];
		xny[ips]=xny_[ips];
	}
	if(!fdpcg) return;
	scale=fdpcg->scale;
	bs=fdpcg->bs;//linear size of each block.
	nb=fdpcg->permhf->nx/bs;//size of non-redundant block
	update(fdpcg);
	{
		/*With oversampling (os>1), the half spectrum has frequencies at the
		  Nyquist of the subaperture that appear twice in permhf, directly and
		  as a conjugate, in the same or a different block. Both compute the
		  same value but round differently, so only the first occurrence stores
		  (the other is flagged with FDPCG_NOSTORE). Otherwise, the result
		  depends on which block writes last.*/
		const long np=nb*bs;
		long nmax=0;
		for(long i=0; i<np; i++){
			long v=labs(P(fdpcg->permhf, i));
			if(v>nmax) nmax=v;
		}
		if(nmax>=FDPCG_NOSTORE) error("permhf entry %ld exceeds the range\n", nmax);
		NumArray<int> permc(np);
		NumArray<char> seen(nmax+1);
		for(long i=0; i<np; i++){
			int v=(int)P(fdpcg->permhf, i);
			int v2=abs(v);
			if(seen[v2]){
				v=v<0?-(v2|FDPCG_NOSTORE):(v2|FDPCG_NOSTORE);
			}
			seen[v2]=1;
			permc[i]=v;
		}
		cp2gpu(perm, permc(), np, 1);
	}
	int nps=npsr;
	int count=0;
	int osi=-1, osj=-1;
	NumArray<int> start(nps);
	for(int ips=0; ips<nps; ips++){
	/*group consecutive layers with the same grid size together in a batch fft.*/
		if(osi!=xnx[ips]||osj!=xny[ips]){
			osi=xnx[ips];
			osj=xny[ips];
			start[count]=ips;
			count++;
		}
	}
	fft.init(count, 1);
	ffti.init(count, 1);
	fftnc=count;
	fftips.init(count+1, 1);
	for(int ic=0; ic<count; ic++){
		fftips[ic]=start[ic];
	}
	fftips[count]=nps;
	for(int ic=0; ic<count; ic++){
		int ncomp[2];
		/*Notice the reverse in specifying dimensions. THe first element is outmost rank.*/
		ncomp[0]=xny[start[ic]];
		ncomp[1]=xnx[start[ic]];

		int nembed[2];
		nembed[0]=xnx[start[ic]]*xny[start[ic]];
		nembed[1]=xnx[start[ic]];
		DO(cufftPlanMany(&fft[ic], 2, ncomp,
			nembed, 1, ncomp[0]*ncomp[1],
			nembed, 1, ncomp[0]*ncomp[1],
			FFT_T_R2C, fftips[ic+1]-fftips[ic]));
		DO(cufftPlanMany(&ffti[ic], 2, ncomp,
			nembed, 1, ncomp[0]*ncomp[1],
			nembed, 1, ncomp[0]*ncomp[1],
			FFT_T_C2R, fftips[ic+1]-fftips[ic]));
	}
	xhat1=cuccell(npsr, 1, xnx(), xny());
	xhat2=cuccell(npsr, 1, xnx(), xny());
	{
	/*nby is blockDim.y: number of FD blocks in each threading block*/
	/*nbz is gridDim.x: number of threading blocks to launch*/
		nby=256/bs;//number of blocks in each grid
		nbz=(nb+nby-1)/nby;//number of grids to launch.
		assert(nby>0&&nbz>0);
	}
	/* notice: performance may be improved by using
	   R2C FFTs instead of C2C. Need to update perm
	   and Mbinv to use R2C.*/
	cufdpcg_data_t* FDDATA=new cufdpcg_data_t[nps];
	for(int ips=0; ips<nps; ips++){
		FDDATA[ips].nx=xnx[ips];
		FDDATA[ips].ny=xny[ips];
		if(scale){
			FDDATA[ips].scale=1.f/sqrtf((Real)(xnx[ips]*xny[ips]));
		} else{
			FDDATA[ips].scale=1.f;
		}
	}
	fddata.init(nps, 1);
	DO(cudaMemcpy(fddata(), FDDATA, sizeof(cufdpcg_data_t)*nps, H2D));
	CUDA_CHECK_ERROR;
	delete[] FDDATA;
}
/**
   Multiply the permuted frequency domain vector by the block diagonal matrix.
   Each thread block row (threadIdx.y) handles one bs*bs block. Negative
   permutation index means the input is conjugated before and the output after
   the multiplication.

   2012-08-01: Have tried the following with no improvement:
   Unroll with template.
   Each 32 threads to handle each bs for bs<32.

   Changed 2013-08-13:
   Input and output may overlap for different blocks due to FFT based mirroring. So separate intput/output.

   @param[out] xout Output frequency domain vector.
   @param[in] xin Input frequency domain vector.
   @param[in] Mi Block matrices, each bs*bs, stored consecutively.
   @param[in] perm Permutation index of length nbb*bs. Negative values flag
   conjugation. Entries with FDPCG_NOSTORE are loaded but not stored.
   @param[in] nbb Number of blocks.
*/
__global__ static void fdpcg_mul_block_sync_half(Comp* xout, const Comp* xin, Comp* Mi, int* restrict perm, int nbb){
	extern __shared__ Comp v[];
	int bs=blockDim.x;//size of each block
	Comp* vin=v+threadIdx.y*2*bs;//stores reordered input
	Comp* vout=vin+bs;//stores output before reorder again
	int nstep=blockDim.y*gridDim.x;
	const int ix=threadIdx.x;
	/*The loop trip count must be the same for all threads in the block so
	  that __syncthreads() is not divergent. Threads with ib>=nbb idle.*/
	for(int ib0=blockIdx.x*blockDim.y; ib0<nbb; ib0+=nstep){
		const int ib=ib0+threadIdx.y;
		const int active=ib<nbb;
		int pm=0, pm2=0;
		if(active){
			pm=perm[ib*bs+ix];//negative value flags conjugate
			pm2=abs(pm)&~FDPCG_NOSTORE;
			vin[ix]=xin[pm2];
			if(pm<0){//doing conjugate
				vin[ix]=Z(cuConj)(vin[ix]);
			}
			vout[ix].x=vout[ix].y=0;
		}
		__syncthreads();//wait for loading of vin
		if(active){
			const Comp* M=Mi+ib*bs*bs;
			for(int iy=0; iy<bs; iy++){
				vout[ix]=Z(cuCfma)(M[ix+iy*bs], vin[iy], vout[ix]);
			}
			if(pm<0){
				vout[ix]=Z(cuConj)(vout[ix]);
			}
			if(!(abs(pm)&FDPCG_NOSTORE)){//a duplicate is stored only once
				xout[pm2]=vout[ix];
			}
		}
		__syncthreads();//wait for use of vin before it is overwritten
	}
}
/**
   Scale a real number in place.

   @param[in,out] a Value to scale.
   @param[in] b Scaling factor.
*/
__device__ static inline void do_scale(Real& a, Real b){
	a*=b;
}
/**
   Scale a complex number in place.

   @param[in,out] a Value to scale.
   @param[in] b Scaling factor.
*/
__device__ static inline void do_scale(Comp& a, Real b){
	a.x*=b;
	a.y*=b;
}
/**
   Scale each layer by its FFT normalization factor. Layer index is blockIdx.z.

   @param[in] fddata Per layer dimension and scaling factor.
   @param[in,out] xall Array of per layer data pointers, scaled in place.
*/
template<typename T> __global__ static void
fdpcg_scale(cufdpcg_data_t* fddata, T* const* xall){
	int ips=blockIdx.z;
	int nx=fddata[ips].nx*fddata[ips].ny;
	const int step=blockDim.x*gridDim.x;
	Real scale=fddata[ips].scale;
	T* restrict x=xall[ips];
	for(int i=blockIdx.x*blockDim.x+threadIdx.x; i<nx; i+=step){
		do_scale(x[i], scale);
	}
}

/*
   The positive (right half) base frequency (os=1) couples to both positive and
   negative frequencies to layers with os=2. Only apply the block matrix to
   positive frequencies maynot be good.

   If all lays have the same oversampling, either os=1 or os=2, then postive
   frequencies only couple with postive frequencies, so does negative
   frequencies. We can actually skip the multiplication of negative frequencies.

*/
#define DBG_FD 0
/**
   Apply the Fourier domain preconditioner xout=F^-1*Mbinv*F*xin: FFT each
   layer, multiply by the block diagonal matrix in frequency domain, and
   inverse FFT. xin (and xout if not empty) must be contiguous; xout is
   allocated if empty.

   @param[in,out] xout Output vector. Allocated if empty, otherwise overwritten.
   @param[in] xin Input vector.
   @param[in] stream CUDA stream.
*/
void cufdpcg_t::Pre(curcell& xout, const curcell& xin, stream_t& stream){
	ctoc_init(30);
	if(!xin.M()){
		error("xin is not continuous");
	}
	if(!xout){
		xout=curcell(npsr, 1, xnx(), xny());
	} else if(!(xout).M()){
		error("xout is not continuous");
	}
	CUDA_CHECK_ERROR;
#if DBG_FD
	cuwrite(xin, stream, "fdg_xin");
#endif
	/*2012-07-11: Use real to complex fft*/
	for(int ic=0; ic<fftnc; ic++){
		int ips=fftips[ic];
		DO(cufftSetStream(fft[ic], stream));
		CUFFTR2C(fft[ic], xin[ips](), xhat1[ips]());
	}
	CUDA_CHECK_ERROR;
	ctoc("FFT");
	if(scale){
		fdpcg_scale<<<dim3(9, 1, npsr), dim3(256, 1), 0, stream>>>
			(fddata(), xhat1.pm());
	}
	CUDA_CHECK_ERROR;
#if DBG_FD
	cuwrite(xhat1, stream, "fdg_fft");
#endif

	fdpcg_mul_block_sync_half<<<nbz, dim3(bs, nby), sizeof(Comp)* bs*2*nby, stream>>>
		(xhat2.M()(), xhat1.M()(), Mb.M()(), perm, nb);
	CUDA_CHECK_ERROR;
	ctoc("MUL");
#if DBG_FD
	cuwrite(xhat2, stream, "fdg_mul");
#endif
	for(int ic=0; ic<fftnc; ic++){
		int ips=fftips[ic];
		DO(cufftSetStream(ffti[ic], stream));
		CUFFTC2R(ffti[ic], xhat2[ips](), xout[ips]());
	}
	CUDA_CHECK_ERROR;
	if(scale){
		fdpcg_scale<<<dim3(9, 1, npsr), dim3(256, 1), 0, stream>>>
			(fddata(), xout.pm());
		CUDA_CHECK_ERROR;
	}
#if DBG_FD
	cuwrite(xout, stream, "fdg_xout");
#endif
	ctoc("FFTI");
	ctoc_final("FDPCG");
}

