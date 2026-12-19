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
/**
   \file cuda/aos/evl.cu
   Science evaluation of OPDs on an aperture in GPU. See cuda/aos/evl.h.
*/
#include "evl.h"
/**Number of thread in a block. (for reduction).*/
const int TT_NBX=128;
/**Number of points a thread adds in Real before adding the sum in Acc (calc_ptt_do(), calc_ngsmod_do()).*/
#define EVL_NFOLD 32
/**
   Accumulate the amplitude weighted inner products needed for piston/tip/tilt
   decomposition: cc={sum(amp*phi*phi), sum(amp*phi), sum(amp*phi*x),
   sum(amp*phi*y)}. Requires bdim_x()==TT_NBX.

   @param[out] part Partial sums: gdim_x() for each of the 4 coefficients, added in a fixed order by calc_ptt().
   @param[in] loc Location of points.
   @param[in] nloc Number of points.
   @param[in] phi Phase at every point.
   @param[in] amp Amplitude at every point.
*/
__global__ static void calc_ptt_do(Acc* part, const Real(*restrict loc)[2], const int nloc, const Real* restrict phi,
	const Real* restrict amp){
	__shared__ Acc ccb[4][TT_NBX];//accumulate in Acc to avoid round off

	//accumulate in registers: in Real for up to EVL_NFOLD points (Acc arithmetic is slow in GeForce GPUs), then in Acc
	Acc c[4]={0,0,0,0};
	Real cr[4]={0,0,0,0};
	int nr=0;
	int istep=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=istep){
		const Real tmp=phi[i]*amp[i];
		cr[0]+=tmp*phi[i];
		cr[1]+=tmp;
		cr[2]+=tmp*loc[i][0];
		cr[3]+=tmp*loc[i][1];
		if(++nr==EVL_NFOLD){
			for(int k=0; k<4; k++){ c[k]+=cr[k]; cr[k]=0; }
			nr=0;
		}
	}
	for(int k=0; k<4; k++) c[k]+=cr[k];
	for(int i=0; i<4; i++){
		ccb[i][tid_x()]=c[i];
	}
	for(int step=(bdim_x()>>1);step>0;step>>=1){
		__syncthreads();
		if(tid_x()<step){
			for(int i=0; i<4; i++){
				ccb[i][tid_x()]+=ccb[i][tid_x()+step];
			}
		}
	}
	__syncthreads();
	if(tid_x()<4){
		part[tid_x()*gdim_x()+bid_x()]=ccb[tid_x()][0];
	}
}
/**
   wraps calc_ptt_do. cc is zeroed first.

   @param[out] cc Coefficients (4 elements) in device memory.
   @param[in] loc Location of points.
   @param[in] nloc Number of points.
   @param[in] phi Phase at every point.
   @param[in] amp Amplitude at every point.
   @param[in] stream CUDA stream.
   @param[in,out] buf Persistent memory for the partial sums, or NULL to allocate.
*/
static void calc_ptt(Real* cc, const Real(*restrict loc)[2], const int nloc, const Real* restrict phi,
	const Real* restrict amp, stream_t& stream, cupart_t* buf){
	cu_zero(cc, 4, stream);
	//deterministic: the partial sums of the blocks are added in a fixed order
	const int nblock=MIN((nloc+TT_NBX-1)/TT_NBX, NREDUCE);
	Acc* part=reduce_part_get(buf, 4*nblock, stream);
	calc_ptt_do<<<nblock, TT_NBX, 0, stream>>>//the reduction needs a power of 2 threads
		(part, loc, nloc, phi, amp);
	reduce_part_done(cc, part, nblock, 4, buf, stream);
}
/**
   Accumulate the amplitude weighted inner products needed for NGS mode
   decomposition: cc={sum(amp*phi*phi), sum(amp*phi), sum(amp*phi*x),
   sum(amp*phi*y), sum(amp*phi*x*x), sum(amp*phi*y*y), sum(amp*phi*x*y)}.
   Requires bdim_x()==TT_NBX.

   @param[out] part Partial sums: gdim_x() for each of the 7 coefficients, added in a fixed order by calc_ngsmod().
   @param[in] loc Location of points.
   @param[in] nloc Number of points.
   @param[in] phi Phase at every point.
   @param[in] amp Amplitude at every point.
*/
__global__ static void calc_ngsmod_do(Acc* part, const Real(*restrict loc)[2], const int nloc, const Real* restrict phi,
	const Real* restrict amp){
	__shared__ Acc ccb[7][TT_NBX];//accumulate in Acc to avoid round off

	//accumulate in registers: in Real for up to EVL_NFOLD points (Acc arithmetic is slow in GeForce GPUs), then in Acc
	Acc c[7]={0,0,0,0,0,0,0};
	Real cr[7]={0,0,0,0,0,0,0};
	int nr=0;
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=bdim_x()*gdim_x()){
		const Real tmp=phi[i]*amp[i];
		const Real x=loc[i][0];
		const Real y=loc[i][1];
		cr[0]+=tmp*phi[i];
		cr[1]+=tmp;
		cr[2]+=tmp*x;
		cr[3]+=tmp*y;
		cr[4]+=tmp*x*x;
		cr[5]+=tmp*y*y;
		cr[6]+=tmp*x*y;
		if(++nr==EVL_NFOLD){
#pragma unroll
			for(int k=0; k<7; k++){ c[k]+=cr[k]; cr[k]=0; }
			nr=0;
		}
	}
#pragma unroll
	for(int k=0; k<7; k++) c[k]+=cr[k];
#pragma unroll
	for(int i=0; i<7; i++){
		ccb[i][tid_x()]=c[i];
	}
	for(int step=(bdim_x()>>1);step>0;step>>=1){
		__syncthreads();
		if(tid_x()<step){
#pragma unroll
			for(int i=0; i<7; i++){
				ccb[i][tid_x()]+=ccb[i][tid_x()+step];
			}
		}
	}
	__syncthreads();

	if(tid_x()<7){
		part[tid_x()*gdim_x()+bid_x()]=ccb[tid_x()][0];
	}
}
/**
   wraps calc_ngsmod_do. cc is zeroed first.

   @param[out] cc Coefficients (7 elements) in device memory.
   @param[in] loc Location of points.
   @param[in] nloc Number of points.
   @param[in] phi Phase at every point.
   @param[in] amp Amplitude at every point.
   @param[in] stream CUDA stream.
   @param[in,out] buf Persistent memory for the partial sums, or NULL to allocate.
*/
static void calc_ngsmod(Real* cc, const Real(*restrict loc)[2], const int nloc, const Real* restrict phi,
	const Real* restrict amp, stream_t& stream, cupart_t* buf){
	cu_zero(cc, 7, stream);
	//deterministic: the partial sums of the blocks are added in a fixed order
	const int nblock=MIN((nloc+TT_NBX-1)/TT_NBX, NREDUCE);
	Acc* part=reduce_part_get(buf, 7*nblock, stream);
	calc_ngsmod_do<<<nblock, TT_NBX, 0, stream>>>//the reduction needs a power of 2 threads
		(part, loc, nloc, phi, amp);
	reduce_part_done(cc, part, nblock, 7, buf, stream);
}

/**
   Partial sums of the complex sum of amp*exp(i*kk*opd), whose squared
   magnitude is the peak of the PSF (Strehl): the real part of each block in
   part[bid_x()] and the imaginary part in part[gdim_x()+bid_x()], added
   in a fixed order by strehlcomp(). Requires 2*bdim_x() Real shared memory.

   @param[in,out] strehlc Complex result, accumulated into. Nothing is saved if NULL.
   @param[in] opd OPD at every point.
   @param[in] amp Amplitude at every point.
   @param[in] nloc Number of points.
   @param[in] kk Wave number 2*pi/wavelength.
*/
__global__ static void
strehlcomp_do(Acc* part,
	const Real* opd, const Real* amp, const int nloc, const Real kk){
	extern __shared__ Real sbx[];
	Real* sby=sbx+bdim_x();
	sbx[tid_x()]=0;
	sby[tid_x()]=0;
	Real s, c;
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=bdim_x()*gdim_x()){
		Z(sincos)(kk*opd[i], &s, &c);
		sbx[tid_x()]+=amp[i]*c;
		sby[tid_x()]+=amp[i]*s;
	}
	for(int step=(bdim_x()>>1);step>0;step>>=1){
		__syncthreads();
		if(tid_x()<step){
			sbx[tid_x()]+=sbx[tid_x()+step];
			sby[tid_x()]+=sby[tid_x()+step];
		}
	}
	if(tid_x()==0){
		part[bid_x()]=sbx[0];
		part[gdim_x()+bid_x()]=sby[0];
		//donot try to accumuate x*x+y*y. that is not correct because of many blocks.
	}
}
/**
   Accumulate the complex sum of amp*exp(i*kk*opd) into strehlc, adding the
   partial sums of the blocks in a fixed order (deterministic).

   @param[in,out] strehlc Complex sum in device memory, accumulated into.
   @param[in] opd OPD at every point.
   @param[in] amp Amplitude at every point.
   @param[in] nloc Number of points.
   @param[in] kk Wave number 2*pi/wavelength.
   @param[in] stream CUDA stream.
   @param[in,out] buf Persistent memory for the partial sums, or NULL to allocate.
*/
static void strehlcomp(Comp* strehlc, const Real* opd, const Real* amp, const int nloc, const Real kk, cudaStream_t stream, cupart_t* buf){
	const int nblock=reduce_nblock(nloc);
	Acc* part=reduce_part_get(buf, 2*nblock, stream);
	strehlcomp_do<<<nblock, DIM_REDUCE, DIM_REDUCE*sizeof(Real)*2, stream>>>(part, opd, amp, nloc, kk);
	reduce_part_done((Real*)strehlc, part, nblock, 2, buf, stream);
}
/**
   Copy the aperture to the current GPU and make the FFT plans for the PSFs.

   @param[in] loc_ The aperture loc.
   @param[in] amp_ Amplitude on loc (normalized to sum to 1 for the usual wavefront error).
   @param[in] locfft For the PSF: embedding and wavelengths, made by locfft_new() on loc and amp. NULL to disable the PSF.
   @param[in] psfsize_ Size of the PSF of each wavelength (cropped from the FFT grid; 1 for Strehl only). NULL for the full FFT grid.
   @param[in] stream_ Stream to use. NULL to make one.
*/
cuevl_t::cuevl_t(const loc_t* loc_, const dmat* amp_, const locfft_t* locfft, const lmat* psfsize_, stream_t* stream_)
	:igpu(0), stream_own(NULL), pstream(stream_), loc(loc_), imcc_cpu(NULL), ipcc(0), ampsum(0){
	igpu=cu_device();
	if(!pstream){
		stream_own=new stream_t;
		pstream=stream_own;
	}
	if(!loc_||!amp_||NX(amp_)!=loc_->nloc){
		error("Invalid input: loc=%p, amp=%p\n", loc_, amp_);
	}
	cp2gpu(amp, amp_);
	ampsum=dsum(amp_);
	dmat* mcc=loc_mcc_ptt(loc_, P(amp_));
	ipcc=1./P(mcc, 0);
	imcc_cpu=dinvspd(mcc);
	dfree(mcc);
	cp2gpu(imcc, imcc_cpu);
	if(locfft){
		if(locfft->loc->nloc!=loc_->nloc){
			error("locfft is not made on loc: %ld vs %ld points\n", locfft->loc->nloc, loc_->nloc);
		}
		const int nwvl=NX(locfft->wvl);
		if(psfsize_&&PN(psfsize_)<nwvl){
			error("psfsize has %ld elements, less than %d wavelengths\n", PN(psfsize_), nwvl);
		}
		nembed.init(nwvl, 1);
		psfsize.init(nwvl, 1);
		wvl.init(nwvl, 1);
		embed.init(nwvl, 1);
		plan.init(nwvl, 1);
		for(int iwvl=0; iwvl<nwvl; iwvl++){
			nembed[iwvl]=(int)P(locfft->nembed, iwvl);
			psfsize[iwvl]=(psfsize_&&P(psfsize_, iwvl)>0)?(int)P(psfsize_, iwvl):nembed[iwvl];
			if(psfsize[iwvl]>nembed[iwvl]) psfsize[iwvl]=nembed[iwvl];
			wvl[iwvl]=P(locfft->wvl, iwvl);
			cp2gpu(embed[iwvl], P(P(locfft->embed, iwvl)), loc_->nloc, 1);
			if(psfsize[iwvl]>1){
				plan[iwvl]=cu_fft_plan2d(nembed[iwvl], nembed[iwvl], *pstream);
			}
		}
	}
}
cuevl_t::~cuevl_t(){
	for(long iwvl=0; iwvl<plan.N(); iwvl++){
		if(plan[iwvl]) cu_fft_free(plan[iwvl]);
	}
	dfree(imcc_cpu);
	delete stream_own;
}
/**
   Inner products for piston/tip/tilt: cc={sum(amp*opd*opd), sum(amp*opd),
   sum(amp*opd*x), sum(amp*opd*y)}. Asynchronous.

   @param[out] cc Device array of 4 elements.
   @param[in] opd OPD on the aperture in device memory.
*/
void cuevl_t::ptt_inn(Real* cc, const Real* opd){
	calc_ptt(cc, loc(), loc.Nloc(), opd, amp(), *pstream, &part);
}
/**
   Inner products for the NGS modes: those of ptt_inn() followed by
   sum(amp*opd*x*x), sum(amp*opd*y*y), and sum(amp*opd*x*y). Asynchronous.

   @param[out] cc Device array of 7 elements.
   @param[in] opd OPD on the aperture in device memory.
*/
void cuevl_t::ngsmod_inn(Real* cc, const Real* opd){
	calc_ngsmod(cc, loc(), loc.Nloc(), opd, amp(), *pstream, &part);
}
/**
   Set the modes of mod_inn(), orthonormal with the amplitude weighting
   (e.g., aper_t.mod of maos, Zernike modes after Gram-Schmidt with amp). The
   data is shared with mod_, not copied.

   @param[in] mod_ The modes on the aperture loc, nloc*nmod, in the GPU of this object.
*/
void cuevl_t::set_mod(const curmat &mod_){
	if(mod_&&mod_.Nx()!=loc.Nloc()){
		error("mod has %ld rows, but the aperture has %ld points.\n", mod_.Nx(), loc.Nloc());
		return;
	}
	mod=mod_;
}
/**
   Elementwise product out=a.*b.
*/
__global__ static void mul_do(Real* restrict out, const Real* restrict a, const Real* restrict b, int n){
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=bdim_x()*gdim_x()){
		out[i]=a[i]*b[i];
	}
}
/**
   Inner products with the modes of set_mod(), as loc_calc_mod():
   cc={sum(amp*opd*opd), sum(amp*opd*mod(:,0)), ..., sum(amp*opd*mod(:,nmod-1))}.
   Deterministic and asynchronous.

   @param[out] cc Device array of 1+Nmod() elements.
   @param[in] opd OPD on the aperture in device memory.
*/
void cuevl_t::mod_inn(Real* cc, const Real* opd){
	const int nmod=Nmod();
	const int nloc=(int)loc.Nloc();
	if(!nmod){
		error("set_mod() is not called.\n");
		return;
	}
	if(!wopd) wopd=curmat(nloc, 1);
	cu_zero(cc, 1+nmod, *pstream);
	mul_do<<<DIM(nloc, 256), 0, *pstream>>>(wopd(), opd, amp(), nloc);
	inn_wrap(cc, opd, wopd(), nloc, *pstream, &part);
	inn_multi_wrap(cc+1, mod(), nmod, wopd(), nloc, *pstream, &part);
}
/**
   Wavefront error and mode coefficients from the inner products of mod_inn()
   copied to CPU, as loc_calc_mod(): rmsout[imod] is the variance after
   removing the first imod+1 modes and coeffout[imod] the coefficient of mode
   imod. Only the entries imod>=3 are set (those below are from ptt_post(), as
   in perfevl_calc_mod() of maos).

   @param[out] rmsout Wavefront variance, entries 3 to nmod-1.
   @param[out] coeffout Mode coefficients, entries 3 to nmod-1. May be NULL.
   @param[in] ccb Host array of the inner products from mod_inn().
   @param[in] nmod Number of modes.
*/
void cuevl_t::mod_post(real* rmsout, real* coeffout, const Real* ccb, int nmod){
	double tot=ccb[0];
	for(int imod=0; imod<nmod; imod++){
		const double val=ccb[1+imod];
		tot-=val*val;
		if(imod>=3){
			rmsout[imod]=tot;
			if(coeffout) coeffout[imod]=val;
		}
	}
}
/**
   Piston/tip/tilt coefficients from the inner products of ptt_inn() in GPU.
   Asynchronous.

   @param[out] coeff Device array of 3 elements.
   @param[in] cc Device array of the inner products from ptt_inn().
*/
void cuevl_t::ptt_coeff(Real* coeff, const Real* cc){
	//cc[0] is the OPD norm; the inner products with the modes start at cc[1].
	curmv(coeff, 0, imcc, cc+1, 'n', 1, *pstream);
}
/**
   Wavefront error and piston/tip/tilt coefficients from the inner products of
   ptt_inn() copied to CPU, as loc_calc_ptt().

   @param[out] rmsout PR, TT, and PTTR variance. Skipped if NULL.
   @param[out] coeffout Piston, tip, and tilt coefficients. Skipped if NULL.
   @param[in] ccb The inner products in CPU.
   @return 1 if a variance is negative beyond round off, which indicates corrupted results, otherwise 0.
*/
int cuevl_t::ptt_post(real* rmsout, real* coeffout, const Real* ccb) const{
	const real inn[3]={ccb[1], ccb[2], ccb[3]};
	return loc_ptt_post(rmsout, coeffout, ipcc, imcc_cpu, ccb[0], inn);
}
/**
   Complex PSF (or, with psfsize of 1, the complex sum of the wavefront whose
   squared magnitude is the Strehl) of each wavelength, as locfft_psf() without
   normalization. Asynchronous.

   @param[in,out] psfs Complex PSF of each wavelength. Allocated if empty, otherwise overwritten.
   @param[in] opd OPD (m) on the aperture.
*/
void cuevl_t::psf(cuccell& psfs, const curmat& opd){
	const int nwvl=Nwvl();
	const int nloc=loc.Nloc();
	stream_t& stream=*pstream;
	if(!psfs) psfs=cuccell(nwvl, 1);
	cucmat wvf;
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		cucmat& psf1=psfs[iwvl];
		if(!psf1){
			psf1=cucmat(psfsize[iwvl], psfsize[iwvl]);
		}
		if(psfsize[iwvl]==1){
			psf1.Zero(stream);
			strehlcomp(psf1(), opd(), amp(), nloc, 2.*M_PI/wvl[iwvl], stream, &part);
		} else{
			if(wvf.Nx()!=nembed[iwvl]){
				wvf=cucmat(nembed[iwvl], nembed[iwvl]);
			} else{
				cuzero(wvf, stream);
			}
			embed_wvf_do<<<DIM(nloc, 256), 0, stream>>>
				(wvf(), opd(), amp(), embed[iwvl](), nloc, wvl[iwvl]);
			CUFFT(plan[iwvl], wvf(), CUFFT_FORWARD);
			//also works when psfsize==nembed, where it is a fftshift copy.
			corner2center_do<<<DIM2(psf1.Nx(), psf1.Ny(), 16), 0, stream>>>
				(psf1(), psf1.Nx(), psf1.Ny(), wvf(), wvf.Nx(), wvf.Ny());
		}
	}
}
/**
   Accumulate the PSF intensity (or Strehl with psfsize of 1) of each
   wavelength, as psf() followed by the squared magnitude. Asynchronous.

   @param[in,out] psf Array of nwvl PSFs. Allocated if empty, otherwise accumulated into. An array of one PSF if iwvl0>=0.
   @param[in] opd OPD (m) on the aperture.
   @param[in] iwvl0 Only do this wavelength if not negative.
*/
void cuevl_t::psf_add(curmat* psf, const curmat& opd, int iwvl0){
	const int nwvl=Nwvl();
	const int nloc=loc.Nloc();
	stream_t& stream=*pstream;
	cucmat wvf;
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		if(iwvl0>=0&&iwvl!=iwvl0) continue;
		curmat& pp=psf[iwvl0>=0?0:iwvl];
		if(!pp) pp=curmat(psfsize[iwvl], psfsize[iwvl]);
		if(wvf.Nx()!=nembed[iwvl]){
			wvf=cucmat(nembed[iwvl], nembed[iwvl]);
		} else{
			cuzero(wvf, stream);
		}
		if(psfsize[iwvl]==1){
			strehlcomp(wvf(), opd(), amp(), nloc, 2.*M_PI/wvl[iwvl], stream, &part);
			addcabs2_do<<<1, 1, 0, stream>>>(pp(), 1.f, wvf(), 1.f, 1);
		} else{
			embed_wvf_do<<<DIM(nloc, 256), 0, stream>>>
				(wvf(), opd(), amp(), embed[iwvl](), nloc, wvl[iwvl]);
			CUFFT(plan[iwvl], wvf(), CUFFT_FORWARD);
			corner2center_abs2_do<<<DIM2(pp.Nx(), pp.Ny(), 16), 0, stream>>>
				(pp(), pp.Nx(), pp.Ny(), wvf(), wvf.Nx(), wvf.Ny());
		}
	}
}
