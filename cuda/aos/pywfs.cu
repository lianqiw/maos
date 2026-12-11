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

#include "pywfs.h"
#include "draw.h"
#include "accphi.h"
#define triscalex 0.866025403784439 //sqrt(3.)/2;
#define PYWFS4_GRAD_CALC\
    grad[i]=(ints[i]-ints[i+nsa]+ints[nsa*2+i]-ints[nsa*3+i])*alpha-goff[i]; \
    grad[i+nsa]=(ints[i]+ints[i+nsa]-ints[nsa*2+i]-ints[nsa*3+i])*alpha-goff[i+nsa]

#define PYWFS3_GRAD_CALC\
    grad[i]=(ints[i+nsa]-ints[nsa*2+i])*alpha*triscalex-goff[i]; \
    grad[i+nsa]=(ints[i]-0.5*(ints[i+nsa]+ints[nsa*2+i]))*alpha-goff[i+nsa]

#define PYWFSR_GRAD_CALC\
	for(int ig=0; ig<ng; ig++){\
		grad[nsa*ig+i]=ints[nsa*ig+i]*alpha-goff[nsa*ig+i];\
	}
//4 side pyramid
/**
   Compute 4 sided pyramid WFS gradients,
   normalized by the expected signal level siglev and subaperture area saa.

   @param[out] grad Gradients, x then y, 2*nsa.
   @param[in] ints Sub-pupil intensities, nsa per side.
   @param[in] saa Subaperture normalized area.
   @param[in] siglev Expected signal level per subaperture.
   @param[in] goff Gradient offset to subtract.
   @param[in] gain Optical gain.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
pywfs4_grad_0_do(Real* grad, const Real* ints, const Real* saa, const Real siglev, const Real* goff, Real gain, int nsa){
	const Real alpha0=gain/siglev;
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<nsa; i+=blockDim.x*gridDim.x){
		const Real alpha=alpha0/saa[i];
		PYWFS4_GRAD_CALC;
	}
}
/**
   Compute 4 sided pyramid WFS gradients,
   normalized by the intensity of each subaperture.

   @param[out] grad Gradients, x then y, 2*nsa.
   @param[in] ints Sub-pupil intensities, nsa per side.
   @param[in] saa Subaperture normalized area. Unused.
   @param[in] goff Gradient offset to subtract.
   @param[in] gain Optical gain.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
pywfs4_grad_1_do(Real* grad, const Real* ints, const Real* saa, const Real* goff, Real gain, int nsa){
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<nsa; i+=blockDim.x*gridDim.x){
		const Real alpha=gain/(ints[i]+ints[i+nsa]+ints[nsa*2+i]+ints[nsa*3+i]);
		PYWFS4_GRAD_CALC;
	}
}
/**
   Compute 4 sided pyramid WFS gradients,
   normalized by the average total intensity *isum/nsa and subaperture area saa.

   @param[out] grad Gradients, x then y, 2*nsa.
   @param[in] ints Sub-pupil intensities, nsa per side.
   @param[in] saa Subaperture normalized area.
   @param[in] isum Total intensity, in device memory.
   @param[in] goff Gradient offset to subtract.
   @param[in] gain Optical gain.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
pywfs4_grad_2_do(Real* grad, const Real* ints, const Real* saa, const Real* isum, const Real* goff, Real gain, int nsa){
	const Real alpha0=gain*nsa/(*isum);
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<nsa; i+=blockDim.x*gridDim.x){
		const Real alpha=alpha0/saa[i];
		PYWFS4_GRAD_CALC;
	}
}
//3 side pyramid
/**
   Compute 3 sided pyramid WFS gradients,
   normalized by the expected signal level siglev and subaperture area saa.

   @param[out] grad Gradients, x then y, 2*nsa.
   @param[in] ints Sub-pupil intensities, nsa per side.
   @param[in] saa Subaperture normalized area.
   @param[in] siglev Expected signal level per subaperture.
   @param[in] goff Gradient offset to subtract.
   @param[in] gain Optical gain.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
pywfs3_grad_0_do(Real* grad, const Real* ints, const Real* saa, const Real siglev, const Real* goff, Real gain, int nsa){
	const Real alpha0=gain/siglev;
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<nsa; i+=blockDim.x*gridDim.x){
		const Real alpha=alpha0/saa[i];
		PYWFS3_GRAD_CALC;
	}
}
/**
   Compute 3 sided pyramid WFS gradients,
   normalized by the intensity of each subaperture.

   @param[out] grad Gradients, x then y, 2*nsa.
   @param[in] ints Sub-pupil intensities, nsa per side.
   @param[in] saa Subaperture normalized area. Unused.
   @param[in] goff Gradient offset to subtract.
   @param[in] gain Optical gain.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
pywfs3_grad_1_do(Real* grad, const Real* ints, const Real* saa, const Real* goff, Real gain, int nsa){
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<nsa; i+=blockDim.x*gridDim.x){
		const Real alpha=gain/(ints[i]+ints[i+nsa]+ints[nsa*2+i]);
		PYWFS3_GRAD_CALC;
	}
}
/**
   Compute 3 sided pyramid WFS gradients,
   normalized by the average total intensity *isum/nsa and subaperture area saa.

   @param[out] grad Gradients, x then y, 2*nsa.
   @param[in] ints Sub-pupil intensities, nsa per side.
   @param[in] saa Subaperture normalized area.
   @param[in] isum Total intensity, in device memory.
   @param[in] goff Gradient offset to subtract.
   @param[in] gain Optical gain.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
pywfs3_grad_2_do(Real* grad, const Real* ints, const Real* saa, const Real* isum, const Real* goff, Real gain, int nsa){
	const Real alpha0=gain*nsa/(*isum);
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<nsa; i+=blockDim.x*gridDim.x){
		const Real alpha=alpha0/saa[i];
		PYWFS3_GRAD_CALC;
	}
}
//RAW: use normalized ints as grads
/**
   Use normalized raw sub-pupil intensities as gradients:
   grad=ints*gain/siglev-goff for all ng values per subaperture.

   @param[out] grad Gradients, ng*nsa.
   @param[in] ints Sub-pupil intensities, ng*nsa.
   @param[in] saa Unused.
   @param[in] siglev Expected signal level per subaperture.
   @param[in] goff Gradient offset to subtract.
   @param[in] gain Optical gain.
   @param[in] nsa Number of subapertures.
   @param[in] ng Number of values per subaperture.
*/
__global__ static void
pywfsr_grad_do(Real *grad, const Real *ints, const Real *saa, const Real siglev, const Real *goff, Real gain, int nsa,int ng){
	const Real alpha=gain/siglev;
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<nsa; i+=blockDim.x*gridDim.x){
		PYWFSR_GRAD_CALC;
	}
}

/**
   Copy the data of a pyramid WFS to the current GPU and make the work arrays
   and FFT plans.

   @param[in] pywfs_ The CPU pyramid WFS. Kept (not copied) for the
   configuration and the optical gain; must outlive this object.
   @param[in] amp_ Amplitude map on pywfs->locfft->loc. NULL to use pywfs->amp.
   @param[in] saa_ Subaperture normalized area. NULL to use pywfs->saa.
   @param[in] stream_ Stream to use. NULL to make one.
*/
cupywfs_t::cupywfs_t(const pywfs_t* pywfs_, const dmat* amp_, const dmat* saa_, stream_t* stream_)
	:pywfs(pywfs_), igpu(0), stream_own(NULL), pstream(stream_), plan_otf(0), plot(0), rne(0), bkgrnd(0){
	DO(cudaGetDevice(&igpu));
	if(!pstream){
		stream_own=new stream_t;
		pstream=stream_own;
	}
	const locfft_t* locfft=pywfs->locfft;
	cp2gpu(amp, amp_?amp_:pywfs->amp);
	cp2gpu(saa, saa_?saa_:pywfs->saa);
	cp2gpu(gradoff, pywfs->gradoff);
	saloc=culoc_t(pywfs->saloc);
	if(pywfs->msaloc){
		msaloc.init(NX(pywfs->msaloc), 1);
		for(int i=0; i<NX(pywfs->msaloc); i++){
			msaloc[i]=culoc_t(P(pywfs->msaloc, i));
		}
	}
	const int nwvl=NX(locfft->wvl);
	embed.init(nwvl, 1);
	nembed.init(nwvl, 1);
	wvf=cuccell(nwvl, 1);
	plan_wvf.init(nwvl, 1);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		cp2gpu(embed[iwvl], P(P(locfft->embed, iwvl)), locfft->loc->nloc, 1);
		nembed[iwvl]=P(locfft->nembed, iwvl);
		wvf[iwvl]=cucmat(nembed[iwvl], nembed[iwvl]);
		DO(cufftPlan2d(&plan_wvf[iwvl], nembed[iwvl], nembed[iwvl], FFT_T_C2C));
		DO(cufftSetStream(plan_wvf[iwvl], *pstream));
	}
	cp2gpu(pyramid, pywfs->pyramid);
	cp2gpu(nominal, pywfs->nominal);
	const int nxotf=pyramid[0].Nx();
	const int nyotf=pyramid[0].Ny();
	otf=cucmat(nxotf, nyotf);
	psf=curmat(nxotf, nyotf);
	DO(cufftPlan2d(&plan_otf, nyotf, nxotf, FFT_T_C2C));
	DO(cufftSetStream(plan_otf, *pstream));
	isum=curmat(1, 1);
}
/**
   Destroy the FFT plans and the stream made here. Call with the device of the
   data current.
*/
cupywfs_t::~cupywfs_t(){
	for(int iwvl=0; iwvl<plan_wvf.N(); iwvl++){
		cufftDestroy(plan_wvf[iwvl]);
	}
	if(plan_otf) cufftDestroy(plan_otf);
	delete stream_own;
}
/**
   Compute pyramid WFS gradients from the sub-pupil intensities. Uses raw
   intensities if cfg->raw is set or nside<3; otherwise normalizes according to
   cfg->sigmatch: 0: by the expected siglev, 1: by each subaperture's
   intensity, 2: by the total intensity (stored in isum). Asynchronous on the stream of the WFS.

   @param[out] grad Gradients.
   @param[in] ints Intensity of each sub-pupil, nsa*nside.
*/
void cupywfs_t::grad(curmat& grad, const curmat& ints){
	cudaStream_t stream=*pstream;
	const curmat& goff=gradoff;
	const pywfs_cfg_t *pycfg=pywfs->cfg;
	const int ng=pywfs_ng(pycfg);
	if(pycfg->raw || pycfg->nside<3){
		pywfsr_grad_do<<<DIM(ints.Nx(), 256), 0, stream>>>
			(grad, ints, saa, pycfg->siglev, goff, pywfs->gain, ints.Nx(),ng);
	}else switch(pycfg->sigmatch){
	case 0://No siglev correction
		info_once("No siglev correction\n");
		if(pycfg->nside==3){
			pywfs3_grad_0_do<<<DIM(ints.Nx(), 256), 0, stream>>>
				(grad, ints, saa, pycfg->siglev, goff, pywfs->gain, ints.Nx());
		}else if(pycfg->nside==4){
			pywfs4_grad_0_do<<<DIM(ints.Nx(), 256), 0, stream>>>
				(grad, ints, saa, pycfg->siglev, goff, pywfs->gain, ints.Nx());
		}
		break;
	case 1:
		info_once("Individual correction\n");
		if(pycfg->nside==3){
			pywfs3_grad_1_do<<<DIM(ints.Nx(), 256), 0, stream>>>
				(grad, ints, saa, goff, pywfs->gain, ints.Nx());
		}else if(pycfg->nside==4){
			pywfs4_grad_1_do<<<DIM(ints.Nx(), 256), 0, stream>>>
				(grad, ints, saa, goff, pywfs->gain, ints.Nx());
		}
		break;
	case 2:
		info_once("Global correction (preferred);\n");
		cursum2(isum, ints, stream);//sum of ints
		if(pycfg->nside==3){
			pywfs3_grad_2_do<<<DIM(ints.Nx(), 256), 0, stream>>>
				(grad, ints, saa, isum, goff, pywfs->gain, ints.Nx());
		}else if(pycfg->nside==4){
			pywfs4_grad_2_do<<<DIM(ints.Nx(), 256), 0, stream>>>
				(grad, ints, saa, isum, goff, pywfs->gain, ints.Nx());
		}
		break;
	default:
		error("Invalid sigmatch.\n");
	}
}
/**
   FFT for PYWFS.

   stream is no longer an input parameter, as the FFT plan depends on it.

   2017-06-22: Tried to parallelize the modulation step to multiple streams
   within a GPU. Does not help since each FFT occupies the full GPU, preventing
   stream concurrency.

   @param[in,out] ints Sub-pupil intensities, nsa*nside, accumulated into.
   @param[in] phiout OPD on the pupil (locfft->loc).
   @param[in] siglev Signal level per subaperture.
*/
void cupywfs_t::ints(curmat& ints, const curmat& phiout, Real siglev){
	stream_t& stream=*pstream;
	const pywfs_cfg_t *pycfg=pywfs->cfg;
	cuzero(psf, stream);
	locfft_t* locfft=pywfs->locfft;
	const int nwvl=locfft->wvl->nx;
	const Real dx=locfft->loc->dx;
	const long nembed0=locfft->nembed->p[0];
	const long nembed2=nembed0/2;
	const long ncomp=pywfs->nominal->nx;
	const long ncomp2=ncomp/2;
	const Real pos_r=pycfg->modulate;
	const int pos_n=pycfg->modulpos;
	const int pos_nr=pycfg->modulring;
	//Total number of points in a full modulation cycle. Each point has the same weight (see pywfs_ints).
	int pos_ntot=0;
	for(int ir=0; ir<pos_nr; ir++){
		pos_ntot+=pos_n*(ir+1)/pos_nr;
	}
	ctoc_init(20);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		cucmat& wvfi=wvf[iwvl];
		const Real wvl=locfft->wvl->p[iwvl];
		cuzero(wvfi, stream);
		embed_wvf_do<<<DIM(phiout.Nx(), 256), 0, stream>>>
			(wvfi, phiout, amp, embed[iwvl], phiout.Nx(), wvl);
		ctoc("embed");
		CUFFT(plan_wvf[iwvl], wvfi, CUFFT_FORWARD);
		ctoc("fft");
		fftshift_do<<<DIM2(wvfi.Nx(), wvfi.Ny(), 16), 0, stream>>>
			(wvfi, wvfi.Nx(), wvfi.Ny());
		ctoc("shift");
		const Real otfnorm=1./(sqrt(locfft->ampnorm)*locfft->nembed->p[iwvl]);
		Scale(wvfi, otfnorm, stream);
		ctoc("scale");
		if(plot){
			cucdraw_gpu("Ints", wvfi, 1, stream, 1, "PWFS PSF", "x", "y", "wfs %d focus", pywfs->iwfs0);
		}
		//cuwrite(wvfi, stream, "gpu_wvf0");
		const Real dtheta=locfft->wvl->p[iwvl]/(dx*nembed0);
		for(int ir=0; ir<pos_nr; ir++){
			real pos_ri=pos_r*(ir+1)/pos_nr;
			//Scale number of points by ring size to have even surface brightness
			int pos_ni=pos_n*(ir+1)/pos_nr;
			const Real alpha=pywfs->cfg->wvlwts->p[iwvl]/(ncomp*ncomp*pos_ntot);
			for(int ipos=0; ipos<pos_ni; ipos++){
				const Real theta=2*M_PI*ipos/pos_ni;
				const Real posx=cos(theta)*pos_ri;
				const Real posy=sin(theta)*pos_ri;
				const long offy=(long)round(posy/dtheta);//offset of center
				const long offy2=nembed2+offy-ncomp2;//offset of corner
				const long iy0=MAX(-offy2, 0);
				const long ny2=MIN(ncomp, nembed0-offy2)-iy0;

				const long offx=(long)round(posx/dtheta);
				const long offx2=nembed0/2+offx-ncomp2;
				const long ix0=MAX(-offx2, 0);
				const long nx2=MIN(ncomp, nembed0-offx2)-ix0;

				cuzero(otf, stream);
				cwm_do<<<DIM2(nx2, ny2, 16), 0, stream>>>
					(otf()+ix0+iy0*ncomp,
						pyramid[iwvl]()+ix0+iy0*ncomp,
						wvfi()+ix0+offx2+(iy0+offy2)*nembed0,
						ncomp, nembed0, nx2, ny2);
				   //cuwrite(otf, stream, "gpu_wvf1_%d", ipos);
				CUFFT(plan_otf, otf, CUFFT_INVERSE);
				//cuwrite(otf, stream, "gpu_wvf2_%d", ipos);
				curaddcabs2(psf, otf, alpha, stream);
				//cuwrite(psf, stream, "gpu_wvf3_%d", ipos);
			}//iposr: points along a ring.
		}//ir: ring of dithering
		if(plot){
			curdraw_gpu("Ints", psf, 1, stream, 1, "PWFS Pupil", "x", "y", "wfs %d pupil", pywfs->iwfs0);
		}
		ctoc("modul");
	}//for iwvl. psf accumulates all wavelengths; detector sampling is done once, as in the CPU version.
	embed_do<<<DIM(ncomp*ncomp, 256), 0, stream>>>
		(otf, psf, ncomp*ncomp);
	ctoc("embed");
	//cuwrite(otf, stream, "gpu_wvf4");
	CUFFT(plan_otf, otf, CUFFT_FORWARD);//otf contains the OTF
	ctoc("fft");
	//cuwrite(otf, stream, "gpu_wvf5");
	cwm_do<<<DIM(ncomp*ncomp, 256), 0, stream>>>
		(otf(), nominal(), ncomp*ncomp);//applying DTF and then FFT
	ctoc("cwm");
	CUFFT(plan_otf, otf, CUFFT_INVERSE);
	ctoc("ifft");
	//cuwrite(otf, stream, "gpu_wvf6");
	//Use ray tracing for si
	const Real dx2=dx*nembed0/ncomp;
	const int nsa=saloc.Nloc();
	const Real alpha=(Real)nsa*siglev/(Real)(ncomp*ncomp);
	for(int ind=0; ind<pycfg->nside; ind++){
		Real shx=0, shy=0;
		const culoc_t& saloci=msaloc?msaloc[ind]:saloc;
		if(pywfs->pupilshift){
			shx=P(pywfs->pupilshift, ind, 0)*saloci.Dx();
			shy=P(pywfs->pupilshift, ind, 1)*saloci.Dy();
		}
		Real* pout=ints()+ind*nsa;
		Real offx=P(pywfs->sioff, ind, 0);
		Real offy=P(pywfs->sioff, ind, 1);
		map2loc_linear<<<DIM(nsa, 256), 0, stream>>>
			(pout, otf, otf.Nx(), otf.Ny(),
				saloci(), saloci.Nloc(),
				1./dx2, 1./dx2,
				(offx*ncomp2)-(-ncomp2+0.5)+shx,
				(offy*ncomp2)-(-ncomp2+0.5)+shy, alpha);
	}
	ctoc("sample");
	ctoc_final("pywfs");
	//cuwrite(ints, stream, "gpu_ints"); exit(0);
}
/**
   Invert the interpolation weight of the points of the input grid where it is
   less than 1 (near the edge), 0 where it is negligible (no point of the input
   grid nearby), as prop_nongrid() and prop_nongrid_cubic() do.
*/
__global__ static void pywfs_mkg_wtinv_do(Real* wt, int n){
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<n; i+=blockDim.x*gridDim.x){
		wt[i]=wt[i]>EPS?(wt[i]+EPS<1?1./wt[i]:1):0;
	}
}
/**
   out=out*wtinv+out0: normalize the interpolation by the weight of the points
   of the input grid and add the unpoked OPD.
*/
__global__ static void pywfs_mkg_norm_do(Real* out, const Real* out0, const Real* wtinv, int n){
	for(int i=threadIdx.x+blockIdx.x*blockDim.x; i<n; i+=blockDim.x*gridDim.x){
		out[i]=out[i]*wtinv[i]+out0[i];
	}
}
/**
   Compute the pyramid WFS interaction matrix numerically in GPU by poking each
   mode in mod (or each point of locin if mod is NULL) and differencing against
   the gradient of the unpoked (opdadd) wavefront. GPU version of pywfs_mkg.

   @param[in] locin Locations (with map) where the modes are defined.
   @param[in] locfft Pupil locations of the WFS.
   @param[in] mod Modes to poke, one per column. NULL to poke each point of locin.
   @param[in] displacex Displacement along x of locin from locfft (m), as in pywfs_mkg.
   @param[in] displacey Displacement along y of locin from locfft (m), as in pywfs_mkg.
   @return Newly allocated nsa*ng x nmod interaction matrix; the caller frees it.
*/
dmat* cupywfs_t::mkg(const loc_t* locin, const loc_t* locfft, const dmat* mod, real displacex, real displacey){
	const pywfs_cfg_t *pycfg=pywfs->cfg;
	stream_t& stream=*pstream;
	mapcell* mapinsq=(mapcell*)cellnew(1, 1);
	dcell* opdin=dcellnew(1, 1);
	const Real siglev=100;//irrelevant in noise free case.
	for(int i=0; i<1; i++){
		//zero filled with one point of padding on each side (loc_embed centers
		//locin in it), so that the interpolation reaches the edge of locin
		if(!locin->map) loc_create_map(locin);
		const map_t* map=locin->map;
		map_t* mapi=mapnew(map->nx+2, map->ny+2, map->dx, map->dy);
		mapi->ox=map->ox-map->dx;
		mapi->oy=map->oy-map->dy;
		mapi->ht=map->ht;
		mapi->iac=map->iac;
		mapi->dratio=map->dratio;
		mapi->aoi=map->aoi;
		mapinsq->p[i]=mapi;
		opdin->p[i]=dnew(locin->nloc, 1);
	}
	culoc_t culocout(locfft);
	//displacex/y are displacements in meters (shiftx/y in the CPU version), not
	//directions. mapcell2loc scales misregistration by the cone effect factor.
	const Real scale=1.-(P(mapinsq,0)->ht-pycfg->hc)/(pycfg->hs-pycfg->hc);
	cumapcell cumapin(1, 1);
	//Interpolation weight of the points of locin, whose inverse normalizes the
	//interpolation near the edge of locin as prop_nongrid() does in CPU.
	curmat wtinv(locfft->nloc, 1);
	{
		dmat* one=dnew(locin->nloc, 1);
		dset(one, 1);
		loc_embed(P(mapinsq, 0), locin, one, 1, 1);
		dfree(one);
		cp2gpu(cumapin, mapinsq);
		mapcell2loc(wtinv, culocout, cumapin, pycfg->hs, pycfg->hc, 0, 0, displacex/scale, displacey/scale, 1, stream);
		pywfs_mkg_wtinv_do<<<DIM(locfft->nloc, 256), 0, stream>>>(wtinv, locfft->nloc);
	}
	curmat phiout(locfft->nloc, 1);
	curmat phiout0(locfft->nloc, 1);
	if(pywfs->opdadd){
		cp2gpu(phiout0, pywfs->opdadd);
	}
	const int nsa=saloc.Nloc();
	curmat ints(nsa, pycfg->nside);
	const int ng=pywfs_ng(pycfg);
	curmat gradi(nsa*ng, 1);
	curmat grad0(nsa*ng, 1);
	cuzero(ints, stream);
	Add(phiout, (Real)1, phiout0, (Real)1, stream);
	this->ints(ints, phiout, siglev);
	grad(grad0, ints);
	TIC;tic;
	//cuwrite(grad0, stream, "grad0_gpu");
	//cuwrite(ints, stream, "ints0_gpu");
	const int nmod=mod?mod->ny:locin->nloc;
	dmat* ggd=dnew(nsa*ng, nmod);

	for(int imod=0; imod<nmod; imod++){
		Real poke=pycfg->poke;
		if(mod){
			dmat* tmp=drefcols(mod, imod, 1);
			//real radial=ceil((sqrt(8.*(imod+1)+1)-3)*0.5)+1;
			real tmax, tmin;
			dmaxmin(tmp, &tmax, &tmin);
			poke/=(tmax-tmin);//sqrt(radial);
			dadd(&P(opdin, 0), 0, tmp, poke);
			dfree(tmp);
		} else{
			opdin->p[0]->p[imod]=poke;
			if(imod>0){
				opdin->p[0]->p[imod-1]=0;
			}
		}
		dzero((dmat*)P(mapinsq, 0));
		loc_embed(P(mapinsq,0), locin, P(opdin,0), 1, 1);
		CUDA_SYNC_STREAM;
		cp2gpu(cumapin, mapinsq);
		cuzero(phiout, stream);
		mapcell2loc(phiout, culocout, cumapin, pywfs->cfg->hs, pywfs->cfg->hc, 0, 0, displacex/scale, displacey/scale, 1, stream);
		pywfs_mkg_norm_do<<<DIM(locfft->nloc, 256), 0, stream>>>(phiout, phiout0, wtinv, locfft->nloc);
		//cuwrite(cumapin[0].p, stream, "gpu_cumapin_%d", imod);
		//cuwrite(phiout, stream, "gpu_phiout_%d", imod);
		cuzero(ints, stream);
		this->ints(ints, phiout, siglev);
		//cuwrite(ints, stream, "gpu_ints_%d", imod);
		grad(gradi, ints);
		Add(gradi, (Real)1, grad0, (Real)-1, stream);
		Scale(gradi, (Real)1./poke, stream);
		dmat* gradc=drefcols(ggd, imod, 1);
		cp2cpu(&gradc, gradi, stream);
		if(imod%((nmod+9)/10)==0){
			Real ts=myclockd()-tk;
			info("%d of %d. %.2f of %.2f seconds. std(grad)=%g.\n", imod, nmod, ts, ts/(imod+1)*nmod, dstd(gradc));
		}
		dfree(gradc);
	}
	cellfree(opdin);
	cellfree(mapinsq);
	return ggd;
}
/**
   The interaction matrix in GPU, as pywfs_mkg() (aos/wfs_gpu.h). Defined here,
   not in aolib_gpu.cu, as pywfs_mkg() of aos calls it with pywfs_t.gpu: maos,
   which makes the GPU pyramid WFS, always links this file, so this replaces
   the weak placeholder of aos/gpu_ext.c.
*/
dmat* gpu_pywfs_mkg(gpu_pywfs_t* cupywfs, const loc_t* locin, const loc_t* locfft, const dmat* mod, real displacex, real displacey){
	if(!cupywfs||!locin) return NULL;
	cudevice_scope_t scope(cupywfs->Igpu());
	if(!locin->map) loc_create_map(locin);
	return cupywfs->mkg(locin, locfft?locfft:cupywfs->Pywfs()->locfft->loc, mod, displacex, displacey);
}
