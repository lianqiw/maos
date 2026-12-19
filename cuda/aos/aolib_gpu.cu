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
   \file aolib_gpu.cu
   The C interface of the GPU WFS, evaluation, turbulence, and reconstruction
   classes declared in aos/wfs_gpu.h, aos/evl_gpu.h, aos/atm_gpu.h, and
   aos/recon_gpu.h, for use outside of maos (bin/aolib.so). Each call makes the
   device of the handle current and restores the previous one.
*/
#include "pywfs.h"
#include "shwfs.h"
#include "evl.h"
#include "atm.h"
#include "tomo.h"
#include "fit.h"
#include "moao.h"
/*
  The handles of the C interface are the classes of cuda/aos (cu prefix) under
  the gpu_ names of the aos/ headers (wfs_gpu.h, ...). gpu_pywfs_t is in
  pywfs.h, as maos also makes it (see pywfs_t.gpu).
*/
struct gpu_shwfs_t:public cushwfs_t{
	using cushwfs_t::cushwfs_t;
};
struct gpu_evl_t:public cuevl_t{
	using cuevl_t::cuevl_t;
};
struct gpu_atm_t:public cuatm_t{
	using cuatm_t::cuatm_t;
};
gpu_pywfs_t* gpu_pywfs_new(const pywfs_t* pywfs, int igpu){
	int ngpu=0;
	ngpu=cu_device_count();
	if(!pywfs||igpu<0||igpu>=ngpu){
		warning("Invalid input: pywfs=%p, igpu=%d (%d GPUs available)\n", pywfs, igpu, ngpu);
		return NULL;
	}
	cudevice_scope_t scope(igpu);
	return new gpu_pywfs_t(pywfs, NULL, NULL, NULL);
}
/**
   Add noise to the nsa*nside intensities if seeded (gpu_pywfs_noise()); the background is removed.
*/
static void pywfs_addnoise(gpu_pywfs_t* cupywfs, Real* ints, long nsa, int nside){
	if(cupywfs->noise){
		cupywfs->noise.ints(ints, nsa, nside, cupywfs->bkgrnd, cupywfs->bkgrnd, NULL, NULL, NULL, cupywfs->rne,
			cupywfs->Stream());
	}
}
/**
   Add noise to the images (pixpsax*pixpsay of each subaperture) if seeded (gpu_shwfs_noise()).
*/
static void shwfs_addnoise(gpu_shwfs_t* cushwfs, Real* ints){
	if(cushwfs->noise){
		cushwfs->noise.ints(ints, cushwfs->Nsa(), cushwfs->Pixpsax()*cushwfs->Pixpsay(), cushwfs->bkgrnd, cushwfs->bkgrndc,
			cushwfs->bkgrnd2?cushwfs->bkgrnd2():NULL, cushwfs->bkgrnd2c?cushwfs->bkgrnd2c():NULL,
			cushwfs->qe?cushwfs->qe():NULL, cushwfs->rne, cushwfs->Stream());
	}
}
void gpu_pywfs_noise(gpu_pywfs_t* cupywfs, int seed, real rne, real bkgrnd){
	if(!cupywfs) return;
	cudevice_scope_t scope(cupywfs->Igpu());
	cupywfs->rne=rne;
	cupywfs->bkgrnd=bkgrnd;
	if(seed<0) cupywfs->noise.clear();
	else cupywfs->noise.seed(cupywfs->Nsa(), seed);
}
void gpu_pywfs_ints(dmat** ints, gpu_pywfs_t* cupywfs, const dmat* opd, real siglev){
	if(!cupywfs||!opd) return;
	cudevice_scope_t scope(cupywfs->Igpu());
	stream_t& stream=cupywfs->Stream();
	const pywfs_t* pywfs=cupywfs->Pywfs();
	const long nloc=pywfs->locfft->loc->nloc;
	const long nsa=cupywfs->Nsa();
	const int nside=pywfs->cfg->nside;
	if(NX(opd)!=nloc){
		error("opd should have %ld rows, but has %ld\n", nloc, NX(opd));
	}
	const long nframe=NY(opd);
	if(*ints&&(NX(*ints)!=nsa||NY(*ints)!=nside*nframe)){
		error("ints should be %ldx%ld, but is %ldx%ld\n", nsa, nside*nframe, NX(*ints), NY(*ints));
	}
	curmat cuopd;
	cp2gpu(cuopd, opd, stream);
	curmat cuints(nsa, nside*nframe);
	for(long iframe=0; iframe<nframe; iframe++){
		curmat opdi(nloc, 1, cuopd, iframe*nloc);
		curmat intsi(nsa, nside, cuints, iframe*nsa*nside);
		cupywfs->ints(intsi, opdi, siglev);
		pywfs_addnoise(cupywfs, intsi(), nsa, nside);
	}
	add2cpu(ints, 1, cuints, 1, stream);
}
void gpu_pywfs_grad(dmat** grad, gpu_pywfs_t* cupywfs, const dmat* ints){
	if(!cupywfs||!ints) return;
	cudevice_scope_t scope(cupywfs->Igpu());
	stream_t& stream=cupywfs->Stream();
	const pywfs_t* pywfs=cupywfs->Pywfs();
	const long nsa=cupywfs->Nsa();
	const int nside=pywfs->cfg->nside;
	const int ng=pywfs_ng(pywfs->cfg);
	if(NX(ints)!=nsa||NY(ints)%nside){
		error("ints should be %ldx(%d*nframe), but is %ldx%ld\n", nsa, nside, NX(ints), NY(ints));
	}
	const long nframe=NY(ints)/nside;
	if(*grad&&(NX(*grad)!=nsa*ng||NY(*grad)!=nframe)){
		dfree(*grad);
	}
	curmat cuints;
	cp2gpu(cuints, ints, stream);
	curmat cugrad(nsa*ng, nframe);
	for(long iframe=0; iframe<nframe; iframe++){
		curmat intsi(nsa, nside, cuints, iframe*nsa*nside);
		curmat gradi(nsa*ng, 1, cugrad, iframe*nsa*ng);
		cupywfs->grad(gradi, intsi);
	}
	cp2cpu(grad, cugrad, stream);
}
void gpu_pywfs_free(gpu_pywfs_t* cupywfs){
	if(!cupywfs) return;
	cudevice_scope_t scope(cupywfs->Igpu());
	delete cupywfs;
}
/**
   Copy column icol (or column 0 if there is only one) of a dcell of vectors to GPU.
*/
static void dcell_col2gpu(curmat& out, const dcell* in, int icol){
	if(!in) return;
	dmat* col=dcell_col((dcell*)in, NY(in)>1?icol:0);
	cp2gpu(out, col);
	dfree(col);
}
gpu_shwfs_t* gpu_shwfs_new(const shwfs_lenslet_t* lenslet, const shwfs_det_t* det, const beam_t* uplink,
	const dmat* amp, int icol, int igpu){
	int ngpu=0;
	ngpu=cu_device_count();
	if(!lenslet||!lenslet->pts||!det||!det->dtf||!amp||igpu<0||igpu>=ngpu){
		warning("Invalid input: lenslet, det (with dtf), and amp are required; igpu=%d (%d GPUs available)\n", igpu, ngpu);
		return NULL;
	}
	if(PN(amp)!=lenslet->pts->nsa*lenslet->pts->nxsa*lenslet->pts->nxsa){
		error("amp should have %ld elements, but has %ld\n",
			lenslet->pts->nsa*lenslet->pts->nxsa*lenslet->pts->nxsa, PN(amp));
	}
	cudevice_scope_t scope(igpu);
	const int nwvl=det->dtf->nwvl;
	gpu_shwfs_t* cu=new gpu_shwfs_t(lenslet, det, uplink, nwvl, 0, 0, NULL);
	const long nsa=lenslet->pts->nsa;
	cp2gpu(cu->amp, amp);
	cu->dtf.init(nwvl, 1);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		dcell_col2gpu(cu->dtf[iwvl].nominal, det->dtf[iwvl].nominal, icol);
	}
	if(det->srot) dcell_col2gpu(cu->srot, det->srot, icol);
	if(det->pixoffx){//each may be NULL
		cp2gpu(cu->pixoffx, PCOL(det->pixoffx, NY(det->pixoffx)>1?icol:0), nsa, 1);
	}
	if(det->pixoffy){
		cp2gpu(cu->pixoffy, PCOL(det->pixoffy, NY(det->pixoffy)>1?icol:0), nsa, 1);
	}
	if(uplink) cp2gpu(cu->lltamp, uplink->amp);
	/*noise levels of the detector (gpu_shwfs_noise())*/
	cu->rne=det->rne;
	cu->bkgrnd=det->bkgrnd;
	cu->bkgrndc=det->bkgrndc;
	if(det->qe) cp2gpu(cu->qe, det->qe);
	if(det->bkgrnd2) dcell_col2gpu(cu->bkgrnd2, det->bkgrnd2, icol);
	if(det->bkgrnd2c) dcell_col2gpu(cu->bkgrnd2c, det->bkgrnd2c, icol);
	cu->rbsum=shwfs_det_bkgrnd_sum(det, nsa, det->pixpsax*det->pixpsay, icol);//residual background removed by the matched filter
	return cu;
}
void gpu_shwfs_set_etf(gpu_shwfs_t* cushwfs, const etf_t* etf, const etf_t* etf2, int illt){
	if(!cushwfs) return;
	cudevice_scope_t scope(cushwfs->Igpu());
	for(int iwvl=0; iwvl<cushwfs->dtf.N(); iwvl++){
		const etf_t* etfs[2]={etf?etf+iwvl:NULL, etf2?etf2+iwvl:NULL};
		for(int k=0; k<2; k++){
			cuetf_t& cuetf=cushwfs->dtf[iwvl].etf[k];
			if(etfs[k]){
				cmat* etfm=ccell_col(etfs[k]->etf, NY(etfs[k]->etf)>1?illt:0);
				cp2gpu(cuetf.etf, etfm);
				cfree(etfm);
			}else{
				cuetf.etf.deinit();
			}
			cuetf.src=etfs[k];
		}
	}
}
void gpu_shwfs_ints(dmat** ints, gpu_shwfs_t* cushwfs, const dmat* opd, const dmat* uplink_opd, real etf2wt,
	real siglev, const dmat* wvlwts){
	if(!cushwfs||!opd||!wvlwts) return;
	cudevice_scope_t scope(cushwfs->Igpu());
	stream_t& stream=cushwfs->Stream();
	const long nsa=cushwfs->Nsa();
	const long nopd=cushwfs->amp.N();
	const long npix=cushwfs->Pixpsax()*cushwfs->Pixpsay();
	if(NX(opd)!=nopd){
		error("opd should have %ld rows, but has %ld\n", nopd, NX(opd));
	}
	const long nframe=NY(opd);
	if(*ints&&(NX(*ints)!=npix*nsa||NY(*ints)!=nframe)){
		error("ints should be %ldx%ld, but is %ldx%ld\n", npix*nsa, nframe, NX(*ints), NY(*ints));
	}
	curmat cuopd, cuuplink, cuints(npix*nsa, nframe);
	cp2gpu(cuopd, opd, stream);
	if(uplink_opd) cp2gpu(cuuplink, uplink_opd, stream);
	if(*ints) cp2gpu(cuints, *ints, stream);//accumulated into
	const long nuplink=uplink_opd?(NY(uplink_opd)>1?NX(uplink_opd):-NX(uplink_opd)):0;
	gpu_shwfs_ints_dev(cuints(), cushwfs, cuopd(), uplink_opd?cuuplink():NULL, nuplink, nframe, etf2wt, siglev, wvlwts);
	cp2cpu(ints, cuints, stream);
}
/**
   Copy saa and the model arrays of cfg needed by cfg->type (column icol) to the
   handle, as gpu_wfsgrad_update_ref() does.

   @return The sum of saa.
*/
static real cushwfs_set_model(gpu_shwfs_t* cushwfs, const shwfs_grad_cfg_t* cfg){
	const long nsa=cushwfs->Nsa();
	const int icol=cfg->icol;
	const shwfs_model_t* model=cfg->model;
	if(!cfg->saa||PN(cfg->saa)!=nsa){
		error("cfg->saa should have %ld elements\n", nsa);
	}
	cp2gpu(cushwfs->saa, cfg->saa);
	cushwfs->mtche.deinit();
	cushwfs->cogmask.deinit();
	cushwfs->i0sum.deinit();
	cushwfs->i0.deinit();
	cushwfs->i0sumsum=0;
	if(model){
		if(cfg->type==PTYPE_MF) dcell_col2gpu(cushwfs->mtche, model->mtche, icol);
		if(cfg->type==PTYPE_COG) dcell_col2gpu(cushwfs->cogmask, model->cogmask, icol);
		if(cfg->type==PTYPE_CORR) dcell_col2gpu(cushwfs->i0, model->i0, icol);
		if(cfg->type==PTYPE_COG&&model->cogsum){
			cp2gpu(cushwfs->i0sum, &PR(model->cogsum, 0, icol), nsa, 1);
		}else if(model->i0sum){
			cp2gpu(cushwfs->i0sum, &PR(model->i0sum, 0, icol), nsa, 1);
			cushwfs->i0sumsum=PR(model->i0sumsum, icol, 0);
		}
	}
	if(cfg->type==PTYPE_MF&&!cushwfs->mtche){
		error("The matched filter requires model->mtche\n");
	}
	if(cfg->type==PTYPE_CORR&&!cushwfs->i0){
		error("Correlation requires model->i0\n");
	}
	real saasum=0;
	for(long isa=0; isa<nsa; isa++) saasum+=P(cfg->saa, isa);
	return saasum;
}
void gpu_shwfs_grad(dmat** grad, gpu_shwfs_t* cushwfs, const dmat* ints, const shwfs_grad_cfg_t* cfg){
	if(!cushwfs||!ints||!cfg) return;
	cudevice_scope_t scope(cushwfs->Igpu());
	stream_t& stream=cushwfs->Stream();
	const long nsa=cushwfs->Nsa();
	const long npix=cushwfs->Pixpsax()*cushwfs->Pixpsay();
	if(NX(ints)!=npix*nsa){
		error("ints should have %ld rows, but has %ld\n", npix*nsa, NX(ints));
	}
	const long nframe=NY(ints);
	curmat cuints, cugrad(nsa*2, nframe);
	cp2gpu(cuints, ints, stream);
	gpu_shwfs_grad_dev(cugrad(), cushwfs, cuints(), nframe, cfg);
	cp2cpu(grad, cugrad, stream);
}
void gpu_shwfs_noise(gpu_shwfs_t* cushwfs, int seed){
	if(!cushwfs) return;
	cudevice_scope_t scope(cushwfs->Igpu());
	if(seed<0) cushwfs->noise.clear();
	else cushwfs->noise.seed(cushwfs->Nsa(), seed);
}
void gpu_shwfs_free(gpu_shwfs_t* cushwfs){
	if(!cushwfs) return;
	cudevice_scope_t scope(cushwfs->Igpu());
	delete cushwfs;
}
int gpu_real_size(void){
	return (int)sizeof(Real);
}
int gpu_count(void){
	int ngpu=0;
	ngpu=cu_device_count();
	return ngpu;
}
/**
   Check that p is GPU memory on device igpu and return it as Real*.
*/
static Real* dev_ptr(const void* p, int igpu, const char* name){
	if(!p) error("%s is NULL\n", name);
	const int dev=cu_ptr_device(p);
	if(dev==-2){
		error("%s (%p) is not GPU memory\n", name, p);
	}
	if(dev>=0&&dev!=igpu){
		error("%s is on GPU %d, but the handle is on GPU %d\n", name, dev, igpu);
	}
	return (Real*)p;
}
void gpu_pywfs_ints_dev(void* ints, gpu_pywfs_t* cupywfs, const void* opd, long nframe, real siglev){
	if(!cupywfs||nframe<=0) return;
	cudevice_scope_t scope(cupywfs->Igpu());
	const pywfs_t* pywfs=cupywfs->Pywfs();
	const long nloc=pywfs->locfft->loc->nloc;
	const long nsa=cupywfs->Nsa();
	const int nside=pywfs->cfg->nside;
	curmat cuopd(nloc, nframe, dev_ptr(opd, cupywfs->Igpu(), "opd"), 0);
	curmat cuints(nsa*nside, nframe, dev_ptr(ints, cupywfs->Igpu(), "ints"), 0);
	for(long iframe=0; iframe<nframe; iframe++){
		curmat opdi(nloc, 1, cuopd, iframe*nloc);
		curmat intsi(nsa, nside, cuints, iframe*nsa*nside);
		cupywfs->ints(intsi, opdi, siglev);
		pywfs_addnoise(cupywfs, intsi(), nsa, nside);
	}
	cudaStream_t stream=cupywfs->Stream();
	CUDA_SYNC_STREAM;
}
void gpu_pywfs_grad_dev(void* grad, gpu_pywfs_t* cupywfs, const void* ints, long nframe){
	if(!cupywfs||nframe<=0) return;
	cudevice_scope_t scope(cupywfs->Igpu());
	const pywfs_t* pywfs=cupywfs->Pywfs();
	const long nsa=cupywfs->Nsa();
	const int nside=pywfs->cfg->nside;
	const int ng=pywfs_ng(pywfs->cfg);
	curmat cuints(nsa*nside, nframe, dev_ptr(ints, cupywfs->Igpu(), "ints"), 0);
	curmat cugrad(nsa*ng, nframe, dev_ptr(grad, cupywfs->Igpu(), "grad"), 0);
	for(long iframe=0; iframe<nframe; iframe++){
		curmat intsi(nsa, nside, cuints, iframe*nsa*nside);
		curmat gradi(nsa*ng, 1, cugrad, iframe*nsa*ng);
		cupywfs->grad(gradi, intsi);
	}
	cudaStream_t stream=cupywfs->Stream();
	CUDA_SYNC_STREAM;
}
void gpu_shwfs_ints_dev(void* ints, gpu_shwfs_t* cushwfs, const void* opd, const void* uplink_opd, long nuplink, long nframe,
	real etf2wt, real siglev, const dmat* wvlwts){
	if(!cushwfs||nframe<=0||!wvlwts) return;
	cudevice_scope_t scope(cushwfs->Igpu());
	const long nsa=cushwfs->Nsa();
	const long nopd=cushwfs->amp.N();
	const long npix=cushwfs->Pixpsax()*cushwfs->Pixpsay();
	Real* popd=dev_ptr(opd, cushwfs->Igpu(), "opd");
	Real* pints=dev_ptr(ints, cushwfs->Igpu(), "ints");
	const long nl=labs(nuplink);
	curmat uplink0;//zero uplink OPD when uplink_opd is NULL but nuplink is set
	Real* puplink=NULL;
	if(uplink_opd){
		puplink=dev_ptr(uplink_opd, cushwfs->Igpu(), "uplink_opd");
	}else if(nl){
		uplink0=curmat(nl, 1);
		puplink=uplink0();
		nuplink=-nl;
	}
	for(long iframe=0; iframe<nframe; iframe++){
		curcell intsi(nsa, 1, cushwfs->Pixpsax(), cushwfs->Pixpsay(), pints+iframe*nsa*npix);
		curmat uplinki;
		if(puplink) uplinki=curmat(nl, 1, puplink+(nuplink>0?iframe*nl:0), 0);
		cushwfs->ints(intsi, popd+iframe*nopd, puplink?&uplinki:NULL, etf2wt, siglev, wvlwts, NULL, NULL, NULL, 0);
		shwfs_addnoise(cushwfs, intsi.M()());
	}
	cudaStream_t stream=cushwfs->Stream();
	CUDA_SYNC_STREAM;
}
void gpu_shwfs_grad_dev(void* grad, gpu_shwfs_t* cushwfs, const void* ints, long nframe, const shwfs_grad_cfg_t* cfg){
	if(!cushwfs||nframe<=0||!cfg) return;
	cudevice_scope_t scope(cushwfs->Igpu());
	const long nsa=cushwfs->Nsa();
	const long npix=cushwfs->Pixpsax()*cushwfs->Pixpsay();
	const real saasum=cushwfs_set_model(cushwfs, cfg);
	Real* pints=dev_ptr(ints, cushwfs->Igpu(), "ints");
	curmat cugrad(nsa*2, nframe, dev_ptr(grad, cushwfs->Igpu(), "grad"), 0);
	for(long iframe=0; iframe<nframe; iframe++){
		curcell intsi(nsa, 1, cushwfs->Pixpsax(), cushwfs->Pixpsay(), pints+iframe*nsa*npix);
		curmat gradi(nsa*2, 1, cugrad, iframe*nsa*2);
		if(cushwfs->grad(gradi, intsi, cfg->type, cfg->sigmatch, cfg->siglev, cfg->cogthres, cfg->cogoff, cfg->saat, saasum, cfg->bkgrnd)){
			error("Pixel processing type %d is not supported in GPU\n", cfg->type);
		}
	}
	cudaStream_t stream=cushwfs->Stream();
	CUDA_SYNC_STREAM;
}
gpu_evl_t* gpu_evl_new(const loc_t* loc, const dmat* amp, const locfft_t* locfft, const lmat* psfsize, int igpu){
	int ngpu=0;
	ngpu=cu_device_count();
	if(!loc||!amp||NX(amp)!=loc->nloc||igpu<0||igpu>=ngpu){
		warning("Invalid input: loc=%p, amp=%p, igpu=%d (%d GPUs available)\n", loc, amp, igpu, ngpu);
		return NULL;
	}
	cudevice_scope_t scope(igpu);
	return new gpu_evl_t(loc, amp, locfft, psfsize, NULL);
}
/**
   Wavefront error and coefficients of the frames of cuopd (nloc*nframe) in GPU.
*/
static void cuevl_ptt_do(dmat** rms, dmat** coeff, gpu_evl_t* cuevl, const Real* cuopd, long nframe){
	stream_t& stream=cuevl->Stream();
	const long nloc=cuevl->Nloc();
	Array<Real, Gpu> cc(4*nframe);
	Array<Real, Pinned> ccb(4*nframe);
	for(long iframe=0; iframe<nframe; iframe++){
		cuevl->ptt_inn(cc()+4*iframe, cuopd+iframe*nloc);
	}
	cu_d2h(ccb(), cc(), (size_t)4*nframe, stream);
	CUDA_SYNC_STREAM;
	if(rms) dinit(rms, 3, nframe);
	if(coeff) dinit(coeff, 3, nframe);
	for(long iframe=0; iframe<nframe; iframe++){
		cuevl->ptt_post(rms?PCOL(*rms, iframe):NULL, coeff?PCOL(*coeff, iframe):NULL, ccb()+4*iframe);
	}
}
void gpu_evl_ptt(dmat** rms, dmat** coeff, gpu_evl_t* cuevl, const dmat* opd){
	if(!cuevl||!opd) return;
	cudevice_scope_t scope(cuevl->Igpu());
	if(NX(opd)!=cuevl->Nloc()){
		error("opd should have %ld rows, but has %ld\n", cuevl->Nloc(), NX(opd));
	}
	curmat cuopd;
	cp2gpu(cuopd, opd, cuevl->Stream());
	cuevl_ptt_do(rms, coeff, cuevl, cuopd(), NY(opd));
}
void gpu_evl_psf(dcell** psf, gpu_evl_t* cuevl, const dmat* opd){
	if(!cuevl||!opd) return;
	cudevice_scope_t scope(cuevl->Igpu());
	stream_t& stream=cuevl->Stream();
	const long nloc=cuevl->Nloc();
	const int nwvl=cuevl->Nwvl();
	if(!nwvl){
		error("The handle is made without locfft\n");
	}
	if(NX(opd)!=nloc){
		error("opd should have %ld rows, but has %ld\n", nloc, NX(opd));
	}
	curmat cuopd;
	cp2gpu(cuopd, opd, stream);
	curcell cupsf(nwvl, 1);
	for(long iframe=0; iframe<NY(opd); iframe++){
		curmat opdi(nloc, 1, cuopd, iframe*nloc);
		cuevl->psf_add(cupsf(), opdi);
	}
	add2cpu(psf, 1, cupsf, 1./(cuevl->Ampsum()*cuevl->Ampsum()), stream);//as locfft_psf() with sum2one=0
}
void gpu_evl_free(gpu_evl_t* cuevl){
	if(!cuevl) return;
	cudevice_scope_t scope(cuevl->Igpu());
	delete cuevl;
}
void gpu_evl_ptt_dev(dmat** rms, dmat** coeff, gpu_evl_t* cuevl, const void* opd, long nframe){
	if(!cuevl||nframe<=0) return;
	cudevice_scope_t scope(cuevl->Igpu());
	cuevl_ptt_do(rms, coeff, cuevl, dev_ptr(opd, cuevl->Igpu(), "opd"), nframe);
}
void gpu_evl_psf_dev(void* psf, gpu_evl_t* cuevl, const void* opd, long nframe, int iwvl){
	if(!cuevl||nframe<=0) return;
	cudevice_scope_t scope(cuevl->Igpu());
	if(iwvl<0||iwvl>=cuevl->Nwvl()){
		error("iwvl=%d is invalid for %d wavelengths\n", iwvl, cuevl->Nwvl());
	}
	const long nloc=cuevl->Nloc();
	const int psfsize=cuevl->Psfsize(iwvl);
	curmat cuopd(nloc, nframe, dev_ptr(opd, cuevl->Igpu(), "opd"), 0);
	curmat cupsf(psfsize, psfsize, dev_ptr(psf, cuevl->Igpu(), "psf"), 0);
	curmat psf1(psfsize, psfsize);
	for(long iframe=0; iframe<nframe; iframe++){
		curmat opdi(nloc, 1, cuopd, iframe*nloc);
		cuevl->psf_add(&psf1, opdi, iwvl);
	}
	cudaStream_t stream=cuevl->Stream();
	Add(cupsf, (Real)1, psf1, (Real)(1./(cuevl->Ampsum()*cuevl->Ampsum())), stream);//as locfft_psf() with sum2one=0
	CUDA_SYNC_STREAM;
}
gpu_atm_t* gpu_atm_new(const atm_screen_cfg_t* cfg, int igpu){
	int ngpu=0;
	ngpu=cu_device_count();
	if(!cfg||igpu<0||igpu>=ngpu){
		warning("Invalid input: cfg=%p, igpu=%d (%d GPUs available)\n", cfg, igpu, ngpu);
		return NULL;
	}
	cudevice_scope_t scope(igpu);
	mapcell* atmc=atm_new(cfg);
	gpu_atm_t* cuatm=new gpu_atm_t;
	cuatm->set_full(atmc);
	cellfree(atmc);
	return cuatm;
}
/**
   OPD of the frames into cuopd (nloc*nframe) in GPU.
*/
static void cuatm_opd_do(Real* cuopd, const gpu_atm_t* cuatm, const loc_t* loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe, stream_t& stream){
	culoc_t culoc(loc);
	for(long iframe=0; iframe<nframe; iframe++){
		cuatm->prop(cuopd+iframe*loc->nloc, culoc, hs, 0, thetax, thetay, 0, 0, dt, isim0+iframe, 1, stream);
	}
}
void gpu_atm_opd(dmat** opd, gpu_atm_t* cuatm, const loc_t* loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe){
	if(!cuatm||!loc||nframe<=0) return;
	cudevice_scope_t scope(cuatm->Igpu());
	if(*opd&&(NX(*opd)!=loc->nloc||NY(*opd)!=nframe)){
		error("opd should be %ldx%ld, but is %ldx%ld\n", loc->nloc, nframe, NX(*opd), NY(*opd));
	}
	stream_t stream;
	curmat cuopd(loc->nloc, nframe);
	cuatm_opd_do(cuopd(), cuatm, loc, hs, thetax, thetay, dt, isim0, nframe, stream);
	add2cpu(opd, 1, cuopd, 1, stream);
}
void gpu_atm_opd_dev(void* opd, gpu_atm_t* cuatm, const loc_t* loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe){
	if(!cuatm||!loc||nframe<=0) return;
	cudevice_scope_t scope(cuatm->Igpu());
	stream_t stream;
	cuatm_opd_do(dev_ptr(opd, cuatm->Igpu(), "opd"), cuatm, loc, hs, thetax, thetay, dt, isim0, nframe, stream);
	CUDA_SYNC_STREAM;
}
void gpu_atm_free(gpu_atm_t* cuatm){
	if(!cuatm) return;
	cudevice_scope_t scope(cuatm->Igpu());
	delete cuatm;
}
/*
  Reconstruction (aos/recon_gpu.h). The CPU vectors of the layers, DMs, and
  gradients are copied to and from GPU arrays laid out as the classes use them.
*/
/**
   Check that a loc is on a square grid and return a map of the grid (sharing loc->map, with the height and influence function of loc).
*/
static map_t* loc2map(const loc_t* loc, const char* name){
	if(!loc){
		error("%s is required\n", name);
	}
	loc_create_map(loc);
	if(NX(loc->map)*NY(loc->map)!=loc->nloc){
		error("%s should be on a square grid (all the %ldx%ld points of its map), but has %ld points\n",
			name, NX(loc->map), NY(loc->map), loc->nloc);
	}
	map_t* map=mapref(loc->map);
	map->ht=loc->ht;
	map->iac=loc->iac;
	return map;
}
/**
   Maps of the grids of a loccell (see loc2map()).
*/
static mapcell* loc2mapcell(const loccell* loc, const char* name){
	if(!loc){
		error("%s is required\n", name);
	}
	mapcell* map=mapcellnew(NX(loc), 1);
	for(long i=0; i<NX(loc); i++){
		P(map, i)=loc2map(P(loc, i), name);
	}
	return map;
}
/**
   Whether igpu is a valid device. Prints a warning if not.
*/
static int gpu_valid(int igpu, const char* name){
	int ngpu=0;
	ngpu=cu_device_count();
	if(igpu<0||igpu>=ngpu){
		warning("%s: invalid igpu=%d (%d GPUs available)\n", name, igpu, ngpu);
		return 0;
	}
	return 1;
}
/**
   Copy the vectors of src to the preallocated blocks of dest (the same number
   of elements). A missing block of src zeros the block of dest.
*/
static void cell2gpu(curcell& dest, const dcell* src, stream_t& stream){
	if(src&&PN(src)!=dest.N()){
		error("Input should have %ld blocks, but has %ld\n", dest.N(), PN(src));
	}
	for(long i=0; i<dest.N(); i++){
		if(!dest[i]) continue;
		const dmat* si=src?P(src, i):NULL;
		if(si){
			if(PN(si)!=dest[i].N()){
				error("Block %ld of the input should have %ld elements, but has %ld\n", i, dest[i].N(), PN(si));
			}
			cp2gpu(dest[i](), P(si), PN(si), 1, stream);
		} else{
			dest[i].Zero(stream);
		}
	}
}
/**
   *out=*out+alpha*in, with *out allocated as vectors if NULL.
*/
static void gpu2cell(dcell** out, const curcell& in, real alpha, stream_t& stream){
	if(!*out){
		*out=dcellnew(in.N(), 1);
		for(long i=0; i<in.N(); i++){
			if(in[i]) P(*out, i)=dnew(in[i].N(), 1);
		}
	}else if(PN(*out)!=in.N()){
		error("Output should have %ld blocks, but has %ld\n", in.N(), PN(*out));
	}
	for(long i=0; i<in.N(); i++){
		if(!in[i]) continue;
		if(!P(*out, i)) P(*out, i)=dnew(in[i].N(), 1);
		add2cpu(&P(*out, i), 1, in[i], alpha, stream);
	}
}
struct gpu_tomo_t{
	int igpu;
	cutomo_t* tomo;
	stream_t* stream;
	NumArray<long> ngrad;/**<Number of gradients of each WFS (0 if skipped)*/
	curcell grad()const{ return curcell(ngrad.N(), 1, ngrad(), (const long*)NULL); }
	curcell layer()const{ return curcell(tomo->Npsr(), 1, tomo->Xnx(), tomo->Xny()); }
};
gpu_tomo_t* gpu_tomo_new(const tomo_op_t* op, const loccell* saloc, const fdpcg_t* fdpcg, int maxit, int cgwarm, int igpu){
	if(!op||!op->GP||!saloc||!gpu_valid(igpu, "gpu_tomo_new")) return NULL;
	if(fdpcg&&!fdpcg->permhf){
		error("fdpcg should be made with half=1\n");
	}
	cudevice_scope_t scope(igpu);
	gpu_tomo_t* tomo=new gpu_tomo_t;
	tomo->igpu=igpu;
	tomo->stream=new stream_t;
	tomo->tomo=new cutomo_t(op, saloc, maxit, cgwarm);
	const long nwfs=NX(op->GP);
	tomo->ngrad.init(nwfs);
	for(long iwfs=0; iwfs<nwfs; iwfs++){
		tomo->ngrad[iwfs]=(op->skip&&P(op->skip, iwfs))?0:P(saloc, iwfs)->nloc*2;
	}
	if(fdpcg){
		tomo->tomo->precond=new cufdpcg_t((fdpcg_t*)fdpcg, tomo->tomo->Npsr(), tomo->tomo->Xnx(), tomo->tomo->Xny());
	}
	return tomo;
}
void gpu_tomo_update(gpu_tomo_t* tomo, const tomo_op_t* op, const fdpcg_t* fdpcg){
	if(!tomo||!op) return;
	cudevice_scope_t scope(tomo->igpu);
	tomo->tomo->update(op);
	if(fdpcg&&tomo->tomo->precond){
		tomo->tomo->update_fdpcg((fdpcg_t*)fdpcg);
	}
}
void gpu_tomo_R(dcell** xout, gpu_tomo_t* tomo, const dcell* gin, real alpha){
	if(!tomo||!xout) return;
	cudevice_scope_t scope(tomo->igpu);
	stream_t& stream=*tomo->stream;
	curcell grad=tomo->grad();
	cell2gpu(grad, gin, stream);
	curcell x=tomo->layer();
	tomo->tomo->R(x, 0, grad, 1, stream);
	gpu2cell(xout, x, alpha, stream);
}
void gpu_tomo_Rt(dcell** gout, gpu_tomo_t* tomo, const dcell* xin, real alpha){
	if(!tomo||!gout) return;
	cudevice_scope_t scope(tomo->igpu);
	stream_t& stream=*tomo->stream;
	curcell x=tomo->layer();
	cell2gpu(x, xin, stream);
	curcell grad=tomo->grad();
	tomo->tomo->Rt(grad, 0, x, 1, stream);
	gpu2cell(gout, grad, alpha, stream);
}
void gpu_tomo_L(dcell** xout, gpu_tomo_t* tomo, const dcell* xin, real alpha){
	if(!tomo||!xout) return;
	cudevice_scope_t scope(tomo->igpu);
	stream_t& stream=*tomo->stream;
	curcell x=tomo->layer();
	cell2gpu(x, xin, stream);
	curcell y=tomo->layer();
	tomo->tomo->L(y, 0, x, 1, stream);
	gpu2cell(xout, y, alpha, stream);
}
real gpu_tomo_solve(dcell** x, gpu_tomo_t* tomo, const dcell* b){
	if(!tomo||!x) return 0;
	cudevice_scope_t scope(tomo->igpu);
	stream_t& stream=*tomo->stream;
	curcell bg=tomo->layer();
	cell2gpu(bg, b, stream);
	curcell xg=tomo->layer();
	cell2gpu(xg, *x, stream);
	real res=tomo->tomo->solve(xg, bg, stream);
	if(*x) dcellzero(*x);
	gpu2cell(x, xg, 1, stream);
	return res;
}
void gpu_tomo_free(gpu_tomo_t* tomo){
	if(!tomo) return;
	cudevice_scope_t scope(tomo->igpu);
	delete tomo->tomo;
	delete tomo->stream;
	delete tomo;
}
struct gpu_dmfit_t{
	int igpu;
	cufit_t* fit;
	stream_t* stream;
	NumArray<long> anx, any, xnx, xny;
	curcell dm()const{ return curcell(anx.N(), 1, anx(), any()); }
	curcell layer()const{ return curcell(xnx.N(), 1, xnx(), xny()); }
};
/**
   The size of the grid of each map in nx and ny.
*/
static void mapcell_size(NumArray<long>& nx, NumArray<long>& ny, const mapcell* map){
	nx.init(NX(map));
	ny.init(NX(map));
	for(long i=0; i<NX(map); i++){
		nx[i]=NX(P(map, i));
		ny[i]=NY(P(map, i));
	}
}
gpu_dmfit_t* gpu_dmfit_new(const dmfit_t* fit, const mapcell* acmap, const mapcell* xcmap, int maxit, int cgwarm, int igpu){
	if(!fit||!gpu_valid(igpu, "gpu_dmfit_new")) return NULL;
	if(fit->cfg.modal){
		error("Modal fitting is not supported\n");
	}
	cudevice_scope_t scope(igpu);
	mapcell* amap=loc2mapcell(fit->cfg.aloc, "aloc");
	mapcell* xmap=fit->cfg.xloc?loc2mapcell(fit->cfg.xloc, "xloc"):NULL;//NULL: from the turbulence (gpu_dmfit_set_atm())
	map_t* fmap=loc2map(fit->cfg.floc, "floc");
	if(acmap&&NX(acmap)!=NX(amap)){
		error("acmap should have %ld grids (one for each DM), but has %ld\n", NX(amap), NX(acmap));
	}
	if(xcmap&&xmap&&NX(xcmap)!=NX(xmap)){
		error("xcmap should have %ld grids (one for each layer), but has %ld\n", NX(xmap), NX(xcmap));
	}
	gpu_dmfit_t* res=new gpu_dmfit_t;
	res->igpu=igpu;
	res->stream=new stream_t;
	res->fit=new cufit_t(fit, amap, xmap, fmap, acmap, xcmap, maxit, cgwarm);
	mapcell_size(res->anx, res->any, amap);
	if(xmap){
		mapcell_size(res->xnx, res->xny, xmap);
	}
	cellfree(amap);
	cellfree(xmap);
	mapfree(fmap);
	return res;
}
void gpu_dmfit_set_atm(gpu_dmfit_t* fit, const gpu_atm_t* atm, real dt, long isim){
	if(!fit) return;
	fit->fit->set_atm(atm, dt);
	fit->fit->set_isim((int)isim);
}
void gpu_dmfit_rhs(dcell** xout, gpu_dmfit_t* fit, const dcell* xin, real alpha){
	if(!fit||!xout) return;
	cudevice_scope_t scope(fit->igpu);
	stream_t& stream=*fit->stream;
	curcell x=fit->layer();
	cell2gpu(x, xin, stream);
	curcell a=fit->dm();
	fit->fit->R(a, 0, x, 1, stream);
	gpu2cell(xout, a, alpha, stream);
}
void gpu_dmfit_lhs(dcell** xout, gpu_dmfit_t* fit, const dcell* xin, real alpha){
	if(!fit||!xout) return;
	cudevice_scope_t scope(fit->igpu);
	stream_t& stream=*fit->stream;
	curcell a=fit->dm();
	cell2gpu(a, xin, stream);
	curcell y=fit->dm();
	fit->fit->L(y, 0, a, 1, stream);
	gpu2cell(xout, y, alpha, stream);
}
real gpu_dmfit_solve(dcell** a, gpu_dmfit_t* fit, const dcell* x){
	if(!fit||!a) return 0;
	cudevice_scope_t scope(fit->igpu);
	stream_t& stream=*fit->stream;
	curcell xg=fit->layer();
	cell2gpu(xg, x, stream);
	curcell rhs=fit->dm();
	fit->fit->R(rhs, 0, xg, 1, stream);
	curcell ag=fit->dm();
	cell2gpu(ag, *a, stream);
	real res=fit->fit->solve(ag, rhs, stream);
	if(*a) dcellzero(*a);
	gpu2cell(a, ag, 1, stream);
	return res;
}
void gpu_dmfit_free(gpu_dmfit_t* fit){
	if(!fit) return;
	cudevice_scope_t scope(fit->igpu);
	delete fit->fit;
	delete fit->stream;
	delete fit;
}
struct gpu_moaofit_t{
	int igpu;
	cumoao_t* moao;
	stream_t* stream;
	int ndir;
	long anx, any;
	NumArray<long> xnx, xny, cnx, cny;
};
gpu_moaofit_t* gpu_moaofit_new(const moaofit_t* fit, const loccell* xloc, const loccell* aloc,
	const dmat* thetax, const dmat* thetay, const dmat* hs, int igpu){
	if(!fit||!xloc||!thetax||!thetay||!hs||!gpu_valid(igpu, "gpu_moaofit_new")) return NULL;
	const int ndir=PN(thetax);
	if(PN(thetay)!=ndir||PN(hs)!=ndir){
		error("thetax, thetay, and hs should have the same length\n");
	}
	cudevice_scope_t scope(igpu);
	map_t* amap=loc2map(P(fit->cfg.aloc, 0), "aloc");
	map_t* fmap=loc2map(fit->cfg.floc, "floc");
	mapcell* xmap=loc2mapcell(xloc, "xloc");
	mapcell* amapc=NULL;
	if(aloc){
		amapc=loc2mapcell(aloc, "aloc");
	} else{//no common DM: an empty one
		amapc=mapcellnew(1, 1);
		P(amapc, 0)=mapnew(2, 2, 1, 1);
	}
	dir_t* dir=new dir_t[ndir];
	for(int idir=0; idir<ndir; idir++){
		dir[idir].thetax=P(thetax, idir);
		dir[idir].thetay=P(thetay, idir);
		dir[idir].hs=P(hs, idir);
	}
	gpu_moaofit_t* res=new gpu_moaofit_t;
	res->igpu=igpu;
	res->stream=new stream_t;
	res->moao=new cumoao_t(fit, amap, dir, ndir, fmap, xmap, amapc, fit->cfg.maxit, fit->cfg.cgwarm);
	res->ndir=ndir;
	res->anx=NX(amap);
	res->any=NY(amap);
	mapcell_size(res->xnx, res->xny, xmap);
	mapcell_size(res->cnx, res->cny, amapc);
	delete[] dir;
	mapfree(amap);
	mapfree(fmap);
	cellfree(xmap);
	cellfree(amapc);
	return res;
}
void gpu_moaofit_solve(dcell** a, gpu_moaofit_t* moao, const dcell* x, const dcell* ac){
	if(!moao||!a) return;
	cudevice_scope_t scope(moao->igpu);
	stream_t& stream=*moao->stream;
	curcell xg(moao->xnx.N(), 1, moao->xnx(), moao->xny());
	cell2gpu(xg, x, stream);
	curcell acg(moao->cnx.N(), 1, moao->cnx(), moao->cny());
	cell2gpu(acg, ac, stream);
	if(*a&&PN(*a)!=moao->ndir){
		error("a should have %d blocks, but has %ld\n", moao->ndir, PN(*a));
	}
	curccell ag(moao->ndir, 1);
	for(int idir=0; idir<moao->ndir; idir++){
		ag[idir]=curcell(1, 1, moao->anx, moao->any);
		if(*a&&P(*a, idir)){
			dcell* ai=dcellnew(1, 1);
			P(ai, 0)=dref(P(*a, idir));
			cell2gpu(ag[idir], ai, stream);
			dcellfree(ai);
		}
	}
	moao->moao->moao_solve(ag, xg, acg, stream);
	if(!*a) *a=dcellnew(moao->ndir, 1);
	for(int idir=0; idir<moao->ndir; idir++){
		dinit(&P(*a, idir), moao->anx*moao->any, 1);
		dzero(P(*a, idir));
		add2cpu(&P(*a, idir), 1, ag[idir][0], 1, stream);
	}
}
void gpu_moaofit_free(gpu_moaofit_t* moao){
	if(!moao) return;
	cudevice_scope_t scope(moao->igpu);
	delete moao->moao;
	delete moao->stream;
	delete moao;
}
struct gpu_fdpcg_t{
	int igpu;
	cufdpcg_t* fdpcg;
	stream_t* stream;
	NumArray<long> xnx, xny;
	curcell layer()const{ return curcell(xnx.N(), 1, xnx(), xny()); }
};
gpu_fdpcg_t* gpu_fdpcg_new(const fdpcg_t* fdpcg, int igpu){
	if(!fdpcg||!gpu_valid(igpu, "gpu_fdpcg_new")) return NULL;
	if(!fdpcg->permhf){
		error("fdpcg should be made with half=1\n");
	}
	cudevice_scope_t scope(igpu);
	const long npsr=PN(fdpcg->nx);
	gpu_fdpcg_t* res=new gpu_fdpcg_t;
	res->igpu=igpu;
	res->stream=new stream_t;
	res->xnx.init(npsr);
	res->xny.init(npsr);
	for(long ips=0; ips<npsr; ips++){
		res->xnx[ips]=P(fdpcg->nx, ips);
		res->xny[ips]=P(fdpcg->ny, ips);
	}
	res->fdpcg=new cufdpcg_t((fdpcg_t*)fdpcg, npsr, res->xnx(), res->xny());
	return res;
}
void gpu_fdpcg_apply(dcell** xout, gpu_fdpcg_t* fdpcg, const dcell* xin){
	if(!fdpcg||!xout) return;
	cudevice_scope_t scope(fdpcg->igpu);
	stream_t& stream=*fdpcg->stream;
	curcell x=fdpcg->layer();
	cell2gpu(x, xin, stream);
	curcell y=fdpcg->layer();
	fdpcg->fdpcg->Pre(y, x, stream);
	if(*xout) dcellzero(*xout);
	gpu2cell(xout, y, 1, stream);
}
void gpu_fdpcg_free(gpu_fdpcg_t* fdpcg){
	if(!fdpcg) return;
	cudevice_scope_t scope(fdpcg->igpu);
	delete fdpcg->fdpcg;
	delete fdpcg->stream;
	delete fdpcg;
}
struct gpu_muv_t{
	int igpu;
	cusolve_sparse* cg;/**<CG with the assembled matrices; also the right hand side*/
	cusolve_l* direct; /**<Cholesky or the inverse*/
	cusolve_muv* R;    /**<The right hand side for direct*/
	int has_R;         /**<The right hand side is given*/
	stream_t* stream;
};
gpu_muv_t* gpu_muv_new(const muv_t* L, const muv_t* R, int maxit, int igpu){
	if(!L||!gpu_valid(igpu, "gpu_muv_new")) return NULL;
	if(!L->C&&!L->MI&&!L->M){
		error("L should have the Cholesky factor, MI, or M\n");
	}
	cudevice_scope_t scope(igpu);
	gpu_muv_t* res=new gpu_muv_t;
	res->igpu=igpu;
	res->stream=new stream_t;
	res->cg=NULL;
	res->direct=NULL;
	res->R=NULL;
	res->has_R=R?1:0;
	if(L->C||L->MI){
		if(L->C){
			res->direct=new cusolve_cbs(L);
		} else{
			res->direct=new cusolve_mvm(L->MI);
		}
		if(R){
			res->R=new cusolve_muv;
			res->R->init(R);
		}
	} else{
		res->cg=new cusolve_sparse(maxit, 0, (muv_t*)(R?R:L), (muv_t*)L);
	}
	return res;
}
real gpu_muv_solve(dcell** x, gpu_muv_t* muv, const dcell* b){
	if(!muv||!x||!b) return 0;
	cudevice_scope_t scope(muv->igpu);
	stream_t& stream=*muv->stream;
	curcell bg;
	cp2gpu(bg, b, stream);
	curcell rhs;
	if(muv->R){
		muv->R->Forward(rhs, 0, bg, 1, stream);
	} else if(muv->cg&&muv->has_R){
		muv->cg->R(rhs, 0, bg, 1, stream);
	} else{
		rhs=bg;
	}
	curcell xg;
	real res=muv->cg?muv->cg->solve(xg, rhs, stream):muv->direct->solve(xg, rhs, stream);
	if(*x) dcellzero(*x);
	gpu2cell(x, xg, 1, stream);
	return res;
}
void gpu_muv_free(gpu_muv_t* muv){
	if(!muv) return;
	cudevice_scope_t scope(muv->igpu);
	delete muv->cg;
	delete muv->direct;
	delete muv->R;
	delete muv->stream;
	delete muv;
}
void gpu_prop_grid_map(map_t* out, map_t* in, real thetax, real thetay, real hs, real alpha, int trans, int igpu){
	if(!out||!in) return;
	cudevice_scope_t scope(igpu);
	stream_t stream;
	cugridcell gin(1, 1);
	gin[0]=in;
	const cugrid_t gout(out);
	dir_t dir;
	dir.thetax=thetax;
	dir.thetay=thetay;
	dir.hs=hs;
	map2map h;
	h.init_l2d(gout, &dir, 1, gin);
	curcell x(1, 1), y(1, 1);
	cp2gpu(x[0], (const dmat*)in, stream);
	cp2gpu(y[0], (const dmat*)out, stream);
	if(trans){
		h.backward(y.pm(stream), x.pm(stream), alpha, NULL, stream);
	} else{
		h.forward(y.pm(stream), x.pm(stream), alpha, NULL, stream);
	}
	dmat* res=trans?(dmat*)in:(dmat*)out;
	cp2cpu(&res, trans?x[0]:y[0], stream);
	stream.sync();
}
