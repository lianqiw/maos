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
   The C interface of the GPU WFS, evaluation, and turbulence classes declared
   in lib/wfs_gpu.h, lib/evl_gpu.h, and lib/atm_gpu.h, for use
   outside of maos (bin/aolib.so). Each call makes the device of the handle
   current and restores the previous one.
*/
#include "pywfs.h"
#include "shwfs.h"
#include "evl.h"
#include "atm.h"
/**
   Make a CUDA device current for the lifetime of the object.
*/
class gpu_scope_t{
	int igpu0;
public:
	explicit gpu_scope_t(int igpu):igpu0(0){
		DO(cudaGetDevice(&igpu0));
		if(igpu!=igpu0) DO(cudaSetDevice(igpu));
	}
	~gpu_scope_t(){
		cudaSetDevice(igpu0);
	}
};
cupywfs_t* cupywfs_new(const pywfs_t* pywfs, int igpu){
	int ngpu=0;
	if(cudaGetDeviceCount(&ngpu)!=cudaSuccess) ngpu=0;
	if(!pywfs||igpu<0||igpu>=ngpu){
		warning("Invalid input: pywfs=%p, igpu=%d (%d GPUs available)\n", pywfs, igpu, ngpu);
		return NULL;
	}
	gpu_scope_t scope(igpu);
	return new cupywfs_t(pywfs, NULL, NULL, NULL);
}
/**
   Add noise to the nsa*nside intensities if seeded (cupywfs_noise()); the background is removed.
*/
static void pywfs_addnoise(cupywfs_t* cupywfs, Real* ints, long nsa, int nside){
	if(cupywfs->noise){
		cupywfs->noise.ints(ints, nsa, nside, cupywfs->bkgrnd, cupywfs->bkgrnd, NULL, NULL, NULL, cupywfs->rne,
			cupywfs->Stream());
	}
}
/**
   Add noise to the images (pixpsax*pixpsay of each subaperture) if seeded (cushwfs_noise()).
*/
static void shwfs_addnoise(cushwfs_t* cushwfs, Real* ints){
	if(cushwfs->noise){
		cushwfs->noise.ints(ints, cushwfs->Nsa(), cushwfs->Pixpsax()*cushwfs->Pixpsay(), cushwfs->bkgrnd, cushwfs->bkgrndc,
			cushwfs->bkgrnd2?cushwfs->bkgrnd2():NULL, cushwfs->bkgrnd2c?cushwfs->bkgrnd2c():NULL,
			cushwfs->qe?cushwfs->qe():NULL, cushwfs->rne, cushwfs->Stream());
	}
}
void cupywfs_noise(cupywfs_t* cupywfs, int seed, real rne, real bkgrnd){
	if(!cupywfs) return;
	gpu_scope_t scope(cupywfs->Igpu());
	cupywfs->rne=rne;
	cupywfs->bkgrnd=bkgrnd;
	if(seed<0) cupywfs->noise.clear();
	else cupywfs->noise.seed(cupywfs->Nsa(), seed);
}
void cupywfs_ints(dmat** ints, cupywfs_t* cupywfs, const dmat* opd, real siglev){
	if(!cupywfs||!opd) return;
	gpu_scope_t scope(cupywfs->Igpu());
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
void cupywfs_grad(dmat** grad, cupywfs_t* cupywfs, const dmat* ints){
	if(!cupywfs||!ints) return;
	gpu_scope_t scope(cupywfs->Igpu());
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
dmat* cupywfs_mkg(cupywfs_t* cupywfs, const loc_t* locin, const dmat* mod, real displacex, real displacey){
	if(!cupywfs||!locin) return NULL;
	gpu_scope_t scope(cupywfs->Igpu());
	if(!locin->map) loc_create_map(locin);
	return cupywfs->mkg(locin, cupywfs->Pywfs()->locfft->loc, mod, displacex, displacey);
}
void cupywfs_free(cupywfs_t* cupywfs){
	if(!cupywfs) return;
	gpu_scope_t scope(cupywfs->Igpu());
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
cushwfs_t* cushwfs_new(const shwfs_lenslet_t* lenslet, const shwfs_det_t* det, const beam_t* uplink,
	const dmat* amp, int icol, int igpu){
	int ngpu=0;
	if(cudaGetDeviceCount(&ngpu)!=cudaSuccess) ngpu=0;
	if(!lenslet||!lenslet->pts||!det||!det->dtf||!amp||igpu<0||igpu>=ngpu){
		warning("Invalid input: lenslet, det (with dtf), and amp are required; igpu=%d (%d GPUs available)\n", igpu, ngpu);
		return NULL;
	}
	if(PN(amp)!=lenslet->pts->nsa*lenslet->pts->nxsa*lenslet->pts->nxsa){
		error("amp should have %ld elements, but has %ld\n",
			lenslet->pts->nsa*lenslet->pts->nxsa*lenslet->pts->nxsa, PN(amp));
	}
	gpu_scope_t scope(igpu);
	const int nwvl=det->dtf->nwvl;
	cushwfs_t* cu=new cushwfs_t(lenslet, det, uplink, nwvl, 0, 0, NULL);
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
	/*noise levels of the detector (cushwfs_noise())*/
	cu->rne=det->rne;
	cu->bkgrnd=det->bkgrnd;
	cu->bkgrndc=det->bkgrndc;
	if(det->qe) cp2gpu(cu->qe, det->qe);
	if(det->bkgrnd2) dcell_col2gpu(cu->bkgrnd2, det->bkgrnd2, icol);
	if(det->bkgrnd2c) dcell_col2gpu(cu->bkgrnd2c, det->bkgrnd2c, icol);
	return cu;
}
void cushwfs_set_etf(cushwfs_t* cushwfs, const etf_t* etf, const etf_t* etf2, int illt){
	if(!cushwfs) return;
	gpu_scope_t scope(cushwfs->Igpu());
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
void cushwfs_ints(dmat** ints, cushwfs_t* cushwfs, const dmat* opd, const dmat* uplink_opd, real etf2wt,
	real siglev, const dmat* wvlwts){
	if(!cushwfs||!opd||!wvlwts) return;
	gpu_scope_t scope(cushwfs->Igpu());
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
	cushwfs_ints_dev(cuints(), cushwfs, cuopd(), uplink_opd?cuuplink():NULL, nuplink, nframe, etf2wt, siglev, wvlwts);
	cp2cpu(ints, cuints, stream);
}
/**
   Copy saa and the model arrays of cfg needed by cfg->type (column icol) to the
   handle, as gpu_wfsgrad_update_ref() does.

   @return The sum of saa.
*/
static real cushwfs_set_model(cushwfs_t* cushwfs, const shwfs_grad_cfg_t* cfg){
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
void cushwfs_grad(dmat** grad, cushwfs_t* cushwfs, const dmat* ints, const shwfs_grad_cfg_t* cfg){
	if(!cushwfs||!ints||!cfg) return;
	gpu_scope_t scope(cushwfs->Igpu());
	stream_t& stream=cushwfs->Stream();
	const long nsa=cushwfs->Nsa();
	const long npix=cushwfs->Pixpsax()*cushwfs->Pixpsay();
	if(NX(ints)!=npix*nsa){
		error("ints should have %ld rows, but has %ld\n", npix*nsa, NX(ints));
	}
	const long nframe=NY(ints);
	curmat cuints, cugrad(nsa*2, nframe);
	cp2gpu(cuints, ints, stream);
	cushwfs_grad_dev(cugrad(), cushwfs, cuints(), nframe, cfg);
	cp2cpu(grad, cugrad, stream);
}
void cushwfs_noise(cushwfs_t* cushwfs, int seed){
	if(!cushwfs) return;
	gpu_scope_t scope(cushwfs->Igpu());
	if(seed<0) cushwfs->noise.clear();
	else cushwfs->noise.seed(cushwfs->Nsa(), seed);
}
void cushwfs_free(cushwfs_t* cushwfs){
	if(!cushwfs) return;
	gpu_scope_t scope(cushwfs->Igpu());
	delete cushwfs;
}
int cuwfs_real_size(void){
	return (int)sizeof(Real);
}
/**
   Check that p is GPU memory on device igpu and return it as Real*.
*/
static Real* dev_ptr(const void* p, int igpu, const char* name){
	if(!p) error("%s is NULL\n", name);
	cudaPointerAttributes attr;
	if(cudaPointerGetAttributes(&attr, p)!=cudaSuccess||(attr.type!=cudaMemoryTypeDevice&&attr.type!=cudaMemoryTypeManaged)){
		cudaGetLastError();//clear the error
		error("%s (%p) is not GPU memory\n", name, p);
	}
	if(attr.type==cudaMemoryTypeDevice&&attr.device!=igpu){
		error("%s is on GPU %d, but the handle is on GPU %d\n", name, attr.device, igpu);
	}
	return (Real*)p;
}
void cupywfs_ints_dev(void* ints, cupywfs_t* cupywfs, const void* opd, long nframe, real siglev){
	if(!cupywfs||nframe<=0) return;
	gpu_scope_t scope(cupywfs->Igpu());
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
void cupywfs_grad_dev(void* grad, cupywfs_t* cupywfs, const void* ints, long nframe){
	if(!cupywfs||nframe<=0) return;
	gpu_scope_t scope(cupywfs->Igpu());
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
void cushwfs_ints_dev(void* ints, cushwfs_t* cushwfs, const void* opd, const void* uplink_opd, long nuplink, long nframe,
	real etf2wt, real siglev, const dmat* wvlwts){
	if(!cushwfs||nframe<=0||!wvlwts) return;
	gpu_scope_t scope(cushwfs->Igpu());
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
void cushwfs_grad_dev(void* grad, cushwfs_t* cushwfs, const void* ints, long nframe, const shwfs_grad_cfg_t* cfg){
	if(!cushwfs||nframe<=0||!cfg) return;
	gpu_scope_t scope(cushwfs->Igpu());
	const long nsa=cushwfs->Nsa();
	const long npix=cushwfs->Pixpsax()*cushwfs->Pixpsay();
	const real saasum=cushwfs_set_model(cushwfs, cfg);
	Real* pints=dev_ptr(ints, cushwfs->Igpu(), "ints");
	curmat cugrad(nsa*2, nframe, dev_ptr(grad, cushwfs->Igpu(), "grad"), 0);
	for(long iframe=0; iframe<nframe; iframe++){
		curcell intsi(nsa, 1, cushwfs->Pixpsax(), cushwfs->Pixpsay(), pints+iframe*nsa*npix);
		curmat gradi(nsa*2, 1, cugrad, iframe*nsa*2);
		if(cushwfs->grad(gradi, intsi, cfg->type, cfg->sigmatch, cfg->siglev, cfg->cogthres, cfg->cogoff, cfg->saat, saasum)){
			error("Pixel processing type %d is not supported in GPU\n", cfg->type);
		}
	}
	cudaStream_t stream=cushwfs->Stream();
	CUDA_SYNC_STREAM;
}
cuevl_t* cuevl_new(const loc_t* loc, const dmat* amp, const locfft_t* locfft, const lmat* psfsize, int igpu){
	int ngpu=0;
	if(cudaGetDeviceCount(&ngpu)!=cudaSuccess) ngpu=0;
	if(!loc||!amp||NX(amp)!=loc->nloc||igpu<0||igpu>=ngpu){
		warning("Invalid input: loc=%p, amp=%p, igpu=%d (%d GPUs available)\n", loc, amp, igpu, ngpu);
		return NULL;
	}
	gpu_scope_t scope(igpu);
	return new cuevl_t(loc, amp, locfft, psfsize, NULL);
}
/**
   Wavefront error and coefficients of the frames of cuopd (nloc*nframe) in GPU.
*/
static void cuevl_ptt_do(dmat** rms, dmat** coeff, cuevl_t* cuevl, const Real* cuopd, long nframe){
	stream_t& stream=cuevl->Stream();
	const long nloc=cuevl->Nloc();
	Array<Real, Gpu> cc(4*nframe);
	Array<Real, Pinned> ccb(4*nframe);
	for(long iframe=0; iframe<nframe; iframe++){
		cuevl->ptt_inn(cc()+4*iframe, cuopd+iframe*nloc);
	}
	DO(cudaMemcpyAsync(ccb(), cc(), 4*nframe*sizeof(Real), D2H, stream));
	CUDA_SYNC_STREAM;
	if(rms) dinit(rms, 3, nframe);
	if(coeff) dinit(coeff, 3, nframe);
	for(long iframe=0; iframe<nframe; iframe++){
		cuevl->ptt_post(rms?PCOL(*rms, iframe):NULL, coeff?PCOL(*coeff, iframe):NULL, ccb()+4*iframe);
	}
}
void cuevl_ptt(dmat** rms, dmat** coeff, cuevl_t* cuevl, const dmat* opd){
	if(!cuevl||!opd) return;
	gpu_scope_t scope(cuevl->Igpu());
	if(NX(opd)!=cuevl->Nloc()){
		error("opd should have %ld rows, but has %ld\n", cuevl->Nloc(), NX(opd));
	}
	curmat cuopd;
	cp2gpu(cuopd, opd, cuevl->Stream());
	cuevl_ptt_do(rms, coeff, cuevl, cuopd(), NY(opd));
}
void cuevl_psf(dcell** psf, cuevl_t* cuevl, const dmat* opd){
	if(!cuevl||!opd) return;
	gpu_scope_t scope(cuevl->Igpu());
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
		cuevl->psf_add(cupsf(), opdi, 0);
	}
	add2cpu(psf, 1, cupsf, 1./(cuevl->Ampsum()*cuevl->Ampsum()), stream);//as locfft_psf() with sum2one=0
}
void cuevl_free(cuevl_t* cuevl){
	if(!cuevl) return;
	gpu_scope_t scope(cuevl->Igpu());
	delete cuevl;
}
void cuevl_ptt_dev(dmat** rms, dmat** coeff, cuevl_t* cuevl, const void* opd, long nframe){
	if(!cuevl||nframe<=0) return;
	gpu_scope_t scope(cuevl->Igpu());
	cuevl_ptt_do(rms, coeff, cuevl, dev_ptr(opd, cuevl->Igpu(), "opd"), nframe);
}
void cuevl_psf_dev(void* psf, cuevl_t* cuevl, const void* opd, long nframe, int iwvl){
	if(!cuevl||nframe<=0) return;
	gpu_scope_t scope(cuevl->Igpu());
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
		cuevl->psf_add(&psf1, opdi, 0, iwvl);
	}
	cudaStream_t stream=cuevl->Stream();
	Add(cupsf, (Real)1, psf1, (Real)(1./(cuevl->Ampsum()*cuevl->Ampsum())), stream);//as locfft_psf() with sum2one=0
	CUDA_SYNC_STREAM;
}
cuatm_t* cuatm_new(const atm_screen_cfg_t* cfg, int igpu){
	int ngpu=0;
	if(cudaGetDeviceCount(&ngpu)!=cudaSuccess) ngpu=0;
	if(!cfg||igpu<0||igpu>=ngpu){
		warning("Invalid input: cfg=%p, igpu=%d (%d GPUs available)\n", cfg, igpu, ngpu);
		return NULL;
	}
	gpu_scope_t scope(igpu);
	mapcell* atmc=atm_new(cfg);
	cuatm_t* cuatm=new cuatm_t;
	cuatm->set_full(atmc);
	cellfree(atmc);
	return cuatm;
}
/**
   OPD of the frames into cuopd (nloc*nframe) in GPU.
*/
static void cuatm_opd_do(Real* cuopd, const cuatm_t* cuatm, const loc_t* loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe, stream_t& stream){
	culoc_t culoc(loc);
	for(long iframe=0; iframe<nframe; iframe++){
		cuatm->prop(cuopd+iframe*loc->nloc, culoc, hs, 0, thetax, thetay, 0, 0, dt, isim0+iframe, 1, stream);
	}
}
void cuatm_opd(dmat** opd, cuatm_t* cuatm, const loc_t* loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe){
	if(!cuatm||!loc||nframe<=0) return;
	gpu_scope_t scope(cuatm->Igpu());
	if(*opd&&(NX(*opd)!=loc->nloc||NY(*opd)!=nframe)){
		error("opd should be %ldx%ld, but is %ldx%ld\n", loc->nloc, nframe, NX(*opd), NY(*opd));
	}
	stream_t stream;
	curmat cuopd(loc->nloc, nframe);
	cuatm_opd_do(cuopd(), cuatm, loc, hs, thetax, thetay, dt, isim0, nframe, stream);
	add2cpu(opd, 1, cuopd, 1, stream);
}
void cuatm_opd_dev(void* opd, cuatm_t* cuatm, const loc_t* loc, real hs, real thetax, real thetay,
	real dt, long isim0, long nframe){
	if(!cuatm||!loc||nframe<=0) return;
	gpu_scope_t scope(cuatm->Igpu());
	stream_t stream;
	cuatm_opd_do(dev_ptr(opd, cuatm->Igpu(), "opd"), cuatm, loc, hs, thetax, thetay, dt, isim0, nframe, stream);
	CUDA_SYNC_STREAM;
}
void cuatm_free(cuatm_t* cuatm){
	if(!cuatm) return;
	gpu_scope_t scope(cuatm->Igpu());
	delete cuatm;
}
