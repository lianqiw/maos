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
   The C interface of the GPU WFS classes declared in lib/wfs_gpu.h, for use
   outside of maos (bin/aolib.so). Each call makes the device of the handle
   current and restores the previous one.
*/
#include "pywfs.h"
#include "shwfs.h"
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
void cushwfs_ints(dcell** ints, cushwfs_t* cushwfs, const dmat* opd, const dmat* uplink_opd, real etf2wt,
	real siglev, const dmat* wvlwts){
	if(!cushwfs||!opd||!wvlwts) return;
	gpu_scope_t scope(cushwfs->Igpu());
	stream_t& stream=cushwfs->Stream();
	const long nsa=cushwfs->Nsa();
	const long nopd=cushwfs->amp.N();
	if(NX(opd)!=nopd){
		error("opd should have %ld rows, but has %ld\n", nopd, NX(opd));
	}
	const long nframe=NY(opd);
	if(*ints&&(NX(*ints)!=nsa||NY(*ints)!=nframe)){
		error("ints should be %ldx%ld, but is %ldx%ld\n", nsa, nframe, NX(*ints), NY(*ints));
	}
	if(!*ints) *ints=dcellnew(nsa, nframe);
	curmat cuopd, cuuplink;
	cp2gpu(cuopd, opd, stream);
	if(uplink_opd) cp2gpu(cuuplink, uplink_opd, stream);
	const int npixx=cushwfs->Pixpsax(), npixy=cushwfs->Pixpsay();
	curcell cuints(nsa, 1, npixx, npixy);
	dcell* intsi=dcellnew(nsa, 1);
	for(long iframe=0; iframe<nframe; iframe++){
		curmat uplinki;
		if(uplink_opd){
			const long nl=NX(uplink_opd);
			uplinki=curmat(nl, 1, cuuplink, NY(uplink_opd)>1?iframe*nl:0);
		}
		cuints.M().Zero(stream);
		cushwfs->ints(cuints, cuopd()+iframe*nopd, uplink_opd?&uplinki:NULL, etf2wt, siglev, wvlwts, NULL, NULL, NULL, 0);
		for(long isa=0; isa<nsa; isa++){
			if(!P(*ints, isa, iframe)) P(*ints, isa, iframe)=dnew(npixx, npixy);
			dfree(P(intsi, isa));
			P(intsi, isa)=dref(P(*ints, isa, iframe));
		}
		add2cpu(&intsi, 1, cuints, 1, stream);
	}
	dcellfree(intsi);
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
	cushwfs->i0sumsum=0;
	if(model){
		if(cfg->type==PTYPE_MF) dcell_col2gpu(cushwfs->mtche, model->mtche, icol);
		if(cfg->type==PTYPE_COG) dcell_col2gpu(cushwfs->cogmask, model->cogmask, icol);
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
	real saasum=0;
	for(long isa=0; isa<nsa; isa++) saasum+=P(cfg->saa, isa);
	return saasum;
}
void cushwfs_grad(dmat** grad, cushwfs_t* cushwfs, const dcell* ints, const shwfs_grad_cfg_t* cfg){
	if(!cushwfs||!ints||!cfg) return;
	gpu_scope_t scope(cushwfs->Igpu());
	stream_t& stream=cushwfs->Stream();
	const long nsa=cushwfs->Nsa();
	if(NX(ints)!=nsa){
		error("ints should have %ld rows, but has %ld\n", nsa, NX(ints));
	}
	const long nframe=NY(ints);
	const real saasum=cushwfs_set_model(cushwfs, cfg);
	if(*grad&&(NX(*grad)!=nsa*2||NY(*grad)!=nframe)){
		dfree(*grad);
	}
	const int npixx=cushwfs->Pixpsax(), npixy=cushwfs->Pixpsay();
	curcell cuints(nsa, 1, npixx, npixy);
	curmat cugrad(nsa*2, nframe);
	dcell* intsi=dcellnew(nsa, 1);
	for(long iframe=0; iframe<nframe; iframe++){
		for(long isa=0; isa<nsa; isa++){
			dfree(P(intsi, isa));
			P(intsi, isa)=dref(P(ints, isa, iframe));
		}
		cp2gpu(cuints, intsi, stream);
		curmat gradi(nsa*2, 1, cugrad, iframe*nsa*2);
		if(cushwfs->grad(gradi, cuints, cfg->type, cfg->sigmatch, cfg->siglev, cfg->cogthres, cfg->cogoff, cfg->saat, saasum)){
			error("Pixel processing type %d is not supported in GPU\n", cfg->type);
		}
	}
	dcellfree(intsi);
	cp2cpu(grad, cugrad, stream);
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
		error("%s is on GPU %d, but the WFS is on GPU %d\n", name, attr.device, igpu);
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
	Real* puplink=uplink_opd?dev_ptr(uplink_opd, cushwfs->Igpu(), "uplink_opd"):NULL;
	const long nl=labs(nuplink);
	for(long iframe=0; iframe<nframe; iframe++){
		curcell intsi(nsa, 1, cushwfs->Pixpsax(), cushwfs->Pixpsay(), pints+iframe*nsa*npix);
		curmat uplinki;
		if(puplink) uplinki=curmat(nl, 1, puplink+(nuplink>0?iframe*nl:0), 0);
		cushwfs->ints(intsi, popd+iframe*nopd, puplink?&uplinki:NULL, etf2wt, siglev, wvlwts, NULL, NULL, NULL, 0);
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
