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
#include "../math/cumath.h"
#include "accphi.h"
#include "cudata.h"
#include "perf.h"

/**
   Initialize performance evaluation in GPU: copy aperture loc, amplitude and
   per-DM loc to the GPUs, create FFT plans for PSF computation, and allocate
   per-direction accumulation arrays. Does nothing if parms->gpu.evl is not set.

   @param[in] parms Simulation parameters.
   @param[in] aper Aperture data.
*/
void gpu_perfevl_init(const parms_t* parms, aper_t* aper){
	if(!parms->gpu.evl){
		return;
	}
	const int nevl=parms->evl.nevl;
	const int nwvl=parms->evl.nwvl;
	/*The following lives in CPU. */
	if(parms->evl.psfmean||parms->evl.psfhist){
		cuglobal->perf.nembed.init(nwvl, 1);
		cuglobal->perf.psfsize.init(nwvl, 1);
		cuglobal->perf.wvls.init(nwvl, 1);

		for(int iwvl=0; iwvl<nwvl; iwvl++){
			cuglobal->perf.nembed[iwvl]=(int)aper->locfft->nembed->p[iwvl];
			cuglobal->perf.psfsize[iwvl]=parms->evl.psfsize->p[iwvl];
			cuglobal->perf.wvls[iwvl]=parms->evl.wvl->p[iwvl];
		}
	}
	/*The following lives in GPU. */
	for(int im=0; im<NGPU; im++){
		gpu_set(im);
		cudata->perf.locs=culoc_t(aper->locs);
		if(aper->hpetal) cudata->perf.hpetal=cusp(aper->hpetal);
		if(aper->hseg) cudata->perf.hseg=cusp(aper->hseg);
		cp2gpu(cudata->perf.amp, aper->amp);
		cp2gpu(cudata->perf.imcc, aper->imcc);
		if(parms->evl.psfmean||parms->evl.psfhist){
			cudata->perf.embed.init(nwvl, 1);//(int**) calloc(nwvl, sizeof(int*));
			for(int iwvl=0; iwvl<nwvl; iwvl++){
				cp2gpu(cudata->perf.embed[iwvl], P(aper->locfft->embed->p[iwvl]), aper->locs->nloc, 1);
			}
		}
	}/*for igpu */
	for(int ievl=0; ievl<nevl; ievl++){
		gpu_set(cuglobal->evlgpu[ievl]);
		if(!cudata->perf.locs_dm){
			cudata->perf.locs_dm.init(nevl, 1);
		}
		cudata->perf.locs_dm[ievl].init(parms->ndm, 1);
		for(int idm=0; idm<parms->ndm; idm++){
			loc_t* loc_dm;
			if(aper->locs_dm&&aper->locs_dm->p[ievl+idm*nevl]){
				loc_dm=aper->locs_dm->p[ievl+idm*nevl];
			} else{
				loc_dm=aper->locs;
			}
			cudata->perf.locs_dm[ievl][idm]=culoc_t(loc_dm);
		}
	}
	if(parms->evl.psfmean||parms->evl.psfhist){
		cuglobal->perf.plan.init(nwvl*nevl, 1);
	}
	for(int ievl=0; ievl<nevl; ievl++){
		gpu_set(cuglobal->evlgpu[ievl]);
		//STREAM_NEW(cuglobal->perf.stream[ievl]);
		//Use stream created per GPU in order to share resource within GPU between different evl dir.
		//cuglobal->perf.stream[ievl]=cudata->perf_stream;
		if(parms->evl.psfmean||parms->evl.psfhist){
			for(int iwvl=0; iwvl<nwvl; iwvl++){
				DO(cufftPlan2d(&cuglobal->perf.plan[iwvl+nwvl*ievl], cuglobal->perf.nembed[iwvl],
					cuglobal->perf.nembed[iwvl], FFT_T_C2C));
				DO(cufftSetStream(cuglobal->perf.plan[iwvl+nwvl*ievl], cudata->perf_stream));
			}/*for iwvl */
		}
	}
	cuglobal->perf.nevl=nevl;
	cuglobal->perf.opd.init(nevl, 1);
	cuglobal->perf.cc_cl.init(nevl, 1);
	cuglobal->perf.cc_ol.init(nevl, 1);
	cuglobal->perf.coeff.init(nevl, 1);
	cuglobal->perf.ccb_ol.init(nevl, 1);
	cuglobal->perf.ccb_cl.init(nevl, 1);
	for(int ievl=0; ievl<nevl; ievl++){
		gpu_set(cuglobal->evlgpu[ievl]);
		cuglobal->perf.ccb_ol[ievl].init(7, 1);
		cuglobal->perf.ccb_cl[ievl].init(7, 1);
		cuglobal->perf.cc_cl[ievl].init(7, 1);
		cuglobal->perf.cc_ol[ievl].init(7, 1);
		cuglobal->perf.coeff[ievl].init(7, 1);
		cuglobal->perf.opd[ievl].init(aper->locs->nloc, 1);
	}
	if(!parms->sim.evlol){
		if(parms->evl.cov||parms->evl.opdmean){//need cell array of both
			cuglobal->perf.opdcov.init(nevl, 1);
			cuglobal->perf.opdcov_ngsr.init(nevl, 1);
			cuglobal->perf.opdmean.init(nevl, 1);
			cuglobal->perf.opdmean_ngsr.init(nevl, 1);
		}

		if(parms->evl.psfmean||parms->evl.psfhist){
			cuglobal->perf.psfcl.init(nwvl, parms->evl.nevl);
			cuglobal->perf.psfcl_ngsr.init(nwvl, parms->evl.nevl);
		}
	}
	if(aper->opdadd){
		cuglobal->perf.surf.init(nevl, 1);
		for(int ievl=0; ievl<nevl; ievl++){
			gpu_set(cuglobal->evlgpu[ievl]);
			cp2gpu(cuglobal->perf.surf[ievl], aper->opdadd->p[ievl]);
		}
	}
	gpu_print_mem("perf init");
}
/**
   Initialize simulation data. Seed dependent. Create for the first seed and zero for the next.

   @param[in] parms Simulation parameters.
   @param[in] aper Aperture data.
*/
void gpu_perfevl_init_sim(const parms_t* parms, aper_t* aper){
	const int nevl=parms->evl.nevl;
	const int nwvl=parms->evl.nwvl;
	int nloc=aper->locs->nloc;
	if(!parms->gpu.evl){
		return;
	}
	/*first open loop ones are on every GPU.*/
	if(parms->evl.psfol){
		for(int im=0; im<NGPU; im++){
			gpu_set(im);
			if(parms->gpu.psf){ /*do OL opd cov*/
				if(parms->evl.cov) initzero(cudata->perf.opdcovol, nloc, nloc);
				if(parms->evl.opdmean) initzero(cudata->perf.opdmeanol, nloc, 1);
			}
			if(parms->evl.psfmean||parms->evl.psfhist){
				if(cudata->perf.psfol){
					cuzero(cudata->perf.psfol);
				} else{
					cudata->perf.psfol.init(nwvl, 1);
					for(int iwvl=0; iwvl<nwvl; iwvl++){
						cudata->perf.psfol[iwvl].init(cuglobal->perf.psfsize[iwvl],
							cuglobal->perf.psfsize[iwvl]);
					}
				}
			}
		}
	}

	if(parms->gpu.psf&&!parms->sim.evlol){
		for(int ievl=0; ievl<nevl; ievl++){
			if(parms->evl.psf->p[ievl]==0){
				continue;
			}
			gpu_set(cuglobal->evlgpu[ievl]);
			if((parms->evl.psf->p[ievl]&2)){//ngs mode removed PSF
				if(parms->evl.cov) initzero(cuglobal->perf.opdcov_ngsr[ievl], nloc, nloc);
				if(parms->evl.opdmean) initzero(cuglobal->perf.opdmean_ngsr[ievl], nloc, 1);
			}
			if((parms->evl.psf->p[ievl]&1)){//regular PSF
				if(parms->evl.cov) initzero(cuglobal->perf.opdcov[ievl], nloc, nloc);
				if(parms->evl.opdmean) initzero(cuglobal->perf.opdmean[ievl], nloc, 1);
			}
		}
	}

	if((parms->evl.psfmean||parms->evl.psfhist)&&!parms->sim.evlol){
		for(int ievl=0; ievl<nevl; ievl++){
			if(parms->evl.psf->p[ievl]==0){
				continue;
			}
			gpu_set(cuglobal->evlgpu[ievl]);
			for(int iwvl=0; iwvl<nwvl; iwvl++){
				if((parms->evl.psf->p[ievl]&2)){//ngs mode removed PSF
					initzero(cuglobal->perf.psfcl_ngsr[iwvl+nwvl*ievl],
						cuglobal->perf.psfsize[iwvl], cuglobal->perf.psfsize[iwvl]);
				}
				if((parms->evl.psf->p[ievl]&1)){//regular PSF
					initzero(cuglobal->perf.psfcl[iwvl+nwvl*ievl],
						cuglobal->perf.psfsize[iwvl], cuglobal->perf.psfsize[iwvl]);
				}
			}
		}
	}
}
/**
   Copy a matrix to the given member of cudata of every GPU.

   @param[in] field The member of cudata_t.
   @param[in] A The matrix. NULL to clear.
*/
static void mode2gpu(curmat cudata_t::*field, const dmat *A){
	for(int im=0; im<NGPU; im++){
		gpu_set(im);
		if(A){
			cp2gpu(cudata->*field, A);
		}else{
			(cudata->*field).deinit();
		}
	}
}
/**
   Copy the random petal piston time series of the current seed to every GPU.
   It is used by both perfevl and wfsgrad.

   @param[in] petal_ts The time series (npetal*sim.end or npetal*1). NULL to clear.
*/
void gpu_petal_ts2gpu(const dmat* petal_ts){
	mode2gpu(&cudata_t::petal_ts, petal_ts);
}
/**
   Copy the random segment piston/tip/tilt time series of the current seed to
   every GPU. It is used by both perfevl and wfsgrad.

   @param[in] segment_ts The time series (nmod*sim.end or nmod*1). NULL to clear.
*/
void gpu_segment_ts2gpu(const dmat* segment_ts){
	mode2gpu(&cudata_t::segment_ts, segment_ts);
}
/**
   Copy the segment control command to every GPU. It is used by both perfevl
   and wfsgrad. Must be called when they are not running.

   @param[in] segment_cmd The command (nmod*1). NULL to clear.
*/
void gpu_segment_cmd2gpu(const dmat* segment_cmd){
	mode2gpu(&cudata_t::segment_cmd, segment_cmd);
}
/**
   Add the OPD of the simulated modes of time step isim, minus the control
   command. Temporary views are used so that concurrent streams do not share
   cusparse descriptors.

   @param[in,out] opd The OPD to add to.
   @param[in] hmode Mapping from the modes to OPD on the grid of opd.
   @param[in] ts The time series of the modes (nmod*nsim). Only one column is used if nsim is 1.
   @param[in] cmd The control command of the modes (nmod*1). Can be NULL.
   @param[in] isim The time step.
   @param[in] stream The stream.
*/
void gpu_mode_screen_add(curmat &opd, const cusp &hmode, const curmat &ts, const curmat *cmd, int isim, stream_t &stream){
	if(ts){
		const long nmod=ts.Nx();
		const long icol=ts.Ny()==1?0:isim;
		curmat mode(nmod, 1, (Real*)ts()+nmod*icol, 0);
		cuspmul(opd, hmode, mode, 1, 'n', 1, stream);
	}
	if(cmd&&*cmd){
		curmat cmd2(cmd->Nx(), 1, (Real*)(*cmd)(), 0);
		cuspmul(opd, hmode, cmd2, 1, 'n', -1, stream);
	}
}
