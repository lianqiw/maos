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
#include "../aos/draw.h"
#if  defined(__cplusplus) && !USE_CPP
extern "C"{
#endif
#include "../../maos/utils.h"
#include "../../maos/ahst.h"
#if  defined(__cplusplus) && !USE_CPP
}
#endif
#undef TIMING
#define TIMING 0
#if !TIMING
#undef TIC
#undef tic
#undef toc
#define TIC
#define tic
#define ctoc(A)
#else
#define ctoc(A) toc2(A)
#endif
/*Inner products: those of ptt_inn() (or ngsmod_inn() for split tomography with
  more NGS modes) in cc[0-6], followed by those of mod_inn() for evl.rmax>1 in cc[7-].*/
#define PERFEVL_WFE_GPU(cc,ccb)						\
    if(!parms->evl.split || recon->ngsmod->nmod==2){			\
	evl->ptt_inn(cc, iopdevl()); \
	DO(cudaMemcpyAsync(ccb, cc, 4*sizeof(Real), D2H, stream)); \
    }else{					\
	evl->ngsmod_inn(cc, iopdevl()); \
	DO(cudaMemcpyAsync(ccb, cc, 7*sizeof(Real), D2H, stream)); \
    }\
    if(parms->evl.nmod!=3){\
	evl->mod_inn((cc)+7, iopdevl());\
	DO(cudaMemcpyAsync((ccb)+7, (cc)+7, (1+parms->evl.nmod)*sizeof(Real), D2H, stream)); \
    }

#define PERFEVL_WFE_CPU(ans, pclep, pclmp, cleNGSmp, ccb)		\
    int ans=0;										\
    if(parms->evl.split){							\
	real *pcleNGSmp=PCOL(cleNGSmp->p[ievl], isim);	\
	real coeff[6];/*convert precision*/				\
	coeff[0]=ccb[1]; coeff[1]=ccb[2];				\
	coeff[2]=ccb[3]; coeff[3]=ccb[4];				\
	coeff[4]=ccb[5]; coeff[5]=ccb[6];				\
	ans=ngsmod_dot_post(nmod==3?pclep:0, nmod==3?pclmp:0,		\
			 pcleNGSmp,ccb[0],coeff,recon->ngsmod, aper->ipcc, aper->imcc, thetax,thetay); \
    }else if(nmod==3){								\
	ans=cuglobal->perf.evl[ievl]->ptt_post(pclep, pclmp, ccb);	\
	if(ans) warning("PTT variance is negative\n");	\
    }\
    if(nmod!=3){/*as perfevl_calc_mod(): the first three from ptt_post(), the others from the modes*/\
	ans|=cuglobal->perf.evl[ievl]->ptt_post(pclep, pclmp, ccb);	\
	if(ans) warning("PTT variance is negative\n");	\
	cuevl_t::mod_post(pclep, pclmp, (ccb)+7, nmod);\
    }
/**
   Accumulate the OPD covariance and OPD mean, in GPU or in CPU.

   @param[in,out] opdcov OPD covariance in GPU, accumulated into if ingpu.
   @param[in,out] opdmean OPD mean in GPU, accumulated into if ingpu.
   @param[in] iopdevl OPD.
   @param[in,out] opdcov_cpu OPD covariance in CPU, accumulated into if not ingpu.
   @param[in,out] opdmean_cpu OPD mean in CPU, accumulated into if not ingpu.
   @param[in] ingpu Whether to accumulate in GPU.
   @param[in] do_cov Whether to accumulate the covariance.
   @param[in] do_opdmean Whether to accumulate the mean.
   @param[in] stream CUDA stream.
*/
static void save_cov_opdmean(curmat& opdcov, curmat& opdmean, curmat& iopdevl, dmat **opdcov_cpu, dmat **opdmean_cpu,
	int ingpu, int do_cov, int do_opdmean, stream_t& stream){
	if(ingpu){
		if(do_cov){
			cugemm(opdcov, (Real)1, iopdevl, iopdevl, "nt", (Real)1, stream);
		}
		if(do_opdmean){
			Add(opdmean, (Real)1., iopdevl, (Real)1., stream);
		}
	} else{//accumulate in CPU to save GPU memory.
		dmat* tmp=NULL;
		cp2cpu(&tmp, iopdevl, stream);
		if(do_cov){
			dmm(opdcov_cpu, (Real)1, tmp, tmp, "nt", 1);
		}
		if(do_opdmean){
			dadd(opdmean_cpu, (Real)1, tmp, (Real)1);
		}
		dfree(tmp);
	}

}
/**
   Add the open loop OPD (piston or piston/tip/tilt removed) of a direction to
   the open loop PSF and OPD statistics (evl.psfol).

   @param[in,out] simu Simulation data. The CPU accumulators are updated if
   gpu.psf=0.
   @param[in] ievl The evaluation direction.
   @param[in] opdcopy The open loop OPD.
   @param[in] stream Stream of the GPU of the direction.
*/
static void gpu_perfevl_ol_add(sim_t* simu, int ievl, curmat& opdcopy, stream_t& stream){
	const parms_t* parms=simu->parms;
	const int nwvl=parms->evl.nwvl;
	cuevl_t* evl=cuglobal->perf.evl[ievl];
	if(parms->evl.cov||parms->evl.opdmean){
		save_cov_opdmean(cudata->perf.opdcovol, cudata->perf.opdmeanol, opdcopy,
						&simu->evlopdcovol, &simu->evlopdmeanol,
						parms->gpu.psf, parms->evl.cov, parms->evl.opdmean, stream);
	}
	if(parms->evl.psfmean){
		evl->psf_add(cudata->perf.psfol(), opdcopy);
		if(parms->plot.run){
			int count=parms->gpu.psf?(simu->perfisim+1-parms->evl.psfisim):1;
			if(parms->evl.psfol==2){
				count*=parms->evl.npsf;//number of directions accumulated, as for saving. evl.psf is a bitmask.
			}

			for(int iwvl=0; iwvl<nwvl; iwvl++){
				char topname[64];
				mysnprintf(topname, sizeof(topname), "PSF %.2f", P(parms->evl.wvl,iwvl)*1e6);
				drawpsf_gpu(topname, cudata->perf.psfol[iwvl], count, stream,
					parms->plot.psf!=2?1:0, parms->plot.psfmin, "Science Open Loop PSF",
					"x", "y", "OL%2d", ievl);
			}
		}
		if(!parms->gpu.psf){ //need to move psf from GPU to CPU for accumulation.
			for(int iwvl=0; iwvl<nwvl; iwvl++){
				add2cpu(&simu->evlpsfolmean->p[iwvl], 1, cudata->perf.psfol[iwvl], 1, stream);
				cuzero(cudata->perf.psfol[iwvl]); //do not accumulate in gpu.
			} 
		}
	}
}
/**
   With evl.psfol=2, add the open loop OPD of each direction, saved by
   gpu_perfevl_queue(), to the open loop PSF and OPD statistics in the order of
   the directions, after all directions are done. The directions are queued by
   several threads, so adding them as they are queued would make the result
   depend on the order of the threads.

   @param[in,out] simu Simulation data.
*/
void gpu_perfevl_ol(sim_t* simu){
	const parms_t* parms=simu->parms;
	if(parms->evl.psfol!=2||!(parms->evl.psfmean||parms->evl.cov||parms->evl.opdmean)
		||simu->perfisim<parms->evl.psfisim) return;
	for(int ievl=0; ievl<parms->evl.nevl; ievl++){
		if(!parms->evl.psf->p[ievl]) continue;
		gpu_set(cuglobal->evlgpu[ievl]);
		gpu_perfevl_ol_add(simu, ievl, cuglobal->perf.opdol[ievl], cudata->perf_stream);
	}
	for(int im=0; im<NGPU; im++){//done before saving, which uses another stream
		gpu_set(im);
		cudaStream_t stream=cudata->perf_stream;
		CUDA_SYNC_STREAM;
	}
}
/**
   Performance evaluation. Designed to replace perfevl_ievl in maos/perfevl.c
   Queues the ray tracing, wavefront error and PSF computation for directions
   info->start to info->end without waiting for the results. Used with thread_t.

   @param[in] info Thread data. info->data is sim_t, whose results are updated.
   @return Always NULL.
*/
void* gpu_perfevl_queue(thread_t* info){
	TIC;tic;
	sim_t* simu=(sim_t*)info->data;
	const parms_t* parms=simu->parms;
	const aper_t* aper=simu->aper;
	const recon_t* recon=simu->recon;
	const int isim=simu->perfisim;
	const int imoao=parms->evl.moao;
	const int nwvl=parms->evl.nwvl;
	for(int ievl=info->start; ievl<info->end; ievl++){
		gpu_set(cuglobal->evlgpu[ievl]);
		cuevl_t* evl=cuglobal->perf.evl[ievl];
		const int nloc=evl->Nloc();
		culoc_t& locs=evl->Loc();
		//info("thread %ld gpu %d ievl %d start\n", thread_id(), cudata->igpu, ievl);
		const int do_psf_cov=(parms->evl.psfmean||parms->evl.psfhist||parms->evl.cov||parms->evl.opdmean)
			&&isim>=parms->evl.psfisim&&parms->evl.psf->p[ievl]!=0;
		const int save_evlopd=parms->save.evlopd>0&&((isim+1)%parms->save.evlopd)==0;
		const real thetax=parms->evl.thetax->p[ievl];
		const real thetay=parms->evl.thetay->p[ievl];

		stream_t& stream=cudata->perf_stream;
		curmat& iopdevl=cuglobal->perf.opd[ievl];
		// iopdevl must be in device memory. 6 times slower if in host memory.
		if(cuglobal->perf.surf&&cuglobal->perf.surf[ievl]){
			Copy(iopdevl, cuglobal->perf.surf[ievl], stream);
		} else{
			iopdevl.Zero(stream);
		}
		if(parms->sim.idealevl){
			mapcell2loc(iopdevl(), cudata->perf.locs_dm[ievl], cudata->dmproj, 
				parms->evl.hs->p[ievl], 0, thetax, thetay, 0, 0, 1, stream);
		} else if(simu->atm&&!parms->sim.wfsalias){
			atm2loc(iopdevl(), locs, parms->evl.hs->p[ievl], 0, thetax, thetay,
				0, 0, parms->sim.dt, isim, 1, stream);
		}
		if(simu->telws){//Wind shake
			Real tt=simu->telws->p[isim];
			Real angle=simu->winddir?simu->winddir->p[0]:0;
			curaddptt(iopdevl, locs(), 0, tt*cosf(angle), tt*sinf(angle), stream);
		}
		if(cudata->perf.hpetal){//random petal piston
			gpu_mode_screen_add(iopdevl, cudata->perf.hpetal, cudata->petal_ts, isim, 1, stream);
		}
		if(cudata->perf.hseg){//random segment errors
			gpu_mode_screen_add(iopdevl, cudata->perf.hseg, cudata->segment_ts, isim, 1, stream);
		}
		if(save_evlopd && simu->save->evlopdol){
			zfarr_push_scale(simu->save->evlopdol[ievl], isim, iopdevl, 1, stream);
		}
		if(parms->plot.run){
			draw_opdamp_gpu("Evlol", aper->locs, iopdevl, stream, aper->amp1, 0,
				"Science Open Loop OPD", "x (m)", "y (m)", "OL %d", ievl);
		}
		PERFEVL_WFE_GPU(cuglobal->perf.cc_ol[ievl](), cuglobal->perf.ccb_ol[ievl]);
		if((parms->evl.psfmean||parms->evl.cov||parms->evl.opdmean)
			&&isim>=parms->evl.psfisim
			&&((parms->evl.psfol==1&&ievl==parms->evl.indoa)
				||(parms->evl.psfol==2&&parms->evl.psf->p[ievl]))){
			  //calculate Openloop PSF. we also test psfisim to synchronize with psfcl.
			curmat opdcopy;
			evl->ptt_coeff(cuglobal->perf.coeff[ievl](), cuglobal->perf.cc_ol[ievl]());
			Copy(opdcopy, iopdevl, stream);
			if(parms->evl.pttr->p[ievl]){//remove piston/tip/tilt
				curaddptt(opdcopy, locs(), cuglobal->perf.coeff[ievl](), -1, -1, -1, stream);
				warning_once("Removing piston/tip/tilt from OPD.\n");
			} else{//remove piston only
				curaddptt(opdcopy, locs(), cuglobal->perf.coeff[ievl](), -1, 0, 0, stream);
			}
			if(parms->evl.psfol==2){//added in the order of the directions by gpu_perfevl_ol()
				Copy(cuglobal->perf.opdol[ievl], opdcopy, stream);
			} else{
				gpu_perfevl_ol_add(simu, ievl, opdcopy, stream);
			}
		}
		if(parms->sim.evlol) continue;
		if(cudata->perf.hpetal){//petal actuator (recon.petal=2)
			gpu_mode_screen_add(iopdevl, cudata->perf.hpetal, cudata->petal_cmd, isim, -1, stream);
		}
		if(cudata->perf.hseg){//segment control
			gpu_mode_screen_add(iopdevl, cudata->perf.hseg, cudata->segment_cmd, isim, -1, stream);
		}
		if(simu->telfocusreal){
			Real focus=-(Real)P(P(simu->telfocusreal,0),0);
			add_focus_do<<<DIM(nloc, 256), 0, stream>>>(iopdevl, locs(), nloc, focus, 0, 0);
		}
		if(parms->evl.tomo){
			if(parms->tomo.square){
				mapcell2loc(iopdevl(), locs, cudata->opdr, 
					parms->evl.hs->p[ievl], 0, thetax, thetay,
					0, 0, -1, stream);
			}else{
				TO_IMPLEMENT;
			}
		} else{
			mapcell2loc(iopdevl(), cudata->perf.locs_dm[ievl], cudata->dmreal, 
				parms->evl.hs->p[ievl], 0, thetax, thetay,
				0, 0, -1, stream);
			if(simu->ttmreal){
				curaddptt(iopdevl, locs(), 0, -simu->ttmreal->p[0], -simu->ttmreal->p[1], stream);
			}
			if(imoao!=-1){
				mapcell2loc(iopdevl(), locs, cudata->dm_evl[ievl], 
					INFINITY, 0, 0, 0, 0, 0, -1, stream);
			}
		}
		if(save_evlopd){
			zfarr_push_scale(simu->save->evlopdcl[ievl], isim, iopdevl, 1, stream);
		}

		if(parms->plot.run){
			draw_opdamp_gpu("Evlcl", aper->locs, iopdevl, stream, aper->amp1, 0,
				"Science Closed loop OPD", "x (m)", "y (m)", "CL %d", ievl);
		}
		PERFEVL_WFE_GPU(cuglobal->perf.cc_cl[ievl](), cuglobal->perf.ccb_cl[ievl]);
		if(do_psf_cov&&(parms->evl.psf->p[ievl]&1)){//also do normal psf
			evl->ptt_coeff(cuglobal->perf.coeff[ievl](), cuglobal->perf.cc_cl[ievl]());
			if(parms->evl.pttr->p[ievl]){
				curaddptt(iopdevl, locs(), cuglobal->perf.coeff[ievl], -1, -1, -1, stream);
			} else{
				curaddptt(iopdevl, locs(), cuglobal->perf.coeff[ievl], -1, 0, 0, stream);
			}
			if(parms->evl.cov || parms->evl.opdmean){
				save_cov_opdmean(cuglobal->perf.opdcov[ievl], cuglobal->perf.opdmean[ievl], iopdevl,
								&simu->evlopdcov->p[ievl], &simu->evlopdmean->p[ievl],
								parms->gpu.psf, parms->evl.cov, parms->evl.opdmean, stream);
			}//opdcov
			if(parms->evl.psfhist||parms->evl.psfmean){
				if(parms->evl.psfhist){
					//Compute complex.
					cuccell psfs(nwvl, 1);
					evl->psf(psfs, iopdevl);
					zfarr_push_scale(simu->save->evlpsfhist[ievl], isim, psfs, 1, stream);
					if(parms->evl.psfmean){
						for(int iwvl=0; iwvl<nwvl; iwvl++){
							curaddcabs2(cuglobal->perf.psfcl[iwvl+nwvl*ievl], 1,
								psfs[iwvl], 1, stream);
						}
					}
				} else if(parms->evl.psfmean){
					evl->psf_add(cuglobal->perf.psfcl+nwvl*ievl, iopdevl);
				}
				if(parms->plot.run){
					int count=parms->gpu.psf?(simu->perfisim+1-parms->evl.psfisim):1;
					for(int iwvl=0; iwvl<nwvl; iwvl++){
						char topname[64];
						mysnprintf(topname, sizeof(topname), "PSF %.2f", P(parms->evl.wvl,iwvl)*1e6);
						drawpsf_gpu(topname, cuglobal->perf.psfcl[iwvl+nwvl*ievl], count, stream,
							parms->plot.psf!=2?1:0, parms->plot.psfmin, "Science Closed Loop PSF",
							"x", "y", "CL%2d", ievl);
					}
				}
				if(!parms->gpu.psf){
					for(int iwvl=0; iwvl<nwvl; iwvl++){
						add2cpu(&simu->evlpsfmean->p[iwvl+ievl*nwvl], 1, cuglobal->perf.psfcl[iwvl+ievl*nwvl], 1, stream);
						cuzero(cuglobal->perf.psfcl[iwvl+ievl*nwvl]);
					}
				}
			}
		}
		//info("thread %ld gpu %d ievl %d queued\n", thread_id(), cudata->igpu, ievl);
		ctoc("queued");
	}//for ievl
	return NULL;
}
/**
   Wait for the GPU performance evaluation queued by gpu_perfevl_queue for
   directions info->start to info->end, then copy results to CPU and compute
   wavefront error (olep, clep, etc.) for the current step. Used with thread_t.

   @param[in] info Thread data. info->data is sim_t, whose results are updated.
   @return Always NULL.
*/
void* gpu_perfevl_sync(thread_t* info){
	TIC;tic;
	sim_t* simu=(sim_t*)info->data;
	const parms_t* parms=simu->parms;
	const int isim=simu->perfisim;
	const aper_t* aper=simu->aper;
	const recon_t* recon=simu->recon;
	const int nmod=parms->evl.nmod;
	for(int ievl=info->start; ievl<info->end; ievl++){
		gpu_set(cuglobal->evlgpu[ievl]);
		cudaStream_t stream=cudata->perf_stream;
		const real thetax=parms->evl.thetax->p[ievl];
		const real thetay=parms->evl.thetay->p[ievl];
		/*Setup pointers for easy usage */
		real* polmp=PCOL(simu->olmp->p[ievl], isim);
		real* pclmp=PCOL(simu->clmp->p[ievl], isim);
		real* polep=PCOL(simu->olep->p[ievl], isim);
		real* pclep=PCOL(simu->clep->p[ievl], isim);
		for(int iredo=0; ; iredo++){
			CUDA_SYNC_STREAM;
			PERFEVL_WFE_CPU(ans1, polep, polmp, simu->oleNGSmp, cuglobal->perf.ccb_ol[ievl]);
			PERFEVL_WFE_CPU(ans2, pclep, pclmp, simu->cleNGSmp, cuglobal->perf.ccb_cl[ievl]);
			if(!ans1&&!ans2) break;
			if(iredo>2){
				error("Step %5d: Perfevl fails, quit after %d redos\n", isim, iredo);
			}else{
				warning("Step %5d: Perfevl fails, redo\n", isim);
			}
			//redo this direction only
			thread_t info2=*info;
			info2.start=ievl;
			info2.end=ievl+1;
			gpu_perfevl_queue(&info2);
		}
		//info("thread %ld gpu %d ievl %d end\n", thread_id(), cudata->igpu, ievl);
	}//for ievl
	ctoc("gpu_perfevl_sync");
	return NULL;
}

/**
   Compute the PSF or OPDCOV for NGS mode removed opd.

   @param[in,out] simu Simulation data. Results are accumulated or saved.
   @param[in] cleNGSm NGS mode vector to remove.
*/
void gpu_perfevl_ngsr(sim_t* simu, real* cleNGSm){
	const parms_t* parms=simu->parms;
	const aper_t* aper=simu->aper;
	const int nwvl=parms->evl.nwvl;
OMP_TASK_FOR(4)	
	for(int ievl=0; ievl<parms->evl.nevl; ievl++){
		if((parms->evl.psf->p[ievl] &2)){
			//warning_once("Compare with CPU code to verify accuracy. Need to verify focus mode\n");
			gpu_set(cuglobal->evlgpu[ievl]);
			cuevl_t* evl=cuglobal->perf.evl[ievl];
			culoc_t& locs=evl->Loc();
			curmat& iopdevl=cuglobal->perf.opd[ievl];
			stream_t& stream=cudata->perf_stream;
			ngsmod2loc(iopdevl, locs(), simu->recon->ngsmod, cleNGSm,
				parms->evl.thetax->p[ievl], parms->evl.thetay->p[ievl],
				-1, stream);
			if(parms->plot.run){
				draw_opdamp_gpu("Evlcl", aper->locs, iopdevl, stream, aper->amp1, 0,
					"Science Closed loop OPD", "x (m)", "y (m)", "ngsr %d", ievl);
			}
			if(parms->evl.pttr->p[ievl]){
				evl->ptt_inn(cuglobal->perf.cc_cl[ievl](), iopdevl());
				DO(cudaMemcpyAsync(cuglobal->perf.ccb_cl[ievl], cuglobal->perf.cc_cl[ievl](),
					4*sizeof(Real), D2H, stream));
				CUDA_SYNC_STREAM;
				real ptt[3]={0,0,0};
				evl->ptt_post(NULL, ptt, cuglobal->perf.ccb_cl[ievl]);
				curaddptt(iopdevl, locs(), -ptt[0], -ptt[1], -ptt[2], stream);
			}
			if(parms->evl.cov || parms->evl.opdmean){
				save_cov_opdmean(cuglobal->perf.opdcov_ngsr[ievl], cuglobal->perf.opdmean_ngsr[ievl], iopdevl,
								&simu->evlopdcov_ngsr->p[ievl], &simu->evlopdmean_ngsr->p[ievl],
								parms->gpu.psf, parms->evl.cov, parms->evl.opdmean, stream);
			}/*opdcov */
			if(parms->evl.psfhist||parms->evl.psfmean){
				if(parms->evl.psfhist){
					/*Compute complex. */
					cuccell psfs(nwvl, 1);
					evl->psf(psfs, iopdevl);
					zfarr_push_scale(simu->save->evlpsfhist_ngsr[ievl], simu->perfisim, psfs, 1, stream);
					if(parms->evl.psfmean){
						for(int iwvl=0; iwvl<nwvl; iwvl++){
							curaddcabs2(cuglobal->perf.psfcl_ngsr[iwvl+nwvl*ievl], 1,
								psfs[iwvl], 1, stream);
						}
					}
				} else if(parms->evl.psfmean){
					evl->psf_add(cuglobal->perf.psfcl_ngsr+nwvl*ievl, iopdevl);
				}
				if(parms->plot.run){
					int count=parms->gpu.psf?(simu->perfisim+1-parms->evl.psfisim):1;
					for(int iwvl=0; iwvl<nwvl; iwvl++){
						char topname[64];
						mysnprintf(topname, sizeof(topname), "PSF %.2f", P(parms->evl.wvl,iwvl)*1e6);
						drawpsf_gpu(topname, cuglobal->perf.psfcl_ngsr[iwvl+nwvl*ievl], count, stream,
							parms->plot.psf!=2?1:0, parms->plot.psfmin, "Science Closed Loop PSF",
							"x", "y", "NGSR %2d", ievl);
					}
				}
				if(!parms->gpu.psf){
					for(int iwvl=0; iwvl<nwvl; iwvl++){
						add2cpu(&simu->evlpsfmean_ngsr->p[iwvl+ievl*nwvl], 1, cuglobal->perf.psfcl_ngsr[iwvl+ievl*nwvl], 1, stream);
						cuzero(cuglobal->perf.psfcl_ngsr[iwvl+ievl*nwvl]);
					}
				}
			}
			CUDA_SYNC_STREAM;
		}
	}
}
/**
   Save time-averaged PSFs (and OPD mean/covariance) accumulated in GPU when
   the save step is reached. Results are scaled by the number of accumulated steps.

   @param[in] simu Simulation data.
*/
void gpu_perfevl_save(sim_t* simu){
	const parms_t* parms=simu->parms;
	if(!parms->evl.nevl) return;
	const int isim=simu->perfisim;
	if(parms->evl.psfmean&&CHECK_SAVE(parms->evl.psfisim, parms->sim.end, isim, parms->evl.psfmean)){
		info("Step %d: Output PSF\n", isim);
		const int nwvl=parms->evl.nwvl;
		int nacc=(simu->perfisim+1-parms->evl.psfisim);//total accumulated.
		const real scale=1./(real)nacc;
		if(cudata->perf.psfol){
			const real scaleol=(parms->evl.psfol==2)?(scale/parms->evl.npsf):(scale);
			/*copy the PSF accumulated in all the GPUs to CPU.*/
			dcell* temp=NULL;
			for(int im=0; im<NGPU; im++){
				gpu_set(im);
				add2cpu(&temp, 1, cudata->perf.psfol, scaleol, 0);
			}
			for(int iwvl=0; iwvl<nwvl; iwvl++){
				if(!temp||!temp->p[iwvl]) continue;
				free(temp->p[iwvl]->keywords);
				temp->p[iwvl]->keywords=evl_keywords(simu->parms, simu->aper, -1, iwvl, isim);
				evl_psf_push(simu->save->evlpsfolmean, isim*nwvl+iwvl, temp->p[iwvl],
					parms->evl.psfcrop, P(simu->aper->psftot, iwvl), &P(simu->aper->psfolcrop, iwvl), evl_psf_strehl(simu, -1, iwvl));
			}
			dcellfree(temp);
		}
		if(cuglobal->perf.psfcl){
			for(int ievl=0; ievl<parms->evl.nevl; ievl++){
				if(!(parms->evl.psf->p[ievl]&1)) continue;
				gpu_set(cuglobal->evlgpu[ievl]);
				cudaStream_t stream=cudata->perf_stream;
				for(int iwvl=0; iwvl<nwvl; iwvl++){
					curmat& pp=cuglobal->perf.psfcl[iwvl+nwvl*ievl];
					if(1){//update keywords for the exposure time
						char *tmp=evl_keywords(simu->parms, simu->aper, ievl, iwvl, isim);
						pp.keywords=tmp;
						free(tmp);
					}
					dmat* tmp=NULL;
					add2cpu(&tmp, 0, pp, scale, stream);
					evl_psf_push(simu->save->evlpsfmean[ievl], isim*nwvl+iwvl, tmp,
						parms->evl.psfcrop, P(simu->aper->psftot, iwvl), &P(simu->aper->psfcrop, iwvl, ievl), evl_psf_strehl(simu, ievl, iwvl));
					dfree(tmp);
				}
			}
		}
		if(cuglobal->perf.psfcl_ngsr){
			for(int ievl=0; ievl<parms->evl.nevl; ievl++){
				if(!(parms->evl.psf->p[ievl]&2)) continue;
				gpu_set(cuglobal->evlgpu[ievl]);
				cudaStream_t stream=cudata->perf_stream;
				for(int iwvl=0; iwvl<nwvl; iwvl++){
					curmat& pp=cuglobal->perf.psfcl_ngsr[iwvl+nwvl*ievl];
					if(1){//update keywords for the exposure time
						char *tmp=evl_keywords(simu->parms, simu->aper, ievl, iwvl, isim);
						pp.keywords=tmp;
						free(tmp);
					}
					dmat* tmp=NULL;
					add2cpu(&tmp, 0, pp, scale, stream);
					evl_psf_push(simu->save->evlpsfmean_ngsr[ievl], isim*nwvl+iwvl, tmp,
						parms->evl.psfcrop, P(simu->aper->psftot, iwvl), &P(simu->aper->psfcrop, iwvl, ievl), NULL);
					dfree(tmp);
				}
			}
		}
	}
	//notice that evl.cov always enables evl.opdmean
	if(parms->evl.opdmean&&CHECK_SAVE(parms->evl.psfisim, parms->sim.end, isim, parms->evl.opdmean)){
		info("Step %d: Output opdcov\n", isim);
		int nacc=(simu->perfisim+1-parms->evl.psfisim);//total accumulated.
		const real scale=1./(real)nacc;
		for(int ievl=0; ievl<parms->evl.nevl&&!parms->sim.evlol; ievl++){//closed loop ones are not allocated with evlol
			if(!parms->evl.psf->p[ievl]) continue;
			gpu_set(cuglobal->evlgpu[ievl]);
			cudaStream_t stream=cudata->perf_stream;
			if((parms->evl.psf->p[ievl]&1)){
				if(parms->evl.cov){
					curmat& pp=cuglobal->perf.opdcov[ievl];
					zfarr_push_scale(simu->save->evlopdcov[ievl], isim, pp, scale, stream);
				}
				{
					curmat& pp=cuglobal->perf.opdmean[ievl];
					zfarr_push_scale(simu->save->evlopdmean[ievl], isim, pp, scale, stream);
				}
			}
			if((parms->evl.psf->p[ievl]&2)){
				if(parms->evl.cov){
					curmat& pp=cuglobal->perf.opdcov_ngsr[ievl];
					zfarr_push_scale(simu->save->evlopdcov_ngsr[ievl], isim, pp, scale, stream);
				}
				{
					curmat& pp=cuglobal->perf.opdmean_ngsr[ievl];
					zfarr_push_scale(simu->save->evlopdmean_ngsr[ievl], isim, pp, scale, stream);
				}
			}
		}
		if(parms->evl.psfol){
			const real scaleol=(parms->evl.psfol==2)?(scale/parms->evl.npsf):(scale);
			if(parms->evl.cov){
				X(mat)* temp=NULL;
				X(mat)* temp2=NULL;
				for(int im=0; im<NGPU; im++){
					gpu_set(im);
					cp2cpu(&temp2, cudata->perf.opdcovol, 0);
					cudaStreamSynchronize(0);
					X(add)(&temp, 1, temp2, scaleol);
				}
				zfarr_push(simu->save->evlopdcovol, isim, temp);
				X(free)(temp);
				X(free)(temp2);
			}
			{
				X(mat)* temp=NULL;
				X(mat)* temp2=NULL;
				for(int im=0; im<NGPU; im++){
					gpu_set(im);
					cp2cpu(&temp2, cudata->perf.opdmeanol, 0);
					cudaStreamSynchronize(0);
					X(add)(&temp, 1, temp2, scaleol);
				}
				zfarr_push(simu->save->evlopdmeanol, isim, temp);
				X(free)(temp);
				X(free)(temp2);
			}
		}
	}
}
