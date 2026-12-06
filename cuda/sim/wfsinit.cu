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
#include <curand_kernel.h>
#include "../math/cumath.h"
#include "accphi.h"
#include "wfs.h"
#include "cudata.h"
#if !USE_CPP
extern "C"
{
#endif
#include "../../maos/powfs_utils.h"
#if !USE_CPP
}
#endif

/**
   Copy one column of the elongation transfer function to GPU.

   @param[out] cuetf GPU ETF. Allocated as needed.
   @param[in] etf CPU ETF data.
   @param[in] icol Column (LLT) index.
*/
static void etf2gpu(cucmat& cuetf, etf_t* etf, int icol){
	cmat* etfm=ccell_col(etf->etf, icol);
	cp2gpu(cuetf, etfm);
	cfree(etfm);
}
/**
   Initialize or update etf. ETF is copied from CPU for the first WFS (or each
   WFS if there are multiple LLTs) and copied or referenced for others.

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
   @param[in] ipowfs WFS type index.
*/
void gpu_wfsgrad_update_etf(const parms_t* parms, const powfs_t* powfs, int ipowfs){
	const int* wfsgpu=cuglobal->wfsgpu();
	//TIC;tic;
	if(parms->powfs[ipowfs].usephy&&parms->powfs[ipowfs].llt){
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		const int nwvl=parms->powfs[ipowfs].nwvl;
		const int iwfs0=parms->powfs[ipowfs].wfs->p[0];
		etf_t* etfsim=powfs_etfsim(&powfs[ipowfs]);//in use (runtime or setup)
		etf_t* etfsim2=powfs[ipowfs].rt.etfsim2;
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			int iwfs=P(parms->powfs[ipowfs].wfs, jwfs);
			gpu_set(wfsgpu[iwfs]);/*Only initialize WFS in assigned GPU. */
			for(int iwvl=0; iwvl<nwvl; iwvl++){
				int skip_1=0;
				if(etfsim2){
					//etfsim is the previous etfsim2, reused by sim_update_sodium(). A newly computed etfsim cannot have
					//the address of the previous etfsim2, which is only released after etfsim is computed.
					if(etfsim&&cuwfs[iwfs].dtf[iwvl].etf[1].src==etfsim+iwvl){
						//dbg("Reuse etf2 as etf for next step for wfs %d\n", iwfs);
						skip_1=1;
						cucmat tmp=cuwfs[iwfs].dtf[iwvl].etf[0].etf;
						cuwfs[iwfs].dtf[iwvl].etf[0].etf=cuwfs[iwfs].dtf[iwvl].etf[1].etf;
						cuwfs[iwfs].dtf[iwvl].etf[1].etf=tmp;
					}
				}
				if(jwfs==0||parms->powfs[ipowfs].llt->nllt>1){
					int kwfs=parms->powfs[ipowfs].llt->nllt>1?jwfs:0;
					if(etfsim && !skip_1){
						//dbg("Copy etf from wfs %d from CPU to GPU\n", iwfs);
						etf2gpu(cuwfs[iwfs].dtf[iwvl].etf[0].etf, &etfsim[iwvl], kwfs);
					}
					if(etfsim2){
						//dbg("Copy etf2 from wfs %d from CPU to GPU\n", iwfs);
						etf2gpu(cuwfs[iwfs].dtf[iwvl].etf[1].etf, &etfsim2[iwvl], kwfs);
					}
				} else {//copy across GPU
					int iwfs2;
					for(iwfs2=iwfs0; iwfs2<iwfs; iwfs2++){
						if(wfsgpu[iwfs2]==wfsgpu[iwfs]){
							break;
						}
					}
					if(iwfs2==iwfs){
						if(etfsim&&!skip_1){
							//dbg("Copy etf from wfs %d to %d within GPU\n", iwfs0, iwfs);
							cuwfs[iwfs].dtf[iwvl].etf[0].etf.Copy(cuwfs[iwfs0].dtf[iwvl].etf[0].etf);
						}
						if(etfsim2){
							//dbg("Copy etf2 from wfs %d to %d within GPU\n", iwfs0, iwfs);
							cuwfs[iwfs].dtf[iwvl].etf[1].etf.Copy(cuwfs[iwfs0].dtf[iwvl].etf[1].etf);
						}
					}else{//reference
						if(etfsim&&!skip_1){
							//dbg("Reference etf from wfs %d to %d within GPU\n", iwfs2, iwfs);
							cuwfs[iwfs].dtf[iwvl].etf[0].etf=cuwfs[iwfs2].dtf[iwvl].etf[0].etf;
						}
						if(etfsim2){
							//dbg("Reference etf2 from wfs %d to %d within GPU\n", iwfs2, iwfs);
							cuwfs[iwfs].dtf[iwvl].etf[1].etf=cuwfs[iwfs2].dtf[iwvl].etf[1].etf;
						}
					}
				}
				cuwfs[iwfs].dtf[iwvl].etf[0].src=etfsim?etfsim+iwvl:NULL;
				cuwfs[iwfs].dtf[iwvl].etf[1].src=etfsim2?etfsim2+iwvl:NULL;
			}
		}
	}
	//toc2("gpu_wfsgrad_update_etf");
}
/**
   Initialize or update mtched filter, cogmask, and i0sum, i0sumsum

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
   @param[in] ipowfs WFS type index.
   @param[in] phytype Physical optics gradient type in use (powfs.phytype_sim at setup, powfs.rt.phytype_sim during simulation).
*/
void gpu_wfsgrad_update_ref(const parms_t* parms, const powfs_t* powfs, int ipowfs, int phytype){
	const int* wfsgpu=cuglobal->wfsgpu();
	Array<cuwfs_t>& cuwfs=cuglobal->wfs;
	const shwfs_model_t* model=powfs_model(&powfs[ipowfs]);//in use (runtime or setup)
	if(parms->powfs[ipowfs].usephy&&!model){//a model made during simulation is discarded at a new seed.
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			int iwfs=P(parms->powfs[ipowfs].wfs, jwfs);
			gpu_set(wfsgpu[iwfs]);
			cuwfs[iwfs].mtche.deinit();
			cuwfs[iwfs].cogmask.deinit();
			cuwfs[iwfs].i0sum.deinit();
			cuwfs[iwfs].i0sumsum=0;
		}
	}else if(parms->powfs[ipowfs].usephy&&model){
		dbg("powfs%d: updating matched filter in GPU\n", ipowfs);
		const int iwfs0=parms->powfs[ipowfs].wfs->p[0];
		const int nsa=powfs[ipowfs].saloc->nloc;
		const int multi=(phytype==PTYPE_MF&&NY(model->mtche)>1)
		||(phytype==PTYPE_COG&&(NY(model->cogmask)>1
			||NY(model->cogsum)>1||NY(model->i0sum)>1));
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			int iwfs=P(parms->powfs[ipowfs].wfs, jwfs);
			gpu_set(wfsgpu[iwfs]);/*Only initialize WFS in assigned GPU. */
			int iwfs2;
			for(iwfs2=iwfs0; iwfs2<iwfs; iwfs2++){
				if(wfsgpu[iwfs2]==wfsgpu[iwfs]){
					break;
				}
			}
			if(multi||iwfs2==iwfs){
				const int icol=multi?jwfs:0;
				if(phytype==PTYPE_MF){//matched filter
					dmat* mtche=dcell_col(model->mtche, icol);
					//Delete old referenced values.
					cuwfs[iwfs].mtche.deinit();
					cp2gpu(cuwfs[iwfs].mtche, mtche);
					dfree(mtche);
				}
				if(phytype==PTYPE_COG){//CoG mask. Removed if absent (restored at a new seed).
					//Delete old referenced values.
					cuwfs[iwfs].cogmask.deinit();
					if(model->cogmask){
						dmat* cogmask=dcell_col(model->cogmask, icol);
						cp2gpu(cuwfs[iwfs].cogmask, cogmask);
						dfree(cogmask);
					}
				}
				//Delete old referenced values. Removed if absent (restored at a new seed).
				cuwfs[iwfs].i0sum.deinit();
				cuwfs[iwfs].i0sumsum=0;
				if(phytype==PTYPE_COG && model->cogsum){//sum of i0 included in CoG
					cp2gpu(cuwfs[iwfs].i0sum, &PR(model->cogsum, 0, jwfs), nsa, 1);
				}else if(model->i0sum){
					cp2gpu(cuwfs[iwfs].i0sum, &PR(model->i0sum, 0, jwfs), nsa, 1);
					cuwfs[iwfs].i0sumsum=PR(model->i0sumsum, jwfs, 0);
				}
			} else{
				cuwfs[iwfs].mtche=cuwfs[iwfs2].mtche;
				cuwfs[iwfs].cogmask=cuwfs[iwfs2].cogmask;
				cuwfs[iwfs].i0sum=cuwfs[iwfs2].i0sum;
				cuwfs[iwfs].i0sumsum=cuwfs[iwfs2].i0sumsum;
			}
		}
	}
}
/**
   Initialize WFS data in GPU: per-GPU powfs geometry (loc, pts, LLT,
   embedding, field stop, etc.) and per-WFS data in the GPU assigned to
   each WFS, then update ETF and reference images.

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
*/
void gpu_wfsgrad_init(const parms_t* parms, const powfs_t* powfs){
	const int* wfsgpu=cuglobal->wfsgpu();
	cuglobal->wfs.init(parms->nwfs, 1);
	for(int im=0; im<NGPU; im++){
		gpu_set(im);
		cudata->powfs.init(parms->npowfs, 1);
		Array<cupowfs_t>& cupowfs=cudata->powfs;

		/* Setup information that are same for wfs in each powfs*/
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(parms->powfs[ipowfs].nwfs==0) continue;
			loc_t* loc=powfs[ipowfs].loc;
			cupowfs[ipowfs].loc=culoc_t(loc);
			if(powfs[ipowfs].hpetal) cupowfs[ipowfs].hpetal=cusp(powfs[ipowfs].hpetal);
			if(powfs[ipowfs].hseg) cupowfs[ipowfs].hseg=cusp(powfs[ipowfs].hseg);
			if(parms->powfs[ipowfs].type==WFS_PY){//only for pywfs
				cupowfs[ipowfs].saloc=culoc_t(powfs[ipowfs].saloc);
			}
			pts_t* pts=powfs[ipowfs].lenslet?powfs[ipowfs].lenslet->pts:NULL;
			if(pts) cupowfs[ipowfs].pts=cupts_t(pts);

			if(powfs[ipowfs].lgs&&powfs[ipowfs].lgs->llt){
				pts=powfs[ipowfs].lgs->llt->pts;
				loc=powfs[ipowfs].lgs->llt->loc;
				cupowfs[ipowfs].llt.pts=cupts_t(pts);
				cupowfs[ipowfs].llt.loc=culoc_t(loc);
			}
			/*cupowfs[ipowfs].skip=parms->powfs[ipowfs].skip; */
			locfft_t** plocfft=0;
			int nlocfft=0;
			if(powfs[ipowfs].pywfs){
				plocfft=&powfs[ipowfs].pywfs->locfft;
				nlocfft=1;
			} else if(powfs[ipowfs].lenslet&&powfs[ipowfs].lenslet->fieldstop){
				plocfft=powfs[ipowfs].lenslet->fieldstop;
				nlocfft=PN(powfs[ipowfs].amp);
			}
			if(plocfft){
				const int nwvl=parms->powfs[ipowfs].nwvl;
				cupowfs[ipowfs].embed.init(nwvl, 1);
				cupowfs[ipowfs].nembed.init(nwvl, 1);
				if((*plocfft)->fieldmask){
					cupowfs[ipowfs].fieldstop=curcell(nwvl, nlocfft);
				}
				for(int iwvl=0; iwvl<nwvl; iwvl++){
					cp2gpu(cupowfs[ipowfs].embed[iwvl], P(plocfft[0]->embed->p[iwvl]), powfs[ipowfs].loc->nloc, 1);
					cupowfs[ipowfs].nembed[iwvl]=plocfft[0]->nembed->p[iwvl];
					if(plocfft[0]->fieldmask){
						if(nwvl>1){
							error("nwvl>1 case is not supported\n");
						}
						for(int iwfs=0; iwfs<PN(powfs[ipowfs].amp); iwfs++){
							cp2gpu(cupowfs[ipowfs].fieldstop(iwvl,iwfs), plocfft[iwfs]->fieldmask->p[iwvl]);
						}
					}
				}
			}
			cp2gpu(cupowfs[ipowfs].saa, powfs[ipowfs].saa);
			if(powfs[ipowfs].det){
				cp2gpu(cupowfs[ipowfs].pixoffx, powfs[ipowfs].det->pixoffx);
				cp2gpu(cupowfs[ipowfs].pixoffy, powfs[ipowfs].det->pixoffy);
			}
			if(powfs[ipowfs].pywfs){
				powfs[ipowfs].pywfs->gpu=1;
				cupowfs[ipowfs].pywfs=powfs[ipowfs].pywfs;
				cp2gpu(cupowfs[ipowfs].pyramid, powfs[ipowfs].pywfs->pyramid);
				cp2gpu(cupowfs[ipowfs].pynominal, powfs[ipowfs].pywfs->nominal);
				cp2gpu(cupowfs[ipowfs].pyoff, powfs[ipowfs].pywfs->gradoff);
				if(powfs[ipowfs].pywfs->msaloc){
					cupowfs[ipowfs].msaloc.init(powfs[ipowfs].pywfs->msaloc->nx, 1);
					for(int i=0; i<powfs[ipowfs].pywfs->msaloc->nx;i++){
						cupowfs[ipowfs].msaloc[i]=culoc_t(powfs[ipowfs].pywfs->msaloc->p[i]);
					}
				}
			}
		}
	}

	/* setup information that maybe different for wfs in same powfs due to
	   misregistration or NCPA.*/
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		const int ipowfs=parms->wfs[iwfs].powfs;
		gpu_set(wfsgpu[iwfs]);/*Only initialize WFS in assigned GPU. */
		Array<cupowfs_t>& cupowfs=cudata->powfs;
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		cuwfs[iwfs].stream.reset();//Recreate streams in current GPU.
		cuwfs[iwfs].powfs=&cupowfs[ipowfs];
		const int nsa=powfs[ipowfs].saloc->nloc;
		const int nwvl=parms->powfs[ipowfs].nwvl;
		const int wfsind=parms->powfs[ipowfs].wfsind->p[iwfs];
		const int iwfs0=parms->powfs[ipowfs].wfs->p[0];
		const int ndm=parms->ndm;
		/*imcc for ztilt. */
		cuwfs[iwfs].loc_dm.init(ndm, 1);
		for(int idm=0; idm<ndm; idm++){
			if(powfs[ipowfs].loc_dm){
				cuwfs[iwfs].loc_dm[idm]=culoc_t(P(powfs[ipowfs].loc_dm, wfsind, idm));
			}else if(powfs[ipowfs].loc_tel){
				cuwfs[iwfs].loc_dm[idm]=culoc_t(P(powfs[ipowfs].loc_tel, wfsind));
			} else{
				cuwfs[iwfs].loc_dm[idm]=culoc_t(powfs[ipowfs].loc);
			}
		}
		if(powfs[ipowfs].loc_tel){
			cuwfs[iwfs].loc_tel=culoc_t(powfs[ipowfs].loc_tel->p[wfsind]);
		} else{
			cuwfs[iwfs].loc_tel=culoc_t(powfs[ipowfs].loc);
		}
		cuwfs[iwfs].phiout=curmat(powfs[ipowfs].loc->nloc, 1);
		if(cupowfs[ipowfs].nembed){
			DO(cufftPlan2d(&cuwfs[iwfs].plan_fs, cupowfs[ipowfs].nembed[0], cupowfs[ipowfs].nembed[0], FFT_T_C2C));
			DO(cufftSetStream(cuwfs[iwfs].plan_fs, cuwfs[iwfs].stream));
		}
		if(powfs[ipowfs].lenslet&&powfs[ipowfs].lenslet->saimcc){
			if(powfs[ipowfs].lenslet->saimcc->nx>1||wfsind==0||wfsgpu[iwfs]!=wfsgpu[iwfs0]){
				int icol=powfs[ipowfs].lenslet->saimcc->nx>1?wfsind:0;
				dmat* imcc=dcell_col(powfs[ipowfs].lenslet->saimcc->p[icol], 0);
				cp2gpu(cuwfs[iwfs].imcc, imcc);
				dfree(imcc);
			} else{
				cuwfs[iwfs].imcc=cuwfs[iwfs0].imcc;
			}
		}
		/*GS0 for gtilt. */
		if(powfs[ipowfs].lenslet&&powfs[ipowfs].lenslet->GS0){
			cuwfs[iwfs].GS0=cusp(powfs[ipowfs].lenslet->GS0->p[powfs[ipowfs].lenslet->GS0->nx>1?wfsind:0]);
		}
		/*wfs amplitude map on loc */
		cp2gpu(cuwfs[iwfs].amp, PR(powfs[ipowfs].amp, wfsind));
		if(powfs[ipowfs].neasim){//neasim is the LL' decomposition of nea
			dmat* neasim=PR(powfs[ipowfs].neasim, wfsind, 0);
			if(neasim) cp2gpu(cuwfs[iwfs].neasim, neasim);
		}
		/* * Now start physical optics setup * */
		if(parms->powfs[ipowfs].type==WFS_PY){//Pyramid WFS
			cuwfs[iwfs].pywvf=cuccell(nwvl, 1);
			for(int iwvl=0; iwvl<nwvl; iwvl++){
				cuwfs[iwfs].pywvf[iwvl]=cucmat(cupowfs[ipowfs].nembed[iwvl], cupowfs[ipowfs].nembed[iwvl]);
			}
			const int nxotf=cupowfs[ipowfs].pyramid[0].Nx();;
			const int nyotf=cupowfs[ipowfs].pyramid[0].Ny();
			cuwfs[iwfs].pyotf=cucmat(nxotf, nyotf);
			cuwfs[iwfs].pypsf=curmat(nxotf, nyotf);
			DO(cufftPlan2d(&cuwfs[iwfs].plan_py, nyotf, nxotf, FFT_T_C2C));
			cufftSetStream(cuwfs[iwfs].plan_py, cuwfs[iwfs].stream);
			cuwfs[iwfs].isum=curmat(1, 1);
		} else if(parms->powfs[ipowfs].usephy||parms->powfs[ipowfs].psfout||parms->powfs[ipowfs].pistatout){
			/*If there is llt. */
			if(powfs[ipowfs].lgs&&powfs[ipowfs].lgs->llt){
				if(powfs[ipowfs].lgs->llt->opd){
					if(powfs[ipowfs].lgs->llt->opd->nx>1||wfsind==0||wfsgpu[iwfs]!=wfsgpu[iwfs0]){
						cp2gpu(cuwfs[iwfs].lltncpa,
							powfs[ipowfs].lgs->llt->opd->p[powfs[ipowfs].lgs->llt->opd->nx>1?wfsind:0]);
					} else{
						cuwfs[iwfs].lltncpa=cuwfs[iwfs0].lltncpa;
					}
				}
				if(wfsind==0||wfsgpu[iwfs]!=wfsgpu[iwfs0]){
					cp2gpu(cuwfs[iwfs].lltimcc, powfs[ipowfs].lgs->llt->imcc->p[0]);
					cp2gpu(cuwfs[iwfs].lltamp, powfs[ipowfs].lgs->llt->amp);
				} else{
					cuwfs[iwfs].lltimcc=cuwfs[iwfs0].lltimcc;
					cuwfs[iwfs].lltamp=cuwfs[iwfs0].lltamp;
				}
			}
			/*CUFFTW is row major. */
			int nwvf=powfs[ipowfs].lenslet->pts->nxsa*parms->powfs[ipowfs].embfac;/*size of fft */
			int nwvf2[2]={nwvf, nwvf};
			const int notfx=powfs[ipowfs].det->notfx;
			const int notfy=powfs[ipowfs].det->notfy;
			int notf2[2]={notfy, notfx};
			/*limit the number of subapertures in each batch to less than 1024
			  to save memory. The speed is actually a tiny bit faster for NFIRAOS.*/
			cuwfs[iwfs].msa=(nsa>1024)?((int)ceil((Real)nsa/(Real)(nsa/800))):nsa;
			if(cufftPlanMany(&cuwfs[iwfs].plan_wvf, 2, nwvf2, NULL, 1, 0, NULL, 1, 0,
							 FFT_T_C2C, cuwfs[iwfs].msa)){
				error("CUFFT plan failed\n");
			}
			cufftSetStream(cuwfs[iwfs].plan_wvf, cuwfs[iwfs].stream);

			if(notfx==nwvf&&notfx==notfy){
				cuwfs[iwfs].plan_psf=cuwfs[iwfs].plan_wvf;
			} else{
				if(cufftPlanMany(&cuwfs[iwfs].plan_psf, 2, notf2, NULL, 1, 0, NULL, 1, 0, FFT_T_C2C, cuwfs[iwfs].msa)){
					error("CUFFT plan failed\n");
				}
				cufftSetStream(cuwfs[iwfs].plan_psf, cuwfs[iwfs].stream);
			}
			if(parms->powfs[ipowfs].llt){
				int nlwvf=powfs[ipowfs].lgs->llt->pts->nxsa*parms->powfs[ipowfs].embfac;
				int nlwvf2[2]={nlwvf, nlwvf};
				cuwfs[iwfs].lltwvf=cucmat(nlwvf, nlwvf);
				if(cufftPlanMany(&cuwfs[iwfs].lltplan_wvf, 2, nlwvf2, NULL, 1, 0, NULL, 1, 0, FFT_T_C2C, 1)){
					error("CUFFT plan failed\n");
				}
				cufftSetStream(cuwfs[iwfs].lltplan_wvf, cuwfs[iwfs].stream);
				if(nlwvf!=nwvf){
					cuwfs[iwfs].lltotfc2=cucmat(nwvf, nwvf);
					if(cufftPlanMany(&cuwfs[iwfs].lltplan_lotfc2, 2, nwvf2, NULL, 1, 0, NULL, 1, 0, FFT_T_C2C, 1)){
						error("CUFFT plan failed\n");
					}
					cufftSetStream(cuwfs[iwfs].lltplan_lotfc2, cuwfs[iwfs].stream);
				}else{
					cuwfs[iwfs].lltplan_lotfc2=cuwfs[iwfs].lltplan_wvf;
				}
				if(nwvf!=notfx||notfx!=notfy){
					cuwfs[iwfs].lltotfc=cucmat(notfx, notfy);
					if(cufftPlanMany(&cuwfs[iwfs].lltplan_lotfc, 2, notf2, NULL, 1, 0, NULL, 1, 0, FFT_T_C2C, 1)){
						error("CUFFT plan failed\n");
					}
					cufftSetStream(cuwfs[iwfs].lltplan_lotfc, cuwfs[iwfs].stream);
				}else{
					cuwfs[iwfs].lltplan_lotfc=cuwfs[iwfs].lltplan_lotfc2;
				}
			}
			/*DTF. */
			if(parms->powfs[ipowfs].usephy){
				if((parms->powfs[ipowfs].llt&&parms->powfs[ipowfs].llt->nllt>1)||wfsind==0||wfsgpu[iwfs]!=wfsgpu[iwfs0]){
					 /*Need one per wfs in this powfs, or the first wfs. */
					cuwfs[iwfs].dtf.init(nwvl, 1);
					for(int iwvl=0; iwvl<nwvl; iwvl++){
						if(!parms->powfs[ipowfs].llt){
							int icol=powfs[ipowfs].det->dtf[iwvl].nominal->ny>1?wfsind:0;
							dmat* nominal=dcell_col(powfs[ipowfs].det->dtf[iwvl].nominal, icol);
							cp2gpu(cuwfs[iwfs].dtf[iwvl].nominal, nominal);
							dfree(nominal);
						}
						//ETF moved to gpu_wfsgrad_update_etf();
					}/*for iwvl. */
					if(parms->powfs[ipowfs].llt){
						cp2gpu(cuwfs[iwfs].srot, PR(powfs[ipowfs].lgs->srot, wfsind, 0));
					}
				} else{
					cuwfs[iwfs].dtf=cuwfs[iwfs0].dtf;
					cuwfs[iwfs].srot=cuwfs[iwfs0].srot;
				}
				if(wfsind==0||wfsgpu[iwfs]!=wfsgpu[iwfs0]){
					cp2gpu(cuwfs[iwfs].qe, parms->powfs[ipowfs].qe);
				} else{
					cuwfs[iwfs].qe=cuwfs[iwfs0].qe;
				}
				//Matched filter is separated with gpu_wfsgrad_upate_mtche();
			
				if(powfs[ipowfs].det->bkgrnd2){
					if(powfs[ipowfs].det->bkgrnd2->ny>1||wfsind==0||wfsgpu[iwfs]!=wfsgpu[iwfs0]){
						int icol=(powfs[ipowfs].det->bkgrnd2->ny>1?wfsind:0);
						dmat* bkgrnd=dcell_col(powfs[ipowfs].det->bkgrnd2, icol);
						cp2gpu(cuwfs[iwfs].bkgrnd2, bkgrnd);
						dfree(bkgrnd);
					} else{
						cuwfs[iwfs].bkgrnd2=cuwfs[iwfs0].bkgrnd2;
					}
				}
				if(powfs[ipowfs].det->bkgrnd2c){
					if(powfs[ipowfs].det->bkgrnd2c->ny>1||wfsind==0||wfsgpu[iwfs]!=wfsgpu[iwfs0]){
						int icol=(powfs[ipowfs].det->bkgrnd2c->ny>1?wfsind:0);
						dmat* bkgrnd=dcell_col(powfs[ipowfs].det->bkgrnd2c, icol);
						cp2gpu(cuwfs[iwfs].bkgrnd2c, bkgrnd);
						dfree(bkgrnd);

					} else{
						cuwfs[iwfs].bkgrnd2c=cuwfs[iwfs0].bkgrnd2c;
					}
				}
				if(parms->powfs[ipowfs].dither==1){
					cuwfs[iwfs].dither=Dither_t(nsa, powfs[ipowfs].det->pixpsax, powfs[ipowfs].det->pixpsay, 1);
				} else if(parms->powfs[ipowfs].dither==-1){
					cuwfs[iwfs].dither=Dither_t(nsa, powfs[ipowfs].det->pixpsax, powfs[ipowfs].det->pixpsay, 0);
				}
			}
			const int msa=cuwfs[iwfs].msa;
			cuwfs[iwfs].wvf=cucmat(nwvf*nwvf, msa);
			if(nwvf!=notfx||notfx!=notfy){
				cuwfs[iwfs].psf=cucmat(notfx*notfy, msa);
			}
			/*if(notfx!=notf||notfy!=notf){
				cuwfs[iwfs].otf=cucmat(notfx*notfy, msa);//no longer used
			}*/
			if(parms->powfs[ipowfs].psfout){
				cuwfs[iwfs].wvfout=cuccell(nsa, nwvl, notfx/2+2, notfy/2+2);
				cuwfs[iwfs].psfout=cucmat(notfx*notfy, msa);
			}
			if(parms->powfs[ipowfs].pistatout){
				cuwfs[iwfs].psfstat=cucmat(notfx*notfy, msa);
			}
			if(powfs[ipowfs].lgs&&powfs[ipowfs].lgs->llt){
				int nlx=powfs[ipowfs].lgs->llt->pts->nxsa;
				int nlwvf=nlx*parms->powfs[ipowfs].embfac;
				cuwfs[iwfs].lltopd=curmat(nlx, nlx);
				if(parms->powfs[ipowfs].pistatout||parms->powfs[ipowfs].idealfsm){
					cuwfs[iwfs].lltg.init(2, 1);
				}
				if(nlwvf!=nwvf){
					cuwfs[iwfs].lltotfc2=cucmat(nwvf, nwvf);
				}
				if(nwvf!=notfx||notfx!=notfy){
					cuwfs[iwfs].lltotfc=cucmat(notfx, notfy);
				}
			}
		}/*if phy */
		CUDA_SYNC_DEVICE;
	}/*for iwfs */
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		gpu_wfsgrad_update_etf(parms, powfs, ipowfs);
		gpu_wfsgrad_update_ref(parms, powfs, ipowfs, parms->powfs[ipowfs].phytype_sim);
	}
	gpu_print_mem("wfs init");
}
/*
void gpu_wfs_update_amp(const parms_t* parms, powfs_t* powfs){
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		for(int wfsind=0; wfsind<parms->powfs[ipowfs].nwfs; wfsind++){
			int iwfs=P(parms->powfs[ipowfs].wfs, wfsind);
			cp2gpu(cuwfs[iwfs].amp, PR(powfs[ipowfs].amp, wfsind));
		}
	}
}*/

/**
   Initialize or zero the WFS runtime data (gradient and image accumulation,
   pistat, intsout) for a new seed.

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
*/
void gpu_wfs_init_sim(const parms_t* parms, powfs_t* powfs){
	int* wfsgpu=cuglobal->wfsgpu();
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		gpu_set(wfsgpu[iwfs]);/*Only initialize WFS in assigned GPU. */
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		int ipowfs=parms->wfs[iwfs].powfs;
		int nsa=powfs[ipowfs].saloc->nloc;
		//gradacc is used for accumulation in geom mode and for output in phy mode
		int ng=parms->powfs[ipowfs].ng;
		initzero(cuwfs[iwfs].gradacc, nsa*ng, 1);
		initzero(cuwfs[iwfs].gradcalc, nsa*ng, 1);
		if(parms->powfs[ipowfs].usephy||parms->powfs[ipowfs].dither){
			if(!cuwfs[iwfs].ints){
				if(parms->powfs[ipowfs].type==WFS_PY){//PYWFS
					cuwfs[iwfs].ints=curcell(1, 1, nsa, powfs[ipowfs].pywfs->cfg->nside);
				} else{
					cuwfs[iwfs].ints=curcell(nsa, 1, powfs[ipowfs].det->pixpsax, powfs[ipowfs].det->pixpsay);
				}
			} else{
				cuzero(cuwfs[iwfs].ints);
			}
		}
		if(parms->powfs[ipowfs].pistatout){
			if(parms->powfs[ipowfs].pistatstc){
				error("pistatstc is not supported yet.\n");
			}
			if(!cuwfs[iwfs].pistatout){
				const int notfx=powfs[ipowfs].det->notfx;/*necessary size to build detector image. */
				const int notfy=powfs[ipowfs].det->notfy;
				//wfsints accumulates notfx*notfy per subaperture, contiguously.
				cuwfs[iwfs].pistatout=curcell(nsa, parms->powfs[ipowfs].nwvl, notfx, notfy);
			} else{
				cuzero(cuwfs[iwfs].pistatout);
			}
		}
		if(parms->powfs[ipowfs].i0save){
			cuzero(cuwfs[iwfs].intsout);
		}
		CUDA_SYNC_DEVICE;
	}
}
/**
   Copy the WFS NCPA OPD (powfs.opdadd) to the GPU assigned to each WFS.

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
*/
void gpu_wfssurf2gpu(const parms_t* parms, powfs_t* powfs){
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		gpu_set(cuglobal->wfsgpu[iwfs]);
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		int ipowfs=parms->wfs[iwfs].powfs;
		int wfsind=parms->powfs[ipowfs].wfsind->p[iwfs];
		if(powfs[ipowfs].opdadd&&powfs[ipowfs].opdadd->p[wfsind]){
			cp2gpu(cuwfs[iwfs].opdadd, powfs[ipowfs].opdadd->p[wfsind]);
		}
	}
}
/**
   Initialize the random number generator state of each thread.

   @param[out] rstat Random number generator state, one per thread.
   @param[in] seed Seed.
*/
__global__ static void setup_rand(curandState* rstat, int seed){
	int id=threadIdx.x+blockIdx.x*blockDim.x;
	curand_init(seed, id, 0, &rstat[id]);
}
/**
   Seed the random number genrator in GPU for each noisy WFS.

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
   @param[in,out] rstat CPU random number generator used to draw the seed of each WFS.
*/
void gpu_wfsgrad_seeding(const parms_t* parms, const powfs_t* powfs, rand_t* rstat){
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		gpu_set(cuglobal->wfsgpu[iwfs]);
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		int seed=lrand(rstat);/*don't put this after continue. */
		int ipowfs=parms->wfs[iwfs].powfs;
		if(!parms->powfs[ipowfs].noisy) continue;
		int nsa=powfs[ipowfs].saloc->nloc;
		if(nsa<RAND_THREAD){
			cuwfs[iwfs].custatt=nsa;//number of threads
			cuwfs[iwfs].custatb=1;//number of blocks
		} else{
			cuwfs[iwfs].custatt=RAND_THREAD;
			cuwfs[iwfs].custatb=(nsa+RAND_THREAD-1)/RAND_THREAD;
		}
		if(!cuwfs[iwfs].custat){//reused for each seed
			DO(cudaMalloc(&cuwfs[iwfs].custat, (cuwfs[iwfs].custatt*cuwfs[iwfs].custatb)*sizeof(curandState)));
		}
		setup_rand<<<cuwfs[iwfs].custatb, cuwfs[iwfs].custatt>>>(cuwfs[iwfs].custat, seed);
	}
	CUDA_SYNC_DEVICE;
	gpu_print_mem("wfs seeding");
}
