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
#include "../math/cumath.h"
#include "accphi.h"
#include "wfs.h"
#include "cudata.h"
#include "../aos/draw.h"
#if !USE_CPP
extern "C"
{
#endif
#include "../../maos/sim.h"
#include "../../maos/dither_utils.h"
#include "../../maos/powfs_utils.h"
#if !USE_CPP
}
#endif




/**
   Accumulate subaperture images for dither: imb+=ints, imx+=ints*cd,
   imy+=ints*sd.

   @param[in,out] imb Per subaperture accumulated images.
   @param[in,out] imx Per subaperture accumulated images weighted by cd.
   @param[in,out] imy Per subaperture accumulated images weighted by sd.
   @param[in] pints Per subaperture images.
   @param[in] cd Cosine of the dither phase times amplitude.
   @param[in] sd Sine of the dither phase times amplitude.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
dither_acc_do(Real* restrict const* imb, Real* restrict const* imx, Real* restrict const* imy,
	Real* restrict const* pints, Real cd, Real sd, int pixpsa, int nsa){
	for(int isa=bid_x(); isa<nsa; isa+=gdim_x()){
		const Real* ints=pints[isa];
		Real* restrict acc_ints=imb[isa];
		Real* restrict acc_intsx=imx[isa];
		Real* restrict acc_intsy=imy[isa];
		for(int ipix=tid_x(); ipix<pixpsa; ipix+=bdim_x()){
			acc_ints[ipix]+=ints[ipix];
			acc_intsx[ipix]+=ints[ipix]*cd;
			acc_intsy[ipix]+=ints[ipix]*sd;
		}
	}
}
/**
   Allocate accumulation arrays for dithering: imb, and imx, imy if xy is set,
   each with nsa subapertures of pixpsax*pixpsay pixels.

   @param[in] nsa Number of subapertures.
   @param[in] pixpsax Number of pixels along x per subaperture.
   @param[in] pixpsay Number of pixels along y per subaperture.
   @param[in] xy Whether to also allocate imx and imy.
*/
Dither_t::Dither_t(int nsa, int pixpsax, int pixpsay, int xy):imc(0){
	imb=curcell(nsa, 1, pixpsax, pixpsay);
	if(xy){
		imx=curcell(nsa, 1, pixpsax, pixpsay);
		imy=curcell(nsa, 1, pixpsax, pixpsay);
	}
}

/**
   Accumulate for matched filter updating. Every npll calls, the accumulated
   images are copied to dither and zeroed.

   @param[in,out] dither CPU dither data. imb, imx, imy are set every npll calls.
   @param[in] ints Subaperture images.
   @param[in] cs Cosine of the dither phase times amplitude.
   @param[in] ss Sine of the dither phase times amplitude.
   @param[in] npll Number of calls to accumulate before output.
   @param[in] stream CUDA stream.
*/
void Dither_t::acc(dither_t* dither, curcell& ints, Real cs, Real ss, int npll, cudaStream_t stream){
	const int nsa=ints.N();
	const int pixpsa=ints[0].N();
	dither_acc_do<<<nsa, MIN(pixpsa, 256), 0, stream>>>
		(imb.pm(stream), imx.pm(stream), imy.pm(stream), ints.pm(stream), cs, ss, pixpsa, nsa);
	imc++;
	if(imc%npll==0){
		//dbg("Dither::acc: output imb, imx, imy\n");
		cp2cpu(&dither->acc.imb, imb, stream);
		cp2cpu(&dither->acc.imx, imx, stream);
		cp2cpu(&dither->acc.imy, imy, stream);
		cuzero(imb);
		cuzero(imx);
		cuzero(imy);
	}
}

/**
   Accumulate for matched filter updating, only the images (no dither
   modulation). Every npll calls, imb is copied to dither and zeroed.

   @param[in,out] dither CPU dither data. imb is set every npll calls.
   @param[in] ints Subaperture images.
   @param[in] npll Number of calls to accumulate before output.
   @param[in] stream CUDA stream.
*/
void Dither_t::acc_i0(dither_t *dither, curcell &ints, int npll, cudaStream_t stream){
	curcelladd(imb, 1, ints, 1, stream);
	imc++;
	if(imc%npll==0){
		//dbg("Dither::acc: output imb, imx, imy\n");
		cp2cpu(&dither->acc.imb, imb, stream);
		cuzero(imb);
	}
}
/**
   Calculate SHWFS gradients from subaperture images in GPU with the pixel
   processing of phytype_sim (all the types are done in GPU). Gradients of
   subapertures with saa<saat are zero.

   @param[out] gradcalc Gradients.
   @param[in] ints Subaperture images.
   @param[in] cuwfs GPU WFS data.
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS type data.
   @param[in] iwfs WFS index.
   @param[in] ipowfs WFS type index.
   @param[in] bkgrnd 1: the images are noisy and contain the residual background, which the matched filter removes.
*/
static void shwfs_grad_gpu(curmat& gradcalc, const curcell& ints, Array<cuwfs_t>& cuwfs,
	const parms_t* parms, const powfs_t* powfs, int iwfs, int ipowfs, int bkgrnd){
	const int wfsind=parms->powfs[ipowfs].wfsind->p[iwfs];
	const int phytype=powfs[ipowfs].rt.phytype_sim;
	CUDA_CHECK_ERROR;
	if(cuwfs[iwfs].shwfs->grad(gradcalc, ints, phytype, parms->powfs[ipowfs].sigmatch,
		parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat, parms->powfs[ipowfs].cogthres, parms->powfs[ipowfs].cogoff,
		parms->powfs[ipowfs].saat, PR(powfs[ipowfs].saasum, wfsind), bkgrnd)){
		error("Pixel processing type %d is not supported in GPU\n", phytype);
	}
}
/**
   Ray tracing and gradient computation for WFS. \todo Expand to do gradients in GPU without transfering
   data back to CPU.

   @param[in] info Thread data. info->data is sim_t. WFS info->start to info->end are processed.
   @return Always NULL.
*/
void *gpu_wfsgrad_queue(thread_t* info){
	sim_t* simu=(sim_t*)info->data;
	const parms_t *parms=simu->parms;
	const powfs_t *powfs=simu->powfs;
	const recon_t *recon=simu->recon;
	const int CL=parms->sim.closeloop;
	const int isim=simu->wfsisim;
	for(int iwfs=info->start; iwfs<info->end; iwfs++){
		const int ipowfs=parms->wfs[iwfs].powfs;
		if(isim<parms->powfs[ipowfs].step) continue;
		gpu_set(cuglobal->wfsgpu[iwfs]);
		Array<cupowfs_t>& cupowfs=cudata->powfs;
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		/*output */
		/*The following are truly constants for this powfs */
		const int imoao=parms->powfs[ipowfs].moao;
		const int nsa=powfs[ipowfs].saloc->nloc;
		const int wfsind=parms->powfs[ipowfs].wfsind->p[iwfs];
		const int dtrat=parms->powfs[ipowfs].dtrat;
		const int save_gradgeom=parms->save.gradgeom->p[iwfs];
		const int save_opd=parms->save.wfsopd->p[iwfs];
		const int save_ints=parms->save.ints->p[iwfs];
		const int noisy=parms->powfs[ipowfs].noisy;
		/*The following depends on isim */
		const int dtrat_output=((isim+1)%dtrat==0);
		//usephy is always true with dither is set
		const int do_phy=(parms->powfs[ipowfs].usephy&&isim>=parms->powfs[ipowfs].phystep);
		const int do_pistatout=parms->powfs[ipowfs].pistatout&&isim>=parms->powfs[ipowfs].pistatstart;
		const int do_geom=!do_phy||save_gradgeom||do_pistatout;
		const Real thetax=parms->wfs[iwfs].thetax;
		const Real thetay=parms->wfs[iwfs].thetay;
		const Real misregx=parms->powfs[ipowfs].type==WFS_SH?parms->wfs[iwfs].misregx:0;
		const Real misregy=parms->powfs[ipowfs].type==WFS_SH?parms->wfs[iwfs].misregy:0;
		Real2* loc=cupowfs[ipowfs].loc();
		/*Out to host for now. \todo : keep grad in device when do reconstruction on device. */
		stream_t& stream=cuwfs[iwfs].stream;
		curmat phiout=cuwfs[iwfs].phiout;
		curmat gradacc=cuwfs[iwfs].gradacc;
		curmat gradcalc=cuwfs[iwfs].gradcalc;
		curmat gradref;
		ctoc_init(30);
		if(isim%dtrat==0){
			cuzero(cuwfs[iwfs].ints, stream);
			cuzero(cuwfs[iwfs].gradacc, stream);
		}
		const int nhs=parms->powfs[ipowfs].llt?parms->powfs[ipowfs].llt->nhs:1;//number of sublayer
		const Real dhs=parms->powfs[ipowfs].llt?parms->powfs[ipowfs].llt->dhs/nhs:0;//spacing of sublayer
		for(int ihs=0; ihs<nhs; ihs++){
			const Real hs=(nhs>1?(ihs-(nhs-1)*0.5):0)*dhs+parms->wfs[iwfs].hs;
			const Real hc=nhs>1?(parms->wfs[iwfs].hc*(1.-hs/parms->wfs[iwfs].hs)):0;//effective hc
			if(cuwfs[iwfs].opdadd){ /*copy to phiout. */
				Copy(phiout, cuwfs[iwfs].opdadd, stream);
			} else{
				cuzero(phiout, stream);
			}
			if(simu->atm&&((!parms->sim.idealwfs&&!parms->powfs[ipowfs].lo)
							||(!parms->sim.wfsalias&&parms->powfs[ipowfs].lo))){
				atm2loc(phiout, cuwfs[iwfs].loc_tel, hs, hc, thetax, thetay, 
					misregx, misregy, parms->sim.dt, isim, 1, stream);
			}
			if(!parms->powfs[ipowfs].lo&&(parms->sim.idealwfs||parms->sim.wfsalias)){
				Real alpha=parms->sim.idealwfs?1:-1;
				if(parms->sim.idealwfs==2||parms->sim.wfsalias==2){
					dmat* opd=dnew(phiout.Nx(), 1);
					add2cpu(&opd, 0, phiout, 1, stream, 0);
					wfs_ideal_atm(simu, opd, iwfs, alpha);
					cp2gpu(phiout, opd);
					dfree(opd);
				} else{
					mapcell2loc(phiout, cuwfs[iwfs].loc_dm, cudata->dmproj, 
						hs, hc, thetax, thetay, misregx, misregy, alpha, stream);
				}
			}
			if(simu->telws){
				Real tt=simu->telws->p[isim];
				Real angle=simu->winddir?simu->winddir->p[0]:0;
				curaddptt(phiout, loc, 0, tt*cosf(angle), tt*sinf(angle), stream);
			}
			if(cupowfs[ipowfs].hpetal){//random petal piston minus petal actuator (recon.petal=2)
				gpu_mode_screen_add(phiout, cupowfs[ipowfs].hpetal, cudata->petal_ts, isim, 1, stream);
				gpu_mode_screen_add(phiout, cupowfs[ipowfs].hpetal, cudata->petal_cmd, isim, -1, stream);
			}
			if(cupowfs[ipowfs].hseg){//random segment errors minus segment control
				gpu_mode_screen_add(phiout, cupowfs[ipowfs].hseg, cudata->segment_ts, isim, 1, stream);
				gpu_mode_screen_add(phiout, cupowfs[ipowfs].hseg, cudata->segment_cmd, isim, -1, stream);
			}
			if(save_opd){
				zfarr_push_scale(simu->save->wfsopdol[iwfs], isim, phiout, 1, stream);
			}
			if(CL){
				if(simu->telfocusreal){
					Real focus=-(Real)P(P(simu->telfocusreal,0),0);
					if(Z(fabs)(focus)>1e-20){
						const int nloc=cupowfs[ipowfs].loc.Nloc();
						add_focus_do<<<DIM(nloc, 256), 0, stream>>>(phiout, loc, nloc, focus, 0, 0);
					}
				}
				if(parms->powfs[ipowfs].llt){
					Real focus=(Real)wfsfocusadj(simu, iwfs);
					if(fabs(focus)>1e-20){
						const int nloc=cupowfs[ipowfs].loc.Nloc();
						add_focus_do<<<DIM(nloc, 256), 0, stream>>>(phiout, loc, nloc, focus, 0, 0);
					}
				}
				mapcell2loc(phiout, cuwfs[iwfs].loc_dm, cudata->dmreal,
					hs, hc, thetax, thetay, misregx, misregy, -1, stream);
				Real ttx=0, tty=0;
				if(simu->ttmreal){
					ttx+=simu->ttmreal->p[0];
					tty+=simu->ttmreal->p[1];
				}
				if(simu->fsmreal&&PN(simu->fsmreal, iwfs)&&!parms->powfs[ipowfs].llt){
					ttx+=simu->fsmreal->p[iwfs]->p[0];
					tty+=simu->fsmreal->p[iwfs]->p[1];
				}
				if(ttx||tty){
					curaddptt(phiout, loc, 0, -ttx, -tty, stream);
				}
			}

			if(parms->tomo.ahst_idealngs==1&&parms->powfs[ipowfs].skip){//same as CPU
				const real* cleNGSm=simu->cleNGSm->p+isim*recon->ngsmod->nmod;
				ngsmod2loc(phiout, cupowfs[ipowfs].loc(), recon->ngsmod, cleNGSm,
					parms->wfs[iwfs].thetax, parms->wfs[iwfs].thetay,
					-1, stream);
			}
			if(imoao>-1){
				mapcell2loc(phiout, cuwfs[iwfs].loc_dm, cudata->dm_wfs[iwfs], 
					INFINITY, hc, 0, 0, 0, 0, -1, stream);
			}

			if(cupowfs[ipowfs].fieldstop){
				if(parms->powfs[ipowfs].nwvl>1){
					error("Implement broadband case\n");
				}
				cu_fieldstop(phiout, cuwfs[iwfs].amp, cupowfs[ipowfs].embed[0], cupowfs[ipowfs].nembed[0],
					cupowfs[ipowfs].fieldstop.R(0,wfsind), parms->powfs[ipowfs].wvl->p[0], cuwfs[iwfs].plan_fs, stream);
			}
			if(save_opd){
				zfarr_push_scale(simu->save->wfsopd[iwfs], isim, phiout, 1, stream);
			}
			if(parms->plot.run){
				const dmat* amp=PR(powfs[ipowfs].amp, wfsind);
				draw_opdamp_gpu("Opdwfs", powfs[ipowfs].loc, phiout, stream, amp, 0,
					"WFS OPD", "x (m)", "y (m)", "WFS %2d", iwfs);
			}
			ctoc("opd");
			if(parms->powfs[ipowfs].type==WFS_PY){
				if(nhs>1) error("Please implement\n");
				CUDA_CHECK_ERROR;
				cuwfs[iwfs].pywfs->plot=parms->plot.run;
				cuwfs[iwfs].pywfs->ints(cuwfs[iwfs].ints[0], phiout, parms->wfs[iwfs].sigsim);
				ctoc("pywfs");
				CUDA_CHECK_ERROR;
			} else{
				if(do_geom){
					real ratio;
					if(do_pistatout&&(dtrat>1||nhs>1)){//compute each
						gradref=gradcalc;
						cuzero(gradcalc, stream);
						ratio=1;
					} else{
						gradref=gradacc;
						ratio=1.f/(dtrat*nhs);
					}

					if(parms->powfs[ipowfs].gtype_sim==GTYPE_Z){
						cuztilt(gradref, phiout,
							cupowfs[ipowfs].pts.Nloc(),
							cupowfs[ipowfs].pts.Dxsa(),
							cupowfs[ipowfs].pts.Nxsa(), cuwfs[iwfs].imcc,
							cupowfs[ipowfs].pts(), cuwfs[iwfs].amp, ratio, stream, &cuwfs[iwfs].ztpart);
					} else{
						cuspmul(gradref, cuwfs[iwfs].GS0, phiout, 1, 'n', ratio, stream);
					}
					if(gradacc()!=gradref()){
						Add(gradacc, (Real)1, gradref, (Real)1.f/(dtrat*nhs), stream);
					}
				}
				if(parms->powfs[ipowfs].psfout){
					zfarr_push_scale(simu->save->ztiltout[iwfs], isim, gradacc, 1, stream);
				}
				if(do_phy||parms->powfs[ipowfs].psfout||do_pistatout){/*physical optics */
					if(nhs>1) error("Please implement\n");
					CUDA_CHECK_ERROR;
					wfsints(simu, phiout, gradref, iwfs, isim);
					CUDA_CHECK_ERROR;
					ctoc("shwfs");
				}/*do phy */
			}
			if(powfs[ipowfs].lgs&&powfs[ipowfs].lgs->llt&&!do_phy&&do_geom){
				/*In geometric optics, the uplink tip/tilt shifts the spot as in
				  physical optics. Same as the CPU code in wfsgrad_iwfs(). gradacc
				  is already scaled by 1/(dtrat*nhs).*/
				dmat* lltopd=wfsgrad_lltopd(simu, iwfs, isim, hs);
				if(save_opd){
					zfarr_push(simu->save->wfslltopd[iwfs], isim, lltopd);
				}
				real ttx=0, tty=0;
				beam_tt(&ttx, &tty, powfs[ipowfs].lgs->llt, lltopd);
				const dmat* saa=PR(powfs[ipowfs].saa, wfsind);
				const real scale=1./(dtrat*nhs);
				dmat* gtt=dnew(nsa*2, 1);
				for(long isa=0; isa<nsa; isa++){
					if(P(saa, isa)<parms->powfs[ipowfs].saat) continue;//vignetted subapertures are not measured
					P(gtt, isa)=-ttx*scale;
					P(gtt, isa+nsa)=-tty*scale;
				}
				curmat cgtt;
				cp2gpu(cgtt, gtt, stream);
				Add(gradacc, (Real)1, cgtt, (Real)1, stream);
				CUDA_SYNC_STREAM;
				dfree(gtt);
			}
			if(dtrat_output && (ihs+1)==nhs){
				Real rne=0, bkgrnd=0;
				if(do_phy){
					curcell &ints=cuwfs[iwfs].ints;	/*signal level was already multiplied in ints. */
					const int totpix=(powfs[ipowfs].pywfs)?powfs[ipowfs].pywfs->cfg->nside:(ints[0].N());//PyWFs and SHWFS
					if(save_ints){
						zfarr_push_scale(simu->save->intsnf[iwfs], isim, ints, 1, stream);
					}
					if(noisy){
						if(parms->save.gradnf->p[iwfs]){
							if(parms->powfs[ipowfs].type==WFS_PY){//PWFS
								cuwfs[iwfs].pywfs->grad(gradcalc, cuwfs[iwfs].ints[0]);
							} else{
								shwfs_grad_gpu(gradcalc, cuwfs[iwfs].ints, cuwfs, parms, powfs, iwfs, ipowfs, 0);//noise free
							}
							zfarr_push_scale(simu->save->gradnf[iwfs], isim, gradcalc, 1, stream);
						}
						rne=parms->powfs[ipowfs].rne;
						bkgrnd=parms->powfs[ipowfs].bkgrnd*dtrat;
						cuwfs[iwfs].noise.ints(ints[0], nsa, totpix, bkgrnd, bkgrnd*parms->powfs[ipowfs].bkgrndc,
							cuwfs[iwfs].bkgrnd2(), cuwfs[iwfs].bkgrnd2c(), cuwfs[iwfs].qe, rne, stream);
						ctoc("noise");
						if(save_ints){
							zfarr_push_scale(simu->save->intsny[iwfs], isim, ints, 1, stream);
						}
					}
					if(parms->powfs[ipowfs].i0save){
						curcelladd(cuwfs[iwfs].intsout, 1, ints, 1, stream);
					}
					if(abs(parms->powfs[ipowfs].dither)==1
						&&isim>=dither_ogstep(&parms->powfs[ipowfs])
						&&parms->powfs[ipowfs].type==WFS_SH
						&&(parms->powfs[ipowfs].dither==-1||parms->powfs[ipowfs].phytype_sim2==PTYPE_MF)){
						int npll=parms->powfs[ipowfs].dither_pllrat;
						if(parms->powfs[ipowfs].dither==1){
							real cs=0, ss=0;
							dither_pos(&cs, &ss, simu->dither[iwfs], isim);
							cuwfs[iwfs].dither.acc(simu->dither[iwfs], ints, cs, ss, npll, stream);
						}else{//just accumulate i0
							cuwfs[iwfs].dither.acc_i0(simu->dither[iwfs], ints, npll, stream);
						}
						ctoc("dither");
					}

					if(parms->powfs[ipowfs].type==WFS_PY){
						cuwfs[iwfs].pywfs->grad(gradcalc, cuwfs[iwfs].ints[0]);
						//cuwrite(gradcalc, stream, "gradcalc"); exit(0);
					} else{
						shwfs_grad_gpu(gradcalc, cuwfs[iwfs].ints, cuwfs, parms, powfs, iwfs, ipowfs, noisy);
					}
					ctoc("grad");

				} else{//geometric
					if(noisy){
						if(parms->save.gradnf->p[iwfs]){
							zfarr_push_scale(simu->save->gradnf[iwfs], isim, gradacc, 1, stream);
						}
						if(!parms->powfs[ipowfs].usephy){//do not add noise for presimulation to physical optics
							cuwfs[iwfs].noise.grad(gradacc, cuwfs[iwfs].neasim, nsa, stream);
							ctoc("geom_noise");
						}
					}
				}
				/*Queue the copy of the output gradients to pinned memory, so
				that gpu_wfsgrad_sync() only waits for the stream once.*/
				const curmat& gradout=do_phy?gradcalc:gradacc;
				if(cuwfs[iwfs].gradhost.N()!=gradout.N()){
					cuwfs[iwfs].gradhost.init(gradout.N(), 1);
				}
				cu_d2h(cuwfs[iwfs].gradhost(), gradout(), gradout.N(), stream);
			}/*dtrat_output */
			ctoc_final("wfs %d", iwfs);
			CUDA_CHECK_ERROR;
		}//for ihs
	}//for iwfs
	return NULL;
}

/**
   Convert the output gradients copied to pinned memory by gpu_wfsgrad_queue()
   to the CPU array, after the stream is synchronized.

   @param[in,out] out CPU gradients. Allocated if NULL.
   @param[in] grad The GPU gradients that were copied, for the dimension.
   @param[in] host The copy in pinned memory.
*/
static void grad2cpu(dmat** out, const curmat& grad, const NumArray<Real, Pinned>& host){
	if(host.N()!=grad.N()){
		error("The gradients were not copied to CPU: %ld vs %ld\n", host.N(), grad.N());
	}
	if(!*out){
		*out=dnew(grad.Nx(), grad.Ny());
	} else if(PN(*out)!=grad.N()){
		error("Dimension mismatch: %ld vs %ld\n", PN(*out), grad.N());
	}
	const Real* p=host();
	for(long i=0; i<grad.N(); i++){
		P(*out, i)=p[i];
	}
}
/**
   Wait for the WFS iwfs stream to finish and, at the output step, copy
   gradients (and intensities when needed) to CPU (simu->gradcl, simu->ints).

   @param[in,out] simu Simulation data.
   @param[in] iwfs WFS index.
*/
void gpu_wfsgrad_sync(sim_t* simu, int iwfs){
	const parms_t* parms=simu->parms;
	gpu_set(cuglobal->wfsgpu[iwfs]);
	Array<cuwfs_t>& cuwfs=cuglobal->wfs;
	stream_t& stream=cuwfs[iwfs].stream;
	CUDA_SYNC_STREAM;
	const int isim=simu->wfsisim;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int dtrat=parms->powfs[ipowfs].dtrat;
	const int dtrat_output=((isim+1)%dtrat==0);
	if(dtrat_output){
		const int save_gradgeom=parms->save.gradgeom->p[iwfs];
		const int do_phy=(parms->powfs[ipowfs].usephy&&isim>=parms->powfs[ipowfs].phystep);
		if(do_phy){
			grad2cpu(&simu->gradcl->p[iwfs], cuwfs[iwfs].gradcalc, cuwfs[iwfs].gradhost);
			if(save_gradgeom){//also do geom grad during phy grad sims
				zfarr_push_scale(simu->save->gradgeom[iwfs], isim, cuwfs[iwfs].gradacc, 1, stream);
			}
			if((parms->plot.run&&draw_current("Ints", NULL))
			||(parms->powfs[ipowfs].lo && parms->recon.petal)){// && parms->powfs[ipowfs].lo){
				cp2cpu(&simu->ints->p[iwfs], cuwfs[iwfs].ints, stream);
			}
		} else{
			grad2cpu(&simu->gradcl->p[iwfs], cuwfs[iwfs].gradacc, cuwfs[iwfs].gradhost);
		}
	}
}
/**
   Save the time-averaged PSF of each subaperture (pistat) for WFS with
   pistatout set. Saved to dirskysim for sky coverage when sim.skysim is set.

   @param[in] simu Simulation data.
*/
void gpu_save_pistat(sim_t* simu){
	const parms_t* parms=simu->parms;
	const int isim=simu->wfsisim;
	for(int iwfs=0; iwfs<simu->parms->nwfs; iwfs++){
		gpu_set(cuglobal->wfsgpu[iwfs]);
		Array<cuwfs_t>& cuwfs=cuglobal->wfs;
		const int ipowfs=simu->parms->wfs[iwfs].powfs;
		stream_t& stream=cuwfs[iwfs].stream;
		if(parms->powfs[ipowfs].pistatout){
			int nstep=(isim+1-parms->powfs[ipowfs].pistatstart);
			if(nstep>0){
				curcell tmp=cuwfs[iwfs].pistatout;
				curcellscale(tmp, 1.f/(Real)nstep, stream);
				if(parms->sim.skysim){
					cuwrite(tmp, stream, "%s/pistat/pistat_seed%d_powfs%d_sa%d_x%g_y%g.bin",
						dirskysim, simu->seed, ipowfs,
						parms->powfs[ipowfs].order,
						parms->wfs[iwfs].thetax*206265,
						parms->wfs[iwfs].thetay*206265);
				} else{
					cuwrite(tmp, stream, "pistat_seed%d_wfs%d.bin", simu->seed, iwfs);
				}
				curcellscale(tmp, nstep, stream);
			}
		}

		if(parms->powfs[ipowfs].i0save){
			const int dtrat=parms->powfs[ipowfs].dtrat;
			const int nstep=(isim+1-parms->powfs[ipowfs].phystep)/dtrat;
			if(nstep>0){
				curcell tmp=cuwfs[iwfs].intsout;
				curcellscale(tmp, 1.f/(Real)nstep, stream);
				cuwrite(tmp, stream, "ints_%d_wfs%d.bin", simu->seed, iwfs);
				curcellscale(tmp, nstep, stream);
			}
		}
	}
}
