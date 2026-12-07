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
#include "shwfs.h"

/*
   Physical optics images of the subapertures of a Shack-Hartmann WFS from the OPD.
*/
enum{
	SHWFS_INTS_WVF,     /*complex wavefront embedded for the FFT*/
	SHWFS_INTS_PSF,     /*PSF/OTF of the size of the DTF*/
	SHWFS_INTS_PISTAT,  /*PSF for pistat*/
	SHWFS_INTS_PSFOUT,  /*complex PSF for psfout*/
	SHWFS_INTS_LWVF,    /*uplink wavefront*/
	SHWFS_INTS_NWORK
};
/**
   Compute out=out*A*(B*wtb+C*wtc) elementwise.
   A, B and C are optional except that when C is present, B must be.

   @param[in,out] out Array (OTF) to be multiplied in place.
   @param[in] A Real multiplier (e.g. nominal detector transfer function). Optional.
   @param[in] B First complex multiplier (e.g. elongation transfer function). Optional.
   @param[in] wtb Weight of B. Only used when C is present.
   @param[in] C Second complex multiplier. Optional.
   @param[in] wtc Weight of C.
*/
static void apply_dtf_etf(cmat *out, const dmat *A, const cmat *B, real wtb, const cmat *C, real wtc){
	if(C){
		if(A){
			for(long i=0; i<PN(out); i++){
				P(out, i)*=P(A, i)*(P(B, i)*wtb+P(C, i)*wtc);
			}
		}else{
			for(long i=0; i<PN(out); i++){
				P(out, i)*=(P(B, i)*wtb+P(C, i)*wtc);
			}
		}
	}else if(B){
		if(A){
			for(long i=0; i<PN(out); i++){
				P(out, i)*=P(A, i)*P(B, i);
			}
		}else{
			for(long i=0; i<PN(out); i++){
				P(out, i)*=P(B, i);
			}
		}
	}else if(A){
		for(long i=0; i<PN(out); i++){
			P(out, i)*=P(A, i);
		}
	}
}
struct shwfs_ints_work_t{
	ccell *arr; /**<The work arrays (SHWFS_INTS_NWORK).*/
	shwfs_ints_work_t **sub; /**<The work space of each thread of shwfs_ints_frames().*/
	long nsub;  /**<Number of sub.*/
};
/**
   Make an empty work space for shwfs_ints(), which allocates the arrays at the first use.

   @return The work space. Free it with shwfs_ints_work_free().
*/
shwfs_ints_work_t *shwfs_ints_work_new(void){
	shwfs_ints_work_t *work=mycalloc(1, shwfs_ints_work_t);
	work->arr=ccellnew(SHWFS_INTS_NWORK, 1);
	return work;
}
/**
   Free the work space of shwfs_ints().

   @param[in] work The work space. May be NULL.
*/
void shwfs_ints_work_free(shwfs_ints_work_t *work){
	if(!work) return;
	cellfree(work->arr);
	for(long i=0; i<work->nsub; i++){
		shwfs_ints_work_free(work->sub[i]);
	}
	free(work->sub);
	free(work);
}
/**
   Get a work array, allocated at the first use or when the size changes. Its
   content is left from the previous use.
*/
static cmat *work_get(shwfs_ints_work_t *work, int iw, long nx, long ny){
	if(P(work->arr, iw)&&(NX(P(work->arr, iw))!=nx||NY(P(work->arr, iw))!=ny)){
		cfree(P(work->arr, iw));
	}
	if(!P(work->arr, iw)){
		P(work->arr, iw)=cnew(nx, ny);
	}
	return P(work->arr, iw);
}
/**
   Check the input of shwfs_ints().
*/
static void shwfs_ints_check(const shwfs_ints_cfg_t *cfg, const dcell *ints, const dcell *pistat, long isa0, long isa1){
	if(!cfg||!cfg->lenslet||!cfg->lenslet->pts||!cfg->amp||!cfg->det||!cfg->det->dtf||!cfg->opd||!cfg->wvlwts){
		error("lenslet (with pts), amp, det (with dtf), opd, and wvlwts of cfg are required.\n");
	}
	const pts_t *pts=cfg->lenslet->pts;
	const dtf_t *dtf=cfg->det->dtf;
	const long nsa=pts->nsa;
	const long npsa=pts->nxsa*pts->nxsa;
	const int nwvl=dtf[0].nwvl;
	if(PN(cfg->opd)!=nsa*npsa||PN(cfg->amp)!=nsa*npsa){
		error("opd (%ld) and amp (%ld) should have %ld points (nsa*nxsa*nxsa).\n", PN(cfg->opd), PN(cfg->amp), nsa*npsa);
	}
	if(PN(cfg->wvlwts)!=nwvl){
		error("wvlwts has %ld elements, but dtf has %d wavelengths.\n", PN(cfg->wvlwts), nwvl);
	}
	if(isa0<0||isa1>nsa||isa0>isa1){
		error("The subaperture range [%ld, %ld) is outside of [0, %ld).\n", isa0, isa1, nsa);
	}
	const int embfac=cfg->det->embfac>0?cfg->det->embfac:2;
	const real dsa=pts->nxsa*pts->dx;
	if(fabs(dtf[0].dtheta*dsa*embfac/dtf[0].wvl-1)>1e-6){
		error("dtf is made with a different embfac or subaperture size than embfac=%d and pts.\n", embfac);
	}
	if(cfg->uplink_opd&&(!cfg->uplink||PN(cfg->uplink_opd)!=cfg->uplink->loc->nloc)){
		error("uplink_opd needs uplink with the same number of points.\n");
	}
	if(cfg->etf2&&!cfg->etf){
		error("etf2 needs etf.\n");
	}
	if(cfg->etf&&(NX(cfg->etf[0].etf)!=nsa||cfg->illt>=NY(cfg->etf[0].etf))){
		error("etf is %ldx%ld, but there are %ld subapertures and illt=%d.\n",
			NX(cfg->etf[0].etf), NY(cfg->etf[0].etf), nsa, cfg->illt);
	}
	if(ints&&PN(ints)<nsa){
		error("ints has %ld cells, but there are %ld subapertures.\n", PN(ints), nsa);
	}
	if(pistat&&(NX(pistat)!=nsa||NY(pistat)!=nwvl)){
		error("pistat should be %ldx%d, but is %ldx%ld.\n", nsa, nwvl, NX(pistat), NY(pistat));
	}
}
/**
   Compute the physical optics images of subapertures isa0 to isa1-1 of a
   Shack-Hartmann WFS from the OPD and add them to ints. The wavefront of each
   subaperture is Fourier transformed to the PSF, which is convolved with the
   uplink PSF of the LLT (LGS), the elongation of the sodium layer (LGS), and
   the pixels of the detector (DTF), and sampled by the pixels.

   Different threads may call it for different subapertures, each with its own work.

   @param[in,out] ints If not NULL, the images (pixpsax*pixpsay) of each
   subaperture are accumulated. The cells should be allocated.
   @param[in,out] psfout If not NULL, the complex PSF of each subaperture and
   wavelength (nsa*nwvl) is replaced, at the size of the allocated cells.
   @param[in,out] pistat If not NULL, the PSF of each subaperture and wavelength
   (nsa*nwvl), centered by cfg->gradref or the CoG, is accumulated, without the
   uplink. The cells are allocated if NULL.
   @param[in] cfg The WFS and the OPD.
   @param[in] isa0 The first subaperture.
   @param[in] isa1 One past the last subaperture.
   @param[in,out] work The work space (from shwfs_ints_work_new()), kept to
   avoid allocating the arrays (and creating FFT plans) in each call. Each
   thread needs its own. NULL: temporary.
*/
void shwfs_ints(dcell *ints, ccell *psfout, dcell *pistat, const shwfs_ints_cfg_t *cfg,
	long isa0, long isa1, shwfs_ints_work_t *work){
	shwfs_ints_check(cfg, ints, pistat, isa0, isa1);
	const pts_t *pts=cfg->lenslet->pts;
	const dtf_t *dtf=cfg->det->dtf;
	const dmat *opd=cfg->opd;
	const dmat *lltopd=cfg->uplink_opd;
	const dmat *wvlwts=cfg->wvlwts;
	const int embfac=cfg->det->embfac>0?cfg->det->embfac:2;
	const int illt=cfg->illt;
	const int hasetf=cfg->etf!=NULL;
	const long nsa=pts->nsa;
	const int notfx=(int)dtf[0].notfx;
	const int notfy=(int)dtf[0].notfy;
	const long nopd=pts->nxsa;
	const long saoffset=nopd*nopd;
	const long nwvf=nopd*embfac;
	const int use1d=(nwvf>2*notfy?1:0)&&(!hasetf)&&(!lltopd);
	const int nwvl=dtf[0].nwvl;
	shwfs_ints_work_t *wk=work?work:shwfs_ints_work_new();
	cmat *wvf=NULL;
	cmat *psf=NULL;
	cmat *psftmp=NULL;
	cmat *lotfc=NULL;
	cmat *lwvf=NULL;
	//this coefficient normalize the complex psf so its abs2 sum to 1.
	//nopd scales the amplitude map, nwvf canceling the scaling of FFT.
	real norm_psf=sqrt(cfg->lenslet->areascale>0?cfg->lenslet->areascale:1)/(real)(nopd*nwvf);
	/*normalized pistat. notf is due to a pair of FFT on psf. */
	real norm_pistat=norm_psf*norm_psf/((real)notfx*notfy);
	/*this notfx*notfy is due to cfft2 after cwm and detector transfer function. */
	real norm_ints=cfg->siglev*norm_psf*norm_psf/((real)notfx*notfy);
	/*wvf first contains the complex wavefront, embed to get nyquist sampling.*/
	wvf=work_get(wk, SHWFS_INTS_WVF, nwvf, nwvf);
	/* psf contains the psf/otf necessary to cover the focal plane. square */
	if(nwvf!=notfx||notfx!=notfy){
		psf=work_get(wk, SHWFS_INTS_PSF, notfx, notfy);
	} else{
		psf=wvf;
	}

	cmat *fftpsfout=NULL;
	if(psfout){
		fftpsfout=work_get(wk, SHWFS_INTS_PSFOUT, NX(psf), NY(psf));
	}
	const real *gx=NULL; const real *gy=NULL;
	if(pistat){
		psftmp=work_get(wk, SHWFS_INTS_PISTAT, NX(psf), NY(psf));
		/* the gradient reference for pistat*/
		if(cfg->gradref){
			gx=P(cfg->gradref);
			gy=gx+nsa;
		}
	}
	const real *amp=P(cfg->amp);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		const real wvl=dtf[iwvl].wvl;
		const real dtheta1=(nwvf*pts->dx)/wvl;//: 1/dtheta
		/* uplink llt opd*/
		if(lltopd){
			const long nlx=cfg->uplink->pts->nxsa;
			const long nlwvf=nlx*embfac;
			/*embed opd to compute complex pupil function*/
			lwvf=work_get(wk, SHWFS_INTS_LWVF, nlwvf, nlwvf);
			czero(lwvf);
			cembed_wvf(lwvf, P(lltopd), P(cfg->uplink->amp), nlx, nlx, wvl, 0);//embed OPD into larger 2-d array
			cfft2(lwvf, -1);//turn to complex psf
			cabs2_inplace(lwvf, 1./((real)nlwvf*nlwvf));//turn to psf and scale so that it sums to 1. scaling is independent of notf
			int islotf=0;//whether lotfc contains OTF
			cmat *lotfc2=NULL;
			if(nlwvf!=nwvf){//need to embed/crop uplink OTF
				/* uplink has different aperture size than LGS subaperture, but
				the same spatial OPD and therefore OTF sampling. Crop or pad OTF toget to get
				the same PSF/OTF sampling.*/
				islotf=1;//note that lotfc contains OTF instead of PSF
				cfft2(lwvf, -1);//turn to OTF
				lotfc2=cnew(nwvf, nwvf);//make uplink PSF(OTF) same size and sampling as downlink
				ccpcorner(lotfc2, lwvf, C_FULL);//crop OTF
			}else{
				lotfc2=lwvf;
			}
			if(nwvf!=notfx||notfx!=notfy){//need to embed/crop uplink PSF to match downlink PSF size
				if(islotf){
					cfft2(lotfc2, 1);//turn back to PSF
					cscale(lotfc2, 1./((real)nwvf*nwvf));//undo scaling due to fft
					islotf=0;
				}
				if(!lotfc){
					lotfc=cnew(notfx, notfy);
				}else{
					czero(lotfc);
				}
				ccpcorner(lotfc, lotfc2, C_FULL);//clip or expand PSF.
				if(lotfc2!=lwvf) cfree(lotfc2);
			}else{
				if(lotfc&&lotfc!=lwvf) cfree(lotfc);//from the previous wavelength
				lotfc=lotfc2; lotfc2=NULL;
			}
			if(!islotf) cfft2(lotfc, -1);/*turn to otf. */
			/*lotfc has peak in lower left corner. */
		}
		int multi_nominal=(NX(dtf[iwvl].si)==nsa);
		/* nominal and si are used to sampled PSF onto detector pixels */
		const dmat *nominal=NULL;
		const dsp *si=NULL;
		if(!multi_nominal){
			/*true only if 1) no elongation, 2) no radpix */
			if(!hasetf){//the nominal is fused into the ETF.
				nominal=P(dtf[iwvl].nominal, 0);
			}
			si=P(dtf[iwvl].si, 0);
		}
		/* elongation due to uplink projection */
		const ccell *petf1=hasetf?cfg->etf[iwvl].etf:NULL;
		const ccell *petf2=cfg->etf2?cfg->etf2[iwvl].etf:NULL;
		const real etf2wt=petf2?cfg->etf2wt:0;
		const real etf1wt=petf2?1.-etf2wt:1;
		/* now big loop over subapertures */
		for(long isa=isa0; isa<isa1; isa++){
			if(multi_nominal){
				//PR: there may be a single column (e.g., pixoffx without radpix), as in gensei.
				if(!hasetf){
					nominal=PR(dtf[iwvl].nominal, isa, illt);
				}
				si=PR(dtf[iwvl].si, isa, illt);
			}
			long ioffset=isa*saoffset;
			/*embed amp/opd to complex wvf with a embedding factor of 2. */
			cembed_wvf(wvf, P(opd)+ioffset, amp+ioffset, nopd, nopd, wvl, 0);
			if(use1d){ /*use 1d fft */
				cfft2partial(wvf, notfy, -1);
			} else{
				cfft2(wvf, -1); /*use 2d fft to form PSF. */
			}
			if(psf!=wvf){/*Embed PSF into a larger array by copying the peaks (at corner) from wvf to psf */
				ccpcorner(psf, wvf, C_FULL);
			}

			/*output complex pupil function (phasor) to use in skycoverage*/
			if(psfout){
				ccp(&fftpsfout, psf);
				/*notf * notf to cancel out the effect of fft pair (one here, one later in skyc)*/
				cscale(fftpsfout, norm_psf/((real)nwvf*nwvf));
				/*peak in corner. become WVF in center.*/
				cfft2(fftpsfout, 1);
				/*output center of the complex pupil function.*/
				cembed(P(psfout, isa, iwvl), fftpsfout, 0);
			}
			cabs2_inplace(psf, 1); /* form PSF with peak in corner*/
			/* need to turn to otf to add llt contribution or output pixel intensities.*/
			cfft2(psf, -1);   /*turn to otf. peak in corner */
			if(pistat){  /*The pistat does not include uplink effect*/
				ccp(&psftmp, psf); /*copy to temporary array. peak in in corner*/
				if(gx){      /*remove tip/tilt from OTF using tilt reference. */
					ctilt(psftmp, -gx[isa]*dtheta1, -gy[isa]*dtheta1, 0);
				}
				cfft2(psftmp, 1);   /*back to psf. */
				cfftshift(psftmp); /*peak in center. */
				cabs_inplace(psftmp);/*take abs.*/
				if(!gx){           /*no gradient reference. compute using cog and shift.*/
					cshift2center(psftmp, 0.5, 0.5);
				}
				/*accumulate the real part of psf*/
				creal_to(&P(pistat, isa, iwvl), 1, psftmp, norm_pistat);
			}
			if(lltopd){            /*add uplink otf */
				ccwmc(psf, lotfc);   /*normalization done in gen of lotfc. */
			}
			/* psf contain OTF with peak in corner */
			if(ints){
				//Apply sodium profile elongation and detector pixel transfer function
				apply_dtf_etf(psf, nominal, petf1?P(petf1, isa, illt):0, etf1wt, petf2?P(petf2, isa, illt):0, etf2wt);
				//max(otf) is 1 after multiply with nominal. peak in corner
				cfft2(psf, 1);
				/*Now peak in center because nominal is pre-treated.*/
				dspmulcreal(P(P(ints, isa)), si, P(psf), P(wvlwts, iwvl)*norm_ints);
			}
		}/*isa */
	}/*iwvl */
	if(lotfc!=lwvf){//lwvf is a work array
		cfree(lotfc);
	}
	if(!work) shwfs_ints_work_free(wk);
}
/**
   Data of the threads of shwfs_ints_frames().
*/
typedef struct{
	dmat *ints;           /**<The images, pixpsax*pixpsay*nsa for each frame (column).*/
	const shwfs_ints_cfg_t *cfg;
	const dmat *opds;     /**<The OPD of each frame (column).*/
	shwfs_ints_work_t **work;/**<The work space of each thread.*/
}shwfs_ints_frames_t;
/**
   Images of the subapertures and frames of a thread partition, the index
   counting the subapertures of each frame in turn.
*/
static void *shwfs_ints_frames_do(thread_t *thread_data){
	shwfs_ints_frames_t *data=(shwfs_ints_frames_t *)thread_data->data;
	const long nsa=data->cfg->lenslet->pts->nsa;
	const long npix=(long)data->cfg->det->pixpsax*data->cfg->det->pixpsay;
	dcell *ints=dcellnew(nsa, 1);
	for(long isa=0; isa<nsa; isa++){
		P(ints, isa)=dnew_do(data->cfg->det->pixpsax, data->cfg->det->pixpsay, P(data->ints), 0);//weak reference: set below to each frame
	}
	for(long i=thread_data->start; i<thread_data->end; ){
		const long iframe=i/nsa;
		const long isa0=i-iframe*nsa;
		const long isa1=MIN(nsa, isa0+thread_data->end-i);
		for(long isa=isa0; isa<isa1; isa++){
			P(P(ints, isa))=PCOL(data->ints, iframe)+isa*npix;
		}
		shwfs_ints_cfg_t cfg=*data->cfg;
		dmat *opd=dnew_do(NX(data->opds), 1, PCOL(data->opds, iframe), 0);
		cfg.opd=opd;
		shwfs_ints(ints, NULL, NULL, &cfg, isa0, isa1, data->work[thread_data->ithread]);
		dfree(opd);
		i+=isa1-isa0;
	}
	dcellfree(ints);//weak references: the data is not freed
	return NULL;
}
/**
   Images of many frames, with the subapertures and frames shared by the
   threads (NTHREAD), and optionally with noise. For simulations driven from
   Python, where the images of a frame are too few to use the threads.

   @param[out] pints The images, pixpsax*pixpsay of each subaperture in turn
   for each frame (column), nsa*pixpsax*pixpsay x nframe. Allocated if NULL or of
   another size; the content is replaced.
   @param[in] cfg The WFS (shwfs_ints()); cfg->opd is not used.
   @param[in] opds The OPD (m) of each frame (column), nxsa*nxsa*nsa x nframe.
   @param[in,out] rstat If not NULL, the noise of the detector (shwfs_det_noise()
   with column icol) is added to the frames in turn with it.
   @param[in] icol The column of the background images of the detector for the noise.
   @param[in,out] work The work space (from shwfs_ints_work_new()), which keeps
   one for each thread. NULL: temporary.
*/
void shwfs_ints_frames(dmat **pints, const shwfs_ints_cfg_t *cfg, const dmat *opds, rand_t *rstat, int icol,
	shwfs_ints_work_t *work){
	if(!pints||!cfg||!cfg->lenslet||!cfg->lenslet->pts||!cfg->det||!opds){
		error("Invalid input: pints, cfg (with lenslet and det), and opds are required.\n");
		return;
	}
	const pts_t *pts=cfg->lenslet->pts;
	const long nsa=pts->nsa;
	const long npix=(long)cfg->det->pixpsax*cfg->det->pixpsay;
	const long nframe=NY(opds);
	if(NX(opds)!=pts->nxsa*pts->nxsa*nsa){
		error("opds has %ld rows, but there are %ld OPD points.\n", NX(opds), pts->nxsa*pts->nxsa*nsa);
	}
	if(*pints&&(NX(*pints)!=npix*nsa||NY(*pints)!=nframe)){
		dfree(*pints);
	}
	if(!*pints){
		*pints=dnew(npix*nsa, nframe);
	}else{
		dzero(*pints);
	}
	shwfs_ints_work_t *wk=work?work:shwfs_ints_work_new();
	const long nthread=MAX(1, MIN((long)NTHREAD, nframe*nsa));
	if(wk->nsub<nthread){
		wk->sub=myrealloc(wk->sub, nthread, shwfs_ints_work_t *);
		for(long i=wk->nsub; i<nthread; i++){
			wk->sub[i]=shwfs_ints_work_new();
		}
		wk->nsub=nthread;
	}
	shwfs_ints_frames_t data={*pints, cfg, opds, wk->sub};
	thread_t *tdata=thread_prep(0, nframe*nsa, nthread, shwfs_ints_frames_do, &data);
	CALL_THREAD(tdata, 1);
	free(tdata);
	if(rstat){
		dcell *ints=dcellnew(nsa, 1);
		for(long isa=0; isa<nsa; isa++){
			P(ints, isa)=dnew_do(cfg->det->pixpsax, cfg->det->pixpsay, P(*pints), 0);//weak reference
		}
		for(long iframe=0; iframe<nframe; iframe++){
			for(long isa=0; isa<nsa; isa++){
				P(P(ints, isa))=PCOL(*pints, iframe)+isa*npix;
			}
			shwfs_det_noise(ints, rstat, cfg->det, icol);
		}
		dcellfree(ints);//weak references
	}
	if(!work) shwfs_ints_work_free(wk);
}
