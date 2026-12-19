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
#include "sodium_fit.h"
#include "gensei.h"
#include "mtch.h"

struct sodium_fit_cache_t{
	dccell *i0m;  /**<Model image of each altitude bin (nh), each nsa*ni0.*/
	dcell *i0mv;  /**<1*nh. i0m of each altitude bin as a vector (references i0m).*/
	dcell *grad;  /**<Gradients the model images are made with (ni0).*/
	dmat *h;      /**<Altitude of the bins, to check that the cache matches the configuration.*/
};
/**
   Make an empty cache for sodium_fit(), which fills it at the first call.

   @return The cache. Free it with sodium_fit_cache_free().
*/
sodium_fit_cache_t *sodium_fit_cache_new(void){
	return mycalloc(1, sodium_fit_cache_t);
}
/**
   Free the data kept by sodium_fit().

   @param[in] cache The cache. May be NULL.
*/
void sodium_fit_cache_free(sodium_fit_cache_t *cache){
	if(!cache) return;
	cellfree(cache->i0m);
	cellfree(cache->i0mv);
	cellfree(cache->grad);
	dfree(cache->h);
	free(cache);
}
/**
   Check that the required fields of cfg are set and are consistent with the images.
*/
static void sodium_fit_check(const sodium_fit_cfg_t *cfg, const dcell *i0in){
	if(!cfg||!cfg->sepsf||!cfg->dtf||!cfg->saloc||!cfg->srot||!cfg->srsa||!cfg->siglev||!cfg->wvlwts){
		error("sepsf, dtf, saloc, srot, srsa, siglev, and wvlwts of cfg are required.\n");
	}
	if(!i0in||NX(i0in)!=cfg->saloc->nloc){
		error("i0in should have %ld rows (subapertures), but has %ld.\n", cfg->saloc->nloc, i0in?NX(i0in):0);
	}
	if(cfg->gradoff&&(PN(cfg->gradoff)!=NY(i0in)||PN(P(cfg->gradoff, 0))!=2*NX(i0in))){
		error("gradoff should have %ld vectors of %ld gradients.\n", NY(i0in), 2*NX(i0in));
	}
	if(cfg->hs<=0||!isfinite(cfg->hs)){
		error("hs=%g should be positive and finite.\n", cfg->hs);
	}
}
/**
   Copy the images to a vector, one image after another, as dcellmm() multiplies a
   cell array of vectors with a cell array of matrices.
*/
static dmat *sodium_fit_vec(const dcell *i0){
	if(i0->m) return dref(i0->m);
	long n=0;
	for(long i=0; i<PN(i0); i++){
		n+=PN(P(i0, i));
	}
	dmat *out=dnew(n, 1);
	long off=0;
	for(long i=0; i<PN(i0); i++){
		memcpy(P(out)+off, P(P(i0, i)), PN(P(i0, i))*sizeof(real));
		off+=PN(P(i0, i));
	}
	return out;
}

/**
   Least squares solution of A*x=b from the SVD of A (A=U*S*V'), which does not
   square the condition number of A as the normal equations (A'*A)x=A'*b do;
   the fit of nearby sodium layers fails with them in single precision. The
   singular values are dropped as dsvd_pow_thres() drops the eigenvalues of
   A'*A (s^2): those below thres1 times the largest, or thres2 times the
   previous one, together with all smaller ones.

   @param[in] A The matrix (model images, one column per layer).
   @param[in] b The vector (measured images).
   @param[in] thres1 Threshold relative to the largest eigenvalue of A'*A.
   @param[in] thres2 Threshold relative to the previous eigenvalue of A'*A.
   @return Newly allocated solution x; the caller frees it.
*/
static dmat *sodium_fit_lsq(const dmat *A, const dmat *b, real thres1, real thres2){
	dmat *U=NULL, *S=NULL, *VT=NULL;
	dsvd(&U, &S, &VT, A);
	dmat *Utb=NULL;
	dmm(&Utb, 0, U, b, "tn", 1);
	const real maxeig=P(S, 0)*P(S, 0);
	const real thres10=fabs(thres1)*maxeig;
	real thres20=thres2*maxeig;
	for(long i=0; i<PN(S); i++){
		const real eig=P(S, i)*P(S, i);
		if((!thres1||eig>thres10)&&(!thres2||eig>thres20)){
			thres20=eig*thres2;
			P(Utb, i)/=P(S, i);
		}else{
			for(; i<PN(S); i++){
				P(Utb, i)=0;
			}
			break;
		}
	}
	dmat *x=NULL;
	dmm(&x, 0, VT, Utb, "tn", 1);
	dfree(U); dfree(S); dfree(VT); dfree(Utb);
	return x;
}
/**
   Data of sodium_fit_layer_do().
*/
typedef struct{
	const sodium_fit_cfg_t *cfg;
	sodium_fit_cache_t *c;
	const dmat *nai;  /**<The altitude of each sublayer in the first column.*/
	dcell *na2s;      /**<The profile of each sublayer (nh*1, 1x2 each).*/
	int radgx;
}sodium_fit_layer_t;
/**
   Make the subaperture images of each sublayer of a thread partition at the
   gradients of the model (c->grad). In threads, as it is also called during
   the simulation, where the loops of mketf() and gensei() run in one thread.
   @param[in,out] info The thread partition of the sublayers.
   @return NULL.
*/
static void *sodium_fit_layer_do(thread_t *info){
	const sodium_fit_layer_t *data=(const sodium_fit_layer_t *)info->data;
	const sodium_fit_cfg_t *cfg=data->cfg;
	sodium_fit_cache_t *c=data->c;
	for(long ix=info->start; ix<info->end; ix++){
		dmat *na2i=P(data->na2s, ix);
		P(na2i, 0, 0)=P(data->nai, ix, 0);
		P(na2i, 0, 1)=1;
		//ETF takes a lot of storage but is inexpensive to build. So we choose to build it on the fly
		etf_t *etf_i=mketf(cfg->dtf, na2i, 0, cfg->srot, cfg->srsa, cfg->hs, cfg->htel, cfg->za, 1);
		gensei(&P(c->i0m, ix), NULL, NULL, NULL, cfg->sepsf, cfg->dtf, etf_i, cfg->saa, data->radgx?cfg->srot:NULL,
			cfg->siglev, cfg->wvlwts, c->grad, 0, 0);
		etf_free(etf_i);
		if(!P(c->i0mv, 0, ix)||P(P(c->i0mv, 0, ix))!=P(P(c->i0m, ix)->m)){
			dfree(P(c->i0mv, 0, ix));
			P(c->i0mv, 0, ix)=dref(P(c->i0m, ix)->m);
		}
	}
	return NULL;
}
/**
   Fit the sodium profile and the gradients of the subapertures to the average
   subaperture images of an LGS WFS. The steps are
   1. Make the model image of each altitude bin of the profile at the current gradients.
   2. Fit the profile with the model images to the input images (least squares).
   3. Determine the gradients with a matched filter made from the fitted profile.
   4. Repeat 1-3 cfg->niter times.

   Focus is removed from the gradients as it is degenerate with the altitude of the profile.

   @param[out] sodium The fitted profile: altitude (m) in the first column and the
   normalized profile in the second. May be NULL.
   @param[out] grad The fitted gradients (radian) of each image column (x then y). May be NULL.
   @param[out] i0 Model images made with the fitted profile at cfg->gradoff. If
   cfg->gradoff is not set, at the fitted gradients if they are computed (grad is
   set or cfg->niter>1), or else at zero gradients. May be NULL. May be the same as i0in.
   @param[out] gx Derivative of i0 along x. May be NULL.
   @param[out] gy Derivative of i0 along y. May be NULL.
   @param[in] i0in The average subaperture images, nsa*ni0.
   @param[in] cfg The WFS and the fitting options.
   @param[in,out] cache If not NULL (from sodium_fit_cache_new()), the model
   images are kept in it and reused in the next call with the same configuration.
*/
void sodium_fit(dmat **sodium, dcell **grad, dcell **i0, dcell **gx, dcell **gy,
	const dcell *i0in, const sodium_fit_cfg_t *cfg, sodium_fit_cache_t *cache){
	sodium_fit_check(cfg, i0in);
	const real dh=cfg->dh>0?cfg->dh:500;
	const real hmin=cfg->hmin>0?cfg->hmin:80e3;
	const real hmax=cfg->hmax>0?cfg->hmax:105e3;
	const real svdthres=cfg->svdthres>0?cfg->svdthres:1e-3;
	const int niter=cfg->niter>0?cfg->niter:1;
	const dtf_t *dtf=cfg->dtf;
	if(hmax<=hmin){
		error("hmax=%g should be larger than hmin=%g.\n", hmax, hmin);
	}
	const long nh=(long)floor((hmax-hmin)/dh)+1;
	const int radgx=0;
	dmat *nai=(sodium&&*sodium)?*sodium:NULL;
	if(!nai){
		nai=dnew(nh, 2);
		if(sodium) *sodium=nai;
	}else if(NX(nai)!=nh||NY(nai)!=2){
		dresize(nai, nh, 2);
	}

	for(long ix=0; ix<nh; ix++){
		P(nai, ix, 0)=hmin+ix*dh;
	}
	const long nsa=NX(i0in);
	const long ni0=NY(i0in);
	real pixthetax=dtf[0].pixthetax;
	real pixthetay=dtf[0].pixthetay;

	dcell *i0tmp=0;
	dcell *gxtmp=0;
	dcell *gytmp=0;
	dcell *gradtmp=0;
	//Do not write to i0in in the iterations
	dcell **pi0tmp=(i0&&*i0!=i0in)?i0:&i0tmp;
	dcell **pgxtmp=gx?gx:&gxtmp;
	dcell **pgytmp=gy?gy:&gytmp;
	dcell **pgrad=grad?grad:&gradtmp;
	const int need_grad=niter>1||grad;
	if(need_grad&&(!*pgrad||NX(*pgrad)!=ni0||PN(P(*pgrad, 0))!=nsa*2)){
		dcellfree(*pgrad);
		*pgrad=dcellnew_same(ni0, 1, nsa*2, 1);
	}
	TIC;tic;
	dcell *i02=dcellnew(1, 1);
	P(i02, 0)=sodium_fit_vec(i0in);
	dcell *mtche=0;
	sodium_fit_cache_t *c=cache?cache:sodium_fit_cache_new();
	if(c->h&&(PN(c->h)!=nh||P(c->h, 0)!=hmin||P(c->h, nh-1)!=P(nai, nh-1, 0)
		||NX(P(c->i0m, 0))!=nsa||NY(P(c->i0m, 0))!=ni0)){
		error("The cache is made with a different configuration.\n");
	}
	int skip_first=0;
	if(!c->h){//prepare to create the sub layer image model
		c->i0mv=dcellnew(1, nh);
		c->i0m=dccellnew(nh, 1);
		c->h=dsub(nai, 0, nh, 0, 1);
		if(cfg->gradoff){
			dcellcp(&c->grad, cfg->gradoff);
		}else{
			c->grad=dcellnew_same(ni0, 1, nsa*2, 1);
		}
		dbg("Initial gradient uses %s.\n", cfg->gradoff?"gradoff":"zero");
		if(cfg->fnsave){
			writebin(c->grad, "%s_grad_in", cfg->fnsave);
		}
	}else{
		skip_first=1;
		dbg("reuse previous grad, i0m, i0mv\n");
	}

	dbg("svdthres=%g, niter=%d\n", svdthres, niter);
	//don't try to cache fotf. It is per WFS and uses too much storage.
	dcell *ata=0, *atb=0;
	etf_t *etf_full=0;
	dcell *na2s=dcellnew_same(nh, 1, 1, 2);
	for(int irep=0; irep<niter; irep++){
		dbg("repeat %d of %d\n", irep+1, niter);
		if(irep>0||!skip_first){//Compute subaperture sublayer imaging model
			if(irep>0){
				dcellcp(&c->grad, *pgrad);
			}
			sodium_fit_layer_t ldata={.cfg=cfg, .c=c, .nai=nai, .na2s=na2s, .radgx=radgx};
			thread_t *tdata=thread_prep(0, nh, MIN(nh, (long)NTHREAD), sodium_fit_layer_do, &ldata);
			CALL_THREAD(tdata, 1);
			free(tdata);
			toc2("gensei each");tic;
		}
		if(cfg->fnsave){
			dcellzero(ata);
			dcellzero(atb);
			dcellmm(&ata, c->i0mv, c->i0mv, "tn", 1);
			dcellmm(&atb, c->i0mv, i02, "tn", 1);
			writebin(ata, "%s_ata_%d", cfg->fnsave, irep);
			writebin(atb, "%s_atb_%d", cfg->fnsave, irep);
			if(irep==0) writebin(c->i0m, "%s_i0m", cfg->fnsave);
		}
		dmat *A=dcell2m(c->i0mv);//model images of the layers, one column each
		dmat *res=sodium_fit_lsq(A, P(i02, 0), svdthres, 1e-3);
		dfree(A);
		real scale=1./dsum(res);//make sure nai sum to 1.
		for(long ix=0; ix<nh; ix++){
			P(nai, ix, 1)=P(res, ix)*scale;
		}
		dfree(res);
		if(need_grad){//determine the gradients with a matched filter of the fitted profile
			if(etf_full) etf_free(etf_full);
			//mketf for full profile must use the same no_interp flag
			etf_full=mketf(dtf, nai, 0, cfg->srot, cfg->srsa, cfg->hs, cfg->htel, cfg->za, 1);
			toc2("mketf full"); tic;
			gensei(pi0tmp, pgxtmp, pgytmp, NULL, cfg->sepsf, dtf, etf_full, cfg->saa, radgx?cfg->srot:NULL,
				cfg->siglev, cfg->wvlwts, c->grad, 0, 0);
			toc2("gensei full"); tic;
			const shwfs_det_t mdet={.pixthetax=pixthetax, .pixthetay=pixthetay, .rne=3};
			mtch_cell(&mtche, NULL, NULL, NULL, *pi0tmp, *pgxtmp, *pgytmp, &mdet, radgx, 1, 1);
			toc2("mtche create"); tic;

			for(long ii0=0; ii0<ni0; ii0++){
				dmat *grad1=P(c->grad, ii0);//model
				dmat *grad2=P(*pgrad, ii0);//output
OMP_FOR(NTHREAD)
				for(long isa=0; isa<nsa; isa++){
					real g[3]={0,0,0};//the third row of mtche is the relative intensity (not used)
					dmulvec(g, P(mtche, isa, ii0), P(P(i0in, isa, ii0)), 1);
					P(grad2, isa)    =P(grad1, isa    )+g[0];
					P(grad2, isa+nsa)=P(grad1, isa+nsa)+g[1];
				}
			}
			toc2("mtche apply"); tic;

OMP_FOR(NTHREAD)
			for(long ii0=0; ii0<ni0; ii0++){
				//Remove focus mode from the gradients as it degenerates with sodium profile shift.
				loc_remove_focus_grad(P(*pgrad, ii0), cfg->saloc, 1);
			}
			if(cfg->fnsave){
				writebin(nai, "%s_prof_%d", cfg->fnsave, irep);
				writebin(*pgrad, "%s_grad_%d", cfg->fnsave, irep);
			}
		}
	}

	//build final i0, gx, gy with the final gradient or the gradient offset.
	if(i0||gx||gy){
		dbg("Replacing i0, gx, gy with fitted value\n");
		if(!etf_full){
			etf_full=mketf(dtf, nai, 0, cfg->srot, cfg->srsa, cfg->hs, cfg->htel, cfg->za, 1);
			toc2("mketf final");tic;
		}
		const dcell *gradf=cfg->gradoff?cfg->gradoff:(need_grad?*pgrad:NULL);
		gensei(i0, gx, gy, NULL, cfg->sepsf, dtf, etf_full, cfg->saa, radgx?cfg->srot:NULL,
			cfg->siglev, cfg->wvlwts, gradf, 0, 0);
		toc2("gensei final");tic;
	}

	if(etf_full) etf_free(etf_full);
	dcellfree(ata);
	dcellfree(atb);
	if(!cache){
		sodium_fit_cache_free(c);
	}
	cellfree(mtche);
	cellfree(i02);
	if(!sodium) dfree(nai);
	cellfree(na2s);
	cellfree(i0tmp);
	cellfree(gxtmp);
	cellfree(gytmp);
	cellfree(gradtmp);
}
