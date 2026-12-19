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
#include "../math/mathdef.h"
#include "accphi.h"
#include "libmisc.h"
#include "tomo.h"
#include "mkg.h"
#include "laplacian.h"
/**
   \file tomo.c
   Operators of minimum variance tomography. See tomo.h.
*/
struct tomo_work_t{
	pthread_mutex_t lock;
	dcell *gg;  /**<Gradients of each WFS.*/
	dcell *xx;  /**<OPD on ploc of each WFS (HXW*x).*/
	dcell *gn;  /**<NEA weighted gradients of each WFS.*/
	dcell *gp;  /**<GP'*NEAI*gg on ploc of each WFS.*/
	dcell *lx;  /**<L2*x of each layer.*/
};
/**
   Make the work arrays of tomo_L().

   @return The work arrays; free with tomo_work_free().
*/
tomo_work_t *tomo_work_new(void){
	tomo_work_t *work=mycalloc(1, tomo_work_t);
	pthread_mutex_init(&work->lock, NULL);
	return work;
}
/**
   Free the work arrays made by tomo_work_new().

   @param[in] work The work arrays. Can be NULL.
*/
void tomo_work_free(tomo_work_t *work){
	if(!work) return;
	pthread_mutex_destroy(&work->lock);
	cellfree(work->gg);
	cellfree(work->xx);
	cellfree(work->gn);
	cellfree(work->gp);
	cellfree(work->lx);
	free(work);
}
/**
   Data of one application of the operators.
*/
typedef struct{
	const tomo_op_t *cfg;
	real alpha;
	const dcell *xin; /**<input on the layers*/
	dcell *gg;        /**<intermediate gradients*/
	dcell *xout;      /**<output on the layers*/
	dcell *gp;        /**<GP'*NEAI*gg on ploc of each WFS*/
	tomo_work_t *work;/**<work arrays to reuse. NULL to use temporary arrays*/
}tomo_data_t;
/**
   Check the inputs.
*/
static void tomo_check(const tomo_op_t *cfg){
	if(!cfg||!cfg->ploc||!cfg->GP||!cfg->neai||!cfg->hs||!cfg->thetax||!cfg->thetay||(!cfg->xmap&&!cfg->HXW)){
		error("Invalid input: ploc, GP, neai, hs, thetax, thetay, and xmap or HXW are required\n");
	}
	const long nwfs=NX(cfg->GP);
	if(NX(cfg->neai)!=nwfs||PN(cfg->hs)!=nwfs||PN(cfg->thetax)!=nwfs||PN(cfg->thetay)!=nwfs){
		error("neai, hs, thetax, and thetay should have %ld (nwfs) elements\n", nwfs);
	}
	if(cfg->xmap&&!cfg->ploc->stat){
		error("ploc->stat is required for ray tracing (loc_create_stat())\n");
	}
}
static long tomo_nps(const tomo_op_t *cfg){
	return cfg->xmap?PN(cfg->xmap):NY(cfg->HXW);
}
/**
   Get a work vector of size nx*1 from cell work (zeroed) or a new one if work is NULL.
*/
static dmat *tomo_work_get(dcell *work, int i, long nx){
	if(!work) return dnew(nx, 1);
	if(!P(work, i)){
		P(work, i)=dnew(nx, 1);
	} else{
		dzero(P(work, i));
	}
	return P(work, i);
}
/**
   Release a vector from tomo_work_get().
*/
static void tomo_work_put(dcell *work, dmat *x){
	if(!work) dfree(x);
}
#define GETV(A,i) ((A)?P(A,i):0)
/**
   Shift (m) of layer ips for WFS iwfs in predictive tomography: wind velocity v times the delay.
*/
static real tomo_shift(const dmat *v, const tomo_op_t *cfg, long iwfs, long ips){
	return (v&&cfg->delay)?P(v, ips)*P(cfg->delay, iwfs):0;
}
/**
   gg = GP * HX * xin for each WFS.
*/
static void tomo_prop(tomo_data_t *data){
	const tomo_op_t *cfg=data->cfg;
	const long nwfs=NX(cfg->GP);
	const long nps=tomo_nps(cfg);
	const loc_t *ploc=cfg->ploc;
	const map_t *pmap=ploc->map;
	for(long iwfs=0; iwfs<nwfs; iwfs++){
		if(GETV(cfg->skip, iwfs)) continue;
		dcell *xxwork=data->work?data->work->xx:NULL;
		dmat *xx=tomo_work_get(xxwork, iwfs, ploc->nloc);
		for(long ips=0; ips<nps; ips++){
			if(cfg->xmap){/*Do the ray tracing instead of using HXW. */
				prop(ADDR((propdata_t){.mapin=P(cfg->xmap, ips), .phiin=P(P(data->xin, ips)),
					.ostat=ploc->stat, .phiout=P(xx), .alpha=1, .hs=P(cfg->hs, iwfs),
					.thetax=P(cfg->thetax, iwfs), .thetay=P(cfg->thetay, iwfs),
					.misregx=GETV(cfg->misregx, iwfs), .misregy=GETV(cfg->misregy, iwfs),
					.shiftx=tomo_shift(cfg->vx, cfg, iwfs, ips), .shifty=tomo_shift(cfg->vy, cfg, iwfs, ips)}));
			} else{
				dspmm(&xx, P(cfg->HXW, iwfs, ips), P(data->xin, ips), "nn", 1);
			}
		}
		dmat *xxr=NULL;//for rotation misregistration
		const real misregc=GETV(cfg->misregc, iwfs);
		if(misregc){
			if(pmap&&pmap->nx*pmap->ny==ploc->nloc){//ploc is square
				xxr=dnew(pmap->nx, pmap->ny);//rotation
				reshape(xx, xxr->nx, xxr->ny);
				dembed(xxr, xx, -misregc);
				reshape(xxr, ploc->nloc, 1);
				reshape(xx, ploc->nloc, 1);//xx may be reused (work)
			}else{
				xxr=dnew(ploc->nloc, 1);
				prop(ADDR((propdata_t){.locin=ploc, .phiin=P(xx), .locout=ploc, .phiout=P(xxr), .rot=-misregc}));
			}
		}
		/*Apply the gradient operation */
		dspmm(&P(data->gg, iwfs), P(cfg->GP, iwfs), xxr?xxr:xx, "nn", 1);
		tomo_work_put(xxwork, xx);
		dfree(xxr);
	}
}
/**
   gp = alpha * GP' * NEAI * gg for each WFS if gpt, otherwise gg = NEAI * gg.
*/
static void tomo_nea_gpt(tomo_data_t *data, int gpt){
	const tomo_op_t *cfg=data->cfg;
	const long nwfs=NX(cfg->GP);
	const loc_t *ploc=cfg->ploc;
	const map_t *pmap=ploc->map;
	if(gpt&&!data->gp){
		data->gp=dcellnew(NX(data->gg), 1);
	}
	for(long iwfs=0; iwfs<nwfs; iwfs++){
		if(GETV(cfg->skip, iwfs)) continue;//not used in tomography, also in R (as in L, HX, and the assembled matrices)
		if(!gpt){
			dmat *gg2=NULL;
			dspmm(&gg2, P(cfg->neai, iwfs, iwfs), P(data->gg, iwfs), "nn", 1);
			dcp(&P(data->gg, iwfs), gg2);
			dfree(gg2);
			continue;
		}
		if(!P(data->gg, iwfs)) continue;
		dcell *gnwork=data->work?data->work->gn:NULL;
		dmat *gn=tomo_work_get(gnwork, iwfs, NX(P(data->gg, iwfs)));
		dspmm(&gn, P(cfg->neai, iwfs, iwfs), P(data->gg, iwfs), "nn", 1);
		if(P(data->gp, iwfs)) dzero(P(data->gp, iwfs));
		const real misregc=GETV(cfg->misregc, iwfs);
		dmat *ggr=NULL;//intermediate for rotation
		dmat **pgg=misregc?&ggr:&P(data->gp, iwfs);
		dspmm(pgg, P(cfg->GP, iwfs), gn, "tn", data->alpha);
		tomo_work_put(gnwork, gn);
		if(misregc){
			if(!P(data->gp, iwfs)) P(data->gp, iwfs)=dnew(ploc->nloc, 1);
			dmat *gp=P(data->gp, iwfs);
			if(pmap&&pmap->nx*pmap->ny==ploc->nloc){//ploc is square
				reshape(ggr, pmap->nx, pmap->ny);
				reshape(gp, pmap->nx, pmap->ny);
				dembed(gp, ggr, misregc);
				reshape(gp, ploc->nloc, 1);
			}else{
				prop(ADDR((propdata_t){.locin=ploc, .phiin=P(ggr), .locout=ploc, .phiout=P(gp), .rot=misregc}));
			}
			dfree(ggr);
		}
	}
}
/**
   xout = HX' * gp (+ alpha*Cxx^-1 * xin if xin is set) for each layer.
*/
static void tomo_iprop(tomo_data_t *data){
	const tomo_op_t *cfg=data->cfg;
	const long nwfs=NX(cfg->GP);
	map_t xmap;
	for(long ips=0; ips<NX(data->xout); ips++){
		if(cfg->xmap){/*Do the ray tracing instead of using HXW. */
			if(!P(data->xout, ips)){
				const map_t *xmapi=P(cfg->xmap, ips);
				P(data->xout, ips)=dnew(xmapi->nx*xmapi->ny, 1);
			}
			memcpy(&xmap, P(cfg->xmap, ips), sizeof(map_t));
			xmap.p=P(P(data->xout, ips));
			for(long iwfs=0; iwfs<nwfs; iwfs++){
				if(!P(data->gp, iwfs)) continue;
				prop(ADDR((propdata_t){.mapin=&xmap, .ostat=cfg->ploc->stat, .phiout=P(P(data->gp, iwfs)),
					.alpha=1, .hs=P(cfg->hs, iwfs), .thetax=P(cfg->thetax, iwfs), .thetay=P(cfg->thetay, iwfs),
					.misregx=GETV(cfg->misregx, iwfs), .misregy=GETV(cfg->misregy, iwfs),
					.shiftx=tomo_shift(cfg->vx, cfg, iwfs, ips), .shifty=tomo_shift(cfg->vy, cfg, iwfs, ips),
					.transpose=1}));
			}
		} else{
			for(long iwfs=0; iwfs<nwfs; iwfs++){
				dspmm(&P(data->xout, ips), P(cfg->HXW, iwfs, ips), P(data->gp, iwfs), "tn", 1);
			}
		}
		if(data->xin){/*data->xin is empty for tomo_R() */
			if(cfg->invpsd){
				invpsd_apply(&data->xout, cfg->invpsd, data->xin, data->alpha, ips, ips);
			}else if(cfg->fractal){
				fractal_apply(&data->xout, cfg->fractal, data->xin, data->alpha, ips, ips);
			}else if(cfg->L2){
				dcell *lxwork=data->work?data->work->lx:NULL;
				dmat *xx=tomo_work_get(lxwork, ips, NX(P(cfg->L2, ips, ips)));
				dspmm(&xx, P(cfg->L2, ips, ips), P(data->xin, ips), "nn", 1);
				dspmm(&P(data->xout, ips), P(cfg->L2, ips, ips), xx, "tn", data->alpha);
				tomo_work_put(lxwork, xx);
			}
			if(cfg->ZZT){
				dspmm(&P(data->xout, ips), P(cfg->ZZT, ips, ips), P(data->xin, ips), "tn", data->alpha);
			}
		}
	}
}
/**
   Tomography right hand side operator: xout+=alpha*HX'*GP'*NEAI*(1-TTF*PTTF)*gin.
   A cgfun_t (Mfun of muv_t) with A the tomo_op_t.

   @param[in,out] xout The OPD of the layers, accumulated into. Allocated if NULL.
   @param[in] A The tomo_op_t.
   @param[in] gin The gradients of each WFS.
   @param[in] alpha Scaling factor.
*/
void tomo_R(dcell **xout, const void *A, const dcell *gin, real alpha){
	const tomo_op_t *cfg=(const tomo_op_t *)A;
	tomo_check(cfg);
	dcell *gg=NULL;
	dcellcp(&gg, gin);/*copy to gg so we don't touch the input. */
	remove_mode(gg, cfg->TTF, cfg->PTTF);
	if(!*xout){
		*xout=dcellnew(tomo_nps(cfg), 1);
	}
	tomo_data_t data={cfg, alpha, NULL, gg, *xout, NULL, NULL};
	tomo_nea_gpt(&data, 1);
	tomo_iprop(&data);
	dcellfree(gg);
	dcellfree(data.gp);
}
/**
   Transpose of tomo_R(): gout+=alpha*NEAI*(1-TTF*PTTF)*GP*HX*xin. A cgfun_t
   (Mtfun of muv_t) with A the tomo_op_t.

   @param[in,out] gout The gradients of each WFS, accumulated into. Allocated if NULL.
   @param[in] A The tomo_op_t.
   @param[in] xin The OPD of the layers.
   @param[in] alpha Scaling factor.
*/
void tomo_Rt(dcell **gout, const void *A, const dcell *xin, real alpha){
	const tomo_op_t *cfg=(const tomo_op_t *)A;
	tomo_check(cfg);
	dcell *gg=dcellnew(NX(cfg->neai), 1);/*use temporary so that existing *gout is not NEA weighted.*/
	tomo_data_t data={cfg, alpha, xin, gg, NULL, NULL, NULL};
	tomo_prop(&data);
	/*Using tomo_nea_gpt followed by TTFRt is equilvaent as using remove_mode followed by tomo_nea_gpt.*/
	remove_mode(gg, cfg->TTF, cfg->PTTF);
	tomo_nea_gpt(&data, 0);
	dcelladd(gout, 1, gg, alpha);
	dcellfree(gg);
}
/**
   Tomography left hand side operator: xout+=alpha*(HX'*GP'*NEAI*(1-TTF_LHS*PTTF_LHS)*GP*HX+Cxx^-1)*xin.
   A cgfun_t (Mfun of muv_t) with A the tomo_op_t. The Tikhonov
   regularization is not included (not needed with CG).

   @param[in,out] xout The OPD of the layers, accumulated into. Allocated if NULL.
   @param[in] A The tomo_op_t.
   @param[in] xin The OPD of the layers.
   @param[in] alpha Scaling factor.
*/
void tomo_L(dcell **xout, const void *A, const dcell *xin, real alpha){
	const tomo_op_t *cfg=(const tomo_op_t *)A;
	tomo_check(cfg);
	assert(NY(xin)==1);
	const long nwfs=NX(cfg->GP);
	tomo_work_t *work=cfg->work;
	if(work&&pthread_mutex_trylock(&work->lock)){
		work=NULL;//in use by another thread
	}
	dcell *gg;
	if(work){
		if(!work->gg){
			work->gg=dcellnew(nwfs, 1);
			work->xx=dcellnew(nwfs, 1);
			work->gn=dcellnew(nwfs, 1);
			work->gp=dcellnew(nwfs, 1);
			work->lx=dcellnew(tomo_nps(cfg), 1);
		}
		gg=work->gg;
		dcellzero(gg);
	} else{
		gg=dcellnew(nwfs, 1);
	}
	if(!*xout){
		*xout=dcellnew(tomo_nps(cfg), 1);
	}
	tomo_data_t data={cfg, alpha, xin, gg, *xout, work?work->gp:NULL, work};
	tomo_prop(&data);
	remove_mode(gg, cfg->TTF_LHS, cfg->PTTF_LHS);
	tomo_nea_gpt(&data, 1);
	tomo_iprop(&data);
	if(work){
		pthread_mutex_unlock(&work->lock);
	} else{
		dcellfree(gg);
		dcellfree(data.gp);
	}
}
/**
   The Fourier domain preconditioner as the preconditioner function of pcg() and muv_t.

   @param[out] xout The preconditioned vector.
   @param[in] A The fdpcg_t.
   @param[in] xin The input vector.
*/
static void tomo_fdpcg_precond(dcell **xout, const void *A, const dcell *xin){
	fdpcg_apply(xout, (const fdpcg_t *)A, xin, NTHREAD);
}
/**
   Solve L*x=b of tomography (tomo_L()) with CG.

   @param[in,out] x The layers. Allocated if NULL; the initial guess is zero.
   @param[in] op The inputs of the operators.
   @param[in] fdpcg The Fourier domain preconditioner (tomo_geom_fdpcg()). May be NULL.
   @param[in] b The right hand side, e.g., from tomo_R().
   @param[in] maxit Maximum number of iterations.
   @return The residual relative to b.
*/
real tomo_cg(dcell **x, const tomo_op_t *op, const fdpcg_t *fdpcg, const dcell *b, int maxit){
	if(!x||!op||!b) return 0;
	return pcg(x, tomo_L, op, fdpcg?tomo_fdpcg_precond:NULL, fdpcg, b, 0, maxit);
}
struct tomo_geom_t{
	tomo_op_t op;
	loc_t *ploc;
	loccell *saloc;  /**<The subapertures of each WFS (the same)*/
	loccell *xloc;
	mapcell *xmap;
	dspcell *GP, *neai, *L2, *ZZT;
	dcell *TTF, *PTTF;
	dmat *hs, *thetax, *thetay;
	dmat *nea;       /**<NEA (radian^2) of each WFS, scaled, for the preconditioner*/
	int precond;     /**<The layers are sized for the preconditioner*/
};
/**
   Make a standard tomography geometry (see tomo_geom_cfg_t).

   @param[in] cfg The parameters.
   @return The geometry; tomo_geom_op() gives the inputs of the operators.
*/
tomo_geom_t *tomo_geom_new(const tomo_geom_cfg_t *cfg){
	if(!cfg||!(cfg->D>0)||!(cfg->dsa>0)||!cfg->ht||!cfg->wt||PN(cfg->wt)!=PN(cfg->ht)||!(cfg->r0>0)
		||!cfg->thetax||!cfg->thetay||!cfg->hs||!cfg->nea){
		error("Invalid input: D, dsa, ht, wt (as ht), r0, thetax, thetay, hs, and nea are required\n");
	}
	const long nwfs=PN(cfg->thetax);
	if(PN(cfg->thetay)!=nwfs||PN(cfg->hs)!=nwfs||PN(cfg->nea)!=nwfs||(cfg->ttr&&PN(cfg->ttr)!=nwfs)){
		error("thetax, thetay, hs, nea, and ttr should have the same length\n");
	}
	const int pos=cfg->pos>0?cfg->pos:2;
	const real dx=cfg->dsa/pos;
	const real scale=cfg->scale>0?cfg->scale:1;
	const long nps=PN(cfg->ht);
	tomo_geom_t *geom=mycalloc(1, tomo_geom_t);
	/*the directions of the WFS for the grids*/
	dmat *dirs=dnew(4, nwfs);
	for(long iwfs=0; iwfs<nwfs; iwfs++){
		P(dirs, 0, iwfs)=P(cfg->thetax, iwfs);
		P(dirs, 1, iwfs)=P(cfg->thetay, iwfs);
		P(dirs, 2, iwfs)=P(cfg->hs, iwfs);
	}
	/*the WFS OPD grid, with a guard of a subaperture*/
	map_t *pmap=NULL;
	map_metapupil(&pmap, 0, 0, dirs, cfg->D, 0, dx, dx, 0, cfg->dsa, 0, 0, 0, 1);
	geom->ploc=loc_from_map(pmap, 0);
	mapfree(pmap);
	loc_create_map(geom->ploc);
	loc_create_stat(geom->ploc);
	loc_t *saloc=NULL;
	long nsa=0;
	if(cfg->saloc){
		saloc=locdup(cfg->saloc);
		nsa=saloc->nloc;
	}else{/*the subapertures whose centers are within the aperture, aligned with ploc*/
		const long nsa1=(long)ceil(cfg->D/cfg->dsa);
		if(nsa1%2==1&&pos%2==1){//the corners of the subapertures are at half dsa
			error("With %ld subapertures across, pos should be even, but is %d\n", nsa1, pos);
		}
		loc_t *sall=mksqloc(nsa1, nsa1, cfg->dsa, cfg->dsa, -nsa1*0.5*cfg->dsa, -nsa1*0.5*cfg->dsa);
		for(long isa=0; isa<sall->nloc; isa++){
			const real cx=sall->locx[isa]+cfg->dsa*0.5, cy=sall->locy[isa]+cfg->dsa*0.5;
			if(cx*cx+cy*cy<=0.25*cfg->D*cfg->D) nsa++;
		}
		saloc=locnew(nsa, cfg->dsa, cfg->dsa);
		for(long isa=0, jsa=0; isa<sall->nloc; isa++){
			const real cx=sall->locx[isa]+cfg->dsa*0.5, cy=sall->locy[isa]+cfg->dsa*0.5;
			if(cx*cx+cy*cy<=0.25*cfg->D*cfg->D){
				saloc->locx[jsa]=sall->locx[isa];
				saloc->locy[jsa]=sall->locy[isa];
				jsa++;
			}
		}
		locfree(sall);
	}
	/*the layers: with precond, the same FFT friendly size, at least 1.5 times the smallest, as maos does*/
	long nin=0;
	if(cfg->precond){
		long nmin=LONG_MAX, nmax=0;
		for(long ips=0; ips<nps; ips++){
			long nxi, nyi;
			map_metapupil(0, &nxi, &nyi, dirs, cfg->D, P(cfg->ht, ips), dx, dx, 0, cfg->dsa, 0, 0, 0, 1);
			nxi=MAX(nxi, nyi)/pos;
			if(nmin>nxi) nmin=nxi;
			if(nmax<nxi) nmax=nxi;
		}
		long nn=MAX(nmax, (long)(nmin*1.5));
		if(nn&1) nn++;
		nin=nextfftsize(nn)*pos;
	}
	geom->precond=cfg->precond;
	geom->xloc=loccellnew(nps, 1);
	geom->xmap=mapcellnew(nps, 1);
	geom->L2=dspcellnew(nps, nps);
	geom->ZZT=dspcellnew(nps, nps);
	for(long ips=0; ips<nps; ips++){
		map_t *xmap=NULL;
		map_metapupil(&xmap, 0, 0, dirs, cfg->D, P(cfg->ht, ips), dx, dx, 0, cfg->dsa, nin, nin, 0, 1);
		loc_t *xloc=P(geom->xloc, ips)=loc_from_map(xmap, 0);
		mapfree(xmap);
		xloc->ht=P(cfg->ht, ips);
		loc_create_map(xloc);
		P(geom->xmap, ips)=mapref(xloc->map);
		P(geom->xmap, ips)->ht=P(cfg->ht, ips);
		P(geom->L2, ips, ips)=laplacian_map(NX(xloc->map), NY(xloc->map), dx, cfg->r0, P(cfg->wt, ips));
		dspscale(P(geom->L2, ips, ips), sqrt(scale));
		/*piston constraint at the center, as maos does*/
		dsp *ZZT=P(geom->ZZT, ips, ips)=dspnew(xloc->nloc, xloc->nloc, 1);
		const long icenter=loc_center(xloc);
		for(long ic=0, count=0; ic<=xloc->nloc; ic++){
			ZZT->pp[ic]=count;
			if(ic==icenter){
				ZZT->pi[0]=icenter;
				ZZT->px[0]=pow(laplacian_coef(cfg->r0, P(cfg->wt, ips), dx), 2)*1e-6*scale;
				count++;
			}
		}
	}
	dfree(dirs);
	/*the WFS*/
	dsp *GP=mkg(geom->ploc, geom->ploc, NULL, saloc, NULL, 0, 1, 0, 0, 1);
	geom->saloc=loccellnew(nwfs, 1);
	geom->GP=dspcellnew(nwfs, 1);
	geom->neai=dspcellnew(nwfs, nwfs);
	geom->TTF=dcellnew(nwfs, nwfs);
	geom->hs=ddup(cfg->hs);
	geom->thetax=ddup(cfg->thetax);
	geom->thetay=ddup(cfg->thetay);
	geom->nea=ddup(cfg->nea);
	dscale(geom->nea, 1./scale);
	int anyttr=0;
	for(long iwfs=0; iwfs<nwfs; iwfs++){
		P(geom->saloc, iwfs)=locref(saloc);
		P(geom->GP, iwfs)=dspref(GP);
		P(geom->neai, iwfs, iwfs)=dspnewdiag(nsa*2, NULL, scale/P(cfg->nea, iwfs));
		if(cfg->ttr&&P(cfg->ttr, iwfs)){
			anyttr=1;
			dmat *ttf=P(geom->TTF, iwfs, iwfs)=dnew(nsa*2, 2);
			for(long isa=0; isa<nsa; isa++){
				P(ttf, isa, 0)=1;
				P(ttf, isa+nsa, 1)=1;
			}
		}
	}
	dspfree(GP);
	locfree(saloc);
	if(anyttr){
		geom->PTTF=dcellpinv(geom->TTF, geom->neai);
	} else{
		dcellfree(geom->TTF);
	}
	geom->op=(tomo_op_t){.ploc=geom->ploc, .xmap=geom->xmap, .GP=geom->GP, .neai=geom->neai,
		.TTF=geom->TTF, .PTTF=geom->PTTF, .TTF_LHS=geom->TTF, .PTTF_LHS=geom->PTTF, .L2=geom->L2, .ZZT=geom->ZZT,
		.hs=geom->hs, .thetax=geom->thetax, .thetay=geom->thetay, .work=tomo_work_new()};
	return geom;
}
/**
   The inputs of the tomography operators of a geometry (tomo_R(), tomo_L(),
   gpu_tomo_new()), owned by it.

   @param[in] geom The geometry.
   @return The operator inputs.
*/
tomo_op_t *tomo_geom_op(tomo_geom_t *geom){
	return geom?&geom->op:NULL;
}
/**
   The subaperture grid (lower left corners) of each WFS of a geometry.

   @param[in] geom The geometry.
   @return A new cell of references; the caller frees it.
*/
loccell *tomo_geom_saloc(const tomo_geom_t *geom){
	if(!geom) return NULL;
	loccell *out=loccellnew(NX(geom->saloc), 1);
	for(long i=0; i<NX(geom->saloc); i++){
		P(out, i)=locref(P(geom->saloc, i));
	}
	return out;
}
/**
   The grid of each layer of a geometry (with the height in ht), e.g., for the
   DM fitting.

   @param[in] geom The geometry.
   @return A new cell of references; the caller frees it.
*/
loccell *tomo_geom_xloc(const tomo_geom_t *geom){
	if(!geom) return NULL;
	loccell *out=loccellnew(NX(geom->xloc), 1);
	for(long i=0; i<NX(geom->xloc); i++){
		P(out, i)=locref(P(geom->xloc, i));
	}
	return out;
}
/**
   The Fourier domain preconditioner of the tomography of a geometry made with
   precond (as maos makes it with tomo.precond=1), for tomo_cg() or, with half,
   gpu_tomo_new().

   @param[in] geom The geometry.
   @param[in] half Make it for the GPU (the permutation for real to complex FFT).
   @return The preconditioner; the caller frees it with fdpcg_free() after the
   last use (it references the grids of geom).
*/
fdpcg_t *tomo_geom_fdpcg(const tomo_geom_t *geom, int half){
	if(!geom) return NULL;
	if(!geom->precond){
		error("The geometry should be made with precond set\n");
	}
	const long nps=NX(geom->xloc);
	const long nwfs=NX(geom->saloc);
	const loc_t *saloc=P(geom->saloc, 0);
	lmat *nx=lnew(nps, 1), *ny=lnew(nps, 1);
	dmat *os=dnew(nps, 1);
	long nxtot=0;
	for(long ips=0; ips<nps; ips++){
		P(nx, ips)=NX(P(geom->xmap, ips));
		P(ny, ips)=NY(P(geom->xmap, ips));
		P(os, ips)=round(saloc->dx/P(geom->xloc, ips)->dx);
		nxtot+=P(nx, ips)*P(ny, ips);
	}
	/*the inverse PSD of the biharmonic regularization (L2'*L2), with the zero frequency at the center*/
	cmat *invpsd=cnew(nxtot, 1);
	for(long ips=0, offset=0; ips<nps; ips++){
		cmat *psd=cnew(P(nx, ips), P(ny, ips));
		dsp *tmp=dspmulsp(P(geom->L2, ips, ips), P(geom->L2, ips, ips), "tn");
		for(long irow=tmp->pp[0]; irow<tmp->pp[1]; irow++){/*the first column*/
			P(psd, tmp->pi[irow])=tmp->px[irow];
		}
		dspfree(tmp);
		cfft2(psd, -1);
		cfftshift(psd);
		const real max=cmax(psd)*sqrt(2.220446049250313e-16);
		for(long i=0; i<P(nx, ips)*P(ny, ips); i++){
			P(invpsd, offset+i)=creal(P(psd, i))+max;
		}
		offset+=P(nx, ips)*P(ny, ips);
		cfree(psd);
	}
	dmat *dispx=dnew(nps, nwfs), *dispy=dnew(nps, nwfs);
	dmat *nea=dnew(nwfs, 1);
	dmat *saa=dnew(saloc->nloc, 1);
	dset(saa, 1);
	for(long iwfs=0; iwfs<nwfs; iwfs++){
		P(nea, iwfs)=sqrt(P(geom->nea, iwfs));
		for(long ips=0; ips<nps; ips++){/*the cone effect cancels with the cone coordinate*/
			P(dispx, ips, iwfs)=P(geom->xloc, ips)->ht*P(geom->thetax, iwfs);
			P(dispy, ips, iwfs)=P(geom->xloc, ips)->ht*P(geom->thetay, iwfs);
		}
	}
	csp *Mhat=fdpcg_mhat(nps, P(nx), P(ny), P(nx, 0), P(ny, 0), geom->ploc->dx, saloc, P(saa), invpsd, nwfs, dispx, dispy, P(nea), NULL, 0);
	fdpcg_t *fdpcg=fdpcg_new(Mhat, nps, P(nx), P(ny), P(os), half, geom->xloc, 1, 0);
	cspfree(Mhat);
	cfree(invpsd); dfree(dispx); dfree(dispy); dfree(nea); dfree(saa); dfree(os); lfree(nx); lfree(ny);
	return fdpcg;
}
/**
   Free a geometry made by tomo_geom_new().

   @param[in] geom The geometry.
*/
void tomo_geom_free(tomo_geom_t *geom){
	if(!geom) return;
	tomo_work_free(geom->op.work);
	cellfree(geom->GP); cellfree(geom->neai); cellfree(geom->L2); cellfree(geom->ZZT);
	cellfree(geom->TTF); cellfree(geom->PTTF);
	cellfree(geom->xmap); cellfree(geom->xloc); cellfree(geom->saloc);
	locfree(geom->ploc);
	dfree(geom->hs); dfree(geom->thetax); dfree(geom->thetay); dfree(geom->nea);
	free(geom);
}
