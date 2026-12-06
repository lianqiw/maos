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
#include "shwfs_utils.h"

/**
   Check the image model.
*/
static void shwfs_fotf_check(const shwfs_fotf_cfg_t *cfg){
	if(!cfg||!cfg->fotf||!cfg->dtf||!cfg->wvlwts||!(cfg->pixthetax>0)||!(cfg->pixthetay>0)){
		error("fotf, dtf, wvlwts, pixthetax, and pixthetay of the model are required.\n");
	}
	const long nwvl=NY(cfg->fotf);
	if(cfg->dtf[0].nwvl!=nwvl||PN(cfg->wvlwts)!=nwvl){
		error("fotf has %ld wavelengths, but dtf has %d and wvlwts has %ld.\n", nwvl, cfg->dtf[0].nwvl, PN(cfg->wvlwts));
	}
	if(cfg->srot&&PN(cfg->srot)!=NX(cfg->fotf)){
		error("srot has %ld elements, but fotf has %ld subapertures.\n", PN(cfg->srot), NX(cfg->fotf));
	}
}
/**
   The image of subaperture isa shifted by (gx, gy) with otf as the work space
   (nwvl*1; allocated as needed). See shwfs_fotf_ints().
*/
static void fotf_ints_do(dmat *ints, ccell *otf, long isa, real gx, real gy, real scale, const shwfs_fotf_cfg_t *cfg){
	dzero(ints);
	for(int iwvl=0; iwvl<NY(cfg->fotf); iwvl++){
		cmat *fotf=P(cfg->fotf, isa, iwvl);
		if(!P(otf, iwvl)){
			P(otf, iwvl)=cnew(NX(fotf), NY(fotf));
		}
		const real dtheta1=1./cfg->dtf[iwvl].dtheta;//shift in unit of the PSF sampling
		ctilt_to(P(otf, iwvl), fotf, gx*dtheta1, gy*dtheta1, 0);
		cfft2(P(otf, iwvl), 1);
		const dsp *si=PR(cfg->dtf[iwvl].si, isa, cfg->icol);
		dspmulcreal(P(ints), si, P(P(otf, iwvl)), P(cfg->wvlwts, iwvl)*cfg->siglev*scale);
	}
}
/**
   Model the image of a subaperture from its final OTF shifted by a tip/tilt.

   @param[in,out] ints The image, dtf->pixpsax*dtf->pixpsay. Allocated if NULL.
   @param[in] isa The subaperture.
   @param[in] gx The shift (radian) along x.
   @param[in] gy The shift (radian) along y.
   @param[in] scale Scaling of the intensity.
   @param[in] cfg The image model.
*/
void shwfs_fotf_ints(dmat **ints, long isa, real gx, real gy, real scale, const shwfs_fotf_cfg_t *cfg){
	shwfs_fotf_check(cfg);
	if(isa<0||isa>=NX(cfg->fotf)){
		error("isa=%ld is out of range [0, %ld).\n", isa, NX(cfg->fotf));
	}
	if(!*ints){
		*ints=dnew(cfg->dtf[0].pixpsax, cfg->dtf[0].pixpsay);
	}
	ccell *otf=ccellnew(NY(cfg->fotf), 1);
	fotf_ints_do(*ints, otf, isa, gx, gy, scale, cfg);
	ccellfree(otf);
}
/**
   Data of the MaxAP residual of a subaperture.
*/
typedef struct{
	const shwfs_maxap_cfg_t *cfg;
	const dmat *ints; /**<The measured image.*/
	long isa;
	ccell *otf;       /**<Work space.*/
	dmat *model;      /**<The model image.*/
}maxap_data_t;
/**
   The residual of the model image of x and the measured image, weighted by the
   noise variance if cfg->noisy is set. x is the gradient along x and y in unit
   of pixel plus 1, so that the search starts from nonzero values (see
   dminsearch()), and the intensity scaling.
*/
static real maxap_fun(const real *x, void *pdata){
	maxap_data_t *data=(maxap_data_t *)pdata;
	const shwfs_maxap_cfg_t *cfg=data->cfg;
	const dmat *ints=data->ints;
	dmat *model=data->model;
	fotf_ints_do(model, data->otf, data->isa, (x[0]-1)*cfg->model->pixthetax, (x[1]-1)*cfg->model->pixthetay, x[2], cfg->model);
	real sigma=0;
	if(cfg->noisy){
		const real noise=cfg->rne*cfg->rne+cfg->bkgrnd;
		for(long i=0; i<PN(ints); i++){
			sigma+=pow(P(ints, i)-P(model, i), 2)/(P(model, i)+noise);
		}
	} else{
		for(long i=0; i<PN(ints); i++){
			sigma+=pow(P(ints, i)-P(model, i), 2);
		}
	}
	return sigma;
}
/**
   Maximum a posteriori (MaxAP) gradient estimate of a subaperture: find the
   tip/tilt and intensity scaling whose model image (shwfs_fotf_ints()) best fits
   the image. A result that is more than about half the pixel field of view is
   wrapped back into it.

   @param[in,out] g Gradient (radian) along x and y and the intensity scaling.
   The input is the initial guess (a scaling of 0 is taken as 1).
   @param[in] ints The image of the subaperture.
   @param[in] isa The subaperture.
   @param[in] cfg The model and the noise.
   @return The number of evaluations of the residual.
*/
int shwfs_maxap(real g[3], const dmat *ints, long isa, const shwfs_maxap_cfg_t *cfg){
	if(!cfg) error("cfg is required.\n");
	const shwfs_fotf_cfg_t *model=cfg->model;
	shwfs_fotf_check(model);
	if(!ints||isa<0||isa>=NX(model->fotf)){
		error("ints is required and isa=%ld must be in [0, %ld).\n", isa, NX(model->fotf));
	}
	const real pixthetax=model->pixthetax;
	const real pixthetay=model->pixthetay;
	maxap_data_t data={cfg, ints, isa, ccellnew(NY(model->fotf), 1), dnew(NX(ints), NY(ints))};
	real x[3]={g[0]/pixthetax+1, g[1]/pixthetay+1, g[2]?g[2]:1};
	int ncall=dminsearch(x, 3, 1e-8, 5000, maxap_fun, &data);//absolute tolerance of the residual
	g[0]=(x[0]-1)*pixthetax;
	g[1]=(x[1]-1)*pixthetay;
	g[2]=x[2];
	ccellfree(data.otf);
	dfree(data.model);
	/*Check for wrapping along the pixel coordinate (r/a for radial pixels).*/
	real cx=1, sx=0;
	if(model->srot){
		cx=cos(P(model->srot, isa));
		sx=sin(P(model->srot, isa));
	}
	real gr=g[0]*cx+g[1]*sx;
	real ga=-g[0]*sx+g[1]*cx;
	real fx=gr/pixthetax*2./NX(ints);//fraction of half the field of view
	real fy=ga/pixthetay*2./NY(ints);
	if(fabs(fx)>0.55||fabs(fy)>0.55){
		warning("sa %4ld iter %3d: wrapped: gx=%6.3f, gy=%6.3f ==> ", isa, ncall, fx, fy);
		fx=fx-floor(fx+0.5);
		fy=fy-floor(fy+0.5);
		warning("gx=%6.3f, gy=%6.3f\n", fx, fy);
		gr=pixthetax*NX(ints)/2*fx;
		ga=pixthetay*NY(ints)/2*fy;
		g[0]=gr*cx-ga*sx;
		g[1]=gr*sx+ga*cx;
	}
	return ncall;
}
/**
   MaxAP gradient estimate (shwfs_maxap()) of all the subapertures of a WFS.

   @param[in,out] pgrad The gradients (radian), x of all the subapertures then
   y. Allocated if NULL. The input is the initial guess. The gradients of
   subapertures with saa<saat are not changed.
   @param[in] ints The image of each subaperture, nsa*ncol: column model->icol
   is used, or column 0 if there is only one.
   @param[in] cfg The model and the noise.
*/
void shwfs_maxap_grad(dmat **pgrad, const dcell *ints, const shwfs_maxap_cfg_t *cfg){
	if(!cfg||!cfg->saa||!ints) error("ints and saa of cfg are required.\n");
	const long nsa=PN(cfg->saa);
	if(NX(ints)!=nsa){
		error("ints has %ld rows, but there are %ld subapertures.\n", NX(ints), nsa);
	}
	if(!*pgrad){
		*pgrad=dnew(nsa*2, 1);
	}else if(PN(*pgrad)!=nsa*2){
		error("pgrad has %ld elements, but there are %ld subapertures.\n", PN(*pgrad), nsa);
	}
	dmat *const *intsc=PCOLR(ints, cfg->model?cfg->model->icol:0);
	real *pgradx=P(*pgrad);
	real *pgrady=pgradx+nsa;
	for(long isa=0; isa<nsa; isa++){
		if(P(cfg->saa, isa)<cfg->saat) continue;
		real g[3]={pgradx[isa], pgrady[isa], 1};//warm restart
		shwfs_maxap(g, intsc[isa], isa, cfg);
		pgradx[isa]=g[0];
		pgrady[isa]=g[1];
	}
}
/**
   Linearity of a pixel processing algorithm: shift the spot of every
   subaperture by each of cfg->sep (pixel) along x, y, radial, and azimuthal
   directions, model the noise free images (shwfs_fotf_ints()), and compute the
   gradients with shwfs_grad() (cfg->grad) or MaxAP (cfg->maxap).

   The radial and azimuthal directions are those of model->srot, or x and y
   without it. The MaxAP initial guess is the true shift plus 0.1 pixel.

   @param[in] cfg The model, the algorithm, and the shifts.
   @return 4x2 cell: for the shift along x, y, radial, and azimuthal (rows), the
   gradients (pixel) along x/y and along radial/azimuthal (columns; NULL without
   model->srot), each nsep x 2nsa (x or radial of all subapertures then y or
   azimuthal). Newly allocated; the caller frees it.
*/
dcell *shwfs_linearity(const shwfs_linearity_cfg_t *cfg){
	if(!cfg||!cfg->model||(!cfg->grad&&!cfg->maxap)){
		error("model and either grad or maxap of cfg are required.\n");
	}
	const shwfs_fotf_cfg_t *model=cfg->model;
	shwfs_fotf_check(model);
	const long nsa=NX(model->fotf);
	const real pixthetax=model->pixthetax;
	const real pixthetay=model->pixthetay;
	const real *srot=model->srot?P(model->srot):NULL;
	dmat *sep=cfg->sep?dref(cfg->sep):dlinspace(-2, 0.1, 41);
	const long nsep=PN(sep);
	dcell *res=dcellnew(4, 2);
	dcell *ints=dcellnew(nsa, 1);
	for(long isa=0; isa<nsa; isa++){
		P(ints, isa)=dnew(model->dtf[0].pixpsax, model->dtf[0].pixpsay);
	}
	ccell *otf=ccellnew(NY(model->fotf), 1);
	dmat *g=dnew(nsa*2, 1);
	for(int dir=0; dir<4; dir++){
		dmat *gxy=P(res, dir, 0)=dnew(nsep, nsa*2);
		dmat *gra=srot?(P(res, dir, 1)=dnew(nsep, nsa*2)):NULL;
		for(long isep=0; isep<nsep; isep++){
			for(long isa=0; isa<nsa; isa++){
				const real cx=srot?cos(srot[isa]):1;
				const real sx=srot?sin(srot[isa]):0;
				real dgx=0, dgy=0;//shift of one pixel
				switch(dir){
				case 0: dgx=pixthetax; break;
				case 1: dgy=pixthetay; break;
				case 2: dgx=cx*pixthetax; dgy=sx*pixthetax; break;
				default: dgx=-sx*pixthetay; dgy=cx*pixthetay; break;
				}
				const real gx=dgx*P(sep, isep);
				const real gy=dgy*P(sep, isep);
				fotf_ints_do(P(ints, isa), otf, isa, gx, gy, 1, model);
				P(g, isa)=gx+pixthetax*0.1;//initial guess of MaxAP
				P(g, isa+nsa)=gy+pixthetay*0.1;
			}
			if(cfg->grad){
				dzero(g);
				shwfs_grad(&g, ints, cfg->grad);
			} else{
				shwfs_maxap_grad(&g, ints, cfg->maxap);
			}
			for(long isa=0; isa<nsa; isa++){
				const real g0=P(g, isa);
				const real g1=P(g, isa+nsa);
				P(gxy, isep, isa)=g0/pixthetax;
				P(gxy, isep, isa+nsa)=g1/pixthetay;
				if(gra){
					const real cx=cos(srot[isa]);
					const real sx=sin(srot[isa]);
					P(gra, isep, isa)=(g0*cx+g1*sx)/pixthetax;
					P(gra, isep, isa+nsa)=(-g0*sx+g1*cx)/pixthetay;
				}
			}
		}
	}
	dfree(g);
	ccellfree(otf);
	dcellfree(ints);
	dfree(sep);
	return res;
}
