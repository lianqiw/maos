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
#include "../sim/accphi.h"
#include "fit.h"


/**
   Set up DM fitting in GPU: ray tracing operators from the tomography grid
   (HXp) and DM grid (HA) to the fitting directions, with optional caching
   (fit.cachex, fit.cachedm), low rank terms (NW), actuator slaving, and fitting
   weights. Requires fit.square=1.

   @param[in] parms Simulation parameters. If NULL, an empty object is created.
   @param[in] recon Reconstruction data. If NULL, an empty object is created.
   @param[in] _grid Reconstruction geometry on GPU. Kept as a reference.
*/
cufit_grid::cufit_grid(const parms_t* parms, const recon_t* recon, const curecon_geom* _grid)
	:cusolve_cg(parms?parms->fit.maxit:0, parms?parms->fit.cgwarm:0), grid(_grid),
	nfit(0), dir(0){
	if(!parms||!recon) return;
	if(!parms->fit.square){
		error("cufit_grid requires parms->fit.square=1.\n");
	}
	/*Initialize*/
	const int ndm=parms->ndm;
	const int npsr=recon->npsr;
	nfit=parms->fit.nfit;

	if(parms->fit.cachedm){
		acmap=cugridcell(ndm, 1);
		for(int idm=0; idm<ndm; idm++){
			acmap[idm]=(recon->acmap->p[idm]);
		}
	}
	if(parms->sim.idealtomo){
		idealtomo=1;
		floc=culoc_t(recon->floc);
	}
	dir=new dir_t[nfit];
	for(int ifit=0; ifit<nfit; ifit++){
		dir[ifit].thetax=parms->fit.thetax->p[ifit];
		dir[ifit].thetay=parms->fit.thetay->p[ifit];
		dir[ifit].hs=parms->fit.hs->p[ifit];
		dir[ifit].skip=0;
	}
	/*Various*/
	if(recon->fit->NW){
		dmat* _fitNW=dcell2m(recon->fit->NW);
		cp2gpu(fitNW, _fitNW);
		dfree(_fitNW);
		dotNW=curmat(fitNW.Ny(), 1);
	}
	if(recon->fit->actslave){
		cp2gpu(actslave, recon->fit->actslave, 1);
	}
	tikcr=0;
	if(fabs(recon->fit->cfg.tikcr)>1.e-15){/*same as in setup_fit_matrix()*/
		long nact=0;
		for(int idm=0; idm<ndm; idm++){
			nact+=P(recon->fit->cfg.aloc, idm)->nloc;
		}
		tikcr=recon->fit->cfg.tikcr*4./nact;
	}
	if(recon->fit->actT){//HA in CPU includes actT, which the ray tracing below does not.
		cp2gpu(actT, recon->fit->actT, 1);
		dmact=curcell(ndm, 1, grid->anx, grid->any);
	}
	if(parms->fit.cachedm){
		NumArray<long> acnx(ndm), acny(ndm);
		for(int idm=0; idm<ndm; idm++){
			acnx[idm]=acmap[idm].nx;
			acny[idm]=acmap[idm].ny;
		}
		dmcache=curcell(ndm, 1, acnx(), acny());
	}
	if(parms->fit.cachex){
		NumArray<long>xcnx(npsr), xcny(npsr);
		for(int ips=0; ips<npsr; ips++){
			xcnx[ips]=grid->xcmap[ips].nx;
			xcny[ips]=grid->xcmap[ips].ny;
		}
		xcache=curcell(npsr, 1, xcnx(), xcny());
	}
	cp2gpu(fitwt, recon->fit->cfg.wt);

	opdfit=curcell(nfit, 1, grid->fmap.nx, grid->fmap.ny);
	opdfit2=curcell(nfit, 1, grid->fmap.nx, grid->fmap.ny);
	/*Data for ray tracing*/
	//dm -> floc
	if(parms->fit.cachex){
		hxp0.init_l2l(grid->xcmap, grid->xmap);
		hxp1.init_l2d(grid->fmap, dir, nfit, grid->xcmap);
	} else{
		hxp.init_l2d(grid->fmap, dir, nfit, grid->xmap);
	}
	if(parms->fit.cachedm){
		ha0.init_l2l(acmap, grid->amap);
		ha1.init_l2d(grid->fmap, dir, nfit, acmap);
	} else{
		ha.init_l2d(grid->fmap, dir, nfit, grid->amap);
	}
}

/*
  Todo: share the ground layer which is both matched and same.
*/

/**
   Do HXp operation, opdfit=Hxp*xin. With idealtomo, opdfit is instead
   obtained by ray tracing the atmosphere directly and xin is not used.

   @param[in] xin Tomography layers.
   @param[in] stream CUDA stream.
*/
void cufit_grid::do_hxp(const curcell& xin, stream_t& stream){
	cuzero(opdfit.M(), stream);
	if(idealtomo){//DM fiting from turbulence directly (bypasses tomography)
		for(int ifit=0; ifit<nfit; ifit++){
			atm2loc(opdfit[ifit](), floc, dir[ifit].hs, 0,
				dir[ifit].thetax, dir[ifit].thetay,
				0, 0, grid->dt, grid->reconisim, 1, stream);
		}
	} else{
		if(xcache){//caching
			cuzero(xcache.M(), stream);
			hxp0.forward(xcache.pm, xin.pm, 1, NULL, stream);
			hxp1.forward(opdfit.pm, xcache.pm, 1, NULL, stream);
		} else{
			hxp.forward(opdfit.pm, xin.pm, 1, NULL, stream);
		}
	}
}
/**
   Do HXp' operation, xout+=alpha*Hxp'*W*opdfit2 where W is the fitting
   direction weight.

   @param[in,out] xout Tomography layers to accumulate into (the cell is const
   but its data is modified).
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
*/
void cufit_grid::do_hxpt(const curcell& xout, Real alpha, stream_t& stream){
	if(xcache){
		cuzero(xcache.M(), stream);
		hxp1.backward(opdfit2.pm, xcache.pm, alpha, fitwt(), stream);
		hxp0.backward(xcache.pm, xout.pm, 1, NULL, stream);
	} else{
		hxp.backward(opdfit2.pm, xout.pm, alpha, fitwt(), stream);
	}
}

/**
   opdfit=HA*xin0: ray trace DM commands xin0, after the actuator treatment
   actT if any (as in the CPU HA), to the fitting directions, through dmcache
   if enabled.

   @param[in] xin0 DM commands.
   @param[in] stream CUDA stream.
*/
void cufit_grid::do_ha(const curcell& xin0, stream_t& stream){
	cuzero(opdfit.M(), stream);
	const curcell* pxin=&xin0;
	if(actT){//xin=actT*xin0
		cuzero(dmact.M(), stream);
		cuspmul(dmact.M(), actT, xin0.M(), 1, 'n', 1, stream);
		pxin=&dmact;
	}
	const curcell& xin=*pxin;
	if(dmcache){
	/*xout->dmcache*/
		cuzero(dmcache.M(), stream);
		ha0.forward(dmcache.pm, xin.pm, 1.f, NULL, stream);
		/*dmcache->opdfit*/
		ha1.forward(opdfit.pm, dmcache.pm, 1.f, NULL, stream);
	} else{
	/*xout->opfit*/
		ha.forward(opdfit.pm, xin.pm, 1.f, NULL, stream);
	}
}

/**
   Do HA' operation, xout0+=alpha*HA'*W*opdfit2 where W is the fitting direction
   weight and HA includes the actuator treatment actT if any.

   @param[in,out] xout0 DM commands to accumulate into.
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
*/
void cufit_grid::do_hat(curcell& xout0, Real alpha, stream_t& stream){
	curcell& xout=actT?dmact:xout0;//xout0+=actT'*xout
	if(actT) cuzero(dmact.M(), stream);
	if(dmcache){
		/*opdfit2->dmcache*/
		cuzero(dmcache.M(), stream);
		ha1.backward(opdfit2.pm, dmcache.pm, alpha, fitwt(), stream);
		/*dmcache->xout*/
		ha0.backward(dmcache.pm, xout.pm, 1, NULL, stream);
	} else{
		/*opfit2->xout	*/
		ha.backward(opdfit2.pm, xout.pm, alpha, fitwt(), stream);
	}
	if(actT){
		cuspmul(xout0.M(), actT, dmact.M(), 1, 't', 1, stream);
	}
}

/**
   Right hand side operator: xout=xout*beta+alpha*HA'*W*HXp*xin, mapping
   tomography layers xin to DM space. xout is allocated if empty.

   @param[in,out] xout Output. Allocated if empty, otherwise scaled by beta and accumulated into.
   @param[in] beta Scaling factor of existing xout.
   @param[in] xin Input tomography layers.
   @param[in] alpha Scaling factor of the operator.
   @param[in] stream CUDA stream.
*/
void cufit_grid::R(curcell& xout, Real beta, curcell& xin, Real alpha, stream_t& stream){
	if(!xout){
		xout=curcell(grid->ndm, 1, grid->anx, grid->any);
	} else{
		Scale(xout.M(), beta, stream);
	}
	do_hxp(xin, stream);//xin->opdfit. 153 us
	//cuwrite(opdfit, stream, "GPU_FitR_x1");
	grid->W01.apply(opdfit2, opdfit, stream);//opdfit->opdfit2. 123 us
	//cuwrite(opdfit2, stream, "GPU_FitR_x2");//Notice that the weighting per direction is applied at the next step(HA^T)
	/*{
		cuzero(opdfit2.M(), stream); 
		CUDA_SYNC_STREAM;
		Real one=1e-7; 
		long nx=opdfit2[0].Nx();
		DO(cudaMemcpy(opdfit2.M()()+opdfit2.M().N()-1, &one, sizeof(Real), H2D));
		CUDA_SYNC_STREAM;
	}*/
	do_hat(xout, alpha, stream);//opdfit2->xout. 390 us
	//cuwrite(xout, stream, "GPU_FitR_x3");
}
/**
   Transpose of the right hand side operator: xout=xout*beta+alpha*HXp'*W*HA*xin,
   mapping DM commands xin to tomography layers. xout is allocated if empty.

   @param[in,out] xout Output. Allocated if empty, otherwise scaled by beta and accumulated into.
   @param[in] beta Scaling factor of existing xout.
   @param[in] xin Input DM commands.
   @param[in] alpha Scaling factor of the operator.
   @param[in] stream CUDA stream.
*/
void cufit_grid::Rt(curcell& xout, Real beta, const curcell& xin, Real alpha, stream_t& stream){
	if(!xout){
		xout=curcell(grid->npsr, 1, grid->xnx, grid->xny);
	} else{
		Scale(xout.M(), beta, stream);
	}
	do_ha(xin, stream);
	grid->W01.apply(opdfit2, opdfit, stream);
	do_hxpt(xout, alpha, stream);
}
/**
   Left hand side operator: xout=xout*beta+alpha*(HA'*W*HA+NW*NW'+actslave+tikcr)*xin.
   xout is allocated if empty.

   @param[in,out] xout Output. Allocated if empty, otherwise scaled by beta and accumulated into.
   @param[in] beta Scaling factor of existing xout.
   @param[in] xin Input DM commands.
   @param[in] alpha Scaling factor of the operator.
   @param[in] stream CUDA stream.
*/
void cufit_grid::L(curcell& xout, Real beta, const curcell& xin, Real alpha, stream_t& stream){
	const int ndm=grid->ndm;
	ctoc_init(10);
	if(!xout){
		xout=curcell(ndm, 1, grid->anx, grid->any);
	} else{
		Scale(xout.M(), beta, stream);
	}
	do_ha(xin, stream);//112 us
	ctoc("HA");
	grid->W01.apply(opdfit2, opdfit, stream);
	ctoc("W");
	do_hat(xout, alpha, stream);//390 us
	ctoc("HAT");
	if(fitNW){
		curmv(dotNW(), 0, fitNW, xin.M()(), 't', 1, stream);
		curmv(xout.M()(), 1, fitNW, dotNW(), 'n', alpha, stream);
	}
	ctoc("NW");
	if(actslave){
		cuspmul(xout.M(), actslave, xin.M(), 1, 'n', alpha, stream);
	}
	if(tikcr){
		Add(xout.M(), (Real)1, xin.M(), alpha*tikcr, stream);
	}
	ctoc("SL");
	ctoc_final("FitL");
}

