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
#include "fit.h"
#include "accphi.h"
/**
   \file cuda/aos/fit.cu
   DM fitting in GPU. See cuda/aos/fit.h.
*/
/**
   Copy the bilinear weighting W0 (sparse) and W1 (vector) to GPU. W0 of
   fully illuminated points is represented by the constant W0v and index list
   W0f, while that of partially illuminated points is kept as sparse W0p.

   @param[in] R_W0 Sparse bilinear weighting W0.
   @param[in] R_W1 Vector weighting W1 for piston removal.
   @param[in] R_nxx Size of the fitting grid along x.
*/
w01_t::w01_t(const dsp* R_W0, const dmat* R_W1, int R_nxx){
	nxx=R_nxx;
	if(!R_W0||!R_W1){
		error("R0, R1 must not be empty\n");
	}
	cp2gpu(W1, R_W1);
	if(1){
	/*W0 of partially illuminates points are stored as sparse matrix in W0p in
	  GPU. Indices of fully illuminated points are stored in W0f.*/
		spint* pp=R_W0->pp;
		spint* pi=R_W0->pi;
		real* px=R_W0->px;
		dsp* W0new=dspnew(R_W0->nx, R_W0->ny, R_W0->nzmax);
		spint* pp2=W0new->pp;
		spint* pi2=W0new->pi;
		real* px2=W0new->px;
		//int *full;
		Array<int> full(R_W0->ny, 1);
		//#define W0_BW 1
		real W1max=dmax(R_W1);
		real thres=W1max*(1.f-1e-6);
		W0v=(Real)(W1max*4./9.);//max of W0 is 4/9 of max of W1. 
		int count=0;
		int count2=0;
		for(int ic=0; ic<R_W0->ny; ic++){
			pp2[ic]=count;
			if(R_W1->p[ic]>thres){
				full[count2]=ic;
				count2++;
			} else{
				int nv=pp[ic+1]-pp[ic];
				memcpy(pi2+count, pi+pp[ic], sizeof(spint)*nv);
				memcpy(px2+count, px+pp[ic], sizeof(real)*nv);
				count+=nv;
			}
		}
		pp2[R_W0->ny]=count;
		W0new->nzmax=count;
		//W0new is the transpose of W0p.
		dsp* W0new2=dsptrans(W0new); dspfree(W0new);
		W0p=cusp(W0new2);
		cp2gpu(W0f, full(), count2, 1);
		dspfree(W0new2);
		//cudaFreeHost(full);
	} else{
		W0p=cusp(R_W0);
	}
}
/**
   Partial sums of res_vec[i]=sum_j(as[i][j]*b[j]); i is bid_y():
   part[i*gdim_x()+bid_x()], added in a fixed order by reduce_part_add().
   Shared memory of bdim_x() Real is required.

   @param[out] part Partial sums of each block.
   @param[in] as Input vectors, each of length n, stored consecutively.
   @param[in] b Input vector of length n.
   @param[in] n Length of each vector.
*/
__global__ void
inn_multi_do(Acc* part, const Real* as, const Real* b, const int n){
	extern __shared__ Real sb[];
	const Real* a=as+n*bid_y();
	Real s=0;//accumulate in a register
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=bdim_x()*gdim_x()){
		s+=a[i]*b[i];
	}
	sb[tid_x()]=s;
	for(int step=(bdim_x()>>1);step>0;step>>=1){
		__syncthreads();
		if(tid_x()<step){
			sb[tid_x()]+=sb[tid_x()+step];
		}
	}
	if(tid_x()==0){
		part[bid_y()*gdim_x()+bid_x()]=sb[0];
	}
}
/**
   a[i][j]=b[j]*beta1[i]*beta2; i is bid_y().

   @param[out] as Output vectors, each of length n, stored consecutively.
   @param[in] b Input vector of length n.
   @param[in] beta1 Scaling factor per output vector.
   @param[in] beta2 Common scaling factor.
   @param[in] n Length of each vector.
*/
__global__ void
assign_multi_do(Real* as, const Real* b, Real* beta1, Real beta2, int n){
	Real* a=as+bid_y()*n;
	Real beta=beta1[bid_y()]*beta2;
	const int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=step){
		a[i]=b[i]*beta;
	}
}
/**
   Apply W0 for fully illuminated points: out+=W0v*(bilinear weighted
   neighborhood of in). Fully illuminated points are surrounded by partially
   illuminated points. So unexpected wrapover won't happen. Direction index is
   bid_y().

   @param[in,out] outs Output, ntot per direction, accumulated into.
   @param[in] ins Input, ntot per direction.
   @param[in] W0f Indices of fully illuminated points.
   @param[in] W0v Value of W0 at fully illuminated points.
   @param[in] nx Grid size along x.
   @param[in] ntot Number of points per direction.
   @param[in] nW0f Number of fully illuminated points.
*/
__global__ void
apply_W0_do(Real* outs, const Real* ins, const int* W0f, Real W0v, int nx, int ntot, int nW0f){
	Real* out=outs+bid_y()*ntot;
	const Real* in=ins+bid_y()*ntot;
	const int step=bdim_x()*gdim_x();
	for(int k=bid_x()*bdim_x()+tid_x(); k<nW0f; k+=step){
		int i=W0f[k];
		out[i]+=W0v*(in[i]
			+0.25f*(in[i-1]+in[i+1]+in[i-nx]+in[i+nx])
			+0.0625*(in[i-nx-1]+in[i-nx+1]+in[i+nx-1]+in[i+nx+1]));
	}
}
/**
   xout=w0*xin - w1*(w1'*xin).
   Notice that the weighting per direction is applied at the next step (HA^T)

   @param[out] xout Output, must be allocated and contiguous. Overwritten.
   @param[in] xin Input, contiguous, one column per direction.
   @param[in] stream CUDA stream.
*/
void w01_t::apply(curcell& xout, const curcell& xin, stream_t& stream) const{
	int ndir=xin.Nx();
	if(pis.Nx()<ndir){
		pis=curmat(ndir, 1);
	} else{
		pis.Zero(stream);
	}
	//Apply W1: Piston removal
	{//deterministic: the partial sums of the blocks are added in a fixed order
		const int nblock=32;
		Acc* ppart=part.get((long)nblock*ndir, stream);
		inn_multi_do<<<dim3(nblock, ndir), dim3(DIM_REDUCE), DIM_REDUCE*sizeof(Real), stream>>>
			(ppart, xin.M()(), W1(), W1.Nx());
		reduce_part_done(pis(), ppart, nblock, ndir, &part, stream);
	}
	assign_multi_do<<<dim3(32, ndir), dim3(256), 0, stream>>>
		(xout.M()(), W1(), pis(), -1, W1.Nx());
	//Apply W0: bilinar-weighting
	if(W0f){
		apply_W0_do<<<dim3(16, ndir), dim3(256, 1), 0, stream>>>
			(xout.M()(), xin.M()(), W0f(), W0v, nxx, W1.Nx(), W0f.Nx());
	}
	if(W0p){
		cuspmul(xout.M(), W0p, xin.M(), ndir, 'n', 1.f, stream);
	}
}

/**
   Set up DM fitting in GPU: ray tracing operators from the layers (HXp) and
   the DMs (HA) to the fitting directions, with optional cache grids, low rank
   terms (NW), actuator slaving and treatment (actT), Tikhonov regularization,
   and the fitting weights, from fit.

   @param[in] fit The DM fitting (aos/dmfit.h).
   @param[in] amap_ Grid of each DM (of fit->cfg.aloc), with its height.
   @param[in] xmap_ Grid of each layer (of fit->cfg.xloc), with its height. NULL for ideal tomography (set_atm()).
   @param[in] fmap_ Grid of the fitting pupil (of fit->cfg.floc).
   @param[in] acmap_ Cache grid of each DM. NULL to disable.
   @param[in] xcmap_ Cache grid of each layer. NULL to disable.
   @param[in] maxit_ Maximum number of CG iterations.
   @param[in] cgwarm_ Warm restart of CG.
*/
cufit_t::cufit_t(const dmfit_t* fit, const mapcell* amap_, const mapcell* xmap_, const map_t* fmap_,
	const mapcell* acmap_, const mapcell* xcmap_, int maxit_, int cgwarm_)
	:cusolve_cg(maxit_, cgwarm_), fmap(fmap_), ndm(0), npsr(0),
	W01(fit?fit->cfg.W0:NULL, fit?fit->cfg.W1:NULL, fmap_?fmap_->nx:0), atm(NULL), dt(0), isim(0),
	nfit(0), dir(0){
	if(!fit||!amap_||!fmap_){
		error("Invalid input: fit, amap, and fmap are required\n");
	}
	const dmfit_cfg_t* cfg=&fit->cfg;
	ndm=NX(amap_);
	amap=cugridcell(ndm, 1);
	anx.init(ndm, 1);
	any.init(ndm, 1);
	for(int idm=0; idm<ndm; idm++){
		amap[idm]=P(amap_, idm);
		anx[idm]=P(amap_, idm)->nx;
		any[idm]=P(amap_, idm)->ny;
	}
	if(xmap_){
		npsr=NX(xmap_);
		xmap=cugridcell(npsr, 1);
		xnx.init(npsr, 1);
		xny.init(npsr, 1);
		for(int ips=0; ips<npsr; ips++){
			xmap[ips]=P(xmap_, ips);
			xnx[ips]=P(xmap_, ips)->nx;
			xny[ips]=P(xmap_, ips)->ny;
		}
	}else{
		floc=culoc_t(cfg->floc);//ideal tomography: ray tracing from the turbulence
	}
	nfit=PN(cfg->thetax);
	if(acmap_){
		acmap=cugridcell(ndm, 1);
		for(int idm=0; idm<ndm; idm++){
			acmap[idm]=P(acmap_, idm);
		}
	}
	if(xcmap_&&xmap_){
		xcmap=cugridcell(npsr, 1);
		for(int ips=0; ips<npsr; ips++){
			xcmap[ips]=P(xcmap_, ips);
		}
	}
	dir=new dir_t[nfit];
	for(int ifit=0; ifit<nfit; ifit++){
		dir[ifit].thetax=P(cfg->thetax, ifit);
		dir[ifit].thetay=P(cfg->thetay, ifit);
		dir[ifit].hs=P(cfg->hs, ifit);
		dir[ifit].skip=0;
	}
	/*Various*/
	if(fit->NW){
		dmat* _fitNW=dcell2m(fit->NW);
		cp2gpu(fitNW, _fitNW);
		dfree(_fitNW);
		dotNW=curmat(fitNW.Ny(), 1);
	}
	if(fit->actslave){
		cp2gpu(actslave, fit->actslave, SP_CSR);
	}
	tikcr=0;
	if(fabs(cfg->tikcr)>1.e-15){/*same as in setup_fit_matrix()*/
		long nact=0;
		for(int idm=0; idm<ndm; idm++){
			nact+=P(cfg->aloc, idm)->nloc;
		}
		tikcr=cfg->tikcr*4./nact;
	}
	if(fit->actT){//HA in CPU includes actT, which the ray tracing below does not.
		cp2gpu(actT, fit->actT, SP_CSR|SP_CSC);//y=actT*x and y=actT'*x
		dmact=curcell(ndm, 1, anx(), any());
	}
	if(acmap){
		NumArray<long> acnx(ndm), acny(ndm);
		for(int idm=0; idm<ndm; idm++){
			acnx[idm]=acmap[idm].nx;
			acny[idm]=acmap[idm].ny;
		}
		dmcache=curcell(ndm, 1, acnx(), acny());
	}
	if(xcmap){
		NumArray<long>xcnx(npsr), xcny(npsr);
		for(int ips=0; ips<npsr; ips++){
			xcnx[ips]=xcmap[ips].nx;
			xcny[ips]=xcmap[ips].ny;
		}
		xcache=curcell(npsr, 1, xcnx(), xcny());
	}
	cp2gpu(fitwt, cfg->wt);

	opdfit=curcell(nfit, 1, fmap.nx, fmap.ny);
	opdfit2=curcell(nfit, 1, fmap.nx, fmap.ny);
	/*Data for ray tracing*/
	//dm -> floc
	if(xmap){
		if(xcmap){
			hxp0.init_l2l(xcmap, xmap);
			hxp1.init_l2d(fmap, dir, nfit, xcmap);
		} else{
			hxp.init_l2d(fmap, dir, nfit, xmap);
		}
	}
	if(acmap){
		ha0.init_l2l(acmap, amap);
		ha1.init_l2d(fmap, dir, nfit, acmap);
	} else{
		ha.init_l2d(fmap, dir, nfit, amap);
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
void cufit_t::do_hxp(const curcell& xin, stream_t& stream){
	cuzero(opdfit.M(), stream);
	if(!xmap){//DM fiting from turbulence directly (bypasses tomography)
		if(!atm) error("The turbulence is not set (set_atm())\n");
		for(int ifit=0; ifit<nfit; ifit++){
			atm->prop(opdfit[ifit](), floc, dir[ifit].hs, 0,
				dir[ifit].thetax, dir[ifit].thetay,
				0, 0, dt, isim, 1, stream);
		}
	} else{
		if(xcache){//caching
			cuzero(xcache.M(), stream);
			hxp0.forward(xcache.pm(stream), xin.pm(stream), 1, NULL, stream);
			hxp1.forward(opdfit.pm(stream), xcache.pm(stream), 1, NULL, stream);
		} else{
			hxp.forward(opdfit.pm(stream), xin.pm(stream), 1, NULL, stream);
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
void cufit_t::do_hxpt(const curcell& xout, Real alpha, stream_t& stream){
	if(xcache){
		cuzero(xcache.M(), stream);
		hxp1.backward(opdfit2.pm(stream), xcache.pm(stream), alpha, fitwt(), stream);
		hxp0.backward(xcache.pm(stream), xout.pm(stream), 1, NULL, stream);
	} else{
		hxp.backward(opdfit2.pm(stream), xout.pm(stream), alpha, fitwt(), stream);
	}
}

/**
   opdfit=HA*xin0: ray trace DM commands xin0, after the actuator treatment
   actT if any (as in the CPU HA), to the fitting directions, through dmcache
   if enabled.

   @param[in] xin0 DM commands.
   @param[in] stream CUDA stream.
*/
void cufit_t::do_ha(const curcell& xin0, stream_t& stream){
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
		ha0.forward(dmcache.pm(stream), xin.pm(stream), 1.f, NULL, stream);
		/*dmcache->opdfit*/
		ha1.forward(opdfit.pm(stream), dmcache.pm(stream), 1.f, NULL, stream);
	} else{
	/*xout->opfit*/
		ha.forward(opdfit.pm(stream), xin.pm(stream), 1.f, NULL, stream);
	}
}

/**
   Do HA' operation, xout0+=alpha*HA'*W*opdfit2 where W is the fitting direction
   weight and HA includes the actuator treatment actT if any.

   @param[in,out] xout0 DM commands to accumulate into.
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
*/
void cufit_t::do_hat(curcell& xout0, Real alpha, stream_t& stream){
	curcell& xout=actT?dmact:xout0;//xout0+=actT'*xout
	if(actT) cuzero(dmact.M(), stream);
	if(dmcache){
		/*opdfit2->dmcache*/
		cuzero(dmcache.M(), stream);
		ha1.backward(opdfit2.pm(stream), dmcache.pm(stream), alpha, fitwt(), stream);
		/*dmcache->xout*/
		ha0.backward(dmcache.pm(stream), xout.pm(stream), 1, NULL, stream);
	} else{
		/*opfit2->xout	*/
		ha.backward(opdfit2.pm(stream), xout.pm(stream), alpha, fitwt(), stream);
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
void cufit_t::R(curcell& xout, Real beta, curcell& xin, Real alpha, stream_t& stream){
	if(!xout){
		xout=curcell(ndm, 1, anx(), any());
	} else{
		Scale(xout.M(), beta, stream);
	}
	do_hxp(xin, stream);//xin->opdfit. 153 us
	//cuwrite(opdfit, stream, "GPU_FitR_x1");
	W01.apply(opdfit2, opdfit, stream);//opdfit->opdfit2. 123 us
	//cuwrite(opdfit2, stream, "GPU_FitR_x2");//Notice that the weighting per direction is applied at the next step(HA^T)
	/*{
		cuzero(opdfit2.M(), stream); 
		CUDA_SYNC_STREAM;
		Real one=1e-7; 
		long nx=opdfit2[0].Nx();
		cu_h2d(opdfit2.M()()+opdfit2.M().N()-1, &one, 1);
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
void cufit_t::Rt(curcell& xout, Real beta, const curcell& xin, Real alpha, stream_t& stream){
	if(!xout){
		xout=curcell(npsr, 1, xnx(), xny());
	} else{
		Scale(xout.M(), beta, stream);
	}
	do_ha(xin, stream);
	W01.apply(opdfit2, opdfit, stream);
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
void cufit_t::L(curcell& xout, Real beta, const curcell& xin, Real alpha, stream_t& stream){
	ctoc_init(10);
	if(!xout){
		xout=curcell(ndm, 1, anx(), any());
	} else{
		Scale(xout.M(), beta, stream);
	}
	do_ha(xin, stream);//112 us
	ctoc("HA");
	W01.apply(opdfit2, opdfit, stream);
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

