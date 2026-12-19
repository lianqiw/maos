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
/**
   \file cuda/aos/moao.cu
   MOAO DM fitting in GPU. See cuda/aos/moao.h.
*/
#include "moao.h"
/**
   Set up MOAO DM fitting in GPU for ndir directions: ray tracing operators
   from the tomography grid (hxp) and common DMs (hap) to each direction, and
   the MOAO DM operator (ha) with low rank terms and actuator slaving.

   @param[in] fit The MOAO fitting (aos/moaofit.h): NW and actslave.
   @param[in] amap_ The grid of the MOAO DM (of fit->cfg.aloc).
   @param[in] dir Array of ndir directions to fit for.
   @param[in] _ndir Number of directions.
   @param[in] fmap_ The grid of the fitting pupil (of fit->cfg.floc).
   @param[in] xmap_ The grid of each tomography layer, with its height.
   @param[in] amapc The grid of each common DM, with its height.
   @param[in] maxit_ Maximum number of CG iterations.
   @param[in] cgwarm_ Warm restart of CG.
*/
cumoao_t::cumoao_t(const moaofit_t* fit, const map_t* amap_, const dir_t* dir, int _ndir,
	const map_t* fmap_, const mapcell* xmap_, const mapcell* amapc, int maxit_, int cgwarm_)
	:cusolve_cg(maxit_, cgwarm_), W01(fit->cfg.W0, fit->cfg.W1, fmap_->nx), ndir(_ndir){
	amap=cugridcell(1, 1);
	amap[0]=amap_;
	cugrid_t fmap(fmap_);
	cugridcell xmap(NX(xmap_), 1);
	for(long ips=0; ips<NX(xmap_); ips++){
		xmap[ips]=P(xmap_, ips);
	}
	cugridcell amapcg(NX(amapc), 1);
	for(long idm=0; idm<NX(amapc); idm++){
		amapcg[idm]=P(amapc, idm);
	}
	if(fit->NW){
		cp2gpu(NW, P(fit->NW, 0));
		dotNW=curmat(NW.Ny(), 1);
	}
	if(fit->actslave){
		actslave=cusp(P(fit->actslave, 0), SP_CSR);
	}

	dir_t dir0;
	ha.init_l2d(fmap, &dir0, 1, amap);
	opdfit=curcell(1, 1, fmap.nx, fmap.ny);
	opdfit2=curcell(1, 1, fmap.nx, fmap.ny);

	hxp=Array<map2map>(ndir, 1);
	hap=Array<map2map>(ndir, 1);
	for(int idir=0; idir<ndir; idir++){
		hxp[idir].init_l2d(fmap, dir+idir, 1, xmap);
		hap[idir].init_l2d(fmap, dir+idir, 1, amapcg);
	}
	rhs=curcell(1, 1, amap[0].nx, amap[0].ny);
}
/**
   Solve the MOAO DM commands for each direction: fit the tomography output
   xin minus the common DM correction ain onto the MOAO DM with CG. xout[idir]
   receives the result.

   @param[in,out] xout MOAO DM commands for each direction. Used as warm
   restart if enabled and updated with the solution.
   @param[in] xin Tomography output.
   @param[in] ain Common DM commands.
   @param[in] stream CUDA stream.
   @return Always 0.
*/
Real cumoao_t::moao_solve(curccell& xout, const curcell& xin, const curcell& ain, stream_t& stream){
	for(int idir=0; idir<ndir; idir++){
		cuzero(opdfit.M(), stream);
		//cuwrite(xin, stream, "xin_%d", idir);
		//dbg("hxp[%d]\n", idir);
		hxp[idir].forward(opdfit.pm(stream), xin.pm(stream), 1.f, NULL, stream);//tomography
		//cuwrite(opdfit, stream, "opdfit0_%d", idir);
		//cuwrite(ain, stream, "ain_%d", idir);
		//dbg("hap[%d]\n", idir);
		hap[idir].forward(opdfit.pm(stream), ain.pm(stream), -1.f, NULL, stream);//minus common DM.
		//cuwrite(opdfit, stream, "opdfit1_%d", idir);
		W01.apply(opdfit2, opdfit, stream);
		//cuwrite(opdfit2, stream, "opdfit2_%d", idir);
		cuzero(rhs.M(), stream);
		ha.backward(opdfit2.pm(stream), rhs.pm(stream), 1, NULL, stream);
		//cuwrite(rhs, stream, "rhs_%d", idir);
		solve(xout[idir], rhs, stream);
		//cuwrite(xout[idir], stream, "xout_%d", idir);
		/*{
			static int ic=-1; ic++;
			cuwrite(xout[idir], stream, "xout_%d", ic);
			cuwrite(rhs, stream, "rhs_%d", ic);
			cuwrite(xin, stream, "xin_%d", ic);
			cuwrite(ain, stream, "ain_%d", ic);
			cuwrite(opdfit, stream, "opd_%d", ic);
			}*/
	}
	return 0;
}
/**
   Left hand side operator of MOAO fitting:
   xout=xout*beta+alpha*(HA'*W*HA+NW*NW'+actslave)*xin.

   @param[in,out] xout Output MOAO DM commands. Allocated if empty, otherwise
   scaled by beta and accumulated into.
   @param[in] beta Scaling factor of existing xout.
   @param[in] xin Input MOAO DM commands.
   @param[in] alpha Scaling factor of the operator.
   @param[in] stream CUDA stream.
*/
void cumoao_t::L(curcell& xout, Real beta, const curcell& xin, Real alpha, stream_t& stream){
	if(!xout){
		xout=curcell(1, 1, amap[0].nx, amap[0].ny);
	} else{
		Scale(xout.M(), beta, stream);
	}
	cuzero(opdfit.M(), stream);
	ha.forward(opdfit.pm(stream), xin.pm(stream), 1, NULL, stream);
	W01.apply(opdfit2, opdfit, stream);
	ha.backward(opdfit2.pm(stream), xout.pm(stream), alpha, NULL, stream);
	if(NW){
		curmv(dotNW(), 0, NW, xin.M()(), 't', 1, stream);
		curmv(xout.M()(), 1, NW, dotNW(), 'n', alpha, stream);
	}
	if(actslave){
		cuspmul(xout.M(), actslave, xin.M(), 1, 'n', alpha, stream);
	}
}

