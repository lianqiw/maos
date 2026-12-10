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
#ifndef AOS_CUDA_LIB_MOAO_H
#define AOS_CUDA_LIB_MOAO_H
#include "fit.h"
/**
   \file cuda/aos/moao.h
   MOAO DM fitting in GPU, as moaofit_solve() of aos/moaofit.h, for a set of
   directions with the tomography output and the common DMs on square grids.
*/
/**
   MOAO DM fitting in GPU, made from a moaofit_t and the grids. moao_solve()
   fits the DM in each direction to the tomography output minus the common DMs.
*/
class cumoao_t:private cusolve_cg{
private:
	w01_t W01;    /**<The aperture weighting on the fitting pupil*/
	curmat NW, dotNW;
	cugridcell amap;
	cusp actslave;
	curcell opdfit;
	curcell opdfit2;
	map2map ha;
	Array<map2map>hxp;
	Array<map2map>hap;
	int ndir;
	curcell rhs;
public:
	virtual void L(curcell& xout, Real beta, const curcell& xin, Real alpha, stream_t& stream);
	Real moao_solve(curccell& xout, const curcell& xin, const curcell& ain, stream_t& stream);
	cumoao_t(const moaofit_t* fit, const map_t* amap, const dir_t* dir, int ndir,
		const map_t* fmap, const mapcell* xmap, const mapcell* amapc, int maxit, int cgwarm);
	operator bool(){
		return amap?1:0;
	}
};
#endif
