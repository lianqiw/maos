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
#ifndef AOS_CUDA_LIB_ACCPHI_H
#define AOS_CUDA_LIB_ACCPHI_H
#include "../math/cumath.h"
#include "cpu.h"
#include "prop_map.h"
/**
   \file cuda/aos/accphi.h
   Ray tracing from maps to locations in GPU.
*/
void map2loc(const cumap_t& map, const culoc_t& loc, Real* phiout,
	Real alpha, Real dispx, Real dispy, Real scale, int wrap, cudaStream_t stream);
void mapcell2loc(Real* phiout, const Array<culoc_t>& locarr, const cumapcell& cudm, 
	Real hs, Real hc, Real thetax, Real thetay,
	Real misregx, Real misregy, Real dmalpha, cudaStream_t stream);
void mapcell2loc(Real* phiout, const culoc_t& locout, const cumapcell& cudm, 
	Real hs, Real hc, Real thetax, Real thetay,
	Real misregx, Real misregy, Real dmalpha, cudaStream_t stream);
#define KARG_COMMON const Real (*restrict loc)[2], const int nloc, const Real dxi, const Real dyi, const Real dispx, const Real dispy, const Real alpha
__global__ void map2loc_linear(Real* restrict out, const Real* restrict in, const int nx, const int ny, KARG_COMMON);
__global__ void map2loc_linear(Real* restrict out, const Comp* restrict in, const int nx, const int ny, KARG_COMMON);
__global__ void map2loc_linear_nocheck(Real* restrict out, const Real* restrict in, const int nx, const int ny, KARG_COMMON);
__global__ void map2loc_linear_wrap(Real* restrict out, const Real* restrict in, const int nx, const int ny, KARG_COMMON);
/**
   One layer of map2loc_layers(): the arguments of map2loc_linear_wrap(),
   map2loc_linear_nocheck(), map2loc_linear() (real input), or map2loc_cubic(),
   per mode.
*/
struct map2loc_layer_t{
	const Real(*loc)[2];/**<Coordinates of output points*/
	const Real* map;/**<Input map, nx*ny*/
	int nx;         /**<Map size along x*/
	int ny;         /**<Map size along y*/
	Real dxi;       /**<Scaling of loc x to map grid index*/
	Real dyi;       /**<Scaling of loc y to map grid index*/
	Real dispx;     /**<Displacement along x in map grid index*/
	Real dispy;     /**<Displacement along y in map grid index*/
	Real alpha;     /**<Scaling factor*/
	const Real* cc; /**<Cubic interpolation coefficients (5 elements) in device memory, for mode 3*/
	int mode;       /**<0: periodic map (wrap), 1: no boundary check, 2: boundary check, 3: cubic with boundary check*/
};
#define MAP2LOC_NLAYER 16 /**<Maximum number of layers in one map2loc_layers()*/
/**
   The layers of map2loc_layers(), passed by value.
*/
struct map2loc_layers_t{
	int n;          /**<Number of layers*/
	map2loc_layer_t l[MAP2LOC_NLAYER];/**<The layers*/
};
map2loc_layer_t map2loc_layer(const cumap_t& map, const culoc_t& loc, Real alpha, Real dispx, Real dispy, Real scale);
void map2loc_layers_add(map2loc_layers_t& layers, const map2loc_layer_t& layer, Real* phiout, int nloc, cudaStream_t stream);
void map2loc_layers_done(map2loc_layers_t& layers, Real* phiout, int nloc, cudaStream_t stream);
#endif
