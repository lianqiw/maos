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
#ifndef AOS_LIB_RECON_GPU_H
#define AOS_LIB_RECON_GPU_H
#include "tomo.h"
#include "dmfit.h"
#include "moaofit.h"
#include "fdpcg.h"
#include "atm_gpu.h"
/**
   \file recon_gpu.h

   Reconstruction in GPU, the equivalents of the CPU routines of tomo.h,
   dmfit.h, moaofit.h, fdpcg.h, and muv.h, for use outside of maos (e.g., from
   Python). Implemented in cuda/aos when compiled with CUDA (bin/aolib.so then
   includes them); otherwise the functions print an error and return NULL or do
   nothing. A handle keeps the GPU data, work arrays, and stream; the CPU
   objects it is made from must not be freed before it.

   The layers, DMs, and fitting pupil must be on square grids: the loc of each
   (xloc, aloc, floc) has all the points of its map (loc_create_map()), so that
   the vectors on the loc are the arrays on the map. The inputs and outputs are
   in CPU memory with the layout of the CPU routines. The GPU computes in
   single precision unless CUDA_DOUBLE is set.
*/

/**
   Tomography in GPU, made by gpu_tomo_new() from the inputs of the CPU
   operators (tomo_op_t, with xmap, the L2 of laplacian_map(), and gradient
   operators GP aligned with the subapertures) and freed by gpu_tomo_free().
   gpu_tomo_R(), gpu_tomo_Rt(), and gpu_tomo_L() work as tomo_R(), tomo_Rt(),
   and tomo_L(), and gpu_tomo_solve() as pcg() with tomo_L().
*/
typedef struct gpu_tomo_t gpu_tomo_t;
gpu_tomo_t *gpu_tomo_new(const tomo_op_t *op, const loccell *saloc, const fdpcg_t *fdpcg, int maxit, int cgwarm, int igpu);
void gpu_tomo_update(gpu_tomo_t *tomo, const tomo_op_t *op, const fdpcg_t *fdpcg);
void gpu_tomo_R(dcell **xout, gpu_tomo_t *tomo, const dcell *gin, real alpha);
void gpu_tomo_Rt(dcell **gout, gpu_tomo_t *tomo, const dcell *xin, real alpha);
void gpu_tomo_L(dcell **xout, gpu_tomo_t *tomo, const dcell *xin, real alpha);
real gpu_tomo_solve(dcell **x, gpu_tomo_t *tomo, const dcell *b);
void gpu_tomo_free(gpu_tomo_t *tomo);

/**
   DM fitting in GPU, made by gpu_dmfit_new() from a dmfit_t and freed by
   gpu_dmfit_free(). gpu_dmfit_rhs() and gpu_dmfit_lhs() work as dmfit_rhs() and
   dmfit_lhs(), and gpu_dmfit_solve() as dmfit_solve() with CG. Without xloc
   (ideal tomography), the OPD in the fitting directions is ray traced from the
   turbulence given by gpu_dmfit_set_atm() instead of the opd_fun of dmfit_t.
*/
typedef struct gpu_dmfit_t gpu_dmfit_t;
gpu_dmfit_t *gpu_dmfit_new(const dmfit_t *fit, const mapcell *acmap, const mapcell *xcmap, int maxit, int cgwarm, int igpu);
void gpu_dmfit_set_atm(gpu_dmfit_t *fit, const gpu_atm_t *atm, real dt, long isim);
void gpu_dmfit_rhs(dcell **xout, gpu_dmfit_t *fit, const dcell *xin, real alpha);
void gpu_dmfit_lhs(dcell **xout, gpu_dmfit_t *fit, const dcell *xin, real alpha);
real gpu_dmfit_solve(dcell **a, gpu_dmfit_t *fit, const dcell *x);
void gpu_dmfit_free(gpu_dmfit_t *fit);

/**
   MOAO DM fitting in GPU for a set of directions, made by gpu_moaofit_new()
   and freed by gpu_moaofit_free(). gpu_moaofit_solve() works as
   moaofit_solve() in each direction, with the OPD ray traced from the layers
   minus the common DMs.
*/
typedef struct gpu_moaofit_t gpu_moaofit_t;
gpu_moaofit_t *gpu_moaofit_new(const moaofit_t *fit, const loccell *xloc, const loccell *aloc,
	const dmat *thetax, const dmat *thetay, const dmat *hs, int igpu);
void gpu_moaofit_solve(dcell **a, gpu_moaofit_t *moao, const dcell *x, const dcell *ac);
void gpu_moaofit_free(gpu_moaofit_t *moao);

/**
   Fourier domain preconditioner in GPU, made by gpu_fdpcg_new() from an
   fdpcg_t made with half=1 and freed by gpu_fdpcg_free(). gpu_fdpcg_apply()
   works as fdpcg_apply().
*/
typedef struct gpu_fdpcg_t gpu_fdpcg_t;
gpu_fdpcg_t *gpu_fdpcg_new(const fdpcg_t *fdpcg, int igpu);
void gpu_fdpcg_apply(dcell **xout, gpu_fdpcg_t *fdpcg, const dcell *xin);
void gpu_fdpcg_free(gpu_fdpcg_t *fdpcg);

/**
   Solver of assembled matrices in GPU, made by gpu_muv_new() and freed by
   gpu_muv_free(). gpu_muv_solve() works as muv_solve(): Cholesky back
   substitution if L has the factor (muv_direct_prep()), the inverse if L has MI,
   otherwise CG with L->M.
*/
typedef struct gpu_muv_t gpu_muv_t;
gpu_muv_t *gpu_muv_new(const muv_t *L, const muv_t *R, int maxit, int igpu);
real gpu_muv_solve(dcell **x, gpu_muv_t *muv, const dcell *b);
void gpu_muv_free(gpu_muv_t *muv);
/**
   Ray tracing between grids in GPU (map2map of cuda/aos/prop_map.h), as
   prop_grid_map() in CPU: out+=alpha*H*in, from the grid of in at the height
   in->ht to the grid of out at the pupil, along the direction (thetax, thetay)
   of a source at the height hs (INFINITY for a natural guide star), with cubic
   interpolation if in->iac is set. With trans, in+=alpha*H'*out instead, the
   transpose, which is the adjoint of the forward ray tracing.
*/
void gpu_prop_grid_map(map_t *out, map_t *in, real thetax, real thetay, real hs, real alpha, int trans, int igpu);
#endif
