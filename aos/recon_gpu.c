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
#include "recon_gpu.h"
/*
  Placeholders, compiled only without CUDA (aos/Makefile.am). With
  CUDA, the functions are in cuda/aos.
*/
/**
   Copy the tomography operators to a GPU (cuda/aos/aolib_gpu.cu).

   @param[in] op The inputs of the CPU operators, with xmap, the L2 of laplacian_map() on xmap, and ploc->map.
   @param[in] saloc Subaperture locations (lower left corners) of each WFS, aligned with ploc.
   @param[in] fdpcg Preconditioner for gpu_tomo_solve(), made by fdpcg_new() with half=1. May be NULL.
   @param[in] maxit Maximum number of CG iterations of gpu_tomo_solve().
   @param[in] cgwarm Warm restart of CG from the input of gpu_tomo_solve().
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
gpu_tomo_t *gpu_tomo_new(const tomo_op_t *op, const loccell *saloc, const fdpcg_t *fdpcg, int maxit, int cgwarm, int igpu){
	(void)op; (void)saloc; (void)fdpcg; (void)maxit; (void)cgwarm; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Update the tomography in GPU after the wind (op->vx, op->vy, op->delay) or
   the preconditioner changes.

   @param[in] tomo The handle.
   @param[in] op The inputs of the CPU operators, the same as for gpu_tomo_new() except the wind.
   @param[in] fdpcg The updated preconditioner. May be NULL.
*/
void gpu_tomo_update(gpu_tomo_t *tomo, const tomo_op_t *op, const fdpcg_t *fdpcg){
	(void)tomo; (void)op; (void)fdpcg;
	warning("Not compiled with CUDA.\n");
}
/**
   Right hand side of tomography in GPU, as tomo_R(): xout+=alpha*R*gin.

   @param[in,out] xout The layers (nps), accumulated into. Allocated if NULL.
   @param[in] tomo The handle.
   @param[in] gin The gradients of each WFS.
   @param[in] alpha Scaling.
*/
void gpu_tomo_R(dcell **xout, gpu_tomo_t *tomo, const dcell *gin, real alpha){
	(void)xout; (void)tomo; (void)gin; (void)alpha;
	warning("Not compiled with CUDA.\n");
}
/**
   Transpose of the right hand side of tomography in GPU, as tomo_Rt():
   gout+=alpha*R'*xin.

   @param[in,out] gout The gradients of each WFS, accumulated into. Allocated if NULL.
   @param[in] tomo The handle.
   @param[in] xin The layers.
   @param[in] alpha Scaling.
*/
void gpu_tomo_Rt(dcell **gout, gpu_tomo_t *tomo, const dcell *xin, real alpha){
	(void)gout; (void)tomo; (void)xin; (void)alpha;
	warning("Not compiled with CUDA.\n");
}
/**
   Left hand side of tomography in GPU, as tomo_L(): xout+=alpha*L*xin.

   @param[in,out] xout The layers, accumulated into. Allocated if NULL.
   @param[in] tomo The handle.
   @param[in] xin The layers.
   @param[in] alpha Scaling.
*/
void gpu_tomo_L(dcell **xout, gpu_tomo_t *tomo, const dcell *xin, real alpha){
	(void)xout; (void)tomo; (void)xin; (void)alpha;
	warning("Not compiled with CUDA.\n");
}
/**
   Solve L*x=b of tomography with CG in GPU (with the preconditioner if given
   to gpu_tomo_new()).

   @param[in,out] x The layers. The initial guess with cgwarm. Allocated if NULL.
   @param[in] tomo The handle.
   @param[in] b The right hand side, e.g., from gpu_tomo_R().
   @return The residual relative to b.
*/
real gpu_tomo_solve(dcell **x, gpu_tomo_t *tomo, const dcell *b){
	(void)x; (void)tomo; (void)b;
	warning("Not compiled with CUDA.\n");
	return 0;
}
/**
   Free the handle made by gpu_tomo_new().

   @param[in] tomo The handle.
*/
void gpu_tomo_free(gpu_tomo_t *tomo){
	(void)tomo;
}
/**
   Copy the DM fitting to a GPU (cuda/aos/aolib_gpu.cu).

   @param[in] fit The DM fitting with aloc and floc (and xloc unless the turbulence is set by
   gpu_dmfit_set_atm()) on square grids, with the height of each layer and DM in ht.
   @param[in] acmap Grid of each DM that its commands are interpolated to before the ray tracing
   (geometry only; usually at the sampling of floc), or NULL. It interpolates twice.
   @param[in] xcmap Grid of each layer, as acmap, or NULL.
   @param[in] maxit Maximum number of CG iterations of gpu_dmfit_solve().
   @param[in] cgwarm Warm restart of CG from the input of gpu_dmfit_solve().
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
gpu_dmfit_t *gpu_dmfit_new(const dmfit_t *fit, const mapcell *acmap, const mapcell *xcmap, int maxit, int cgwarm, int igpu){
	(void)fit; (void)acmap; (void)xcmap; (void)maxit; (void)cgwarm; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Set the turbulence for the DM fitting without layers (ideal tomography): the
   OPD in the fitting directions is ray traced from it at step isim.

   @param[in] fit The handle, made from a dmfit_t without xloc.
   @param[in] atm The turbulence in the same GPU (gpu_atm_new()); not owned.
   @param[in] dt The time step (s) for the wind.
   @param[in] isim The time step index.
*/
void gpu_dmfit_set_atm(gpu_dmfit_t *fit, const gpu_atm_t *atm, real dt, long isim){
	(void)fit; (void)atm; (void)dt; (void)isim;
	warning("Not compiled with CUDA.\n");
}
/**
   Right hand side of DM fitting in GPU, as dmfit_rhs(): xout+=alpha*FR*xin.

   @param[in,out] xout The DM commands (ndm), accumulated into. Allocated if NULL.
   @param[in] fit The handle.
   @param[in] xin The layers; NULL with the turbulence of gpu_dmfit_set_atm().
   @param[in] alpha Scaling.
*/
void gpu_dmfit_rhs(dcell **xout, gpu_dmfit_t *fit, const dcell *xin, real alpha){
	(void)xout; (void)fit; (void)xin; (void)alpha;
	warning("Not compiled with CUDA.\n");
}
/**
   Left hand side of DM fitting in GPU, as dmfit_lhs(): xout+=alpha*FL*xin.

   @param[in,out] xout The DM commands, accumulated into. Allocated if NULL.
   @param[in] fit The handle.
   @param[in] xin The DM commands.
   @param[in] alpha Scaling.
*/
void gpu_dmfit_lhs(dcell **xout, gpu_dmfit_t *fit, const dcell *xin, real alpha){
	(void)xout; (void)fit; (void)xin; (void)alpha;
	warning("Not compiled with CUDA.\n");
}
/**
   Fit the DMs to the layers with CG in GPU, as dmfit_solve().

   @param[in,out] a The DM commands. The initial guess with cgwarm. Allocated if NULL.
   @param[in] fit The handle.
   @param[in] x The layers; NULL with the turbulence of gpu_dmfit_set_atm().
   @return The residual relative to the right hand side.
*/
real gpu_dmfit_solve(dcell **a, gpu_dmfit_t *fit, const dcell *x){
	(void)a; (void)fit; (void)x;
	warning("Not compiled with CUDA.\n");
	return 0;
}
/**
   Free the handle made by gpu_dmfit_new().

   @param[in] fit The handle.
*/
void gpu_dmfit_free(gpu_dmfit_t *fit){
	(void)fit;
}
/**
   Copy the MOAO fitting to a GPU for a set of directions (cuda/aos/aolib_gpu.cu).

   @param[in] fit The MOAO fitting with aloc and floc on square grids. Its maxit and cgwarm are used.
   @param[in] xloc The grid of each layer, square, with the height in ht.
   @param[in] aloc The grid of each common DM, square, with the height in ht. May be NULL.
   @param[in] thetax The direction (radian) along x of each MOAO DM.
   @param[in] thetay The direction (radian) along y.
   @param[in] hs The range (m) of the source in each direction.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
gpu_moaofit_t *gpu_moaofit_new(const moaofit_t *fit, const loccell *xloc, const loccell *aloc,
	const dmat *thetax, const dmat *thetay, const dmat *hs, int igpu){
	(void)fit; (void)xloc; (void)aloc; (void)thetax; (void)thetay; (void)hs; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Fit the MOAO DM of each direction in GPU to the OPD of the layers minus the
   common DMs in that direction, as moaofit_solve().

   @param[in,out] a The MOAO DM commands of each direction. The initial guess with cgwarm. Allocated if NULL.
   @param[in] moao The handle.
   @param[in] x The layers.
   @param[in] ac The common DM commands. May be NULL.
*/
void gpu_moaofit_solve(dcell **a, gpu_moaofit_t *moao, const dcell *x, const dcell *ac){
	(void)a; (void)moao; (void)x; (void)ac;
	warning("Not compiled with CUDA.\n");
}
/**
   Free the handle made by gpu_moaofit_new().

   @param[in] moao The handle.
*/
void gpu_moaofit_free(gpu_moaofit_t *moao){
	(void)moao;
}
/**
   Copy the Fourier domain preconditioner to a GPU (cuda/aos/aolib_gpu.cu).

   @param[in] fdpcg The preconditioner, made by fdpcg_new() with half=1.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
gpu_fdpcg_t *gpu_fdpcg_new(const fdpcg_t *fdpcg, int igpu){
	(void)fdpcg; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Apply the preconditioner in GPU, as fdpcg_apply().

   @param[out] xout Output on the grid of each layer. Allocated if NULL. The content is replaced.
   @param[in] fdpcg The handle.
   @param[in] xin Input on the grid of each layer.
*/
void gpu_fdpcg_apply(dcell **xout, gpu_fdpcg_t *fdpcg, const dcell *xin){
	(void)xout; (void)fdpcg; (void)xin;
	warning("Not compiled with CUDA.\n");
}
/**
   Free the handle made by gpu_fdpcg_new().

   @param[in] fdpcg The handle.
*/
void gpu_fdpcg_free(gpu_fdpcg_t *fdpcg){
	(void)fdpcg;
}
/**
   Copy the assembled matrices of a solver to a GPU (cuda/aos/aolib_gpu.cu).

   @param[in] L The left hand side: with the Cholesky factor (muv_direct_prep()), the inverse MI, or M (sparse or dense) for CG.
   @param[in] R The right hand side (M with optional U, V). May be NULL.
   @param[in] maxit Maximum number of CG iterations.
   @param[in] igpu Index of the CUDA device.
   @return The handle, or NULL if not compiled with CUDA.
*/
gpu_muv_t *gpu_muv_new(const muv_t *L, const muv_t *R, int maxit, int igpu){
	(void)L; (void)R; (void)maxit; (void)igpu;
	warning("Not compiled with CUDA.\n");
	return NULL;
}
/**
   Solve L*x=R*b (L*x=b without R) in GPU, as muv_solve().

   @param[out] x The solution. Allocated if NULL. The content is replaced.
   @param[in] muv The handle.
   @param[in] b The right hand side.
   @return The residual of CG relative to the right hand side, 0 for the others.
*/
real gpu_muv_solve(dcell **x, gpu_muv_t *muv, const dcell *b){
	(void)x; (void)muv; (void)b;
	warning("Not compiled with CUDA.\n");
	return 0;
}
/**
   Free the handle made by gpu_muv_new().

   @param[in] muv The handle.
*/
void gpu_muv_free(gpu_muv_t *muv){
	(void)muv;
}
/**
   Ray tracing between grids in GPU (cuda/aos/aolib_gpu.cu).

   @param[in,out] out Grid at the pupil: output, or input with trans.
   @param[in,out] in Grid at the height in->ht: input, or output with trans.
   @param[in] thetax Direction in x (radian).
   @param[in] thetay Direction in y (radian).
   @param[in] hs Height of the source, INFINITY for a natural guide star.
   @param[in] alpha Scaling of the result added.
   @param[in] trans Whether to apply the transpose.
   @param[in] igpu GPU to use.
*/
void gpu_prop_grid_map(map_t *out, map_t *in, real thetax, real thetay, real hs, real alpha, int trans, int igpu){
	(void)out; (void)in; (void)thetax; (void)thetay; (void)hs; (void)alpha; (void)trans; (void)igpu;
	warning("Not compiled with CUDA.\n");
}
