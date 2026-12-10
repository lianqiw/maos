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
#ifndef AOS_LIB_TOMO_H
#define AOS_LIB_TOMO_H
#include "muv.h"
#include "turbreg.h"
#include "fdpcg.h"
/**
   \file tomo.h

   Operators of minimum variance tomography, applied without assembling the
   matrices: the right hand side R=HX'*GP'*NEAI*(1-TTF*PTTF), its transpose,
   and the left hand side L=R*GP*HX+Cxx^-1 (with the low rank term of
   TTF_LHS), for the conjugate gradient solver (cgfun_t of pcg.h, and the
   Mfun/Mtfun of muv_t).

   The WFS OPD on the pupil grid ploc is made from the OPD of the layers by
   ray tracing (HX), with the layers on square grids (xmap), or by the
   sparse matrices HXW. The gradients are GP times the OPD (with the WFS
   rotated by misregc), weighted by the inverse NEA. For predictive
   tomography, each layer is shifted along its wind (vx, vy) by the delay of
   each WFS.
*/
/**
   Work arrays of tomo_L(), reused between calls by one caller at a time
   (locked); concurrent callers use temporary arrays. Made by tomo_work_new().
*/
typedef struct tomo_work_t tomo_work_t;
/**
   The inputs of the tomography operators, all referenced (not copied or
   freed), so that the caller updates them in place (e.g., the NEA or the
   regularization). Arrays of WFS have nwfs elements, of layers nps.
*/
typedef struct tomo_op_t{
	const loc_t *ploc;     /**<Pupil grid of the WFS OPD. ploc->map (square) is used for rotation*/
	const mapcell *xmap;   /**<Square grid of each layer for ray tracing. NULL to use HXW*/
	const dspcell *HXW;    /**<Ray tracing from the layers to ploc as sparse matrices, nwfs*nps, if xmap is NULL*/
	const dspcell *GP;     /**<Gradient operator on ploc of each WFS*/
	const dspcell *neai;   /**<Inverse of the gradient noise covariance (NEA), nwfs*nwfs block diagonal*/
	const dcell *TTF;      /**<Modes removed from the gradients in R (global tip/tilt and focus), nwfs*nwfs, may be NULL*/
	const dcell *PTTF;     /**<Projector of TTF*/
	const dcell *TTF_LHS;  /**<Modes removed from the gradients in L, may be NULL*/
	const dcell *PTTF_LHS; /**<Projector of TTF_LHS*/
	const dspcell *L2;     /**<Regularization L2'*L2 of each layer (nps*nps diagonal), if invpsd and fractal are NULL*/
	const invpsd_t *invpsd;/**<Regularization by the inverse PSD (invpsd_apply()), may be NULL*/
	const fractal_t *fractal;/**<Regularization by the fractal operator (fractal_apply()) if invpsd is NULL, may be NULL*/
	const dspcell *ZZT;    /**<Piston constraint of each layer (nps*nps diagonal), may be NULL*/
	const lmat *skip;      /**<WFS not used in tomography (1), may be NULL*/
	const dmat *hs;        /**<Height (m) of the guide star of each WFS*/
	const dmat *thetax;    /**<Direction (radian) of each WFS along x*/
	const dmat *thetay;    /**<Direction (radian) of each WFS along y*/
	const dmat *misregx;   /**<Misregistration (m) of each WFS along x in ray tracing, may be NULL*/
	const dmat *misregy;   /**<Misregistration (m) of each WFS along y in ray tracing, may be NULL*/
	const dmat *misregc;   /**<Rotation (radian, CCW) of each WFS, may be NULL*/
	const dmat *delay;     /**<Delay (s) of each WFS for predictive tomography, may be NULL*/
	const dmat *vx;        /**<Wind velocity (m/s) of each layer along x for predictive tomography, may be NULL*/
	const dmat *vy;        /**<Wind velocity (m/s) of each layer along y, may be NULL*/
	tomo_work_t *work;     /**<Work arrays of tomo_L(), may be NULL*/
}tomo_op_t;
tomo_work_t *tomo_work_new(void);
void tomo_work_free(tomo_work_t *work);
void tomo_R(dcell **xout, const void *cfg, const dcell *gin, real alpha);
void tomo_Rt(dcell **gout, const void *cfg, const dcell *xin, real alpha);
void tomo_L(dcell **xout, const void *cfg, const dcell *xin, real alpha);
real tomo_cg(dcell **x, const tomo_op_t *op, const fdpcg_t *fdpcg, const dcell *b, int maxit);
/**
   The parameters of a standard tomography geometry, for tomo_geom_new(): Shack-
   Hartmann WFS with the square subapertures (dsa) whose centers are within a
   circular aperture (D), the WFS OPD grid (ploc) and the layers on square grids
   at dsa/pos, the biharmonic regularization of the layers (laplacian_map()) with
   a piston constraint, a diagonal NEA, and optionally the global tip/tilt removed
   from the gradients (e.g., for a laser guide star). Set it with designated
   initializers; fields that are not set are 0.
*/
typedef struct tomo_geom_cfg_t{
	real D;             /**<Aperture diameter (m).*/
	real dsa;           /**<Subaperture size (m).*/
	int pos;            /**<Points of the WFS OPD grid and of the layers per subaperture. 0 for 2.*/
	const dmat *ht;     /**<Height (m) of each layer.*/
	const dmat *wt;     /**<Weight of each layer (fraction of the turbulence).*/
	real r0;            /**<Fried parameter (m) at 0.5 micron of the turbulence.*/
	const dmat *thetax; /**<Direction (radian) of each WFS along x.*/
	const dmat *thetay; /**<Direction (radian) of each WFS along y.*/
	const dmat *hs;     /**<Range (m) of the guide star of each WFS (inf for a natural guide star).*/
	const dmat *nea;    /**<Noise variance (radian^2) of each gradient of each WFS.*/
	const lmat *ttr;    /**<Remove the tip/tilt from the gradients of each WFS (1). May be NULL.*/
	const loc_t *saloc; /**<Subaperture lower left corners (of size dsa), the same for all WFS, e.g., of a Shack-Hartmann
	                       WFS (shwfs_lenslet_new()). NULL for those whose centers are within the aperture.*/
	int precond;        /**<Make the layers square grids of the same size suitable for the Fourier domain
	                       preconditioner (tomo_geom_fdpcg()), as maos does with tomo.precond=1.*/
	real scale;         /**<Scaling of the noise and regularization terms (maos uses 1e-12) to keep them
	                       in range in single precision; the solution does not change. 0 for 1.*/
}tomo_geom_cfg_t;
/**
   A standard tomography geometry, made by tomo_geom_new() and freed by
   tomo_geom_free(). It owns the inputs of the operators.
*/
typedef struct tomo_geom_t tomo_geom_t;
tomo_geom_t *tomo_geom_new(const tomo_geom_cfg_t *cfg);
tomo_op_t *tomo_geom_op(tomo_geom_t *geom);
loccell *tomo_geom_saloc(const tomo_geom_t *geom);
loccell *tomo_geom_xloc(const tomo_geom_t *geom);
fdpcg_t *tomo_geom_fdpcg(const tomo_geom_t *geom, int half);
void tomo_geom_free(tomo_geom_t *geom);
#endif
