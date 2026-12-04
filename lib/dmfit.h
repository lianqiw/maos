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
#ifndef AOS_LIB_DMFIT_H
#define AOS_LIB_DMFIT_H
#include "muv.h"
/**
   \file dmfit.h

   Fitting of deformable mirrors (DM) to the OPD in a set of directions: find
   the actuator commands a that minimize \f$\sum_i wt_i ||H_X x - H_A a||^2_W\f$,
   where \f$H_X\f$ and \f$H_A\f$ are the ray tracing from the turbulence layers
   x (on xloc) and from the actuators (on aloc) to the pupil grid floc along
   direction i, and W is the weighting of the aperture (W0-W1*W1', from mkw_circular()).
   It is solved as \f$FL a=FR x\f$.
*/
/**
   The input of the DM fitting, for dmfit_new(). The pointers are borrowed and
   must stay valid while the dmfit_t is used. Set it with designated
   initializers; fields that are not set are 0.
*/
typedef struct dmfit_cfg_t{
	/*The geometry. Required unless marked optional.*/
	loccell *xloc;       /**<Grid of each turbulence layer. NULL: the OPD is given on floc by opd_fun of dmfit_t.*/
	loc_t *floc;         /**<Grid in the pupil plane where the fitting error is evaluated.*/
	loccell *aloc;       /**<Actuator grid of each DM.*/
	dcell *amod;         /**<Modes of each DM on aloc (block diagonal) for modal fitting. Optional.*/
	dsp *W0;             /**<The sparse part of the aperture weighting on floc (from mkw_circular()).*/
	dmat *W1;            /**<The low rank part of the aperture weighting on floc.*/
	dmat *thetax;        /**<Fitting directions (radian), x.*/
	dmat *thetay;        /**<Fitting directions (radian), y.*/
	dmat *wt;            /**<Weight of each direction.*/
	dmat *hs;            /**<Range (m) of the source in each direction. Inf: natural star.*/
	lcell *actstuck;     /**<Stuck actuators of each DM (nonzero). Optional.*/
	lcell *actfloat;     /**<Floating actuators of each DM (nonzero). Optional.*/
	/*Options.*/
	int modal;           /**<Fit the modes amod instead of the actuators.*/
	int alg;             /**<Solver: 0: Cholesky (CBS), 1: CG, 2: SVD or EVD.*/
	int bgs;             /**<Use block Gauss-Seidel over the DMs, with alg to solve each block.*/
	int maxit;           /**<Maximum iterations for CG.*/
	int cgwarm;          /**<Warm restart in CG.*/
	int assemble;        /**<Assemble FR and FL also for CG. They are always assembled for alg 0 and 2.*/
	real tikcr;          /**<Tikhonov regularization, relative to the maximum eigenvalue.*/
	real svdthres;       /**<Threshold of the SVD inversion (alg=2).*/
	int lrt_piston;      /**<Constrain the piston of each DM with a low rank term.*/
	int lrt_tt;          /**<Constrain the tip/tilt of the upper DMs with a low rank term.*/
	int slave;           /**<Slave the actuators that are not coupled to the aperture (output actslave):
	                        1: to the neighbors, 2: also limit the difference to the neighbors.*/
	int extrap;          /**<Extrapolate the commands to the actuators that are not coupled to the aperture (output actextrap).*/
	real actthres;       /**<Coupling below which an actuator is slaved or extrapolated.*/
	int exclude_stuck;   /**<Exclude the stuck actuators (actstuck) from the fitting.*/
}dmfit_cfg_t;
typedef struct dmfit_t dmfit_t;
/**
   The function that computes the OPD on floc in each direction (nfit x 1) when
   dmfit_rhs() has no input, e.g., from the atmosphere for ideal tomography.
*/
typedef void (*dmfit_opd_fun)(dcell *opd, const dmfit_t *fit);
/**
   The DM fitting, made by dmfit_new() (or dmfit_alloc() and dmfit_setup()) and
   freed by dmfit_free(). Fit with dmfit_solve(), or muv_solve(&a, &fit->FL,
   &fit->FR, x).
*/
struct dmfit_t{
	dmfit_cfg_t cfg;     /**<The input (a copy of the struct; the pointers are borrowed).*/
	char *const *misreg; /**<Misregistration (loc_transform() string) of floc for direction i and DM j at [i+j*nfit]. Optional.*/
	dmfit_opd_fun opd_fun;/**<Computes the OPD on floc when dmfit_rhs() has no input. Optional.*/
	void *opd_data;      /**<Data for opd_fun. Optional.*/
	int isref;           /**<The output is borrowed from another dmfit_t and is not freed by dmfit_free().*/
	/*The output.*/
	dspcell *HXF;        /**<Ray tracing from xloc to floc in each direction. Freed after assembling FR.*/
	cell *HA;            /**<Ray tracing from aloc (or amod) to floc in each direction, including actT.*/
	dcell *actcpl;       /**<Coupling of each actuator to the aperture.*/
	dspcell *actextrap;  /**<Extrapolation of the commands to the uncoupled actuators (cfg.extrap is set).*/
	dspcell *actT;       /**<Treatment of stuck, extrapolated, and floating actuators included in HA:
	                        HA=(ray tracing)*actT. Block diagonal.*/
	dspcell *actslave;   /**<Slaving of the uncoupled actuators to the neighbors (cfg.slave is set).*/
	dcell *NW;           /**<Low rank constraints (lrt_piston and lrt_tt).*/
	muv_t FR;            /**<The right hand side operator.*/
	muv_t FL;            /**<The left hand side operator.*/
};
dmfit_t *dmfit_new(const dmfit_cfg_t *cfg);
dmfit_t *dmfit_alloc(const dmfit_cfg_t *cfg);
void dmfit_setup(dmfit_t *fit);
void dmfit_solve(dcell **a, dmfit_t *fit, const dcell *x);
void dmfit_free(dmfit_t *fit);
void dmfit_rhs(dcell **xout, const void *A, const dcell *xin, const real alpha);
void dmfit_lhs(dcell **xout, const void *A, const dcell *xin, const real alpha);
#endif
