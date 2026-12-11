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
#ifndef AOS_LIB_MOAOFIT_H
#define AOS_LIB_MOAOFIT_H
#include "muv.h"
/**
   \file moaofit.h

   Fitting of a multi-object adaptive optics (MOAO) DM, one per direction: find
   the actuator commands a that minimize \f$||opd - H_A a||^2_W\f$ (with the
   optional piston/tip/tilt constraint and slaving of the uncoupled actuators),
   where opd is the residual OPD on the pupil grid floc in that direction
   (after the common DMs), \f$H_A\f$ the ray tracing from the actuators to floc,
   and W the aperture weighting (W0-W1*W1', from mkw_circular()). It is solved
   with CG.
*/
/**
   The input of the MOAO fitting, for moaofit_new(). The pointers are borrowed
   and must stay valid while the moaofit_t is used. Set it with designated
   initializers; fields that are not set are 0.
*/
typedef struct moaofit_cfg_t{
	loccell *aloc;     /**<Actuator grid of the DM (1x1). Floating actuators (actfloat) are merged into their neighbors.*/
	loc_t *floc;       /**<Grid in the pupil plane where the fitting error is evaluated.*/
	dsp *W0;           /**<The sparse part of the aperture weighting on floc (from mkw_circular()).*/
	dmat *W1;          /**<The low rank part of the aperture weighting on floc.*/
	lcell *actstuck;   /**<Stuck actuators (nonzero), 1x1. Optional.*/
	lcell *actfloat;   /**<Floating actuators (nonzero), 1x1. Optional.*/
	real D;            /**<Aperture diameter (m), for the scaling of the tip/tilt constraint.*/
	int lrt_ptt;       /**<Constrain the piston/tip/tilt of the DM with a low rank term.*/
	int slave;         /**<Slave the actuators that are not coupled to the aperture to the neighbors.*/
	int stuck_fit;     /**<Model the stuck actuators in the fitting (they are otherwise only used in slaving).*/
	int maxit;         /**<Maximum CG iterations.*/
	int cgwarm;        /**<Warm restart of CG from the input commands.*/
	real stroke;       /**<Clip the commands to +-stroke (m) if finite and positive.*/
}moaofit_cfg_t;
/**
   The MOAO fitting, made by moaofit_new() and freed by moaofit_free().
*/
typedef struct moaofit_t{
	moaofit_cfg_t cfg; /**<The input (a copy of the struct; the pointers are borrowed).*/
	dspcell *HA;       /**<Ray tracing from aloc to floc, 1x1.*/
	dcell *NW;         /**<Piston/tip/tilt constraint (lrt_ptt), 1x1.*/
	dcell *actcpl;     /**<Coupling of each actuator to the aperture (slave).*/
	dspcell *actslave; /**<Slaving of the uncoupled actuators (slave).*/
}moaofit_t;
moaofit_t *moaofit_new(const moaofit_cfg_t *cfg);
void moaofit_free(moaofit_t *fit);
void moaofit_rhs(dcell **xout, const moaofit_t *fit, const dmat *opd, real alpha);
void moaofit_lhs(dcell **xout, const void *A, const dcell *xin, real alpha);
int moaofit_solve(dmat **a, const moaofit_t *fit, const dmat *opd);
void moaofit_solve_dirs(dcell **a, const moaofit_t *fit, const loccell *xloc, const dcell *x,
	const loccell *aloc, const dcell *ac, const dmat *thetax, const dmat *thetay, const dmat *hs);
#endif
