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
#ifndef AOS_LIB_MVM_H
#define AOS_LIB_MVM_H
#include "muv.h"
#include "tomo.h"
#include "dmfit.h"
/**
   \file mvm.h
   Assembly of the matrix vector multiply (MVM) control matrix of the minimum
   variance reconstructor, a=FL^-1*FR*RL^-1*RR*g, from the operators of
   tomography (RR, RL) and DM fitting (FR, FL), one actuator at a time.
*/
dmat *mvm_mvr(const muv_t *FL, const muv_t *FR, const muv_t *RL, const muv_t *RR,
	const lmat *nact, const lmat *ngrad, const dcell *actcpl);
dmat *mvm_tomo_fit(const dmfit_t *fit, const tomo_op_t *op, const fdpcg_t *fdpcg, int maxit);
#endif
