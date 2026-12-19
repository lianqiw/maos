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
#ifndef AOS_LIB_STFUN_H
#define AOS_LIB_STFUN_H
#include "loc.h"

/**
   \file stfun.h
   Routine to compute structure function.
*/
typedef struct stfun_t stfun_t;
stfun_t* stfun_new(long nx, long ny, const real *amp);
void stfun_push(stfun_t *A, const dmat *opd);
dmat *stfun_result(stfun_t *A);
dmat *stfun_batch(const_anyarray opd, const dmat *amp);
dmat* stfun_kolmogorov(const loc_t *loc, real r0);
//dmat *vkcov(long nx, real dx, real r0, real L0);
#endif
