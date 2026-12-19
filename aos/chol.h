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
#ifndef AOS_LIB_CHOL_H
#define AOS_LIB_CHOL_H
#include "../math/mathdef.h"
/**
   \file chol.h
   Wraps the CHOLESKY Library to provide a simple interface.*/

typedef struct spchol_t{
	struct cholmod_factor_struct* L;
	struct cholmod_common_struct* c;
	dsp* Cl;/*The sparse matrix (lower). A=Cl*CL' with reordering.*/
	dsp* Cu;/*The sparse matrix (upper). A=Cu'*Cu with reordering. Cu==CL'*/
	spint* Cp;/*The Permutation vector.*/
}spchol_t;
/* assume large file support.  If problems occur, compile with -DNLARGEFILE */
spchol_t* chol_factorize(const dsp* A_in);
dsp* chol_factor_sparse(lmat** Cp, const dsp* A_in);
void chol_solve(dmat** x, spchol_t* A, const dmat* y);
dsp* chol_spsolve(spchol_t* A, const dsp* y);
void chol_free_do(spchol_t* A);
#define chol_free(A) ({chol_free_do(A);A=NULL;})
void chol_save(spchol_t* A, const char* format, ...) CHECK_ARG(2);
spchol_t* chol_read(const char* format, ...) CHECK_ARG(1);
void chol_convert(spchol_t* A, int keep);
#endif
