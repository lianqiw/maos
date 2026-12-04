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
/**
   \file cell.h

   Function for a generic cell. Cast a typed cell (dcell, ccell, ...) to cell* to use them.

*/
#ifndef AOS_MATH_CELL_H
#define AOS_MATH_CELL_H
#include "type.h"
cell* cellnew(long nx, long ny)CHECK_UNUSED_RESULT;
/**
   Cast A to cell* if it is a cell array, otherwise return NULL.

   @param[in] A Pointer to the object. May be NULL.
   @return A cast to cell* (not a copy; do not free separately), or NULL if A is not a cell array.
*/
static inline cell* cell_cast(const void* A){
	return iscell(A)?(cell*)A:0;
}
cell *cellref(const_anyarray in);
uint32_t cellhash(const_anyarray A, uint32_t key) CHECK_UNUSED_RESULT;
cell *cellconvert(cell *A, cell* (*fun_convert)(cell*));
int cellinit(panyarray A, long nx, long ny);
void cellinit2(panyarray A, const_anyarray B);
void celldim(const_anyarray A_, long* nx, long* ny, long** nxs, long** nys);
void cellresize(anyarray in, long nx, long ny);
int cell_is_diag(const_anyarray A);
/*!free a cell array and zero the pointer.*/
#define cellfree(A) if(A){cellfree_do(A); A=NULL;}

void cellfree_do(anyarray dc);

#endif
