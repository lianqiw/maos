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
#ifndef AOS_LIB_AOLIB_H
#define AOS_LIB_AOLIB_H
#include "../math/mathdef.h"
/**
   \file aolib.h
   Functions of aolib.so (the library for Python and Matlab) that wrap
   routines whose arguments the bindings cannot pass (printf style formats).
   scripts/lib2py.py and scripts/lib2mex.py export a function named aolib_X
   here as X (e.g., aolib_read as read). The other functions of the lib headers and
   the math routines are exported under their own names.
*/
cell* aolib_read(const char* fn);
void aolib_write(const cell* A, const char* fn);
void aolib_write_header(cell* A, const char* keywords, const char* fn);
cell* aolib_readsock(int sock);
void aolib_writesock(const cell* A, int sock);
void aolib_addpath(const char* path);
void aolib_rmpath(const char* path);
int aolib_real_size(void);
#endif
