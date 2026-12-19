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
#ifndef AOS_MATH_CELLBIN_H
#define AOS_MATH_CELLBIN_H
#include "type.h"
/**
   \file cellbin.h
   Reading and writing arrays and cell arrays of any type. The type of the data in the file is converted to the
   type requested (see readvec()); use the typed functions, such as dread(), dcellread(), lread(), or iread(),
   in mathdef.h to read and convert to a type.
*/
void writedata(file_t* fd, const_anyarray A, long ncol);
void writebin(const_anyarray dc, const char* format, ...) CHECK_ARG(2);
cell *readdata(file_t *fp, M_ID id, header_t *header);
cell* readbin_fp(file_t* fp, M_ID id, int level);
cell* readbin_id(M_ID id, int level, const char* format, ...) CHECK_ARG(3);
cell* readbin(const char* format, ...) CHECK_ARG(1);
void writecell_async(const_anyarray A, long ncol);
#define writebin_async(A,ncol) writecell_async(A, ncol)
void writebin_header(anyarray dc, const char* keywords, const char* format, ...) CHECK_ARG(3);
cell* readsock(int sock);
void writesock(const_anyarray dc, int sock);
spint *readspint(file_t *fp, long* nx, long* ny);
int readvec(void *p, uint32_t magic_p, uint32_t magic_file, size_t size, size_t nmemb, file_t *fp);
#endif
