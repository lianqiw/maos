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
#ifndef AOS_LIB_READCFG_H
#define AOS_LIB_READCFG_H
/**
   \file readcfg.h

   Routines to read .conf type config files. Each entry is composed of a key and
   a value. The entries are maintained in a hash table. Each entry can be
   retrieved from the key.
*/
#include "../math/mathdef.h"
#define format2key				\
    char key[512];				\
    va_list ap;					\
    va_start(ap,format);			\
    if(vsnprintf(key,sizeof(key), format, ap)>=(int)sizeof(key)){\
		error("Key %s... is longer than %zu characters.\n", key, sizeof(key)-1);\
	}\
    va_end(ap)

void   open_config_prefix(const char*fn, const char *prefix, const char *prekey, int i);
void   open_config(const char *fn, int priority);
void   close_config(const char*format,...) CHECK_ARG(1);

int    readcfg_peek(const char*format,...) CHECK_ARG(1);
int    readcfg_peek_n(const char *format, ...) CHECK_ARG(1);
int    readcfg_peek_nblock(const char *group);
int    readcfg_peek_override(const char *key1, const char *key2);
int    readcfg_peek_priority(const char *format, ...) CHECK_ARG(1);
int    readcfg_peek_index(const char *format, ...) CHECK_ARG(1);
void   readcfg_ignore(const char *format, ...) CHECK_ARG(1);
void   readcfg_ignore_match(const char *pattern);

const char*  readcfg_raw(const char*format,...) CHECK_ARG(1);
char*  readcfg_str(const char*format,...) CHECK_ARG(1);
int    readcfg_int(const char*format,...) CHECK_ARG(1);
real   readcfg_dbl(const char*format,...) CHECK_ARG(1);

int    readcfg_strarr(char ***res, int len, int relax, const char *format, ...) CHECK_ARG(4);
int    readcfg_intarr(int **ret, int len, int relax, const char *format,...) CHECK_ARG(4);
int    readcfg_dblarr(real **ret,int len, int relax, const char *format,...) CHECK_ARG(4);

dmat*  readstr_dmat(int n, int relax, const char* key, const char *str);
dmat*  readcfg_dmat(int n, int relax, const char *format, ...) CHECK_ARG(3);
lmat*  readcfg_lmat(int n, int relax, const char *format,...) CHECK_ARG(3);

dcell* readcfg_dcell(const char *format,...) CHECK_ARG(1);
#endif
