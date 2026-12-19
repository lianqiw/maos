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
#ifndef AOS_SYS_MEM_H
#define AOS_SYS_MEM_H
#ifdef HAVE_CONFIG_H
#include "config.h"
#endif
#ifdef __cplusplus
extern "C"{
#endif
  void *calloc_maos(size_t, size_t);
  void *malloc_maos(size_t);
  void *realloc_maos(void *, size_t);
  void *recalloc_maos(void *, size_t, size_t);
  void  free_maos(void *);
  extern void *(*calloc_default)(size_t, size_t);
  extern void *(*malloc_default)(size_t);
  extern void *(*realloc_default)(void *, size_t);
  extern void  (*free_default)(void *);
  int realloc_check(void **p0, size_t oldsize, size_t newsize);
#ifdef __cplusplus
}
#endif
#include <signal.h>
extern int MEM_VERBOSE;
extern int MEM_DEBUG;
extern int MEM_FUNTRACE;
extern __thread char funtrace[];
#define funtrace_len 128
#define funtrace_set (((MEM_DEBUG || MEM_VERBOSE) && !funtrace[0] && MEM_FUNTRACE)?(void*)(long)snprintf(funtrace, funtrace_len, "%s:%d (%s)", BASEFILE,__LINE__,__func__):NULL)
#define funtrace_unset funtrace[0]=0;
extern void  (*free_default)(void *);
//Do not convert alloca to function call. It is auto freed after function returns.
#define myalloca(nelem, type)     (type*)alloca((nelem)*sizeof(type))
#define mycalloc(nelem, type)     (type*)(funtrace_set, MEM_VERBOSE?(info_line("mycalloc: %zux%zu bytes ", (size_t)(nelem), sizeof(type)),0):0, calloc_maos(nelem, sizeof(type)))
#define mymalloc(nelem, type)     (type*)(funtrace_set, MEM_VERBOSE?(info_line("mymalloc: %zux%zu bytes ", (size_t)(nelem), sizeof(type)),0):0, malloc_maos((nelem)*sizeof(type)))
#define myrealloc(p, nelem, type) (type*)(funtrace_set, MEM_VERBOSE?(info_line("myrealloc: %zux%zu bytes ", (size_t)(nelem), sizeof(type)),0):0, realloc_maos(p, (nelem)*sizeof(type)))
#define myrecalloc(p, oldtype, newtype) (newtype*)(funtrace_set, MEM_VERBOSE?(info_line("myrecalloc: 1x%zu bytes ", sizeof(newtype)),0):0,recalloc_maos(p, sizeof(oldtype), sizeof(newtype)))
#define myfree(p) free_maos(p) /*p is evaluated once; NULL is ignored*/

//Also in C++ (CUDA and the CC=clang++ build), so that memory from mycalloc() is not freed by the libc free() or vice versa.
#if !defined(IN_MEM_C)
#if defined(__cplusplus) && !defined(AOS_CUDA_H)
//The standard headers that call std::realloc() etc. (e.g., <locale>, included by <complex> in libc++) must come before the macros.
//Not in CUDA (AOS_CUDA_H, as numtype.h), which includes them with C linkage after its own headers.
#include <cstdlib>
#include <complex>
#endif
#define calloc(nelem, size) (funtrace_set, MEM_VERBOSE?(info_line("calloc: %zux%zu bytes ", (size_t)(nelem), (size_t)(size)),0):0,calloc_maos(nelem, size))
#define malloc(size)        (funtrace_set, MEM_VERBOSE?(info_line("malloc: %zu bytes ", (size_t)(size)),0):0,malloc_maos(size))
#define realloc(p, size)    (funtrace_set, MEM_VERBOSE?(info_line("realloc: %zu bytes ", (size_t)(size)),0):0,realloc_maos(p, size))
#define free(p) free_maos(p) /*p is evaluated once; NULL is ignored*/
#endif
void register_malloc(void* (*ex_malloc)(size_t), void* (*ex_calloc)(size_t, size_t), void* (*ex_realloc)(void*, size_t), void (*ex_free)(void*));
void register_deinit(void (*fun)(void), void *data);
void read_sys_env();
///Check whether signal is crash
#define iscrash(sig) (sig==SIGABRT||sig==SIGSEGV||sig==SIGILL||sig==SIGFPE)
void register_signal_handler(int(*)(int));
void register_error_handler(int(*)(int));
int dummy_signal_handler(int sig);
void signal_quit_block(void);
void signal_quit_unblock(void);
int signal_quit_fd(void);
int signal_quit_read(int *pid);
void signal_quit_wake(void);
void signal_quit(int sig, int pid);
#endif
