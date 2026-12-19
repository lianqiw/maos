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
#ifndef AOS_SYS_PROCESS_H
#define AOS_SYS_PROCESS_H
#include "common.h"
/**
   \file process.h
   A few routines handles process resource.
*/
#if defined(__CYGWIN__)
void GetTempPath(long, char*);
#endif
void init_process(void);
void free_process(void);
int    get_usage_running(void);
double get_usage_load(void);
double get_usage_mem(void);
double get_usage_cpu(void);

int get_job_progname(char *res, int nres, int pid);
size_t get_job_mem(void);
double get_job_launchtime(int pid);

int get_cpu_avail(void);
int read_cpu_counter(long *user, long *tot);
double read_self_cpu(void);
extern int NCPU;
extern int MAXTHREAD;
extern int NTHREAD;
extern int TCK;
extern int PID;
extern long NMEM;
extern const char *HOME;
extern const char *USER;
extern char* HOST;
extern char* TEMP;
extern char* DIRCACHE;
extern char* DIRLOCK;
extern char* DIREXE;
extern char* DIRSTART;
extern char* DIROUT;
extern char *EXENAME;
int get_ncpu(void);
void set_dirout(const char* dir);
#define print_mem(A,...) dbg(A ": %.1f MiB.\n", ##__VA_ARGS__, get_job_mem()/1024.);
#endif
