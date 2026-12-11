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
#ifdef __linux__
#ifndef _GNU_SOURCE
#define _GNU_SOURCE //for SYSCALL
#endif
#endif
#include <signal.h>
#include <dlfcn.h> //RTLD_DEFAULT requires _GNU_SOURCE in Linux
#include "common.h"
#include "thread.h"
/**
   Functions regarding to threading
*/
PNEW2(mutex_fftw);

/**
   Create a new detached thread and forget.

   @param[in] fun Thread function.
   @param[in] arg Argument passed to fun.
   @return Thread id, or 0 on failure.
*/
pthread_t thread_new(thread_fun fun, void* arg){
	int ans;
	pthread_t temp=0;
	pthread_attr_t attr;
	if((ans=pthread_attr_init(&attr))){
		error("pthread_attr_init failed with %d\n", ans);
		return 0;
	}
	if((ans=pthread_attr_setdetachstate(&attr, PTHREAD_CREATE_DETACHED))){
		error("pthread_attr_setdetachstate failed with %d\n", ans);
	}else if((ans=pthread_create(&temp, &attr, fun, arg))){
		error("pthread_create failed with answer %d\n", ans);
	}
	pthread_attr_destroy(&attr);
	if(ans) temp=0;
	return temp;
}
/**
   Break out the job to be executed by multiple threads. The index range is
   split evenly; threads beyond the range get empty ranges and NULL fun.
   thd[0].nthread is set to the number of active threads.

   @param[in] start Start index (inclusive).
   @param[in] end End index (exclusive).
   @param[in] nthread Number of threads.
   @param[in] fun Function to be called by each thread.
   @param[in] data Data shared by all threads.
   @return Newly allocated array of nthread thread_t; the caller frees it. NULL if nthread is 0.
*/
thread_t* thread_prep(long start, long end, long nthread, thread_wrapfun fun, void* data){
	if(nthread==0) return NULL;
	thread_t *thd=mycalloc((size_t)nthread, thread_t);
	long nt=(end-start+nthread-1)/nthread;
	int skip=0;
	long nthread_active=0; //active threads
	for(long ithread=0; ithread<nthread; ithread++){
		thd[ithread].ithread=ithread;
		thd[ithread].nthread=nthread;
		thd[ithread].data=data;
		thd[ithread].fun=fun;
		if(skip){//skip the rest
			thd[ithread].start=0;
			thd[ithread].end=0;
		} else{
			thd[ithread].start=start;
			start+=nt;
			if(start>=end){
				start=end;
				skip=1;
				data=0;
				fun=0;
				nthread_active=ithread+1;
			}
			thd[ithread].end=start;
		}
	}
	thd[0].nthread=nthread_active;
	/*Make sure we terminate at the right place. */
	if(thd[nthread-1].end&&thd[nthread-1].end!=end){
		error("Not correctly terminated\n");
	}
	return thd;
}

/**
   Set the number of threads used by the BLAS library inside each call. The
   BLAS library is looked up at run time as it is not known at compile time.
   Without it, a threaded BLAS (e.g., pthread OpenBLAS) uses all CPUs regardless
   of the -n option.

   @param[in] nthread Number of threads.
*/
void blas_set_nthread(int nthread){
	static const char *const funs[]={"openblas_set_num_threads", "MKL_Set_Num_Threads", "bli_thread_set_num_threads"};
	for(unsigned int i=0; i<sizeof(funs)/sizeof(funs[0]); i++){
		void (*fun)(int)=(void (*)(int))dlsym(RTLD_DEFAULT, funs[i]);
		if(fun){
			fun(nthread);
			dbg("BLAS uses %d threads (%s).\n", nthread, funs[i]);
		}
	}
}
/**
   Set the number of threads used by the BLAS library in calls from the calling
   thread only (MKL), e.g., 1 in the threads of the thread pool, whose jobs run
   in parallel. No effect with other BLAS libraries.

   @param[in] nthread Number of threads.
*/
void blas_set_nthread_local(int nthread){
	int (*fun)(int)=(int (*)(int))dlsym(RTLD_DEFAULT, "MKL_Set_Num_Threads_Local");
	if(fun) fun(nthread);
}
/**
   After calling this routine, this thread will nolonger receive signals
 */
void thread_block_signal(){
	sigset_t set;
	sigfillset(&set);
	pthread_sigmask(SIG_BLOCK, &set, NULL);
}
#if _OPENMP
/**
   Return the openmp thread number of the calling thread.

   @return OpenMP thread number.
*/
long thread_id(){
	return (long)omp_get_thread_num();
}
#else
#ifdef __linux__
#include <sys/types.h>
#include <unistd.h>
#include <sys/syscall.h>
/**
   Return the kernel thread id of the calling thread.

   @return Kernel thread id.
*/
long thread_id(){
	return (long)syscall(SYS_gettid);
}
#else
/**
   Return the pthread id of the calling thread.

   @return pthread id cast to long.
*/
long thread_id(){
	return (long)pthread_self();
}
#endif
#endif
