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
   A thread pool is a pool of threads that can be used to run functions without
   spawning/ending a new thread. The threads are created with no job designated,
   but waiting for a condition and wake up to do jobs.

   Contains implementation of a thread pool. It has the following capabilities:

   1) Maintains pending jobs in a double ended queue (deque) per thread. Wakes
   up idle threads to handle them.

   2) Maintains a pool of fixed number of threads. The threads take jobs from
   the pool and run them. Enters into idle state if no jobs are pending.

   3) A thread waiting for a group of jobs runs the jobs of that group that are
   still queued, and returns when all of them are finished.

*/
/*
  Work stealing: each thread of the pool pushes the jobs it queues to its own
  deques (urgent and normal); the threads not in the pool (e.g., the main
  thread) share deque 0. A thread waiting for a group (thread_pool_wait) takes
  only the jobs of that group: the newest ones of its own deques, then the
  oldest ones of the others. It never runs a job of another group, which could
  delay it. An idle thread takes the newest jobs of its own deques, then steals
  the oldest job of the others, urgent jobs first. Each deque is protected by a
  spin lock, which is rarely contended as the owner works at the top and the
  thieves at the bottom of different deques.

  2010-12-13: Improved the thread scheduling by test pool->nidle instead of
  pool->jobstail. This reduces the tomography of 100 steps down to 0.65s from
  0.8s for 8 threads at taurus.

  2010-12-16: Do not interrupt a thread and let it do other things. If the
  thread is caught in a mutex locked environment (like malloc/free), there will
  be a deadlock.

  2021-10-29: replaced mutex lock by lock free operation (stacks of jobs).

  2026-12-11: replaced the global lock free stacks by per thread deques with
  work stealing, so that a waiting thread runs only the jobs of its group.
*/

#include <unistd.h>
#include <pthread.h>
#include <limits.h>
#include <stdint.h> //uintptr_t
#include <signal.h>
#ifdef __linux__
#include <linux/futex.h>
#include <sys/syscall.h>
#endif
#include "common.h"
#include "misc.h" //mysleep
#include "thread.h"
#include "thread_pool.h"
/**Index of the deques of this thread: 1 to nmax-1 for the threads of the pool,
   0 (shared) for the other threads.*/
static __thread unsigned int tp_idx=0;
/**A queued job.*/
typedef struct jobs_t{
	thread_fun fun;        /**<The function*/
	void *arg;             /**<The argument*/
	tp_counter_t *counter; /**<The job group.*/
}jobs_t;
/**Capacity of each deque. Must be a power of 2. A job queued to a full deque is run at once.*/
#define TP_DEQUE_CAP 1024u
/**
   Double ended queue of jobs (ring buffer) of a thread. The owner pushes and
   takes at the top (newest), the other threads steal at the bottom (oldest).
*/
typedef struct tp_deque_t{
	unsigned int lock;  /**<Spin lock.*/
	unsigned int bot;   /**<Index of the oldest job.*/
	unsigned int top;   /**<Index after the newest job.*/
	unsigned int n;     /**<top-bot, read without the lock to skip empty deques.*/
	jobs_t *jobs;       /**<TP_DEQUE_CAP jobs.*/
}__attribute__((aligned(64))) tp_deque_t;
/**
 *  The thread pool struct.
 */
typedef struct thread_pool_t{
	pthread_mutex_t mutex; /**<mutex to protect thread creation and exit.*/
	pthread_cond_t jobwait;/**<there are jobs (wake up without futex).*/
	pthread_cond_t exited; /**<all threads have exited*/
	pthread_attr_t attr;   /**<The attribution of newly created threads.*/

	unsigned int nmax; /**<the maximum number of threads, including the master thread.*/
	unsigned int ncur; /**<the number of live threads, including the master thread.*/
	unsigned int nidle;/**<Number of idle threads, excluding the master thread.*/
	unsigned int ndq;  /**<Number of deque pairs allocated (index 0 is shared).*/
	unsigned int nscan;/**<Number of deque pairs that may have jobs (largest thread index+1).*/
	unsigned char *alive;/**<Whether the thread of each index is running.*/
	tp_deque_t *dq;    /**<2*ndq deques: 2*i for normal and 2*i+1 for urgent jobs of thread i.*/
	char *dq_mem;      /**<Memory of dq, which is aligned to its 64 bytes in it.*/
	unsigned int nqueued __attribute__((aligned(64)));/**<Number of jobs in all deques.*/
	unsigned int epoch __attribute__((aligned(64)));/**<Incremented to wake up sleeping threads (futex word).*/
	unsigned int nsleep;/**<Number of sleeping threads.*/
}thread_pool_t;
/**The default pool;*/
static thread_pool_t pool;
/**Time (in microseconds) an idle thread looks for jobs before sleeping, which
   covers the short gaps between the batches of jobs of a simulation step. A
   wake up from sleep takes tens of microseconds.*/
#define TP_SPIN_US 50
/**
   Hint to the processor that we are in a spin loop.
*/
static inline void tp_pause(void){
#if defined(__x86_64__)||defined(__i386__)
	__builtin_ia32_pause();
#elif defined(__aarch64__)
	__asm__ __volatile__("yield");
#endif
}
/**
   Run a thread_t job with its own function. Used for jobs queued by QUEUE_THREAD.

   @param[in] arg The thread_t.
   @return The return value of its function.
*/
static void *run_thread_job(void *arg){
	thread_t *t=(thread_t *)arg;
	return t->fun(t);
}
/**
   Lock a deque.
   @param[in,out] d The deque.
*/
static inline void dq_lock(tp_deque_t *d){
	while(__atomic_exchange_n(&d->lock, 1, __ATOMIC_ACQUIRE)){
		while(__atomic_load_n(&d->lock, __ATOMIC_RELAXED)) tp_pause();
	}
}
/**
   Unlock a deque.
   @param[in,out] d The deque.
*/
static inline void dq_unlock(tp_deque_t *d){
	__atomic_store_n(&d->lock, 0, __ATOMIC_RELEASE);
}
/**
   Get the deque of thread i.
   @param[in] i Thread index.
   @param[in] urgent Whether the deque of urgent jobs.
   @return The deque.
*/
static inline tp_deque_t *dq_get(unsigned int i, int urgent){
	return pool.dq+2*i+(urgent?1:0);
}
/**
   Whether jobs are pending.
   @return Nonzero if any deque has jobs.
*/
static inline int jobs_pending(void){
	return __atomic_load_n(&pool.nqueued, __ATOMIC_RELAXED)!=0;
}
/**
   Take a job from a deque. With counter, takes only a job of that group.

   @param[in,out] d The deque.
   @param[in] counter Group of the job to take, or NULL for any job.
   @param[in] newest Take the newest (top) job instead of the oldest (bottom).
   @param[out] job The job taken.
   @return 1 if a job was taken, 0 otherwise.
*/
static int dq_take(tp_deque_t *d, const tp_counter_t *counter, int newest, jobs_t *job){
	if(!__atomic_load_n(&d->n, __ATOMIC_RELAXED)) return 0;
	const unsigned int mask=TP_DEQUE_CAP-1;
	int found=0;
	dq_lock(d);
	const unsigned int n=d->top-d->bot;
	for(unsigned int k=0; k<n; k++){
		const unsigned int i=newest?(d->top-1-k):(d->bot+k);
		if(!counter||d->jobs[i&mask].counter==counter){
			*job=d->jobs[i&mask];
			//Remove it by shifting the jobs between it and the end it is taken from.
			if(newest){
				for(unsigned int j=i; j+1!=d->top; j++) d->jobs[j&mask]=d->jobs[(j+1)&mask];
				d->top--;
			} else{
				for(unsigned int j=i; j!=d->bot; j--) d->jobs[j&mask]=d->jobs[(j-1)&mask];
				d->bot++;
			}
			__atomic_store_n(&d->n, d->top-d->bot, __ATOMIC_RELAXED);
			found=1;
			break;
		}
	}
	dq_unlock(d);
	if(found){
		__atomic_sub_fetch(&job->counter->queued, 1, __ATOMIC_RELAXED);
		__atomic_sub_fetch(&pool.nqueued, 1, __ATOMIC_RELAXED);
	}
	return found;
}
/**
   Run a job and mark it as finished in its group.

   @param[in] job The job.
*/
static void run_job(const jobs_t *job){
	tp_counter_t *counter=job->counter;
#if ENABLE_TP_TIMING
	double tk0=myclockd();
#endif
	job->fun(job->arg);
#if ENABLE_TP_TIMING
	{
		unsigned int tk1=(unsigned int)ceil((myclockd()-tk0)*1e3);
		unsigned int old_value=counter->tmax;
		while(old_value<tk1&&!atomic_compare_exchange_n(&counter->tmax, &old_value, tk1));
		old_value=counter->tmin;
		unsigned int zero=0;
		if(!atomic_compare_exchange_n(&counter->tmin, &zero, tk1)){//not zero
			while(old_value>tk1&&!atomic_compare_exchange_n(&counter->tmin, &old_value, tk1));
		}
	}
#endif
	//_ATOMIC_RELEASE makes the job results visible to thread_pool_wait() that loads with _ATOMIC_ACQUIRE.
	if(__atomic_sub_fetch(&counter->group, 1, __ATOMIC_ACQ_REL)==UINT_MAX){
		warning("group %p is now -1.\n", counter);
	}
}
/**
   Do a job of any group: the newest of the own deques, otherwise steal the
   oldest of the other threads, urgent jobs first.

   @return 1 if a job was done, 0 if no job is available.
*/
static int do_job(void){
	jobs_t job;
	const unsigned int me=tp_idx;
	if(dq_take(dq_get(me, 1), NULL, 1, &job)||dq_take(dq_get(me, 0), NULL, 1, &job)){
		run_job(&job);
		return 1;
	}
	const unsigned int nscan=__atomic_load_n(&pool.nscan, __ATOMIC_RELAXED);
	for(int urgent=1; urgent>=0; urgent--){
		for(unsigned int k=1; k<nscan; k++){
			if(dq_take(dq_get((me+k)%nscan, urgent), NULL, 0, &job)){
				run_job(&job);
				return 1;
			}
		}
	}
	return 0;
}
/**
   Do a job of the group of counter: the newest of the own deques, otherwise
   the oldest of the other threads.

   @param[in] counter The job group.
   @return 1 if a job was done, 0 if no job of the group is queued.
*/
static int do_job_group(const tp_counter_t *counter){
	jobs_t job;
	const unsigned int me=tp_idx;
	if(dq_take(dq_get(me, 1), counter, 1, &job)||dq_take(dq_get(me, 0), counter, 1, &job)){
		run_job(&job);
		return 1;
	}
	const unsigned int nscan=__atomic_load_n(&pool.nscan, __ATOMIC_RELAXED);
	for(unsigned int k=1; k<nscan; k++){
		const unsigned int i=(me+k)%nscan;
		if(dq_take(dq_get(i, 1), counter, 0, &job)||dq_take(dq_get(i, 0), counter, 0, &job)){
			run_job(&job);
			return 1;
		}
	}
	return 0;
}
/**
   Wake up to nwake sleeping threads after jobs are pushed. Lock free: either a
   thread going to sleep sees the jobs (tp_sleep()), or we see it sleeping.
   @param[in] nwake Number of threads to wake up.
*/
static void tp_wake(int nwake){
	__atomic_thread_fence(__ATOMIC_SEQ_CST);//pairs with the one in tp_sleep()
	if(__atomic_load_n(&pool.nsleep, __ATOMIC_RELAXED)){
		__atomic_add_fetch(&pool.epoch, 1, __ATOMIC_RELEASE);
#ifdef __linux__
		syscall(SYS_futex, &pool.epoch, FUTEX_WAKE_PRIVATE, nwake, NULL, NULL, 0);
#else
		pthread_mutex_lock(&pool.mutex);
		if(nwake==1){
			pthread_cond_signal(&pool.jobwait);
		}else{
			pthread_cond_broadcast(&pool.jobwait);
		}
		pthread_mutex_unlock(&pool.mutex);
#endif
	}
}
/**
   Whether the thread of the pool with index tp_idx should exit.
   @return Nonzero if it should exit.
*/
static inline int tp_should_exit(void){
	return tp_idx>=__atomic_load_n(&pool.nmax, __ATOMIC_RELAXED);
}
/**
   Sleep until tp_wake() is called, unless jobs are pending or the thread should
   quit. Uses a futex in Linux, without a mutex.
*/
static void tp_sleep(void){
	const unsigned int epoch=__atomic_load_n(&pool.epoch, __ATOMIC_ACQUIRE);
	__atomic_add_fetch(&pool.nsleep, 1, __ATOMIC_SEQ_CST);
	__atomic_thread_fence(__ATOMIC_SEQ_CST);//pairs with the one in tp_wake()
	if(!jobs_pending()&&!tp_should_exit()){
#ifdef __linux__
		syscall(SYS_futex, &pool.epoch, FUTEX_WAIT_PRIVATE, epoch, NULL, NULL, 0);//returns at once if epoch changed
#else
		pthread_mutex_lock(&pool.mutex);
		while(__atomic_load_n(&pool.epoch, __ATOMIC_ACQUIRE)==epoch){
			pthread_cond_wait(&pool.jobwait, &pool.mutex);
		}
		pthread_mutex_unlock(&pool.mutex);
#endif
	}
	__atomic_sub_fetch(&pool.nsleep, 1, __ATOMIC_SEQ_CST);
}

/**
   Queue jobs that belongs to group denoted by counter. counter->group will be
   incremented by 1 for each job queued and decreased by 1 after each job is
   finished. Wait on it will clear when count is decreased to zero.

   The jobs are pushed, in order, to the urgent or normal deque of the calling
   thread (the shared deque 0 for threads not in the pool), and idle threads
   are woken up. thread_t elements with NULL fun or an empty index range are
   skipped. A job that does not fit in the deque is run at once.

   @param[in,out] counter Job group counter.
   @param[in] fun Function to call with arg for each job. If NULL, arg is an array of thread_t and each valid element's own fun is called with it.
   @param[in] arg Argument of fun, or array of njob thread_t if fun is NULL.
   @param[in] njob Number of jobs.
   @param[in] urgent Whether the jobs are urgent.
*/
void thread_pool_queue(tp_counter_t *counter, thread_fun fun, void *arg, int njob, int urgent){
	thread_t *arg2=(thread_t *)arg;
	if(!pool.dq){
		extern int NTHREAD;
		thread_pool_init(NTHREAD);
	}
	tp_deque_t *d=dq_get(tp_idx, urgent);
	const unsigned int mask=TP_DEQUE_CAP-1;
	int ijob=0;
	while(ijob<njob){
		jobs_t job={0};
		unsigned int npush=0;
		int full=0;
		dq_lock(d);
		for(; ijob<njob; ijob++){
			if(fun){
				job.fun=fun;
				job.arg=arg;
			} else if(arg2[ijob].fun&&arg2[ijob].start<arg2[ijob].end){
				job.fun=run_thread_job;
				job.arg=&arg2[ijob];
			} else{
				continue;
			}
			job.counter=counter;
			//_ATOMIC_RELEASE after store, and _ATOMIC_ACQUIRE before load. Always in pairs.
			__atomic_add_fetch(&counter->group, 1, __ATOMIC_RELEASE);
			if(d->top-d->bot>=TP_DEQUE_CAP){
				full=1;
				ijob++;
				break;
			}
			__atomic_add_fetch(&counter->queued, 1, __ATOMIC_RELAXED);
			d->jobs[d->top&mask]=job;
			d->top++;
			npush++;
		}
		if(npush){
			__atomic_store_n(&d->n, d->top-d->bot, __ATOMIC_RELAXED);
			__atomic_add_fetch(&pool.nqueued, npush, __ATOMIC_RELAXED);
		}
		dq_unlock(d);
		if(npush){
			tp_wake((int)npush);//wakes up as many threads as there are jobs, if they sleep
		}
		if(full){//the deque is full: run the job now.
			run_job(&job);
		}
	}
}

/**
   The working function in each thread which never quits until pool is being
   resized or destroyed. The master thread does not run this routine.

   @param[in] data Thread index cast to pointer. Stored in tp_idx.
   @return NULL.
*/
static void *run_thread(void *data){
	tp_idx=(unsigned int)(long)data;
	blas_set_nthread_local(1);//the jobs run in parallel; a threaded BLAS would oversubscribe
	while(1){
		while(do_job());//do until no jobs are left
		if(tp_should_exit()){//quit this thread
			pthread_mutex_lock(&pool.mutex);
			if(tp_should_exit()){
				pool.alive[tp_idx]=0;
				pool.ncur--;
				if(pool.ncur==1){//all thread are exited except the master thread.
					pthread_cond_broadcast(&pool.exited);
				}
				pthread_mutex_unlock(&pool.mutex);
				break;
			}
			pthread_mutex_unlock(&pool.mutex);
		}
		__atomic_add_fetch(&pool.nidle, 1, __ATOMIC_RELAXED);
		//Look for jobs for a while before sleeping, as a wake up is slow.
		const double tk_end=myclockd()+TP_SPIN_US*1e-6;
		int found=0;
		for(int i=1; ; i++){
			if(jobs_pending()){
				found=1;
				break;
			}
			if(!(i&63)&&myclockd()>tk_end) break;
			tp_pause();
		}
		if(!found){
			tp_sleep();
		}
		__atomic_sub_fetch(&pool.nidle, 1, __ATOMIC_RELAXED);
	}
	return NULL;
}

/**
   Wait for jobs in the count to be done. Runs the jobs of the group that are
   still queued while waiting, but not the jobs of other groups, which could
   delay the caller (they are done by the other threads).

   @param[in] counter Job group counter to wait for.
   @param[in] urgent Unused: only the jobs of the group are run.
*/
void thread_pool_wait(tp_counter_t *counter, int urgent){
	(void)urgent;
	while(__atomic_load_n(&counter->group, __ATOMIC_ACQUIRE)){
		if(!__atomic_load_n(&counter->queued, __ATOMIC_RELAXED)||!do_job_group(counter)){
			tp_pause();
		}
	}
}
/**
   Wait for all jobs to be done.
*/
void thread_pool_wait_all(void){
	//Polls: it is rarely used and the threads do not signal when they become idle.
	while(jobs_pending()||__atomic_load_n(&pool.nidle, __ATOMIC_RELAXED)+1<__atomic_load_n(&pool.ncur, __ATOMIC_RELAXED)){
		/*some job is still doing the last bit. */
		mysleep(1e-4);
	}
}
/**
   Initialize the thread pool. Repeated call to resize the pool

   @param[in] nthread Number of threads including the master thread. 0 or more than the number of processors uses the
   number of processors.
*/
void thread_pool_init(unsigned int nthread){
	unsigned int nthread_max=(unsigned int)sysconf(_SC_NPROCESSORS_ONLN);
	if(nthread_max<1) nthread_max=1;
	if(!pool.dq){
		memset(&pool, 0, sizeof(thread_pool_t));
		pthread_mutex_init(&pool.mutex, NULL);
		pthread_cond_init(&pool.jobwait, NULL);
		pthread_cond_init(&pool.exited, NULL);
		pthread_attr_init(&pool.attr);
		pthread_attr_setdetachstate(&pool.attr, PTHREAD_CREATE_DETACHED);
		pool.nidle=0;
		pool.ncur=1;/*counting the master thread. */
		pool.nmax=1;
		pool.nscan=1;
		pool.ndq=nthread_max;
		pool.alive=mycalloc(pool.ndq, unsigned char);
		//calloc() aligns to 16 bytes only: align to the 64 bytes of tp_deque_t by hand.
		pool.dq_mem=mycalloc(2*pool.ndq*sizeof(tp_deque_t)+sizeof(tp_deque_t)-1, char);
		tp_deque_t *dq=(tp_deque_t *)(((uintptr_t)pool.dq_mem+sizeof(tp_deque_t)-1)&~(uintptr_t)(sizeof(tp_deque_t)-1));
		for(unsigned int i=0; i<2*pool.ndq; i++){
			dq[i].jobs=mycalloc(TP_DEQUE_CAP, jobs_t);
		}
		__atomic_store_n(&pool.dq, dq, __ATOMIC_RELEASE);
	}
	if(nthread<=0) nthread=nthread_max;
	if(nthread>pool.ndq) nthread=pool.ndq;
	pthread_mutex_lock(&pool.mutex);
	__atomic_store_n(&pool.nmax, nthread, __ATOMIC_RELAXED);
	/*Launch the threads of the missing indices. A thread exits only when its index is not less than nmax.*/
	for(unsigned int i=1; i<pool.nmax; i++){
		if(!pool.alive[i]){
			pthread_t thread;/*we don't need the thread information. */
			if(pthread_create(&thread, &pool.attr, run_thread, (void*)(long)i)){
				warning("Can not create thread\n");
				pool.nmax=i;//only count threads that are running
				break;
			}
			pool.alive[i]=1;
			pool.ncur++;
		}
	}
	if(pool.nscan<pool.nmax){
		__atomic_store_n(&pool.nscan, pool.nmax, __ATOMIC_RELAXED);
	}
	pthread_mutex_unlock(&pool.mutex);
	tp_wake(INT_MAX);/*wake up all threads, so that those of indices not less than nmax quit. */
}

/**
   Exit all threads and free thread pool.
*/
void thread_pool_destroy(void){
	//only 1 thread can destroy the pool
	if(!pool.dq) return;
	/*tell all jobs to quit. */
	pthread_mutex_lock(&pool.mutex);
	__atomic_store_n(&pool.nmax, 1, __ATOMIC_RELAXED);
	pthread_mutex_unlock(&pool.mutex);
	tp_wake(INT_MAX);/*wake up all threads. */
	pthread_mutex_lock(&pool.mutex);
	while(pool.ncur>1){
		pthread_cond_wait(&pool.exited, &pool.mutex);
	}
	pthread_mutex_unlock(&pool.mutex);
	pthread_mutex_destroy(&pool.mutex);
	pthread_cond_destroy(&pool.jobwait);
	pthread_cond_destroy(&pool.exited);
	pthread_attr_destroy(&pool.attr);
	for(unsigned int i=0; i<2*pool.ndq; i++){
		myfree(pool.dq[i].jobs);
	}
	myfree(pool.dq_mem);
	myfree(pool.alive);
	pool.dq=NULL;
	pool.dq_mem=NULL;
}
