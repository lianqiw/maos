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
#include <fftw3.h>
#include "mathdef.h"
#include "defs.h"
#include "gpu_ext.h"
//This file is only used by cmath and zmath, which defines COMP_COMPLEX
#if defined(COMP_COMPLEX) && (!defined(COMP_SINGLE) || HAS_FFTWF==1)

/**File name to save FFT wisdom.*/
static char fnwisdom[PATH_MAX];
/**
   load FFT wisdom from file.
*/
static void load_wisdom(){
	FILE* fpwisdom;
	if((fpwisdom=fopen(fnwisdom, "r"))){
		FFTW(import_wisdom_from_file)(fpwisdom);
		fclose(fpwisdom);
	}
}
//Put the following within COMP_COMPLEX to avoid run multiple copies of it.

/**
   save FFT wisdom to file.
*/
static void save_wisdom(){
	FILE* fpwisdom;
	if((fpwisdom=fopen(fnwisdom, "w"))){
		FFTW(export_wisdom_to_file)(fpwisdom);
		fclose(fpwisdom);
	}
}  
#if HAS_FFTW_CALLBACK
//sometimes the callback function is not included in the header.
typedef void callback_fun(void *(*work)(char *), char *jobdata, size_t elsize, int njobs, void *data);
#ifdef __cplusplus
	extern "C" 	
#endif
void FFTW(threads_set_callback)(callback_fun callback, void *callback_data);
#if !_OPENMP && !defined(FFT_JOB_DEFINED)
#define FFT_JOB_DEFINED
/*A job of FFTW for the thread pool, which requires the thread_fun signature.*/
typedef struct{
	void *(*work)(char *);
	char *data;
}fft_job_t;
static void *fft_job_run(void *p){
	fft_job_t *job=(fft_job_t *)p;
	return job->work(job->data);
}
#endif
/**
   Callback for FFTW to run its parallel jobs using OpenMP or the internal thread pool.

   @param[in] work The work function.
   @param[in,out] jobdata Data of the jobs; job i uses jobdata+elsize*i.
   @param[in] elsize Size of the data of each job.
   @param[in] njobs Number of jobs.
   @param[in] data Unused.
*/
static void FFTW(parallel_callback)(void *(*work)(char *), char *jobdata, size_t elsize, int njobs, void *data){
	(void)data;
	//dbg("fft_task_callback: %d threads\n", njobs);
#if _OPENMP
	//1 in a thread running a job of FFTW, whose nested parallel loops run inline (as tasks they are many times slower).
	static __thread int in_fft_job=0;
	if(in_fft_job||njobs==1){
		for(int i=0; i<njobs; ++i){
			work(jobdata+elsize*i);
		}
	}else if(NTHREAD>1&&!omp_in_parallel()){//Adaptively handling in or outside of parallel region.
		//A team of njobs threads: a full team for fewer jobs costs ~10 ms per call.
		#pragma omp parallel for default(shared) num_threads(njobs)
		for(int i=0; i<njobs; ++i){
			in_fft_job=1;
			work(jobdata+elsize*i);
			in_fft_job=0;
		}
	}else{
		#pragma omp taskloop default(shared) num_tasks(njobs) priority(1)
		for(long i=0; i<njobs; ++i){
			const int in_fft_job0=in_fft_job;
			in_fft_job=1;
			work(jobdata+elsize*i);
			in_fft_job=in_fft_job0;
		}
	}
#else
	tp_counter_t group={0};
	fft_job_t jobs[njobs];
	for(int i=0; i<njobs; ++i){
		jobs[i].work=work;
		jobs[i].data=jobdata+elsize*i;
		QUEUE(&group, fft_job_run, &jobs[i], 1, 1);
	}
	WAIT(&group, 1);
#endif//_OPENMP
}
#endif//HAS_FFTW_CALLBACK
/**
   executed after main() exits.
*/
static __attribute__((destructor))void deinit(){
	save_wisdom();
}
/**
   Initialize FFTW threading (if available), set the parallel callback, and load wisdom from file.

   @return Function pointer to fftw_plan_with_nthreads, or NULL if FFTW threads is not available.
*/
static void (*init_threads())(int){
	void (*p_fftw_plan_with_nthreads)(int)=NULL;
#if HAS_FFTW_THREADS
	const char *suffix="_threads";
#ifdef COMP_SINGLE
	fftwf_init_threads();
	p_fftw_plan_with_nthreads=(void(*)(int))fftwf_plan_with_nthreads;
#else
	fftw_init_threads();
	p_fftw_plan_with_nthreads=(void(*)(int))fftw_plan_with_nthreads;
#endif//COMP_SINGLE
#if HAS_FFTW_CALLBACK
	FFTW(threads_set_callback)(FFTW(parallel_callback), NULL); //since version 3.3.9. Each precision has its own callback.
	dbg("fftw_threads_set_callback is set.\n");
#else			
	dbg("fftw_thread_set_callback is not available.\n");
#endif//HAS_FFTW_CALLBACK
#else//#if HAS_FFTW_THREADS
	dbg("FFTW thread library is not evailable\n");
	const char *suffix="_serial";
#endif//HAS_FFTW_THREADS
#ifdef COMP_SINGLE
	const char *libname="fftwf";
#else
	const char *libname="fftw";
#endif//COMP_SINGLE
	snprintf(fnwisdom, sizeof(fnwisdom), "%s/%s_wisdom%s", DIRCACHE, libname, suffix);
	load_wisdom();
	return p_fftw_plan_with_nthreads;
}
/**
   Set number of threads for FFTW based on array size: one for each 32768
   points (measured), up to NTHREAD.

   @param[in] nx Number of rows of the array.
   @param[in] ny Number of columns of the array.
*/
static void FFTW(fft_threads)(long nx, long ny){
	static int fft_has_threads=-1;
	static int last_nthread=-1;
	static void (*p_fftw_plan_with_nthreads)(int)=NULL;
	if(fft_has_threads==-1){
		if((p_fftw_plan_with_nthreads=init_threads())){
			fft_has_threads=1;
		} else{
			dbg("FFTW threads is not available.\n");
			fft_has_threads=0;
		}
	}
	
	if(fft_has_threads==1){
		//One thread per 32768 points: the fastest in the benchmark from 256x256 to 4096x4096.
		const long nth0=nx*ny/32768+1;
		int nth=(int)MIN(nth0, (long)NTHREAD);
		if(nth!=last_nthread){
			dbg3("FFTW %ldx%ld using %d threads \n", nx, ny, nth);
			p_fftw_plan_with_nthreads(nth);
			last_nthread=nth;
		}
	}
}

#ifdef __cplusplus
#ifdef  COMP_SINGLE
#define COMP(A) reinterpret_cast<fftwf_complex*>(A)
#else
#define COMP(A) reinterpret_cast<fftw_complex*>(A)
#endif
#else
#define COMP(A) A
#endif
struct fft_t{
	FFTW(plan) plan[3];
};
/**
   Free FFTW plans in fft and fft itself.

   @param[in,out] fft The FFT plans to free. May be NULL.
*/
void X(fft_free_plan)(fft_t *fft){
	if(!fft) return;
	for(int idir=-1; idir<2; idir+=2){
		LOCK_FFT;
		if(fft->plan[idir+1]){
			FFTW(destroy_plan)(fft->plan[idir+1]);
			dbg3("Plan %p destroyed\n", fft->plan[idir+1]);

		}
		UNLOCK_FFT;
	}
	free(fft);
}
/**
   A plan of X(fft2) shared by the arrays of the same size, direction, and
   alignment, which FFTW(execute_dft) (the new-array execute) runs on any of
   them. Arrays, e.g., temporary ones, thus do not create and destroy plans
   under LOCK_FFT, which serialized the threads that use them.
*/
typedef struct fft_plan_t{
	long nx;
	long ny;
	int dir;
	int align;/**<FFTW(alignment_of) of the arrays*/
	FFTW(plan) plan;
	struct fft_plan_t *next;
}fft_plan_t;
/*The plans. Added to under LOCK_FFT and published atomically, freed at exit, so they are looked up without the lock.*/
static fft_plan_t *fft_plans=NULL;
/**
   Free the plans of X(fft2) at exit (register_deinit()).
*/
static void X(fft_plans_free)(void){
	for(fft_plan_t *p=fft_plans, *next; p; p=next){
		next=p->next;
		FFTW(destroy_plan)(p->plan);
		myfree(p);
	}
	fft_plans=NULL;
}
/**
   Find the plan for 2d FFT of A among those of the same size, direction, and
   alignment, or create it with FFTW_ESTIMATE, which does not change the data
   of A.

   @param[in] A The array.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
   @return The plan, to be run on A with FFTW(execute_dft).
*/
static FFTW(plan) X(fft2plan)(X(mat)* A, int dir){
	assert(abs(dir)==1&&A&&P(A));
	const int align=FFTW(alignment_of)((R*)P(A));
#define FFT_PLAN_MATCH(p) ((p)->nx==A->nx&&(p)->ny==A->ny&&(p)->dir==dir&&(p)->align==align)
	for(fft_plan_t *p=__atomic_load_n(&fft_plans, __ATOMIC_ACQUIRE); p; p=p->next){
		if(FFT_PLAN_MATCH(p)) return p->plan;
	}
	LOCK_FFT;
	fft_plan_t *p;
	for(p=fft_plans; p; p=p->next){//another thread may have created it
		if(FFT_PLAN_MATCH(p)) break;
	}
#undef FFT_PLAN_MATCH
	if(!p){
		FFTW(fft_threads)(A->nx, A->ny);
		FFTW(plan) plan;
		/*!!fft uses row major mode. so need to reverse order */
		if(A->nx==1||A->ny==1){
			plan=FFTW(plan_dft_1d)((int)(A->ny*A->nx), COMP(P(A)), COMP(P(A)), dir, FFTW_ESTIMATE);
		} else{
			plan=FFTW(plan_dft_2d)((int)A->ny, (int)A->nx, COMP(P(A)), COMP(P(A)), dir, FFTW_ESTIMATE);
		}
		if(!plan){
			error("Plan is empty\n");
		}
		p=mycalloc(1, fft_plan_t);
		p->nx=A->nx;
		p->ny=A->ny;
		p->dir=dir;
		p->align=align;
		p->plan=plan;
		p->next=fft_plans;
		if(!fft_plans){
			register_deinit(X(fft_plans_free), NULL);
		}
		__atomic_store_n(&fft_plans, p, __ATOMIC_RELEASE);
		dbg3("Plan %p created for %ldx%ld\n", plan, A->nx, A->ny);
	}
	UNLOCK_FFT;
	return p->plan;
}

/**
   A plan of in place 1-d FFTs of howmany vectors of length n, with their
   elements stride apart and the vectors dist apart, shared by the arrays of the
   same layout, direction, and alignment as those of X(fft2).
*/
typedef struct fft_many_t{
	long n;
	long howmany;
	long stride;
	long dist;
	int dir;
	int align;/**<FFTW(alignment_of) of the first element*/
	FFTW(plan) plan;
	struct fft_many_t *next;
}fft_many_t;
/*The plans. Added to under LOCK_FFT and published atomically, freed at exit, so they are looked up without the lock.*/
static fft_many_t *fft_many_plans=NULL;
/**
   Free the plans of X(fft_many) at exit (register_deinit()).
*/
static void X(fft_many_plans_free)(void){
	for(fft_many_t *p=fft_many_plans, *next; p; p=next){
		next=p->next;
		FFTW(destroy_plan)(p->plan);
		myfree(p);
	}
	fft_many_plans=NULL;
}
/**
   In place 1-d FFTs of howmany vectors of length n that start at p, with their
   elements stride apart and the vectors dist apart. The plan is created with
   FFTW_ESTIMATE on first use and shared like those of X(fft2).

   @param[in,out] p The first element of the first vector.
   @param[in] n Length of the vectors.
   @param[in] howmany Number of vectors.
   @param[in] stride Distance between the elements of a vector.
   @param[in] dist Distance between the first elements of the vectors.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
*/
static void X(fft_many)(T *p, long n, long howmany, long stride, long dist, int dir){
	if(n<=0||howmany<=0) return;
	const int align=FFTW(alignment_of)((R*)p);
#define FFT_PLAN_MATCH(q) ((q)->n==n&&(q)->howmany==howmany&&(q)->stride==stride&&(q)->dist==dist&&(q)->dir==dir&&(q)->align==align)
	fft_many_t *q;
	for(q=__atomic_load_n(&fft_many_plans, __ATOMIC_ACQUIRE); q; q=q->next){
		if(FFT_PLAN_MATCH(q)) break;
	}
	if(!q){
		LOCK_FFT;
		for(q=fft_many_plans; q; q=q->next){//another thread may have created it
			if(FFT_PLAN_MATCH(q)) break;
		}
		if(!q){
			FFTW(fft_threads)(n, howmany);
			const int nn=(int)n;//FFTW uses int
			FFTW(plan) plan=FFTW(plan_many_dft)(1, &nn, (int)howmany,
				COMP(p), NULL, (int)stride, (int)dist,
				COMP(p), NULL, (int)stride, (int)dist,
				dir, FFTW_ESTIMATE);
			if(!plan){
				error("Plan is empty\n");
			}
			q=mycalloc(1, fft_many_t);
			q->n=n;
			q->howmany=howmany;
			q->stride=stride;
			q->dist=dist;
			q->dir=dir;
			q->align=align;
			q->plan=plan;
			q->next=fft_many_plans;
			if(!fft_many_plans){
				register_deinit(X(fft_many_plans_free), NULL);
			}
			__atomic_store_n(&fft_many_plans, q, __ATOMIC_RELEASE);
			dbg3("Plan %p created for %ld FFTs of %ld\n", plan, howmany, n);
		}
		UNLOCK_FFT;
	}
#undef FFT_PLAN_MATCH
	FFTW(execute_dft)(q->plan, COMP(p), COMP(p));
}
/**
   Do 2d FFT transforms in place. No scaling is applied.

   A vector is transformed as 1d. The data is column major (x fastest), so the dimensions are passed to FFTW
   (row major) in reverse order. dir=-1 is FFTW_FORWARD, sum_x A(x)*exp(-2*pi*i*k*x/n), and dir=1 the backward
   transform with exp(+2*pi*i*k*x/n). The zero frequency is at index 0 (use X(fftshift) to center it). The plan
   is created on first use with FFTW_ESTIMATE and shared by the arrays of the same size and alignment.

   @param[in,out] A The array.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
*/
void X(fft2)(X(mat)* A, int dir){
	assert(abs(dir)==1); assert(A&&P(A));
	if(NX(A)>1024&&!XG(fft2)(A, dir)){//GPU if enabled
		return;
	}
	/*do 2d FFT on A. */
	FFTW(execute_dft)(X(fft2plan)(A, dir), COMP(P(A)), COMP(P(A)));
}

/**
   Do 2d FFT in place with scaling factor of 1/(nx*ny) applied. Usually used for inverse FFT.

   @param[in,out] A The array.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
*/
void X(fft2i)(X(mat)* A, int dir){
	/*Apply scaling factor*/
	X(fft2)(A, dir);
	X(scale)(A, 1./(R)(A->nx*A->ny));
}

/**
   Do 2d FFT transforms and scale the output by 1/sqrt(nx*ny)

   @param[in,out] A The array.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
*/
void X(fft2s)(X(mat)* A, int dir){/*symmetrical cfft2. */
	X(fft2)(A, dir);
	X(scale)(A, 1./sqrt((R)(A->nx*A->ny)));
}

/**
   Apply 2d FFT partially over ncomp \f$\times\f$ncomp region use two 1d plans that
   takes 1d fft through its column and selectly for its rows to produce smaller
   psf.
   if ncomp==0, only do FFT along the columns.

   The 1d FFT is first done along x for all columns, then along y only for the first ncomp/2 and last ncomp/2
   rows, which hold the low frequencies along x in FFT layout. The result is correct only in the four corners
   that form the central ncomp*ncomp region after X(fftshift); the other rows are transformed along x only.
   The plans are shared by the arrays of the same size (X(fft_many)).

   @param[in,out] A The array.
   @param[in] ncomp Size of the region to transform along rows.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
*/
void X(fft2partial)(X(mat)* A, long ncomp, int dir){
	assert(abs(dir)==1);
	assert(A&&P(A));
	const long nx=A->nx;
	const long ny=A->ny;
	X(fft_many)(P(A), nx, ny, 1, nx, dir);//along x for all columns
	if(ncomp>0){
		const long nc2=ncomp/2;
		X(fft_many)(P(A), ny, nc2, nx, 1, dir);//along y, rows of the beginning
		X(fft_many)(P(A)+nx-nc2, ny, nc2, nx, 1, dir);//along y, rows of the end
	}
}
/**
   2d FFT in place of A whose columns other than iy0 to iy0+ny1-1 are zero, as
   X(fft2) but faster: the 1d FFT along x is done only for these columns, then
   that along y for all rows, or, if 0<ncomp<nx, only for the first and last
   ncomp/2 rows, which form the central ncomp*ncomp region after X(fftshift) as
   in X(fft2partial). The transforms are those of the 2d plan of FFTW, which
   transforms along x first (a FFT of zeros gives exact zeros), so the result
   equals that of X(fft2) (bitwise with FFTW 3.3; verified in cmocka_fft).
   Large arrays are transformed in full by the GPU if enabled (gpu_ext.h), as
   by X(fft2).

   @param[in,out] A The array.
   @param[in] iy0 The first column that is not zero.
   @param[in] ny1 Number of columns that are not zero. All are transformed if <=0.
   @param[in] ncomp Size of the region to transform along y. All rows are transformed if <=0 or >=nx.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
   @return 1 if the whole array is transformed (by the GPU), 0 otherwise.
*/
int X(fft2sub)(X(mat)* A, long iy0, long ny1, long ncomp, int dir){
	assert(abs(dir)==1); assert(A&&P(A));
	const long nx=A->nx;
	const long ny=A->ny;
	if(nx>1024&&!XG(fft2)(A, dir)){//GPU if enabled
		return 1;
	}
	if(nx==1||ny==1){//1-d
		X(fft2)(A, dir);
		return 1;
	}
	if(ny1<=0||iy0<0||iy0+ny1>ny){
		iy0=0;
		ny1=ny;
	}
	X(fft_many)(P(A)+iy0*nx, nx, ny1, 1, nx, dir);//along x, columns that are not zero
	const long nc2=ncomp/2;
	if(ncomp<=0||nc2*2>=nx){
		X(fft_many)(P(A), ny, nx, nx, 1, dir);//along y, all rows
	} else{
		X(fft_many)(P(A), ny, nc2, nx, 1, dir);//along y, rows of the beginning
		X(fft_many)(P(A)+nx-nc2, ny, nc2, nx, 1, dir);//along y, rows of the end
	}
	return 0;
}

/**
   returns IFFT(fftshift(FFT(A)))

   @param[in] A The array.
   @return Newly allocated result; the caller frees it. NULL if A is NULL.
*/
X(mat)* X(ffttreat)(X(mat)* A){
	if(!A) return NULL;
	X(mat)* B=X(new)(A->nx, A->ny);
	X(cp)(&B, A);
	X(fft2)(B, -1);
	X(fftshift)(B);
	X(fft2)(B, 1);
	X(scale)(B, 1./(R)(A->nx*A->ny));
	return B;
}
/**
   Free FFTW plans. Same as X(fft_free_plan) but named with real type prefix.

   @param[in,out] fft The FFT plans to free. May be NULL.
*/
void XR(fft_free_plan)(fft_t *fft){
	if(fft) X(fft_free_plan)(fft);
}
/**
   Create a fftw plan based on a 2 element cell array that contains real/imaginary parts respectively.

   @param[in,out] dc The 2 element cell array; the plan is stored in dc->fft.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
*/
static void XR(cell_fft2plan)(XR(cell)* dc, int dir){
	assert(abs(dir)==1);
	if(dc->nx*dc->ny!=2||!P(dc,0)||!P(dc,1)){
		error("XR(cell) of two elements is required\n");
		return;
	}
	int nx=(int)P(dc,0)->nx;//FFTW uses int
	int ny=(int)P(dc,0)->ny;
	if(P(dc,1)->nx!=nx||P(dc,1)->ny!=ny){
		error("The two elements in XR(cell) must be of the same size\n");
		return;
	}
	FFTW(iodim) dims[2]={{nx,1,1},{ny,nx,nx}};
	FFTW(iodim) howmany_dims={1,1,1};
	/*split dft is always forward. backward transform is done by swapping real and imaginary parts.*/
	R* restrict p1=P(P(dc,dir==-1?0:1));
	R* restrict p2=P(P(dc,dir==-1?1:0));
	/*Use FFTW_ESTIMATE since the size may be large, and measuring takes too long. */
	fft_t* fft=dc->fft?dc->fft:mycalloc(1, fft_t);
	if(!fft->plan[dir+1]){
		LOCK_FFT;
		FFTW(fft_threads)(nx, ny);
		fft->plan[dir+1]=FFTW(plan_guru_split_dft)
			(2, dims, 1, &howmany_dims, p1, p2, p1, p2, FFTW_ESTIMATE);
		if(!fft->plan[dir+1]){
			error("Plan is empty\n");
		}
		UNLOCK_FFT;
	}
	dc->fft=fft;
}
/**
   Do FFT based on a 2 element cell array that contains real/imaginary parts respectively.

   Uses the FFTW split format, which only does forward transforms. The backward transform is obtained by
   swapping the real and imaginary arrays, since conj(FFT(conj(a)))=IFFT(a)*n and swapping is conjugation
   times i. No scaling is applied.

   @param[in,out] dc The 2 element cell array.
   @param[in] dir FFT direction: -1 for forward and 1 for inverse.
*/
void XR(cell_fft2)(XR(cell)* dc, int dir){
	assert(abs(dir)==1);
	if(!dc->fft||!dc->fft->plan[dir+1]){
		XR(cell_fft2plan)(dc, dir);
	}
	if(dc->fft&&dc->fft->plan[dir+1]) FFTW(execute)(dc->fft->plan[dir+1]);
}
/**
   Create a fftw plan for 1d real to real FFT.

   @param[in,out] A The vector; the plan is stored in A->fft.
   @param[in] dir -1 for real to half complex and 1 for half complex to real.
*/
void XR(fft1plan_r2hc)(XR(mat)* A, int dir){
	assert(abs(dir)==1&&A&&P(A));
	if(A->nx!=1&&A->ny!=1){
		error("not supported\n");
		return;
	}
	if(!A->fft) A->fft=mycalloc(1, fft_t);
	int FFTW_FLAGS;
	FFTW_FLAGS=FFTW_ESTIMATE;
	LOCK_FFT;
	if(!A->fft->plan[dir+1]){
		if(dir==-1){
			A->fft->plan[dir+1]=FFTW(plan_r2r_1d)((int)(A->nx*A->ny), P(A), P(A), FFTW_R2HC, FFTW_FLAGS);
		} else{
			A->fft->plan[dir+1]=FFTW(plan_r2r_1d)((int)(A->nx*A->ny), P(A), P(A), FFTW_HC2R, FFTW_FLAGS);
		}
		if(!A->fft->plan[dir+1]){
			error("fftw_plan_r2r_1d: Plan is empty. Please check FFT library.\n");
		}
	}
	UNLOCK_FFT;
}
/**
   Do 1d real to real FFT. The plan must have been created by XR(fft1plan_r2hc).

   @param[in,out] A The vector.
   @param[in] dir -1 for real to half complex and 1 for half complex to real.
*/
void XR(fft1)(XR(mat)* A, int dir){
	assert(abs(dir)==1);
	if(!A||!A->fft||!A->fft->plan[dir+1]){
		error("Plan is not created. Call XR(fft1plan_r2hc) first.\n");
		return;
	}
	FFTW(execute)(A->fft->plan[dir+1]);
}

#endif //if defined(COMP_COMPLEX) && (!defined(COMP_SINGLE) || HAS_FFTWF==1) 
/**
   shift frequency components by n/2

   @param[in,out] A The matrix shifted in place. Dimensions should be even. A row or column vector is
   shifted along its length.
*/
void X(fftshift)(X(mat)* A){
	if(!check_mat(A)) return;
	long i;
	const int isvec=(A->nx==1||A->ny==1);//row or column vector
	const long nx=isvec?PN(A):A->nx;
	const long ny=isvec?1:A->ny;
	if((nx&1)==1){
		warning_once("nx=%ld is not multiple of 2\n", nx);
	}
	const long nx2=nx/2;
	const long ny2=ny/2;
	const long nx2d=nx2*sizeof(T);
	T* tmp=(T*)malloc(nx2d);
	T* data=P(A);
	if(ny==1){
		memcpy(tmp, data, nx2d);
		memcpy(data, data+nx2, nx2d);
		memcpy(data+nx2, tmp, nx2d);
	} else{
		assert((ny&1)==0);
		for(i=0; i<ny2; i++){
			memcpy(tmp, data+i*nx, nx2d);
			memcpy(data+i*nx, data+(i+ny2)*nx+nx2, nx2d);
			memcpy(data+(i+ny2)*nx+nx2, tmp, nx2d);
			memcpy(tmp, data+i*nx+nx2, nx2d);
			memcpy(data+i*nx+nx2, data+(i+ny2)*nx, nx2d);
			memcpy(data+(i+ny2)*nx, tmp, nx2d);
		}
	}

	free(tmp);
}
/**
   reorder B and embed/crop into center of A .

   \verbatim
   4 * * 3
   * * * *
   * * * *
   2 * * 1
   \endverbatim
   to
   \verbatim
   1 2
   3 4
   \endverbatim

   @param[out] A Output matrix. Zeroed if larger than B.
   @param[in] B Input matrix. Must not share memory with A.
   @return 0 on success, -1 if the inputs are invalid or A and B share memory.
*/
int X(cpcorner2center)(X(mat)* A, const X(mat)* B){
	if(!check_mat(A)||!check_mat(B) || P(A)==P(B)) return -1;
	const long Anx=A->nx;
	const long Any=A->ny;
	const long Bnx=B->nx;
	const long Bny=B->ny;
	if(Anx>Bnx||Any>Bny){
		X(zero)(A);
	}
	if(!((Anx&1)==0&&(Any&1)==0&&(Bnx&1)==0&&(Bny&1)==0)){
		warning("Arrays with odd index may not work as expected\n");
	}
	const long ny2=MIN(Any, Bny)>>1;
	const long nx2=MIN(Anx, Bnx)>>1;
	const long xoff=Anx/2-nx2;
	const long yoff=Any/2-ny2;
	const size_t nx2d=nx2*sizeof(T);
	for(long i=0; i<ny2; i++){
		memcpy(&P(A, xoff, 		yoff+i), 	 &P(B, Bnx-nx2,	Bny-ny2+i), nx2d);
		memcpy(&P(A, xoff+nx2, 	yoff+i),	 &P(B, 0, 	  	Bny-ny2+i), nx2d);
		memcpy(&P(A, xoff, 		yoff+i+ny2), &P(B, Bnx-nx2,	i), 		nx2d);
		memcpy(&P(A, xoff+nx2, 	yoff+i+ny2), &P(B, 0, 		i), 		nx2d);
	}
	return 0;
}
/**
   cyclic shift A by nx and ny to B.
   \verbatim
   4   3     1   2

   2   1 to  3   4
   \endverbatim

   @param[in,out] B0 Output matrix. Allocated if NULL; otherwise its dimension must match A.
   @param[in] A Input matrix. Must not share memory with *B0.
   @param[in] sx Shift along x (rows).
   @param[in] sy Shift along y (columns).
   @return 0 on success, -1 if A is invalid or shares memory with *B0.
*/
int X(shift)(X(mat)** B0, const X(mat)* A, int sx, int sy){
	if(!check_mat(A)) return -1;
	if(X(init)(B0, A->nx, A->ny)) return -1;
	X(mat)* B=*B0;
	if(P(B)==P(A)) return -1;
	const long nx=A->nx;
	const long ny=A->ny;
	sx=(int)(sx%nx); if(sx<0) sx+=nx;
	sy=(int)(sy%ny); if(sy<0) sy+=ny;
	if(sx!=0||sy!=0){
		long dy=ny-sy;
		long dx=nx-sx;
		for(long iy=0; iy<sy; iy++){
			memcpy(&P(B, 0, iy), &P(A, dx, iy+dy), sx*sizeof(T));/*3 */
			memcpy(&P(B, sx, iy), &P(A, 0, iy+dy), dx*sizeof(T));/*4 */
		}
		for(long iy=sy; iy<ny; iy++){
			memcpy(&P(B, 0, iy), &P(A, dx, iy-sy), sx*sizeof(T));/*1 */
			memcpy(&P(B, sx, iy), &P(A, 0, iy-sy), dx*sizeof(T));/*2 */
		}
	} else{
		X(cp)(B0, A);
	}
	return 0;
}
#ifdef COMP_COMPLEX
/*The following are for complex types only*/
/**
   reshape amp.*exp(-2*pi/lambda*opd) into square and embed into center of A,
   with optional rotation of theta CW.

   benchmark: embed 32x32 into 64x64,
   without rotation takes 0.161 ms.
   with rotation takes 0.330 ms.

   @param[out] A Output complex array. Zeroed and then filled.
   @param[in] opd OPD array of nopdx*nopdy (m).
   @param[in] amp Amplitude array of nopdx*nopdy.
   @param[in] nopdx Number of points along x of opd and amp.
   @param[in] nopdy Number of points along y of opd and amp.
   @param[in] wvl Wavelength (m).
   @param[in] theta Rotation angle (radian).
*/
void X(embed_wvf)(X(mat)* restrict A, const R* opd, const R* amp, const long nopdx, const long nopdy, const R wvl, const R theta){
	if(!check_mat(A)) return;
	T* psf=P(A);
	const long npsfx=A->nx;
	const long npsfy=A->ny;

	R wvk=TWOPI/wvl;
	memset(psf, 0, sizeof(T)*npsfx*npsfy);
	if(fabs(theta)<1.e-10){/*no rotation. */
		const long skipx=(npsfx-nopdx)/2;
		const long skipy=(npsfy-nopdy)/2;
		assert(skipx>=0&&skipy>=0);
		T* psf0=psf+skipy*npsfx+skipx;
		for(long iy=0; iy<nopdy; iy++){
			T* psfi=psf0+iy*npsfx;
			const R* opdi=opd+iy*nopdx;
			const R* ampi=amp+iy*nopdx;
			for(long ix=0; ix<nopdx; ix++){
			/*sqrt(1-cos^2)!=sin due to sign problem.  */
				psfi[ix]=ampi[ix]*EXPI(wvk*opdi[ix]);
				/*most time is spend in EXP. */
			}
		}
	} else{
	/*rotated for LGS. */
	/*rotate image CCW to -theta. coordinate rotate in reverse way. */
	/*xnew=x*cos(theta)-y*sin(theta) */
	/*ynew=x*sin(theta)+y*cos(theta); */
	/*rotation is around the fft center: (nx/2, ny/2); */
	/*
	  The original method of adding in to out is not right.
	*/
		const R ctheta=cos(theta);
		const R stheta=sin(theta);
		const long nopdx2=nopdx/2;
		const long npsfx2=npsfx/2;
		const long nopdy2=nopdy/2;
		const long npsfy2=npsfy/2;
		const int maxr=iceil(sqrt(nopdx*nopdx+nopdy*nopdy));
		const long xskip=npsfx>maxr?(npsfx-maxr)/2:0;
		const long yskip=npsfy>maxr?(npsfy-maxr)/2:0;
		for(long iy=yskip; iy<npsfy-yskip; iy++){
			R y=iy-npsfy2;
			for(long ix=xskip; ix<npsfx-xskip; ix++){
				R x=ix-npsfx2;
				R x2=x*ctheta+y*stheta+nopdx2;
				R y2=-x*stheta+y*ctheta+nopdy2;
				if(x2>0&&x2<nopdx-1&&y2>0&&y2<nopdy-1){
					int ix2=ifloor(x2);
					int iy2=ifloor(y2);
					x2=x2-ix2;
					y2=y2-iy2;
					R iopd=opd[iy2*nopdx+ix2]*(1.-x2)*(1.-y2)
						+opd[iy2*nopdx+ix2+1]*(x2*(1.-y2))
						+opd[(iy2+1)*nopdx+ix2]*((1-x2)*y2)
						+opd[(iy2+1)*nopdx+ix2+1]*(x2*y2);
					R iamp=amp[iy2*nopdx+ix2]*(1.-x2)*(1.-y2)
						+amp[iy2*nopdx+ix2+1]*(x2*(1.-y2))
						+amp[(iy2+1)*nopdx+ix2]*((1-x2)*y2)
						+amp[(iy2+1)*nopdx+ix2+1]*(x2*y2);
					psf[iy*npsfx+ix]=iamp*EXPI(wvk*iopd);
				}
			}
		}
	}
}
#define cmpcpy(A,B,S) memcpy(A,B,S*sizeof(T)); /**<macro to do copying*/
/**
   do a modulus square and copy to real part of output

   @param[out] out Output array.
   @param[in] in Input array.
   @param[in] length Number of elements.
*/
static inline void sq2cpy(T* out, const T* in, const long length){
	for(long i=0; i<length; i++){
		out[i]=ABS2(in[i]);
	}
}
/**
   Copy the real part.

   @param[out] out Output array.
   @param[in] in Input array.
   @param[in] length Number of elements.
*/
static inline void realcpy(T* out, const T* in, const long length){
	for(long i=0; i<length; i++){
		out[i]=REAL(in[i]);
	}
}
/**
   Copy the absolute value to output.

   @param[out] out Output array.
   @param[in] in Input array.
   @param[in] length Number of elements.
*/
static inline void abscpy(T* out, const T* in, const long length){
	for(long i=0; i<length; i++){
		out[i]=ABS(in[i]);
	}
}
/**
   convert r/a to x/y

   @param[in] A Value with radius in real part and angle (radian) in imaginary part.
   @return Value in x/y (real/imaginary) form.
*/
static inline T RA2XY(T A){
	return COMPLEX(REAL(A)*cos(IMAG(A)), REAL(A)*sin(IMAG(A)));
}
/**
   convert x/y to r/a

   @param[in] A Value in x/y (real/imaginary) form.
   @return Value with radius in real part and angle (radian) in imaginary part.
*/
static inline T XY2RA(T A){
	return COMPLEX(ABS(A), atan2(IMAG(A), REAL(A)));
}
/**
   copy and embed/crop psfin into psfout
   \verbatim
   4 * * 3
   * * * *
   * * * *
   2 * * 1
   \endverbatim
   to
   \verbatim
   4 * * * 3
   * * * * *
   * * * * *
   * * * * *
   2 * * * 1
   \endverbatim

   @param[out] A Output array. Zeroed and then filled. Dimensions must be even.
   @param[in] B Input array. Dimensions must be even.
   @param[in] flag Operation applied while copying: C_FULL, C_ABS2, C_REAL, or C_ABS.
*/
void X(cpcorner)(X(mat)* A, const X(mat)* restrict B, CEMBED flag){
	if(!check_mat(A, B)) return;
	const long nx=A->nx;
	const long ny=A->ny;
	const long ninx=B->nx;
	const long niny=B->ny;
	T* psfout=P(A);
	const T* restrict psfin=P(B);
	assert((nx&1)==0&&(ny&1)==0&&(ninx&1)==0&&(niny&1)==0);
	memset(psfout, 0, sizeof(T)*nx*ny);
	const long ny2=(ny<niny)?ny/2:niny/2;
	const long nx2=(nx<ninx)?nx/2:ninx/2;

#define DO_COPY2(CCMD)			\
	CCMD(psfout+(ny-ny2+i)*nx+(nx-nx2),		\
	     psfin+(niny-ny2+i)*ninx+(ninx-nx2),nx2);	\
	CCMD(psfout+(ny-ny2+i)*nx,			\
	     psfin+(niny-ny2+i)*ninx, nx2);		\
	CCMD(psfout+i*nx+(nx-nx2),			\
	     psfin+i*ninx+(ninx-nx2), nx2);		\
	CCMD(psfout+i*nx,				\
	     psfin+i*ninx, nx2); 
	for(long i=0; i<ny2; i++){
		switch(flag){
		case C_FULL:
			DO_COPY2(cmpcpy);
			break;
		case C_ABS2:
			DO_COPY2(sq2cpy);
			break;
		case C_REAL:
			DO_COPY2(realcpy);
			break;
		case C_ABS:
			DO_COPY2(abscpy);
			break;
		default:
			error("Invalid flag\n");
		}
	}
}
/**
   Tilt the otf to make the image shift.

   apply exp(-2*pi*sx/nx)*exp(-2*pi*sy/ny) to otf to move the image
   sx, sy are shifts in terms of pixel.
   sx/nx is equivalent to sx*dtheta*du.

   @param[out] otf Output OTF. May be the same as otfin.
   @param[in] otfin Input OTF.
   @param[in] sx Shift along x (pixel).
   @param[in] sy Shift along y (pixel).
   @param[in] peak_corner 1: peak is in center; 0: peak is in corner.
*/
void X(tilt_to)(X(mat)* otf, X(mat)* otfin, R sx, R sy, int peak_corner){
	if(!check_mat(otf, otfin)) return;
	long nx=otf->nx;
	long ny=otf->ny;
	R dux=1./(R)nx;
	R duy=1./(R)ny;
	T ux[nx];
	T uy[ny];
	T cx=EXPI(-TWOPI*dux*sx);
	T cy=EXPI(-TWOPI*duy*sy);
	//warning_once("Consider caching ux, uy\n");
	if(peak_corner==1){/*peak in center */
		ux[0]=EXPI(-TWOPI*dux*sx*(-nx/2));
		for(long i=1; i<nx; i++){
			ux[i]=ux[i-1]*cx;
		}
		uy[0]=EXPI(-TWOPI*duy*sy*(-ny/2));
		for(long i=1; i<ny; i++){
			uy[i]=uy[i-1]*cy;
		}
	} else{
		ux[0]=1;
		for(long i=1; i<nx/2; i++){
			ux[i]=ux[i-1]*cx;
		}
		ux[nx/2]=EXPI(-TWOPI*dux*sx*(-nx/2));
		for(long i=nx/2+1; i<nx; i++){
			ux[i]=ux[i-1]*cx;
		}
		uy[0]=1;
		for(long i=1; i<ny/2; i++){
			uy[i]=uy[i-1]*cy;
		}
		uy[ny/2]=EXPI(-TWOPI*duy*sy*(-ny/2));
		for(long i=ny/2+1; i<ny; i++){
			uy[i]=uy[i-1]*cy;
		}
	}
	for(long iy=0; iy<ny; iy++){
		for(long ix=0; ix<nx; ix++){
			P(otf, ix, iy)=P(otfin, ix, iy)*ux[ix]*uy[iy];
		}
	}
}
/**
   Inplace tilt the otf to make the image shift.

   @param[in,out] otf OTF modified in place.
   @param[in] sx Shift along x (pixel).
   @param[in] sy Shift along y (pixel).
   @param[in] peak_corner 1: peak is in center; 0: peak is in corner.
*/
void X(tilt)(X(mat)* otf, R sx, R sy, int peak_corner){
	X(tilt_to)(otf, otf, sx, sy, peak_corner);
}
#endif //COMP_COMPLEX
