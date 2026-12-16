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
#include <pthread.h>
#include "copy.h"
#include "curmat.h"

cuconvbuf_t cuconvbuf;
/**
   Pinned host memory of the calling thread to stage the copies from the GPU,
   so that cudaMemcpyAsync() returns at once and the stream is synchronized once
   for all the copies of a call. A copy to pageable memory is staged by the
   driver and waits for the copy, which costs much more than the copy (e.g.,
   hundreds of us under WSL). The memory is used only within one call (between
   the copies and the reading after the synchronization), with no scheduling
   point of OpenMP in between, so a thread can keep one buffer.

   @param[in] size Number of bytes needed.
   @return The pinned memory, owned by the thread, or NULL if size is too large
   (64 MB) or pinned memory cannot be allocated.
*/
static void* host_stage(size_t size){
	struct stage_t{
		void* p=NULL;
		size_t n=0;
		~stage_t(){
			if(p) cu_free_host(p);//no check: the CUDA runtime may already be finished at exit.
		}
	};
	static thread_local stage_t stage;
	if(size>((size_t)64<<20)) return NULL;
	if(size>stage.n){
		if(stage.p){
			DO(cu_free_host(stage.p));//its last copy is done (synchronized by its call).
			stage.p=NULL;
			stage.n=0;
		}
		size_t n=MAX(size+size/2, (size_t)4096);
		if(cu_malloc_host(&stage.p, n)){
			return NULL;
		}
		stage.n=n;
	}
	return stage.p;
}
/*
The generic one:
template<typename T, template<typename> class Dev>
template<typename S, template<typename> class Dev2>
void NumArray<T, Dev>::Copy(const NumArray<S, Dev2> &in, cudaStream_t stream){}
//Note that you cannot partially spatially a member function.
*/

/**
   Copy map_t to cumap_t. Allow multiple calling to override the data.

   @param[in,out] dest GPU map array. Allocated if empty; otherwise its
   parameters and data are overridden.
   @param[in] source CPU map array. Nothing is done if it is empty.
*/
void cp2gpu(cumapcell& dest, const mapcell* source){
	if(source->nx==0) return;
	if(!dest){
		dest=cumapcell(source->nx, 1);
	}
	//initalize or override parameters.
	for(int ips=0; ips<source->nx; ips++){
		dest[ips]=(source->p[ips]);
	}
	//The time is spend on loading data from disk/network. parallel does not help
	for(int ips=0; ips<source->nx; ips++){
		cp2gpu(dest[ips].p, (const dmat*)source->p[ips]);
	}
}

/**
   Concatenate a dspcell into a single sparse matrix and copy it to GPU.

   @param[out] dest GPU sparse matrix. Replaced.
   @param[in] srcc CPU sparse cell array.
   @param[in] type What to store: TYPE_SP flags (see cusp::cusp()).
*/
void cp2gpu(cusp& dest, const dspcell* srcc, int type){
	dsp* src=dspcell2sp(srcc);
	dest=cusp(src, type);
	dspfree(src);
}
/**
   Copy a dspcell to GPU block by block. dest is allocated if empty.

   @param[in,out] dest GPU sparse cell array. Allocated if empty; each block is replaced.
   @param[in] src CPU sparse cell array. Nothing is done if NULL.
   @param[in] type What to store: TYPE_SP flags (see cusp::cusp()).
*/
void cp2gpu(cuspcell& dest, const dspcell* src, int type){
	if(!src) return;
	if(!dest){
		dest=cuspcell(src->nx, src->ny);
	}
	for(int i=0; i<src->nx*src->ny; i++){
		dest[i]=cusp(src->p[i], type);
	}
}
/**
   Copy a real dmat or smat to GPU, converting to Real. dest is allocated if
   empty, otherwise its size must match. Zeros dest if src_ is NULL.

   @param[in,out] dest GPU array. Allocated if empty, otherwise copied into.
   @param[in] src_ CPU dmat or smat.
   @param[in] stream Stream to copy in.
*/
void cp2gpu(curmat &dest, const_anyarray src_, cudaStream_t stream){
	if(src_.c==0){
		dest.Zero(stream);
	}else if((src_.c->id&M_DBL)==M_DBL){
		cp2gpu(dest, src_.dm->p, src_.c->nx, src_.c->ny, stream);
	}else if((src_.c->id&M_FLT)==M_FLT){
		cp2gpu(dest, src_.sm->p, src_.c->nx, src_.c->ny, stream);
	}else{
		error("Invalid: id=%u\n", src_.c->id);
	}
}
/**
   Copy a complex cmat or zmat to GPU, converting to Comp. dest is allocated
   if empty, otherwise its size must match. Zeros dest if src_ is NULL.

   @param[in,out] dest GPU array. Allocated if empty, otherwise copied into.
   @param[in] src_ CPU cmat or zmat.
   @param[in] stream Stream to copy in.
*/
void cp2gpu(cucmat &dest, const_anyarray src_, cudaStream_t stream){
	if(src_.c==0){
		dest.Zero(stream);
	}else if((src_.c->id&M_CMP)==M_CMP){
		cp2gpu(dest, src_.cm->p, src_.c->nx, src_.c->ny, stream);
	}else if((src_.c->id&M_ZMP)==M_ZMP){
		cp2gpu(dest, src_.zm->p, src_.c->nx, src_.c->ny, stream);
	}else{
		error("Invalid: id=%u\n", src_.c->id);
	}
}

/**
   Scale and add host arrays: p1=p1*alpha+p2*beta. p1 is not read if alpha is
   0. Specialized below for complex arrays of different precision.

   @param[in,out] p1 Array of length n.
   @param[in] alpha Scaling factor of p1.
   @param[in] p2 Array of length n.
   @param[in] beta Scaling factor of p2.
   @param[in] n Number of elements.
*/
template <typename T, typename R, typename S>
void scale_add(T* p1, R alpha, const S* p2, R beta, long n){
	if(alpha==(R)0){//do not read p1: it may be uninitialized or contain NaN.
		for(long i=0; i<n; i++){
			p1[i]=p2[i]*beta;
		}
	}else{
		for(long i=0; i<n; i++){
			p1[i]=p1[i]*alpha+p2[i]*beta;
		}
	}
}
/**
   Specialization of scale_add() for double2 p1 and float2 p2.

   @param[in,out] p1 Array of length n.
   @param[in] alpha Scaling factor of p1.
   @param[in] p2 Array of length n.
   @param[in] beta Scaling factor of p2.
   @param[in] n Number of elements.
*/
template <>
void scale_add<double2, double, float2>(double2* p1, double alpha, const float2* p2, double beta, long n){
	if(alpha==0){//do not read p1
		for(long i=0; i<n; i++){
			p1[i].x=p2[i].x*beta;
			p1[i].y=p2[i].y*beta;
		}
	}else{
		for(long i=0; i<n; i++){
			p1[i].x=p1[i].x*alpha+p2[i].x*beta;
			p1[i].y=p1[i].y*alpha+p2[i].y*beta;
		}
	}
}
/**
   Specialization of scale_add() for float2 p1 and double2 p2.

   @param[in,out] p1 Array of length n.
   @param[in] alpha Scaling factor of p1.
   @param[in] p2 Array of length n.
   @param[in] beta Scaling factor of p2.
   @param[in] n Number of elements.
*/
template <>
void scale_add<float2, float, double2>(float2* p1, float alpha, const double2* p2, float beta, long n){
	if(alpha==0){//do not read p1
		for(long i=0; i<n; i++){
			p1[i].x=p2[i].x*beta;
			p1[i].y=p2[i].y*beta;
		}
	}else{
		for(long i=0; i<n; i++){
			p1[i].x=p1[i].x*alpha+p2[i].x*beta;
			p1[i].y=p1[i].y*alpha+p2[i].y*beta;
		}
	}
}
/**
   Copy device array to host, convert type and accumulate:
   dest = alpha * dest + beta *src. Synchronizes the stream.

   @param[in,out] dest Pointer to host array. Allocated (uninitialized) if NULL.
   @param[in] alpha Scaling factor of dest.
   @param[in] src Device array of length n.
   @param[in] beta Scaling factor of src.
   @param[in] n Number of elements.
   @param[in] stream Stream to copy in.
   @param[in,out] mutex If not NULL, locked during the accumulation.
*/
template <typename R, typename T, typename S>
static void add2cpu(T* restrict* dest, R alpha, const S* src, R beta, long n,
	cudaStream_t stream, pthread_mutex_t* mutex){
	S* tmp=(S*)host_stage(n*sizeof(S));
	S* tmp_own=NULL;
	if(!tmp) tmp=tmp_own=(S*)malloc(n*sizeof(S));
	cu_d2h(tmp, src, n, stream);
	if(!*dest){
		*dest=(T*)calloc(n, sizeof(T));//zeroed as it is read unless alpha is 0
	}
	T* restrict p=*dest;
	cu_sync(stream);//the copy to pinned memory is asynchronous, also in stream 0.
	if(mutex) LOCK(*mutex);
	scale_add(p, alpha, tmp, beta, n);
	if(mutex) UNLOCK(*mutex);
	free(tmp_own);
}
/**
   Copy GPU array to CPU and accumulate: *out=*out*alpha+in*beta. *out is
   allocated if NULL; if in is empty, *out is only scaled by alpha. mutex, if
   not NULL, protects the accumulation. Synchronizes the stream.
*/
#define add2cpu_mat(D, T, C)						\
void add2cpu(D##mat **out, T alpha, const NumArray<C, Gpu> &in, T beta, \
	cudaStream_t stream, pthread_mutex_t *mutex){		\
	if(!in){							\
	    if(*out) D##scale(*out, alpha);				\
	    return;							\
	}								\
	if(!*out) {							\
	    *out=D##new(in.Nx(), in.Ny());				\
		if(in.keywords.length()) (*out)->keywords=strdup(in.keywords.c_str());\
	}else{								\
	    assert((*out)->nx*(*out)->ny==in.N());			\
	}								\
	add2cpu(&(*out)->p, alpha, in(), beta, in.N(), stream, mutex); \
}
/*
	We provide add2cpu and cp2cpu for all CPU types.
*/
add2cpu_mat(d, real, Real)
add2cpu_mat(c, real, Comp)
add2cpu_mat(s, float, Real)
add2cpu_mat(z, float, Comp)
/**
   Cell version of add2cpu: *out=*out*alpha+in*beta for each block. The blocks
   are copied first, then the stream is synchronized once.
*/
#define add2cpu_cell(D, T, C, E)				    \
    void add2cpu(D##cell **out, T alpha, const C &in, T beta,	\
		 cudaStream_t stream, pthread_mutex_t *mutex){		\
	if(!in){							\
	    if(*out) D##cellscale(*out, alpha);				\
	    return;							\
	}								\
	if(!*out) {							\
	    *out=D##cellnew(in.Nx(), in.Ny());				\
		if(in.keywords.length()) (*out)->keywords=strdup(in.keywords.c_str());\
	}else{								\
	    assert((*out)->nx*(*out)->ny==in.N());			\
	}								\
	long ntot=0;							\
	for(int i=0; i<in.N(); i++) ntot+=in[i].N();			\
	E* tmp=(E*)host_stage(ntot*sizeof(E));				\
	E* tmp_own=NULL;						\
	if(!tmp) tmp=tmp_own=(E*)malloc(ntot*sizeof(E));		\
	long off=0;							\
	for(int i=0; i<in.N(); i++){					\
		if(!in[i]) continue;					\
		cu_d2h(tmp+off, in[i](), in[i].N(), stream); \
		off+=in[i].N();						\
	}								\
	cu_sync(stream);				\
	off=0;								\
	for(int i=0; i<in.N(); i++){					\
		D##mat** pout=(*out)->p+i;				\
		if(!in[i]){						\
			if(*pout) D##scale(*pout, alpha);		\
			continue;					\
		}							\
		if(!*pout){						\
			*pout=D##new(in[i].Nx(), in[i].Ny());		\
			if(in[i].keywords.length()) (*pout)->keywords=strdup(in[i].keywords.c_str());\
		}else{							\
			assert((*pout)->nx*(*pout)->ny==in[i].N());	\
		}							\
		if(mutex) LOCK(*mutex);					\
		scale_add((*pout)->p, alpha, tmp+off, beta, in[i].N());	\
		if(mutex) UNLOCK(*mutex);				\
		off+=in[i].N();						\
	}								\
	free(tmp_own);							\
    }

add2cpu_cell(d, real, curcell, Real)
add2cpu_cell(c, real, cuccell, Comp)

add2cpu_cell(s, float, curcell, Real)
add2cpu_cell(z, float, cuccell, Comp)

/**
   Copy GPU array to CPU of the same precision. *out is allocated if NULL,
   otherwise its size must match; zeroed if in is empty. Keywords are copied.
   Synchronizes the stream.
*/
#define cp2cpu_same(dmat,dzero,dnew,T)				\
void cp2cpu(dmat **out, const NumArray<T, Gpu> &in, cudaStream_t stream){ \
	if(!in) {							\
	    if(*out) dzero(*out);					\
	    return;							\
	}								\
	if(!*out) {\
		*out=dnew(in.Nx(), in.Ny());				\
		if(in.keywords.length()) (*out)->keywords=strdup(in.keywords.c_str());\
	}else{\
		if(PN((*out))!=in.N()){\
			error("Dimension mismatch: %ldx%ld vs %ldx%ld\n", NX((*out)), NY((*out)), in.Nx(), in.Ny());\
		}\
	}\
	dmat *pout=*out;						\
	T* tmp=(T*)host_stage(in.N()*sizeof(T));/*pinned: asynchronous copy*/ \
	cu_d2h(tmp?tmp:P(pout), in(), in.N(), stream);	\
	cu_sync(stream);\
	if(tmp) memcpy(P(pout), tmp, in.N()*sizeof(T));\
	if(pout->keywords) free(pout->keywords);				\
	if(in.keywords.length()) pout->keywords=strdup(in.keywords.c_str());	\
}
cp2cpu_same(dmat, dzero, dnew, real)
cp2cpu_same(cmat, czero, cnew, dcomplex)
cp2cpu_same(smat, szero, snew, float)
cp2cpu_same(zmat, zzero, znew, fcomplex)
#if CUDA_DOUBLE
#if CPU_SINGLE
/**
   Copy GPU array to CPU with precision conversion (via add2cpu).

   @param[in,out] out CPU array. Allocated if NULL, otherwise overwritten.
   @param[in] in GPU array.
   @param[in] stream Stream to copy in.
*/
void cp2cpu(dmat** out, const curmat& in, cudaStream_t stream){
	add2cpu(out, 0, in, 1, stream, 0);
}
/**
   Copy GPU array to CPU with precision conversion (via add2cpu).

   @param[in,out] out CPU array. Allocated if NULL, otherwise overwritten.
   @param[in] in GPU array.
   @param[in] stream Stream to copy in.
*/
void cp2cpu(cmat** out, const cucmat& in, cudaStream_t stream){
	add2cpu(out, 0, in, 1, stream, 0);
}
#endif
/**
   Copy GPU array to CPU with precision conversion (via add2cpu).

   @param[in,out] out CPU array. Allocated if NULL, otherwise overwritten.
   @param[in] in GPU array.
   @param[in] stream Stream to copy in.
*/
void cp2cpu(smat** out, const curmat& in, cudaStream_t stream){
	add2cpu(out, 0, in, 1, stream, 0);
}
/**
   Copy GPU array to CPU with precision conversion (via add2cpu).

   @param[in,out] out CPU array. Allocated if NULL, otherwise overwritten.
   @param[in] in GPU array.
   @param[in] stream Stream to copy in.
*/
void cp2cpu(zmat** out, const cucmat& in, cudaStream_t stream){
	add2cpu(out, 0, in, 1, stream, 0);
}
#else
#if CPU_SINGLE==0
/**
   Copy GPU array to CPU with precision conversion (via add2cpu).

   @param[in,out] out CPU array. Allocated if NULL, otherwise overwritten.
   @param[in] in GPU array.
   @param[in] stream Stream to copy in.
*/
void cp2cpu(dmat** out, const curmat& in, cudaStream_t stream){
	add2cpu(out, 0, in, 1, stream, 0);
}
/**
   Copy GPU array to CPU with precision conversion (via add2cpu).

   @param[in,out] out CPU array. Allocated if NULL, otherwise overwritten.
   @param[in] in GPU array.
   @param[in] stream Stream to copy in.
*/
void cp2cpu(cmat** out, const cucmat& in, cudaStream_t stream){
	add2cpu(out, 0, in, 1, stream, 0);
}
#endif
#endif
/**
   Copy GPU cell array to CPU block by block. *out is allocated if NULL and
   zeroed if in is empty.
*/
#define cp2cpu_cell(S, T)						\
void cp2cpu(S##cell **out, const NumCell<T, Gpu> &in, cudaStream_t stream){ \
	if(!in){							\
	    if(*out) S##cellzero(*out);					\
	    return;							\
	}								\
	if(!*out){\
		 *out=S##cellnew(in.Nx(), in.Ny());			\
		 if(in.keywords.length()) (*out)->keywords=strdup(in.keywords.c_str());\
	}\
	for(int i=0; i<in.N(); i++){					\
	    cp2cpu(&(*out)->p[i], in[i], stream);			\
	}								\
}
cp2cpu_cell(s, Real)
cp2cpu_cell(d, Real)
cp2cpu_cell(c, Comp)
cp2cpu_cell(z, Comp)

/**
   Copy A to CPU, scale by scale, and save it as the i'th entry of ca.

   @param[in,out] ca File array to save to.
   @param[in] i Index of the entry.
   @param[in] A GPU array.
   @param[in] scale Scaling factor.
   @param[in] stream Stream to copy in.
*/
void zfarr_push_scale(struct zfarr* ca, int i, const curmat& A, Real scale, cudaStream_t stream){
	X(mat)* tmp=NULL;
	if(scale==1) cp2cpu(&tmp, A, stream);
	else add2cpu(&tmp, 0, A, scale, stream);
	zfarr_push(ca, i, tmp);
	X(free)(tmp);
}

/**
   Copy A to CPU, scale by scale, and save it as the i'th entry of ca.

   @param[in,out] ca File array to save to.
   @param[in] i Index of the entry.
   @param[in] A GPU array.
   @param[in] scale Scaling factor.
   @param[in] stream Stream to copy in.
*/
void zfarr_push_scale(struct zfarr *ca, int i, const cucmat &A, Real scale, cudaStream_t stream){
	XC(mat)* tmp=NULL;
	if(scale==1) cp2cpu(&tmp, A, stream);
	else add2cpu(&tmp, 0, A, scale, stream);
	zfarr_push(ca, i, tmp);
	XC(free)(tmp);
}

/**
   Copy A to CPU, scale by scale, and save it as the i'th entry of ca.

   @param[in,out] ca File array to save to.
   @param[in] i Index of the entry.
   @param[in] A GPU array.
   @param[in] scale Scaling factor.
   @param[in] stream Stream to copy in.
*/
void zfarr_push_scale(struct zfarr *ca, int i, const curcell &A, Real scale, cudaStream_t stream){
	X(cell)* tmp=NULL;
	if(scale==1) cp2cpu(&tmp, A, stream);
	else add2cpu(&tmp, 0, A, scale, stream);
	zfarr_push(ca, i, tmp);
	X(cellfree)(tmp);
}

/**
   Copy A to CPU, scale by scale, and save it as the i'th entry of ca.

   @param[in,out] ca File array to save to.
   @param[in] i Index of the entry.
   @param[in] A GPU array.
   @param[in] scale Scaling factor.
   @param[in] stream Stream to copy in.
*/
void zfarr_push_scale(struct zfarr *ca, int i, const cuccell &A, Real scale, cudaStream_t stream){
	XC(cell)* tmp=NULL;
	if(scale==1) cp2cpu(&tmp, A, stream);
	else add2cpu(&tmp, 0, A, scale, stream);
	zfarr_push(ca, i, tmp);
	XC(cellfree)(tmp);
}

