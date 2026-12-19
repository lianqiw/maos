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
#ifndef AOS_CUDA_COPY_H
#define AOS_CUDA_COPY_H
#include <typeinfo>
#include "types.h"
#include "memcache.h"
#include "cublas.h"
#include "curmat.h"
/**
   Host buffer for the type conversion of the copies to GPU (cp2gpu_copy()),
   reused by the calls one at a time (locked by the caller).
*/
class cuconvbuf_t{
public:
	void* p=NULL;
	long n=0;
	pthread_mutex_t mutex;
	/**Initialize the mutex.*/
	cuconvbuf_t(){
		pthread_mutex_init(&mutex, 0);
	}
	/**Free the buffer.*/
	~cuconvbuf_t(){
		free(p); p=NULL; n=0;
	}
};
extern cuconvbuf_t cuconvbuf;

/**
   Convert an array of type N to type M element by element.

   @param[out] out Output array of length nx.
   @param[in] in Input array of length nx.
   @param[in] nx Number of elements.
*/
template<typename M, typename N>
void type_convert(M *out, const N *in, long nx){
	for(long i=0; i<nx; i++){
		type_convert(out[i], in[i]);
	}
}

/**
   Convert and copy CPU array to preallocated GPU memory, without the check of
   cp2gpu(). A cached host buffer is used for type conversion when the types
   differ in size.

   @param[out] dest GPU memory of nx*ny elements.
   @param[in] src CPU array of nx*ny elements.
   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] stream Stream to copy in.
*/
template<typename M, typename N>
void cp2gpu_copy(M* dest, const N* src, long nx, long ny, cudaStream_t stream=0){
	M* from=0;
	int free_from=0;
	if(sizeof(M)!=sizeof(N)){//use cache memory for type conversion
		long memsize=nx*ny*sizeof(M);
		if(memsize>20000000){//Too large. Don't cache.
			from=(M*)malloc(memsize);
			free_from=1;
		} else{
			LOCK(cuconvbuf.mutex);
			if(cuconvbuf.n<memsize){
				cuconvbuf.n=memsize;
				cuconvbuf.p=realloc(cuconvbuf.p, cuconvbuf.n);
			}
			from=(M*)cuconvbuf.p;
		}
		//TIC;tic;
		type_convert(from, src, nx*ny);
		//toc("converting %ld elements", nx*ny);
	} else{
		from=(M*)(src);
	}
	//From pageable memory, cudaMemcpyAsync() returns after staging the data, so the source may be changed at once.
	cu_h2d(dest, from, nx*ny, stream);
	if((const void*)from==(const void*)src&&cu_ptr_pinned(src)){//from pinned memory, the copy is done later: wait for it, as the caller may change src.
		CUDA_SYNC_STREAM;
	}
	if(sizeof(M)!=sizeof(N)){
		if(free_from){
			if(stream!=0){
				CUDA_SYNC_STREAM;
			}
			free(from);
		} else {
			UNLOCK(cuconvbuf.mutex);
		}
	}
}
/**
   Convert and copy CPU array to preallocated GPU memory. A cached host buffer
   is used for type conversion when the types differ in size. Errors out if
   dest is deduplicated memory shared by more than one user (see
   cp2gpu_dedup()), also after setup.

   @param[out] dest GPU memory of nx*ny elements.
   @param[in] src CPU array of nx*ny elements.
   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] stream Stream to copy in.
*/
template<typename M, typename N>
void cp2gpu(M* dest, const N* src, long nx, long ny, cudaStream_t stream=0){
	unsigned int nuser=cumemcache.users(dest);//the deduplicated memory stays shared after setup (cu_dedup off)
	if(nuser>1){
		error("Copying into deduplicated memory %p shared by %u users, which would change all of them. "
			"Allocate the array before copying, or copy it outside setup.\n", (void*)dest, nuser);
	}
	cp2gpu_copy(dest, src, nx, ny, stream);
}
/**
   Convert and copy CPU data to GPU with deduplication if cu_dedup is set
   (by maos_setup()). Identical data already in the same GPU are reference
   counted instead of copied. *dest is allocated if NULL. Deduplicated memory
   is read only: cp2gpu() into it is an error while it is shared, and kernels
   must not change it. An array updated later (e.g., per WFS) must be
   allocated before it is copied into, which does not deduplicate.

   @param[in,out] dest Pointer to GPU memory. Allocated (or set to the
   deduplicated copy) if NULL; otherwise copied into, unless it is shared
   deduplicated memory in which case new memory is allocated.
   @param[in] src CPU array of nx*ny elements. Must not be NULL.
   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] stream Stream to copy in.
*/
template<typename M, typename N>
void cp2gpu_dedup(M** dest, const N* src, long nx, long ny, cudaStream_t stream=0){
	if(!src){
		error("src=null\n");
	}
	uint64_t key=0;
	const size_t size=nx*ny*sizeof(M);//size of the GPU memory, checked with the key
	if(cu_dedup&&!*dest){
		const int igpu=cu_device();
		//64 bit fingerprint of the data, the GPU, and both element types (two 32 bit hashes with
		//different seeds), as a collision would silently use the wrong data.
		const size_t nbyte=nx*ny*sizeof(N);
		const uint64_t types=typeid(N).hash_code()*31u+typeid(M).hash_code();
		const uint32_t seed=(uint32_t)(nx*ny)^((uint32_t)igpu<<24)^(uint32_t)types^(uint32_t)(types>>32);
		key=((uint64_t)hashlittle(src, nbyte, seed)<<32)|hashlittle(src, nbyte, ~seed);
		if((*dest=(M*)cumemcache.find(key, size, nbyte))){
			return;//already in this GPU
		}
	} else if(*dest&&cumemcache.users(*dest)){
		//Copying into deduplicated memory: use memory of its own instead.
		warning("cp2gpu_dedup: allocate new memory instead of copying into deduplicated data %p\n", (void*)*dest);
		if(cumemcache.release(*dest)) cu_free(*dest);//as the last user
		*dest=0;
	}
	if(!*dest){
		*dest=(M*)new Gpu<M>[nx*ny];
		cp2gpu_copy(*dest, src, nx, ny, stream);
		if(key){//only once the data is there: other users may use it in any stream
			CUDA_SYNC_STREAM;
			cumemcache.add(*dest, key, size);
		}
	}else{
		cp2gpu_copy(*dest, src, nx, ny, stream);
	}
}

/**
   Convert and copy CPU array to GPU. dest is allocated (with deduplication)
   if empty, otherwise its size must match.

   @param[in,out] dest GPU array. Allocated if empty, otherwise copied into.
   @param[in] src CPU array of nx*ny elements. Nothing is done if NULL.
   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] stream Stream to copy in.
*/
template<typename M, typename N> static inline void
cp2gpu(NumArray<M, Gpu>& dest, const N* src, long nx, long ny, cudaStream_t stream=0){
	if(!src||!nx||!ny) return;
	if(dest){
		if(dest.N()!=nx*ny){
			error("Array is %ldx%ld, input is %ldx%ld\n", dest.Nx(), dest.Ny(), nx, ny);
		}
		cp2gpu(dest(), src, nx, ny, stream);
	} else{
		M* tmp=0;
		cp2gpu_dedup(&tmp, src, nx, ny, stream);
		dest=NumArray<M, Gpu>(nx, ny, tmp, 1);
	}
}
/**
   dmat version of cp2gpu_dedup.

   @param[in,out] dest Pointer to GPU memory. See cp2gpu_dedup().
   @param[in] src CPU matrix. Nothing is done if NULL.
   @param[in] stream Stream to copy in.
*/
static inline void cp2gpu_dedup(Real** dest, const dmat* src, cudaStream_t stream=0){
	if(!src) return;
	cp2gpu_dedup(dest, src->p, src->nx, src->ny, stream);
}
void cp2gpu(cumapcell& dest, const mapcell* source);
void cp2gpu(cusp& dest, const dspcell* src, int type=SP_CSR);
void cp2gpu(cuspcell& dest, const dspcell* src, int type=SP_CSR);
//void cp2gpu(curmat& dest, const loc_t* src);
void cp2gpu(curmat &dest, const_anyarray src_, cudaStream_t stream=0);
void cp2gpu(cucmat &dest, const_anyarray src_, cudaStream_t stream=0);
/**
   Convert and copy CPU cell array to GPU. dest is allocated with the same
   layout if empty, otherwise its dimension must match. If src is NULL, dest is
   zeroed.

   @param[in,out] dest GPU cell array. Allocated if empty, otherwise copied into.
   @param[in] src_ CPU cell array.
   @param[in] stream Stream to copy in.
*/
template <typename T>
void cp2gpu(NumCell<T, Gpu>& dest, const_anycell src_, cudaStream_t stream=0){
	const cell* src=src_.c;
	if(!src){
		dest.Zero();
		return;
	}
	if(!dest){
		long nc=src->nx*src->ny;
		NumArray<long> nx(nc);
		NumArray<long> ny(nc);
		for(long i=0; i<nc; i++){
			if(src->p[i]){
				nx[i]=src->p[i]->nx;
				ny[i]=src->p[i]->ny;
			} else{
				nx[i]=0;
				ny[i]=0;
			}
		}
		dest=NumCell<T, Gpu>(src->nx, src->ny, nx(), ny());
	} else if(dest.Nx()!=src->nx||dest.Ny()!=src->ny){
		error("Mismatch: %ldx%ld vs %ldx%ld\n",
			dest.Nx(), dest.Ny(), src->nx, src->ny);
	}
	if(src->m&&dest.HasM()){
		cp2gpu(dest.M(), src->m, stream);
	} else{
		for(int i=0; i<src->nx*src->ny; i++){
			cp2gpu(dest[i], src->p[i], stream);
		}
	}
}
//scalar follow the type of the destination
void add2cpu(float* restrict* dest, float alpha, Real* src, float beta, long n, cudaStream_t stream, pthread_mutex_t* mutex=0);
void add2cpu(double* restrict* dest, double alpha, Real* src, double beta, long n, cudaStream_t stream, pthread_mutex_t* mutex=0);

void add2cpu(dmat** out, real alpha, const curmat& in, real beta, cudaStream_t stream, pthread_mutex_t* mutex=0);
void add2cpu(cmat** out, real alpha, const cucmat& in, real beta, cudaStream_t stream, pthread_mutex_t* mutex=0);

void add2cpu(smat** out, float alpha, const curmat& in, float beta, cudaStream_t stream, pthread_mutex_t* mutex=0);
void add2cpu(zmat** out, float alpha, const cucmat& in, float beta, cudaStream_t stream, pthread_mutex_t* mutex=0);


void cp2cpu(dmat **out, const curmat& in, cudaStream_t stream=0);
void cp2cpu(cmat **out, const cucmat &in, cudaStream_t stream=0);
void cp2cpu(smat **out, const curmat &in, cudaStream_t stream=0);
void cp2cpu(zmat **out, const cucmat &in, cudaStream_t stream=0);

void add2cpu(scell** out, float alpha, const curcell& in, float beta, cudaStream_t stream, pthread_mutex_t* mutex=0);
void add2cpu(zcell **out, float alpha, const cuccell &in, float beta, cudaStream_t stream, pthread_mutex_t *mutex=0);
void add2cpu(dcell **out, real alpha, const curcell &in, real beta, cudaStream_t stream, pthread_mutex_t *mutex=0);
void add2cpu(ccell **out, real alpha, const cuccell &in, real beta, cudaStream_t stream, pthread_mutex_t *mutex=0);

void cp2cpu(scell** out, const curcell& in, cudaStream_t stream=0);
void cp2cpu(zcell** out, const cuccell& in, cudaStream_t stream=0);
void cp2cpu(dcell** out, const curcell& in, cudaStream_t stream=0);
void cp2cpu(ccell** out, const cuccell& in, cudaStream_t stream=0);

void zfarr_push_scale(struct zfarr *ca, int i, const curmat &A, Real scale, cudaStream_t stream=0);
void zfarr_push_scale(struct zfarr *ca, int i, const cucmat &A, Real scale, cudaStream_t stream=0);
void zfarr_push_scale(struct zfarr *ca, int i, const curcell &A, Real scale, cudaStream_t stream=0);
void zfarr_push_scale(struct zfarr *ca, int i, const cuccell &A, Real scale, cudaStream_t stream=0);
#endif
