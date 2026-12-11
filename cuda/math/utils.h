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
#ifndef AOS_CUDA_UTILS_H
#define AOS_CUDA_UTILS_H
#include <typeinfo>
#include <map>
#include "types.h"
#include "cublas.h"
#include "curmat.h"
class lock_t{
	pthread_mutex_t& mutex;
	int enable;
public:
	/**
	   Scoped lock: lock the mutex if enabled. It is unlocked on destruction.

	   @param[in,out] _mutex Mutex to lock.
	   @param[in] _enable Whether to lock at all.
	*/
	lock_t(pthread_mutex_t& _mutex, int _enable=1):mutex(_mutex), enable(_enable){
		if(enable) LOCK(mutex);
	}
	/**
	   Unlock the mutex if it was locked.
	*/
	~lock_t(){
		if(enable) UNLOCK(mutex);
	}
};
/**
   A deduplicated GPU memory of cp2gpu_dedup().
*/
struct cumemref_t{
	unsigned int count=0;/**<Number of users*/
	uint64_t key=0;      /**<Key in cumemcache_t::memhash*/
	size_t size=0;       /**<Size in bytes, checked with the key*/
};
class cumemcache_t{
	public:
	std::map<uint64_t, void *> memhash;/*hash is mapped to memory address*/
	std::map<void *, cumemref_t> memcount; /*Store usage count of memory*/
	pthread_mutex_t mutex_hash;
	long nsave=0;
	void *memcache=NULL;/*For reuse temp array for type conversion.*/
	long nmemcache=0;
	pthread_mutex_t mutex_cache;
	
	/**
	   Initialize the mutexes.
	*/
	cumemcache_t(){
		pthread_mutex_init(&mutex_cache, 0);
		pthread_mutex_init(&mutex_hash, 0);
	}
	/**
	   Free the type conversion cache.
	*/
	~cumemcache_t(){
		free(memcache); memcache=NULL; nmemcache=0;
	}
};
extern cumemcache_t cumemcache;
extern int cuda_dedup;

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
			LOCK(cumemcache.mutex_cache);
			if(cumemcache.nmemcache<memsize){
				cumemcache.nmemcache=memsize;
				/*dbg("GPU%d: Enlarge mem cache to %ld: %p->",
				  current_gpu(), memsize, cumemcache.memcache);*/
				cumemcache.memcache=realloc(cumemcache.memcache, cumemcache.nmemcache);
				//dbg("%p\n", cumemcache.memcache);
			}
			from=(M*)cumemcache.memcache;
		}
		//TIC;tic;
		type_convert(from, src, nx*ny);
		//toc("converting %ld elements", nx*ny);
	} else{
		from=(M*)(src);
	}
	//From pageable memory, cudaMemcpyAsync() returns after staging the data, so the source may be changed at once.
	DO(cudaMemcpyAsync(dest, from, sizeof(M)*nx*ny, cudaMemcpyHostToDevice, stream));
#if CUDART_VERSION >= 10000
	if((const void*)from==(const void*)src){//from pinned memory, the copy is done later: wait for it, as the caller may change src.
		cudaPointerAttributes attr;
		if(cudaPointerGetAttributes(&attr, src)==cudaSuccess){
			if(attr.type==cudaMemoryTypeHost) CUDA_SYNC_STREAM;
		}else{
			(void)cudaGetLastError();//unregistered memory in older CUDA
		}
	}
#endif
	if(sizeof(M)!=sizeof(N)){
		if(free_from){
			if(stream!=0){
				CUDA_SYNC_STREAM;
			}
			free(from);
		} else {
			UNLOCK(cumemcache.mutex_cache);
		}
	}
}
/**
   Convert and copy CPU array to preallocated GPU memory. A cached host buffer
   is used for type conversion when the types differ in size. Errors out if
   dest is a deduplicated pointer shared by more than one user.

   @param[out] dest GPU memory of nx*ny elements.
   @param[in] src CPU array of nx*ny elements.
   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] stream Stream to copy in.
*/
template<typename M, typename N>
void cp2gpu(M* dest, const N* src, long nx, long ny, cudaStream_t stream=0){
	if(cuda_dedup){//the table is only filled with deduplication
		lock_t tmp(cumemcache.mutex_hash);
		std::map<void*, cumemref_t>::iterator it=cumemcache.memcount.find((void*)dest);
		if(it!=cumemcache.memcount.end()&&it->second.count>1){
			error("Should not copy to deduped pointer %p. Count=%u\n", (void*)dest, it->second.count);
		}
	}
	cp2gpu_copy(dest, src, nx, ny, stream);
}
/**
   Convert and copy CPU data to GPU with deduplication if cuda_dedup is set.
   Identical data already in the same GPU are reference counted instead of
   copied. *dest is allocated if NULL.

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
	//dbg("cp2gpu_dedup: copy %p to GPU.\n", src);
	uint64_t key=0;
	const size_t size=nx*ny*sizeof(M);//size of the GPU memory, checked with the key
	int skip_copy=0;
	lock_t tmp(cumemcache.mutex_hash, ((cuda_dedup&&!*dest) || (!cuda_dedup&&*dest)));
	if(cuda_dedup&&!*dest){
		int igpu;
		cudaGetDevice(&igpu);
		//64 bit fingerprint of the data, the GPU, and the GPU type size (two 32 bit hashes with different seeds),
		//as a collision would silently use the wrong data.
		const size_t nbyte=nx*ny*sizeof(N);
		const uint32_t seed=(uint32_t)(nx*ny)^((uint32_t)igpu<<24)^((uint32_t)sizeof(M)<<16);
		key=((uint64_t)hashlittle(src, nbyte, seed)<<32)|hashlittle(src, nbyte, ~seed);
		std::map<uint64_t, void *>::iterator ih=cumemcache.memhash.find(key);
		if(ih!=cumemcache.memhash.end()){//memory is already in the correct gpu
			std::map<void*, cumemref_t>::iterator it=cumemcache.memcount.find(ih->second);
			if(it!=cumemcache.memcount.end()&&it->second.count>0&&it->second.size==size){//sanity check
				*dest=(M*)ih->second;//memory address
				it->second.count++;
				skip_copy=1;//no need to copy again
				cumemcache.nsave+=nbyte;
			} else{
				warning("cp2gpu_dedup: invalid deduplicated data %p (key=%lx, size %zu, want %zu). Not reused.\n",
					ih->second, (unsigned long)key, it!=cumemcache.memcount.end()?it->second.size:0, size);
				key=0;//do not register the new copy under this key
			}
		}//else: first time
	} else if(!cuda_dedup&&*dest){
		//Avoid overriding previously deduplicate memory
		std::map<void*, cumemref_t>::iterator it=cumemcache.memcount.find((void*)*dest);
		if(it!=cumemcache.memcount.end()){
			if(it->second.count>1){
				warning("cp2gpu_dedup: allocate new memory for deduplicated data: %p (count=%u)\n", (void*)*dest, it->second.count);
				it->second.count--;
				*dest=0;
			}else{
				warning("cp2gpu_dedup: reuse memory for singular deduplicated data: %p\n", (void*)*dest);
				cumemcache.memhash.erase(it->second.key);
				cumemcache.memcount.erase(it);
			}
		}
	}//else: regular copy to existing target

	if(!*dest){
		*dest=(M*)new Gpu<M>[nx*ny];
		if(cuda_dedup&&key){
			cumemcache.memhash[key]=*dest;
			cumemref_t &ref=cumemcache.memcount[(void*)*dest];
			ref.count=1;
			ref.key=key;
			ref.size=size;
		}
	}
	if(!skip_copy){
		cp2gpu_copy(*dest, src, nx, ny, stream);//mutex_hash may be held: not cp2gpu()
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
	if(src->m){
		//warning("cp2gpu: use m to M\n");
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
/**
   Make a CUDA device current for the lifetime of the object, and restore the
   previous one after.
*/
class cudevice_scope_t{
	int igpu0;
public:
	explicit cudevice_scope_t(int igpu):igpu0(0){
		DO(cudaGetDevice(&igpu0));
		if(igpu!=igpu0) DO(cudaSetDevice(igpu));
	}
	~cudevice_scope_t(){
		cudaSetDevice(igpu0);
	}
};
#endif
