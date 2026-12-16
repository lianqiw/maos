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
#include "runtime.h"
#include "memcache.h"
/**
   Return the index of the current CUDA device. Weak symbol; overridden by
   cuda/sim/cudata.cu when linked.

   @return Index of the current CUDA device.
*/
__attribute__((weak)) int current_gpu(){
	int igpu;
	cudaGetDevice(&igpu);
	return igpu;
}
/**
   Free device memory of cu_malloc(): unreference deduplicated memory
   (cp2gpu() with cu_dedup), and free it if not deduplicated or the reference
   count drops to 0.

   @param[in] pp Device memory. Nothing is done if NULL.
   @param[in] stream Stream to free it in, after the work queued in it. 0 (the
   legacy stream): after the work queued in the blocking streams.
   @return CUDA error code, or 0 if not freed.
*/
int cu_free(void* pp, cudaStream_t stream){
	if(!pp) return 0;
	if(!cumemcache.release(pp)) return 0;//deduplicated memory still used
#if CUDART_VERSION >= 11020
	if(has_stream_ordered_alloc()){//from cu_malloc()
		if(stream) return cudaFreeAsync(pp, stream);
		cudaPointerAttributes attr;
		int dev=-1;
		if(cudaPointerGetAttributes(&attr, pp)==cudaSuccess&&attr.type==cudaMemoryTypeDevice){
			cudaGetDevice(&dev);
			if(dev==attr.device) dev=-1;//already current
			else cudaSetDevice(attr.device);
		}else{
			cudaGetLastError();//clear the error
		}
		//In the legacy default stream: after the work queued in the (blocking) streams, without waiting.
		int ans=cudaFreeAsync(pp, 0);
		if(dev!=-1) cudaSetDevice(dev);
		return ans;
	}
#endif
	(void)stream;
	return cudaFree(pp);//waits for the device
}
/**
   Copy device memory asynchronously, also between devices: memory allocated in
   the stream order (cu_malloc()) is not accessible from another device
   without peer access, so the copy between devices that cudaMemcpyAsync()
   rejects is done with cudaMemcpyPeerAsync().

   @param[out] dst Destination.
   @param[in] src Source.
   @param[in] size Number of bytes.
   @param[in] stream Stream to run in.
   @return CUDA error code.
*/
int cu_d2d_bytes(void* dst, const void* src, size_t size, cudaStream_t stream){
	cudaError_t ans=cudaMemcpyAsync(dst, src, size, cudaMemcpyDefault, stream);
	if(ans==cudaErrorInvalidValue){
		cudaPointerAttributes adst, asrc;
		if(cudaPointerGetAttributes(&adst, dst)==cudaSuccess&&cudaPointerGetAttributes(&asrc, src)==cudaSuccess
			&&adst.type==cudaMemoryTypeDevice&&asrc.type==cudaMemoryTypeDevice&&adst.device!=asrc.device){
			cudaGetLastError();//clear the error
			ans=cudaMemcpyPeerAsync(dst, adst.device, src, asrc.device, size, stream);
		}
	}
	return ans;
}
/**
   Allocate device memory in the stream order if available, otherwise with
   cudaMalloc(). Freed with cu_free().

   @param[out] p Allocated device memory.
   @param[in] size Number of bytes.
   @param[in] stream Stream to allocate it in: the work queued later in it can
   use the memory, and the host does not wait. 0 (the legacy stream): the work
   queued later in the blocking streams.
   @return CUDA error code.
*/
int cu_malloc(void** p, size_t size, cudaStream_t stream){
#if CUDART_VERSION >= 11020
	if(has_stream_ordered_alloc()){
		return cudaMallocAsync(p, size, stream);
	}
#endif
	(void)stream;
	return cudaMalloc(p, size);
}
