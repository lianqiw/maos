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
#ifndef AOS_CUDA_RUNTIME_H
#define AOS_CUDA_RUNTIME_H
/**
   \file runtime.h
   The GPU runtime layer of cuda/math: device memory, copies, zeroing,
   synchronization, streams and library handles, devices, events, graphs, and
   page locking. cuda/aos, cuda/sim, and cuda/recon make no cuda* runtime call
   of their own, so that a port to another GPU API replaces this pair, fft.h
   and fft.cu, and the kernel macros of common.h.
*/
#include "common.h"
/*
  Allocate and free device memory with cu_malloc() and cu_free(), not
  cudaMalloc() and cudaFree() directly: they allocate in the stream order (no
  synchronization of the device when freeing) and cu_free() keeps the memory
  shared by cp2gpu() (cu_dedup) until its last user frees it.
*/
int cu_malloc(void** p, size_t size, cudaStream_t stream=0);
int cu_free(void* p, cudaStream_t stream=0);
int cu_d2d_bytes(void* dst, const void* src, size_t size, cudaStream_t stream);

#define CUDA_SYNC_STREAM if(stream!=0){CUDA_CHECK_ERROR;DORELAX(cudaStreamSynchronize(stream));}
#define CUDA_SYNC_DEVICE ({CUDA_CHECK_ERROR;DORELAX(cudaDeviceSynchronize());})
//STREAM_NEW creates a blocking stream: work in the legacy stream 0 waits for the work queued in it, and the reverse.
#define STREAM_NEW(stream) if(NULL_STREAM) {stream=0; info("Warning NULL stream\n");} else DO(cudaStreamCreateWithFlags(&stream,cudaStreamDefault))
#define STREAM_DONE(stream) if(!NULL_STREAM) DO(cudaStreamSynchronize(stream),cudaStreamDestroy(stream))
#define HANDLE_NEW(handle,stream) ({DO(cublasCreate(&handle)); DO(cublasSetStream(handle, stream));})
#define SPHANDLE_NEW(handle,stream) ({DO(cusparseCreate(&handle)); DO(cusparseSetStream(handle, stream));})
#define HANDLE_DONE(handle) DO(cublasDestroy(handle))
#define SPHANDLE_DONE(sphandle) DO(cusparseDestroy(sphandle))
#define D2D cudaMemcpyDefault
#define D2H cudaMemcpyDeviceToHost
#define H2D cudaMemcpyHostToDevice
/*
   GPU runtime layer: memory transfers, zeroing, synchronization, devices,
   events, and graphs, for cuda/aos, cuda/sim, and cuda/recon, which make no
   cuda* runtime call of their own, so that a port to another GPU API replaces
   only cuda/math. Counts are in elements of T; the versions with a stream are
   asynchronous in it, the others complete before returning.
*/
/**Copy n elements from host to device.*/
template<typename T>
static inline void cu_h2d(T* dst, const T* src, size_t n){ DO(cudaMemcpy(dst, src, n*sizeof(T), H2D)); }
/**Copy n elements from host to device, in stream.*/
template<typename T>
static inline void cu_h2d(T* dst, const T* src, size_t n, cudaStream_t stream){ DO(cudaMemcpyAsync(dst, src, n*sizeof(T), H2D, stream)); }
/**Copy n elements from device to host.*/
template<typename T>
static inline void cu_d2h(T* dst, const T* src, size_t n){ DO(cudaMemcpy(dst, src, n*sizeof(T), D2H)); }
/**Copy n elements from device to host, in stream.*/
template<typename T>
static inline void cu_d2h(T* dst, const T* src, size_t n, cudaStream_t stream){ DO(cudaMemcpyAsync(dst, src, n*sizeof(T), D2H, stream)); }
/**Copy n elements between device memory, in stream, also between GPUs (cu_d2d_bytes()).*/
template<typename T>
static inline void cu_d2d(T* dst, const T* src, size_t n, cudaStream_t stream){ DO(cu_d2d_bytes(dst, src, n*sizeof(T), stream)); }
/**Set n elements in device memory to zero, in stream.*/
template<typename T>
static inline void cu_zero(T* p, size_t n, cudaStream_t stream){ DO(cudaMemsetAsync(p, 0, n*sizeof(T), stream)); }
/**Block until the work in stream is done.*/
static inline void cu_sync(cudaStream_t stream){ DO(cudaStreamSynchronize(stream)); }
/**Block until the work in the current device is done.*/
static inline void cu_sync_device(){ DO(cudaDeviceSynchronize()); }
/**Number of devices; 0 if none or the driver is missing.*/
static inline int cu_device_count(){
	int n=0;
	if(cudaGetDeviceCount(&n)!=cudaSuccess){
		cudaGetLastError();//clear the error
		n=0;
	}
	return n;
}
/**
   Whether the stream ordered allocator (cudaMallocAsync(), CUDA 11.2) is
   available in the toolkit and supported by the current device.

   @return 1 if available.
*/
static inline int has_stream_ordered_alloc(){
#if CUDART_VERSION >= 11020
	int dev=0, supported=0;
	if(cudaGetDevice(&dev)==cudaSuccess
		&&cudaDeviceGetAttribute(&supported, cudaDevAttrMemoryPoolsSupported, dev)==cudaSuccess){
		return supported;
	}
#endif
	return 0;
}
/**CUDA index of the current device.*/
static inline int cu_device(){
	int i=0;
	DO(cudaGetDevice(&i));
	return i;
}
/**Make device i current. Returns 0 on success.*/
static inline int cu_set_device(int i){
	int ans=(int)cudaSetDevice(i);
	if(ans) cudaGetLastError();
	return ans;
}
/**Free and total memory of the current device in bytes. Returns 0 on success.*/
static inline int cu_mem_info(size_t* fr, size_t* tot){
	int ans=(int)cudaMemGetInfo(fr, tot);
	if(ans) cudaGetLastError();
	return ans;
}
/**Properties of a device.*/
struct cu_device_t{
	char name[256];   /**<Name*/
	int major;        /**<Compute capability major*/
	int minor;        /**<Compute capability minor*/
	int pci_bus;      /**<PCI bus id (the order of nvidia-smi)*/
	int pageable;     /**<Accesses pageable host memory*/
	int concurrent_managed;/**<Managed memory accessed concurrently with the CPU*/
	int managed;      /**<Supports managed memory*/
	int unified;      /**<Unified addressing*/
	size_t shared_per_block;/**<Shared memory per block*/
	int regs_per_block;/**<Registers per block*/
	int warp_size;    /**<Warp size*/
};
/**Properties of device i. Returns 0 on success.*/
static inline int cu_device_query(int i, cu_device_t* d){
	cudaDeviceProp prop;
	int ans=(int)cudaGetDeviceProperties(&prop, i);
	if(ans){
		cudaGetLastError();
		return ans;
	}
	memset(d, 0, sizeof(*d));
	snprintf(d->name, sizeof(d->name), "%s", prop.name);
	d->major=prop.major;
	d->minor=prop.minor;
	d->pci_bus=prop.pciBusID;
#if CUDA_VERSION >= 8000
	d->pageable=prop.pageableMemoryAccess;
	d->concurrent_managed=prop.concurrentManagedAccess;
	d->managed=prop.managedMemory;
	d->unified=prop.unifiedAddressing;
#endif
	d->shared_per_block=prop.sharedMemPerBlock;
	d->regs_per_block=prop.regsPerBlock;
	d->warp_size=prop.warpSize;
	return 0;
}
/**Release the context and memory of the current device.*/
static inline void cu_device_reset(){ cudaDeviceReset(); }
/**Whether the driver is older than the runtime.*/
static inline int cu_driver_too_old(int* driver, int* runtime){
	*driver=0; *runtime=0;
	cudaDriverGetVersion(driver);
	cudaRuntimeGetVersion(runtime);
	return *driver<*runtime;
}
/**Text of an error code of the runtime layer.*/
static inline const char* cu_error_string(int ans){ return cudaGetErrorString((cudaError_t)ans); }
/**Where p is: the device index for device memory, -1 for managed memory, -2 if not GPU memory.*/
static inline int cu_ptr_device(const void* p){
	cudaPointerAttributes attr;
	if(cudaPointerGetAttributes(&attr, p)!=cudaSuccess){
		cudaGetLastError();//clear the error
		return -2;
	}
	if(attr.type==cudaMemoryTypeDevice) return attr.device;
	if(attr.type==cudaMemoryTypeManaged) return -1;
	return -2;
}
/**Whether p is page locked (pinned) host memory, from whose copies to the device the host returns before they are done.*/
static inline int cu_ptr_pinned(const void* p){
#if CUDART_VERSION >= 10000
	cudaPointerAttributes attr;
	if(cudaPointerGetAttributes(&attr, p)!=cudaSuccess){
		cudaGetLastError();//clear the error: unregistered memory in older CUDA
		return 0;
	}
	return attr.type==cudaMemoryTypeHost;
#else
	(void)p;
	return 0;
#endif
}
/**
   Allocate page locked (pinned) host memory, freed with cu_free_host().

   @return Error code, nonzero if it cannot be allocated (the error is cleared,
   so the caller may fall back to pageable memory).
*/
static inline int cu_malloc_host(void** p, size_t size){
	int ans=(int)cudaMallocHost(p, size);
	if(ans){
		cudaGetLastError();
		*p=NULL;
	}
	return ans;
}
/**Free page locked host memory. @return Error code (unchecked at exit, when the runtime may be finished).*/
static inline int cu_free_host(void* p){ return (int)cudaFreeHost(p); }
/**
   An event to order work between streams: record() in one stream, then
   wait() makes another stream wait for the work queued before the record.
*/
class cuevent_t{
	cudaEvent_t ev;
	cuevent_t(const cuevent_t&)=delete;
	cuevent_t& operator=(const cuevent_t&)=delete;
public:
	cuevent_t(){ DO(cudaEventCreateWithFlags(&ev, cudaEventDisableTiming)); }
	~cuevent_t(){ cudaEventDestroy(ev); }
	/**Record the event after the work queued in stream.*/
	void record(cudaStream_t stream){ DO(cudaEventRecord(ev, stream)); }
	/**Make stream wait for the work before the last record().*/
	void wait(cudaStream_t stream){ DO(cudaStreamWaitEvent(stream, ev, 0)); }
};
#if CUDART_VERSION >= 11040
/**
   A graph of the work queued in a stream between begin() and end(), replayed
   by launch(). Graph capture is thread local: the work of other threads is not
   captured.
*/
class cugraph_t{
	cudaGraphExec_t exec;
	cugraph_t(const cugraph_t&)=delete;
	cugraph_t& operator=(const cugraph_t&)=delete;
public:
	cugraph_t():exec(0){}
	~cugraph_t(){ reset(); }
	/**Whether a graph is captured.*/
	bool ready() const{ return exec!=0; }
	/**Free the captured graph.*/
	void reset(){
		if(exec){
			DO(cudaGraphExecDestroy(exec));
			exec=0;
		}
	}
	/**Start capturing the work queued in stream (not run).*/
	void begin(cudaStream_t stream){
		reset();
		DO(cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal));
	}
	/**Stop capturing and make the graph.*/
	void end(cudaStream_t stream){
		cudaGraph_t graph;
		DO(cudaStreamEndCapture(stream, &graph));
		DO(cudaGraphInstantiateWithFlags(&exec, graph, 0));
		DO(cudaGraphDestroy(graph));
	}
	/**Run the graph in stream.*/
	void launch(cudaStream_t stream){ DO(cudaGraphLaunch(exec, stream)); }
};
#endif
typedef struct event_t{
	cudaEvent_t event;
	/**
	   Create a cuda event.

	   @param[in] flag Event creation flags passed to cudaEventCreateWithFlags.
	*/
	event_t(unsigned int flag=cudaEventDefault){
		DO(cudaEventCreateWithFlags(&event, flag));
	}
	~event_t(){
		cudaEventDestroy(event);
	}
	/**
	   Record the event in a stream.

	   @param[in] stream Stream to record the event in.
	*/
	void record(cudaStream_t stream){
		DO(cudaEventRecord(event, stream));
	}
	/**
	   Implicit conversion to the underlying event.

	   @return The cuda event. Owned by this object.
	*/
	operator cudaEvent_t(){
	//assert(this);
		return event;
	}
}event_t;
/**
   Page lock (pin) the host memory of a NULL terminated list of matrices to
   speed up transfer to GPU.

   @param[in] A First matrix, followed by more matrices and a terminating NULL.
*/
static inline void X(pagelock)(X(mat)* A, ...){
	va_list ap;
	va_start(ap, A);
	do{
		cudaHostRegister(A->p, A->nx*A->ny*sizeof(Real), cudaHostRegisterPortable);
		A=va_arg(ap, X(mat)*);
	} while(A);
	va_end(ap);
}
/**
   Undo X(pagelock) for a NULL terminated list of matrices.

   @param[in] A First matrix, followed by more matrices and a terminating NULL.
*/
static inline void X(pageunlock)(X(mat)* A, ...){
	va_list ap;
	va_start(ap, A);
	do{
		cudaHostUnregister(A->p);
		A=va_arg(ap, X(mat)*);
	} while(A);
	va_end(ap);
}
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
