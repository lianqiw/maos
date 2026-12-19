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
#ifndef AOS_CUDA_KERNEL_H
#define AOS_CUDA_KERNEL_H
#include "common.h"
/*
__device__ static inline float atomicAdd(float* address, float val)
{
	float old = *address;
	float assumed;
	do {
	assumed = old;
	old = __int_as_float( atomicCAS((unsigned int*)address,
					__float_as_int(assumed),
					__float_as_int(val + assumed)));
	} while (assumed != old);
	return old;
}
#endif
*/
#if CUDA_ARCH < 600  && CUDA_DOUBLE
/**
   Atomic add for double precision on devices without native support.

   @param[in,out] address Device address to add to.
   @param[in] val Value to add.
   @return Old value at address.
*/
__device__ static inline double myAtomicAdd(double* address, double val){
	double old=*address;
	double assumed;
	do{
		assumed=old;
		old=__longlong_as_double(atomicCAS((unsigned long long*)address,
			__double_as_longlong(assumed),
			__double_as_longlong(val+assumed)));
	} while(assumed!=old);
	return old;
}
#define atomicAdd myAtomicAdd
#endif
/**
   Atomic maximum for float: *address=max(*address, val).

   @param[in,out] address Device address to update.
   @param[in] val Value to compare with.
   @return Old value at address.
*/
__device__ static inline float atomicMax(float* address, float val){
	float old=*address;
	float assumed;
	do{
		assumed=old;
		old=__int_as_float(atomicCAS((unsigned int*)address,
			__float_as_int(assumed),
			__float_as_int(val>assumed?val:assumed)));
	} while(assumed!=old);
	return old;
}
/**
   Atomic maximum for double: *address=max(*address, val).

   @param[in,out] address Device address to update.
   @param[in] val Value to compare with.
   @return Old value at address.
*/
__device__ static inline double atomicMax(double* address, double val){
	double old=*address;
	double assumed;
	do{
		assumed=old;
		old=__longlong_as_double(atomicCAS((unsigned long long*)address,
			__double_as_longlong(assumed),
			__double_as_longlong(val>assumed?val:assumed)));
	} while(assumed!=old);
	return old;
}
/**
   The two input points along one axis of the bilinear interpolation at index
   i+f (i=floor, 0<=f<1) on a grid of n points, without wrapping, as
   edge_clamp() in aos/accphi.c: a neighbor outside the grid is dropped and the
   weights are renormalized, which gives the edge value within one grid step
   beyond the edge.

   @return 0 if the point is not covered.
*/
__device__ static inline int edge_clamp(int& i0, int& i1, int i, Real f, int n){
	if(i>=0&&i<n-1){
		i0=i; i1=i+1;
	} else if(i==-1&&f>EPS){
		i0=i1=0;
	} else if(i==n-1&&f<1.f-EPS){
		i0=i1=n-1;
	} else{
		return 0;
	}
	return 1;
}
/**
   The range [k0, k1) of the offsets k=-1 to 2 of the cubic stencil of the point
   at index i on a grid of n points that are within the grid.
*/
__device__ static inline void cubic_range(int& k0, int& k1, int i, int n){
	k0=i<1?-i:-1;
	k1=i>n-3?n-i:3;
}
/**
   Squared magnitude of a complex number.

   @param[in] r Complex number.
   @return abs(r)^2.
*/
__device__ static inline Real CABS2(Comp r){
	const Real a=Z(cuCreal)(r);
	const Real b=Z(cuCimag)(r);
	return a*a+b*b;
}
/**
   Set every element of an array to a value.

   @param[out] a Array of length n.
   @param[in] alpha Value to set.
   @param[in] n Number of elements.
*/
template <typename T>
__global__ void set_do(T *a, T alpha, int n){
	const int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=step){
		a[i]=alpha;
	}
}
/**
   Scale an array in place: in*=alpha.

   @param[in,out] in Array of length n.
   @param[in] n Number of elements.
   @param[in] alpha Scaling factor.
*/
template <typename T, typename S>
__global__ void scale_do(T *restrict in, int n, S alpha){
	const int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=step){
		in[i]*=alpha;
	}
}
/**
   add a vector to another, scaled by alpha and beta. all in device memory.
   a=a*(*alpha1)*alpha2+b*(*beta1)*beta2;

   @param[in,out] a Array of length n.
   @param[in] alpha1 Device pointer to scaling factor of a. NULL is treated as 1.
   @param[in] alpha2 Scaling factor of a.
   @param[in] b Array of length n.
   @param[in] beta1 Device pointer to scaling factor of b. NULL is treated as 1.
   @param[in] beta2 Scaling factor of b.
   @param[in] n Number of elements.
*/
template <typename T>
__global__ void add_do(T *restrict a, T *alpha1, T alpha2,
	const T *restrict b, T *beta1, T beta2, int n){
	T alpha=alpha1?(*alpha1*alpha2):alpha2;
	T beta=beta1?(*beta1*beta2):beta2;
	const int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=step){
		a[i]=a[i]*alpha+b[i]*beta;
	}
}
/**
   a=a+b*(*beta1)*beta2.

   @param[in,out] a Array of length n.
   @param[in] b Array of length n.
   @param[in] beta1 Device pointer to scaling factor of b. NULL is treated as 1.
   @param[in] beta2 Scaling factor of b.
   @param[in] n Number of elements.
*/
template <typename T>
__global__ void add_do(T *restrict a, const T *restrict b, T *beta1, T beta2, int n){
	T beta=beta1?(*beta1*beta2):beta2;
	const int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=step){
		a[i]+=b[i]*beta;
	}
}
/**
   a=a*(*alpha1)*alpha2+b.

   @param[in,out] a Array of length n.
   @param[in] alpha1 Device pointer to scaling factor of a. NULL is treated as 1.
   @param[in] alpha2 Scaling factor of a.
   @param[in] b Array of length n.
   @param[in] n Number of elements.
*/
template <typename T>
__global__ void add_do(T *restrict a, T *alpha1, T alpha2, const T *restrict b, int n){
	T alpha=alpha1?(*alpha1*alpha2):alpha2;
	const int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=step){
		a[i]=a[i]*alpha+b[i];
	}
}

/**
   Add a scalar to a vector: vec+=beta.

   @param[in,out] vec Array of length n.
   @param[in] beta Value to add.
   @param[in] n Number of elements.
*/
template <typename T>
__global__ void add_do(T *vec, T beta, int n){
	const int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=step){
		vec[i]+=beta;
	}
}
//__global__ void set_do(Real* a, Real alpha, int n);
//__global__ void scale_do(Real* restrict in, int n, Real alpha);
//__global__ void scale_do(Comp* restrict in, int n, Real alpha);
__global__ void add_ptt_do(Real* restrict opd, Real(*restrict loc)[2], int n, Real pis, Real tx, Real ty);
__global__ void add_ptt_do(Real* restrict opd, Real(*restrict loc)[2], int n, Real* ptt, Real pis, Real tx, Real ty);
__global__ void add_focus_do(Real* restrict opd, Real(*restrict loc)[2], int n, Real focus, Real ox, Real oy);
__global__ void add_ngsmod_do(Real* restrict opd, Real(*restrict loc)[2], int n,
	Real ttx, Real tty,
	Real ps1, Real ps2, Real ps3,
	Real astig1, Real astig2, Real focus,
	Real thetax, Real thetay, Real scale, Real ht, Real alpha);


__global__ void addcabs2_do(Real *restrict a, Real alpha, const Comp *restrict b, Real beta, int n);
__global__ void addcabs2_do(Real *restrict a, const Comp *restrict b, Real beta, int n);
__global__ void max_do(Real* restrict res, const Real* a, const int n);
__global__ void maxabs_do(Real* restrict res, const Real* a, const int n);
__global__ void sum_do(Acc* restrict part, const Real* a, const int n);
__global__ void sum2_do(Acc* restrict part, const Real* a, const int n);
__global__ void inn_do(Acc* part, const Real* a, const Real* b, const int n);
__global__ void reduce_add_do(Real* res, const Acc* part, int npart);
/**
   Number of blocks of a reduction over n elements (the grid size of REDUCE(n)).
*/
static inline int reduce_nblock(long n){
	return (int)MIN((n+DIM_REDUCE-1)/DIM_REDUCE, NREDUCE);
}
/**
   Device memory for the partial sums of the deterministic reductions,
   allocated in the stream (freed by reduce_part_free()).

   @param[in] n Number of partial sums.
   @param[in] stream Stream to run in.
   @return The device memory.
*/
static inline Acc* reduce_part_new(long n, cudaStream_t stream){
	Acc* part=NULL;
	DO(cu_malloc((void**)&part, n*sizeof(Acc), stream));
	return part;
}
/**
   Free the memory of reduce_part_new() after the work queued in the stream.

   @param[in] part The device memory.
   @param[in] stream Stream to run in.
*/
static inline void reduce_part_free(Acc* part, cudaStream_t stream){
	DO(cu_free(part, stream));
}
/**
   Add the nv sets of npart partial sums in part to res[0..nv-1] in a fixed
   order and free part. See reduce_add_do().

   @param[in,out] res Results in device memory, accumulated into.
   @param[in] part Partial sums from reduce_part_new(), npart for each result.
   @param[in] npart Number of partial sums of each result.
   @param[in] nv Number of results.
   @param[in] stream Stream to run in.
*/
static inline void reduce_part_add(Real* res, Acc* part, int npart, int nv, cudaStream_t stream){
	reduce_add_do<<<nv, DIM_REDUCE, DIM_REDUCE*sizeof(Acc), stream>>>(res, part, npart);
	reduce_part_free(part, stream);
}
/**
   Persistent device memory for the partial sums of the deterministic
   reductions of one object, so that they do not allocate and free memory at
   each call (each one an API call, expensive under WSL). Kept by the object
   whose reductions use it, which must run them one after another in the stream
   order (in one stream, or in streams ordered by events, as the CUDA graph of
   pcg()). It grows on demand, which must not happen while a stream is captured
   in a CUDA graph (the graph would keep the old memory): the first call of
   pcg() runs directly. Copying gives an empty buffer.
*/
class cupart_t{
	Acc* p;
	long n;
public:
	cupart_t():p(NULL), n(0){}
	cupart_t(const cupart_t&):p(NULL), n(0){}
	cupart_t& operator=(const cupart_t&){ return *this; }
	~cupart_t(){
		if(p) cu_free(p);//in the legacy stream, after the work queued in the blocking streams
	}
	/**
	   Get memory for at least nneed partial sums.

	   @param[in] nneed Number of partial sums.
	   @param[in] stream Stream of the reduction, in which the old memory is freed when it grows.
	   @return The device memory, owned by this object.
	*/
	Acc* get(long nneed, cudaStream_t stream){
		if(nneed>n){
#if CUDART_VERSION >= 11020
			cudaStreamCaptureStatus status=cudaStreamCaptureStatusNone;
			DO(cudaStreamIsCapturing(stream, &status));
			if(status!=cudaStreamCaptureStatusNone){
				error("cupart_t grows during the capture of a CUDA graph\n");
			}
#endif
			if(p) reduce_part_free(p, stream);
			p=reduce_part_new(nneed, stream);
			n=nneed;
		}
		return p;
	}
};
/**
   Get the memory for the partial sums: from the persistent buffer if given,
   otherwise newly allocated (freed by reduce_part_done()).
*/
static inline Acc* reduce_part_get(cupart_t* buf, long n, cudaStream_t stream){
	return buf?buf->get(n, stream):reduce_part_new(n, stream);
}
/**
   Add the nv sets of npart partial sums in part to res[0..nv-1] in a fixed
   order, and free part unless it is from the persistent buffer buf.
*/
static inline void reduce_part_done(Real* res, Acc* part, int npart, int nv, cupart_t* buf, cudaStream_t stream){
	reduce_add_do<<<nv, DIM_REDUCE, DIM_REDUCE*sizeof(Acc), stream>>>(res, part, npart);
	if(!buf) reduce_part_free(part, stream);
}

/**
   Accumulate the inner product: *res_add+=sum(a.*b). *res_add (device memory)
   must be initialized by the caller. Deterministic: the partial sums of the
   blocks are added in a fixed order (reduce_part_add()).

   @param[in,out] res_add Result in device memory, accumulated into.
   @param[in] a First array of length n.
   @param[in] b Second array of length n.
   @param[in] n Number of elements.
   @param[in] stream Stream to run in.
   @param[in,out] buf Persistent memory for the partial sums (cupart_t), or NULL to allocate.
*/
static inline void inn_wrap(Real* res_add, const Real* a, const Real* b, const int n, cudaStream_t stream, cupart_t* buf=NULL){
	if(n<=0) return;
	const int nb=reduce_nblock(n);
	Acc* part=reduce_part_get(buf, nb, stream);
	inn_do<<<nb, DIM_REDUCE, DIM_REDUCE*sizeof(Acc), stream>>>(part, a, b, n);
	reduce_part_done(res_add, part, nb, 1, buf, stream);
}
/**
   Accumulate the inner product of each of the acol columns of a (each of
   length n) with b into res_add[icol].

   @param[in,out] res_add Results (acol elements) in device memory, accumulated into.
   @param[in] a Matrix of n*acol.
   @param[in] acol Number of columns of a.
   @param[in] b Array of length n.
   @param[in] n Number of rows of a and length of b.
   @param[in] stream Stream to run in.
   @param[in,out] buf Persistent memory for the partial sums (cupart_t), or NULL to allocate.
*/
static inline void inn_multi_wrap(Real* res_add, const Real* a, const int acol, const Real* b, const int n, cudaStream_t stream, cupart_t* buf=NULL){
	if(n<=0||acol<=0) return;
	const int nb=reduce_nblock(n);
	Acc* part=reduce_part_get(buf, (long)nb*acol, stream);
	for(int icol=0; icol<acol; icol++){
		inn_do<<<nb, DIM_REDUCE, DIM_REDUCE*sizeof(Acc), stream>>>(part+icol*nb, a+icol*n, b, n);
	}
	reduce_part_done(res_add, part, nb, acol, buf, stream);
}
/**
   Accumulate the sum of a into *res (device memory); *res must be initialized.

   @param[in,out] res Result in device memory, accumulated into.
   @param[in] a Array of length n.
   @param[in] n Number of elements.
   @param[in] stream Stream to run in.
*/
static inline void sum_wrap(Real* res, const Real* a, const int n, cudaStream_t stream){
	if(n<=0) return;
	const int nb=reduce_nblock(n);
	Acc* part=reduce_part_new(nb, stream);
	sum_do<<<nb, DIM_REDUCE, DIM_REDUCE*sizeof(Acc), stream>>>(part, a, n);
	reduce_part_add(res, part, nb, 1, stream);
}
/**
   Accumulate the sum of a into *res (device memory) using the warp shuffle
   reduction sum2_do; *res must be initialized. Launched with DIM_REDUCE
   threads per block.

   @param[in,out] res Result in device memory, accumulated into.
   @param[in] a Array of length n.
   @param[in] n Number of elements.
   @param[in] stream Stream to run in.
*/
static inline void sum2_wrap(Real* res, const Real* a, const int n, cudaStream_t stream){
	if(n<=0) return;
	const int nb=reduce_nblock(n);
	Acc* part=reduce_part_new(nb, stream);
	sum2_do<<<nb, DIM_REDUCE, 0, stream>>>(part, a, n);
	reduce_part_add(res, part, nb, 1, stream);
}
/**
   *res=max(*res, max(a)) in device memory. See max_do().

   @param[in,out] res Result in device memory, updated.
   @param[in] a Array of length n.
   @param[in] n Number of elements.
   @param[in] stream Stream to run in.
*/
static inline void max_wrap(Real* res, const Real* a, const int n, cudaStream_t stream){
	max_do<<<REDUCE(n), DIM_REDUCE*sizeof(Real), stream>>>(res, a, n);
}
/**
   *res=max(*res, max(abs(a))) in device memory. See maxabs_do().

   @param[in,out] res Result in device memory, updated.
   @param[in] a Array of length n.
   @param[in] n Number of elements.
   @param[in] stream Stream to run in.
*/
static inline void maxabs_wrap(Real* res, const Real* a, const int n, cudaStream_t stream){
	maxabs_do<<<REDUCE(n), DIM_REDUCE*sizeof(Real), stream>>>(res, a, n);
}
__global__ void embed_do(Comp* out, Real* in, int nx);
__global__ void extract_do(Real* out, Comp* in, int nx);
__global__ void perm_f_do(Comp* restrict out, const Comp* restrict in, int* restrict perm, int nx);
__global__ void perm_i_do(Comp* restrict out, const Comp* restrict in, int* restrict perm, int nx);
__global__ void perm_f_do(Real* restrict out, const Real* restrict in, int* restrict perm, int nx);
__global__ void perm_i_do(Real* restrict out, const Real* restrict in, int* restrict perm, int nx);
__global__ void embed_wvf_do(Comp* restrict wvf,
	const Real* restrict opd, const Real* restrict amp,
	const int* embed, const int nloc, const Real wvl);
__global__ void corner2center_do(Comp* restrict out, int noutx, int nouty,
	const Comp* restrict in, int ninx, int niny);
__global__ void corner2center_abs2_do(Real* restrict out, int noutx, int nouty,
	const Comp* restrict in, int ninx, int niny);
__global__ void fftshift_do(Comp* wvf, const int nx, const int ny);
__global__ void add_tilt_do(Real* opd, int nx, int ny, Real ox, Real oy, Real dx, Real ttx, Real tty);
/**
   Component wise multiply: dest=dest.*from.

   @param[in,out] dest Array of length n.
   @param[in] from Array of length n.
   @param[in] n Number of elements.
*/
template<typename D, typename F>
__global__ void cwm_do(D *dest, const F *from, long n){
	for(long i=tid_x()+bid_x()*bdim_x(); i<n; i+=bdim_x()*gdim_x()){
		dest[i]*=from[i];
	}
}
/**
   Copy with type conversion: dest=from. See type_convert().

   @param[out] dest Array of length n.
   @param[in] from Array of length n.
   @param[in] n Number of elements.
*/
template<typename D, typename F>
__global__ void copy_do(D *dest, const F *from, long n){
	for(long i=tid_x()+bid_x()*bdim_x(); i<n; i+=bdim_x()*gdim_x()){
		//dest[i]=(D)from[i];
		type_convert(dest[i], from[i]);
	}
}

__global__ void cwm_do(Comp* dest, Comp* from, int lda, int ldb, int nx, int ny);
__global__ void cwm_do(Comp* dest, Comp* from1, Comp* from2, int lda, int ldb, int nx, int ny);
__global__ void unwrap_phase_do(Comp* wvf, Real* opd, int* embed, int n, Real wvl);
__global__ void mvm_do(const Real* restrict mvm, Real* restrict a, const Real* restrict g, int nact, int ng);
__global__ void multimv_do(const Real* restrict mvm, Real* restrict a, const Real* restrict g, int nact, int ng);

/**
   Raise the first nstop singular values to power and set the rest to 0.

   @param[in,out] S Singular values of length n.
   @param[in] n Number of singular values.
   @param[in] power Power to apply.
   @param[in] nstop Device pointer to the number of singular values to keep.
*/
template<typename T>
__global__ void singular_pow(T *restrict S, int n, T power, const int *nstop){
	/*if(tid_x()==0 && bid_x()==0){
		printf("gpu: crop at %d out of %d\n", nstop, n);
	}*/
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=bdim_x()*gdim_x()){
		if(i<*nstop){
			S[i]=pow(S[i], power);
		} else{
			S[i]=0;
		}
	}
}
/**
   Determine the index to stop compute: the first index i>0 where
   S[i]<thres1*S[0] or S[i]<S[i-1]*thres2. Needs bdim_x()*sizeof(int)
   dynamic shared memory with bdim_x() a power of 2.

   @param[in] S Singular values of length n in descending order.
   @param[in] n Number of singular values.
   @param[in,out] nstop Device pointer to the index to stop, updated with
   atomicMin. Must be initialized to n by the caller.
   @param[in] thres1 Threshold relative to S[0].
   @param[in] thres2 Threshold relative to the previous singular value.
*/
template<typename T>
__global__ void singular_gap(T *restrict S, int n, int *nstop, T thres1, T thres2){
	extern __shared__ int nb[];//index 
	nb[tid_x()]=n;
	thres1*=S[0];
	//First, find the index where S[i]>S[i-1]*thres2 is no longer true
	//First, use shared memory to process for each element
	for(int i=bid_x()*bdim_x()+tid_x(); i<n; i+=bdim_x()*gdim_x()){
		if(i>0 && (S[i]<thres1 || S[i]<S[i-1]*thres2)){
			if(nb[tid_x()]>i){
				nb[tid_x()]=i;
			}
			//printf("nb[%d]=%d, i=%ld\n", tid_x(), nb[tid_x()], i);
			break;
		}
	}
	//Then reduce all threads within each block
	for(int step=(bdim_x()>>1);step>0;step>>=1){
		__syncthreads();
		if(tid_x()<step){
			if(nb[tid_x()]>nb[tid_x()+step]){
				nb[tid_x()]=nb[tid_x()+step];
				//printf("nb[%d]=%d\n", tid_x(), nb[tid_x()]);
			}
		}
	}
	if(tid_x()==0){
		atomicMin(nstop, nb[tid_x()]);
	}
}

/**
   Transpose a matrix in naive way. Faster way is to use shared memory and handle
   a block each time.

   @param[out] out Output matrix of ny*nx.
   @param[in] in Input matrix of nx*ny.
   @param[in] nx Size of in along x (contiguous dimension).
   @param[in] ny Size of in along y.
*/
template <typename T>
__global__ void transpose(T *restrict out, const T *restrict in, int nx, int ny){
	const int stepx=bdim_x()*gdim_x();
	const int stepy=bdim_y()*gdim_y();
	const int ix0=tid_x()+bdim_x()*bid_x();
	const int iy0=tid_y()+bdim_y()*bid_y();
	for(int iy=iy0; iy<ny; iy+=stepy){
		for(int ix=ix0; ix<nx; ix+=stepx){
			out[iy+ix*ny]=in[ix+iy*nx];
		}
	}
}
#endif
