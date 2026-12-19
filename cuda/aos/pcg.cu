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
#define TIMING 0

#include <float.h>
#include <string.h>
#include <vector>
#include "solve.h"


/**
   dest = a/dest. Set to 0 if the result is not finite or a is below amin (CG
   converged to round off), which stops CG without synchronizing. Do not use
   restrict because the pointers may alias.

   @param[in,out] dest Device scalar, divisor on input and result on output.
   @param[in] a Device scalar, dividend.
   @param[in] amin Device scalar, threshold of a.
*/
__global__ static void div_do(Real* dest, const Real* a, const Real* amin){
	dest[0]=a[0]/dest[0];
	if(!isfinite(dest[0])||a[0]<amin[0]) dest[0]=0;
}
/**
   dest = a*scale.

   @param[out] dest Device scalar result.
   @param[in] a Device scalar.
   @param[in] scale Scaling factor.
*/
__global__ static void scale_do(Real* dest, const Real* a, Real scale){
	dest[0]=a[0]*scale;
}
/**
   dest = a/b; then b=a. dest is set to 0 if the result is not finite.

   @param[out] dest Device scalar result.
   @param[in] a Device scalar, dividend.
   @param[in,out] b Device scalar, divisor on input and set to a on output.
*/
__global__ static void div_assign_do(Real* dest, const Real* a, Real* b){
	dest[0]=a[0]/b[0];
	b[0]=a[0];
	if(!isfinite(dest[0])) dest[0]=0;
}


/**
   Accumulate the inner product of two cell arrays: res+=A'*B. **The caller
   has to zero res**.

   @param[in,out] res Scalar in device memory to accumulate into.
   @param[in] A First cell array.
   @param[in] B Second cell array, same layout as A.
   @param[in] stream CUDA stream.
   @param[in,out] buf Persistent memory for the partial sums, or NULL to allocate.
*/
void curcellinn_add(Real* restrict res, const curcell& A, const curcell& B, cudaStream_t stream, cupart_t* buf=NULL){
	//cudaMemsetAsync(res, 0,sizeof(Real), stream);
	if(A.HasM()&&B.HasM()){
		const int n=A.M().N();
		inn_wrap(res, A.M()(), B.M()(), n, stream, buf);
	} else{
		for(int i=0; i<A.N(); i++){
			const curmat& a=A[i];
			const curmat& b=B[i];
			inn_wrap(res, a(), b(), a.N(), stream, buf);
		}
	}
}

/**
   dest = sqrt(a/b);

   @param[out] dest Device scalar result. May alias a.
   @param[in] a Device scalar, dividend.
   @param[in] b Device scalar, divisor.
*/
__global__ static void div_sqrt_do(Real* dest, const Real* a, const Real* b){
	dest[0]=sqrt(a[0]/b[0]);
}
/**
   Compute the normalized CG residual sqrt(r0'*r0/rr0), or sqrt(rkzk/rr0) if
   not preconditioned. Only use kernels to avoid synchronization.

   @param[in,out] r0r0 Device scalar for the result. Must be zero on entry if precond is set.
   @param[in] rkzk Device scalar r0'*z0. Not used if precond is set.
   @param[in] rr0 Device scalar b'*b for normalization.
   @param[in] r0 Residual vector.
   @param[in] precond Whether preconditioner is used.
   @param[in] stream CUDA stream.
   @param[in,out] buf Persistent memory for the partial sums.
*/
static inline void pcg_residual(Real* r0r0, Real* rkzk, Real* rr0, curcell& r0, int precond, cudaStream_t stream, cupart_t* buf){
	if(precond){
	/*r0r0=r0'*r0; */
		curcellinn_add(r0r0, r0, r0, stream, buf);
		/*r0r0=sqrt(r0r0/rr0); */
		div_sqrt_do<<<1, 1, 0, stream>>>(r0r0, r0r0, rr0);
	} else{
	/*r0r0=sqrt(rkzk/rr0); */
		div_sqrt_do<<<1, 1, 0, stream>>>(r0r0, rkzk, rr0);
	}
}
#define PRINT_RES 0

/**
   The asynchronous part of pcg(): only stream operations without
   synchronization (when cgthres<=0), so that it can be captured in a CUDA
   graph. x0 and the work arrays of cg_data (store, diff) must be allocated and
   diff zeroed. Returns the index of diff that holds the final residual.
*/
static int pcg_do(curcell& x0, cusolve_cg* Amul, cusolve_cgpre* Mmul,
	const curcell& b, cgtmp_t& cg_data, int warm, int maxiter,
	stream_t& stream, Real cgthres){
	curcell& r0=cg_data.r0;
	curcell& z0=cg_data.z0;/*Is reference to r0 or preconditioned value. */
	curcell& p0=cg_data.p0;
	curcell& Ap=cg_data.Ap;
	int ntot=maxiter*2+4;
	cg_data.store.Zero(stream);
	Real* store=cg_data.store;
	Real* rzmin=store; store++;
	Real* rr0=store; store++;
	Real* bk=store; store++;
	Real* rkzk=store; store+=maxiter+1;
	Real* ak=store; store+=maxiter;
	curcellinn_add(rr0, b, b, stream, &cg_data.part);//rr0=b*b; initial residual norm
	Real* diff=cg_data.diff;
#if PRINT_RES == 2
	info("GPU %sCG %d:", Mmul?"P":"", maxiter);
#endif
	if(!warm){
		x0.Zero(stream);
	}

	int kover=0; //k overflows maxit
	int kres=maxiter;//index of diff that holds the final residual
	for(int k=0; ; k++){
		ctoc_init(20);
		if(k==maxiter){
			k=0;//reset 
			kover++;
			cg_data.diff.Zero();
			cu_zero(rr0+1, ntot-2, stream);
		}
		if(k%500==0){/*initial or re-start every 500 steps*/
			ctoc("prep");
			/*computes r0=b-A*x0 */
			Copy(r0, b, stream);/*r0=b; */
			ctoc("cp");
			(*Amul)(r0, 1.f, x0, -1.f, stream);/*r0=r0+(-1)*A*x0 */
			CUDA_CHECK_ERROR;
			ctoc("Amul");
			if(Mmul){/*z0=M*r0*/
				if(z0()==r0()) z0=0;
				(*Mmul)(z0, r0, stream);
				CUDA_CHECK_ERROR;
			} else{
				z0=r0;
			}
			ctoc("Mmul");
			Copy(p0, z0, stream);
			ctoc("cp");
			curcellinn_add(rkzk+0, r0, z0, stream, &cg_data.part);//9
			if(k==0&&!kover){
				scale_do<<<1, 1, 0, stream>>>(rzmin, rkzk, sizeof(Real)==sizeof(float)?FLT_EPSILON:DBL_EPSILON);
			}
			ctoc("inn");
		}
		if(PRINT_RES){
			pcg_residual(&diff[k], rkzk+k, rr0, r0, Mmul?1:0, stream, &cg_data.part);
		}
#if PRINT_RES == 2
		info("%.5f ", diff[k]);
#endif
	/*Ap=A*p0*/
		(*Amul)(Ap, 0.f, p0, 1.f, stream);
		ctoc("Amul");
		/*ak[k]=rkzk[k]/(p0'*Ap); */
		curcellinn_add(ak+k, p0, Ap, stream, &cg_data.part);
		ctoc("inn");
		div_do<<<1, 1, 0, stream>>>(ak+k, rkzk+k, rzmin);
		/*x0=x0+ak[k]*p0 */
		curcelladd(x0, p0, ak+k, 1.f, stream);
		ctoc("add");
		/*Stop CG when 1)max iterations reached or 2)residual is below cgthres (>0), which ever is higher.*/
		if(((kover||k+1==maxiter)&&(cgthres<=0||diff[k]<cgthres))||kover>=3){
			curcelladd(r0, Ap, ak+k, -1, stream);
			pcg_residual(&diff[k+1], NULL, rr0, r0, 1, stream, &cg_data.part);
			kres=k+1;
			ctoc("add");
			ctoc_final("CG final %d", k, maxiter);
			break;
		}
		/*r0=r0-ak[k]*Ap */
		curcelladd(r0, Ap, ak+k, -1, stream);
		ctoc("add");
		/*preconditioner */
		if(Mmul){/*z0=M*r0*/
			(*Mmul)(z0, r0, stream);
		}
		ctoc("Mul");
		/*rkzk[k+1]=r0'*z0 for next step*/
		curcellinn_add(rkzk+k+1, r0, z0, stream, &cg_data.part);
		ctoc("add");
		/*bk=rkzk[k+1]/rkzk[k];*/
		div_assign_do<<<1, 1, 0, stream>>>(bk, rkzk+k+1, rkzk+k);
		/*p0=bk*p0+z0 */
		curcelladd(p0, bk, z0, stream);
		ctoc("add");
		ctoc_final("CG %d/%d", k, maxiter);
	}
	return kres;
}




#if CUDART_VERSION >= 11040
/**
   CUDA graph of a pcg() call and the arguments it was captured with. It is
   captured and replayed in its own stream, which does not synchronize with
   the legacy stream 0, so that other threads using the legacy stream (e.g.,
   cudaMemcpy()) do not invalidate the capture. Events order it after the
   preceding work in the caller's stream and the following work after it.
*/
class pcg_graph_t{
public:
	std::vector<long> key;//arguments the graph was captured with (see pcg_graph_key())
	int ncall;//number of calls with this key
	int kres;//index of the final residual
	stream_t stream;
	cuevent_t fork;
	cuevent_t join;
	cugraph_t exec;
	pcg_graph_t():ncall(0), kres(0), stream(1){
	}
	void reset(){
		exec.reset();
	}
};
#endif
/**
   Free the CUDA graph of pcg(). Called by the destructor of cgtmp_t.
*/
void pcg_graph_free(void* graph){
#if CUDART_VERSION >= 11040
	delete (pcg_graph_t*)graph;
#else
	(void)graph;
#endif
}
#if CUDART_VERSION >= 11040
/**
   Append to key what the kernels of a captured graph use of a curcell: the
   device array of block pointers (pm(), updated first if a block changed) and
   the pointer and size of each block.
*/
static void pcg_graph_key(std::vector<long>& key, const curcell& A, cudaStream_t stream){
	key.push_back((long)A.pm(stream));
	key.push_back(A.N());
	for(long i=0; i<A.N(); i++){
		key.push_back((long)A[i]());
		key.push_back(A[i].Nx());
		key.push_back(A[i].Ny());
	}
}
/**
   Run pcg_do() through a CUDA graph: directly at the first call with a set of
   arguments, captured at the second, and replayed afterwards. Returns the
   index of the final residual, or -1 if the caller should run pcg_do() (first
   call).
*/
static int pcg_graph_run(curcell& x0, cusolve_cg* Amul, cusolve_cgpre* Mmul,
	const curcell& b, cgtmp_t& cg_data, int warm, int maxiter, stream_t& stream){
	//The caller stream: the graph shares its sparse work buffer, so it must stay the one ordered with the graph.
	std::vector<long> key={(long)Amul, (long)Mmul, warm, maxiter, (long)(cudaStream_t)stream};
	pcg_graph_key(key, x0, stream);
	pcg_graph_key(key, b, stream);
	pcg_graph_t* g=(pcg_graph_t*)cg_data.graph;
	if(!g){
		g=new pcg_graph_t;
		cg_data.graph=g;
	}
	if(key!=g->key){
		g->reset();
		g->key.swap(key);
		g->ncall=0;
	}
	g->ncall++;
	if(!g->exec.ready()&&g->ncall==1) return -1;//run directly to allocate the work arrays
	g->fork.record(stream);
	g->fork.wait(g->stream);
	if(!g->exec.ready()){
		//The direct call (same stream, as it is in the key) sized the buffer of the sparse products, which
		//cannot grow during the capture. The graph runs ordered with stream by fork and join, never concurrently.
		g->stream.sparse_share(stream);
		g->exec.begin(g->stream);
		g->kres=pcg_do(x0, Amul, Mmul, b, cg_data, warm, maxiter, g->stream, -1);
		g->exec.end(g->stream);
	}
	g->exec.launch(g->stream);
	g->join.record(g->stream);
	g->join.wait(stream);
	return g->kres;
}
#endif
/**
   The PCG algorithm. Copy of aos/pcg.c, but replacing dcell with curcell. To
   avoid synchronization, once r'z drops below the machine precision times its
   initial value (converged to round off; iterating further diverges), ak is
   set to 0 so that x and r no longer change, instead of exiting the loop.
   Timing:
   curcellinn implemented with blas takes 0.457 ms each call.
   curcellinn implemented with kernel takes 0.193 ms each call with 256x32 split. 0.158 with 128x16 split. 0.137 with 64x64 split.
   curcelladd takes 0.048 ms per call.

   TODO: With Compute Capability of 4.0, all operations can be done in one big kernel, which launches other kernels.

   @param[in,out] x0 Solution. Allocated if empty. Used as initial guess if warm
   is set, otherwise zeroed first.
   @param[in] Amul Left hand side operator A.
   @param[in] Mmul Preconditioner. NULL to disable.
   @param[in] b Right hand side.
   @param[in,out] cg_data Work space, allocated as needed.
   @param[in] warm Whether to use x0 as initial guess.
   @param[in] maxiter Maximum number of iterations.
   @param[in] stream CUDA stream.
   @param[in] cgthres If positive, continue iterating beyond maxiter (up to
   three times) until the residual is below it.

   When cg_data.use_graph is set and cgthres<=0, the first call with a set of
   arguments runs directly (allocating the work arrays of the operators), the
   second captures the call in a CUDA graph, and later calls with the same
   arguments (operators, warm, maxiter, stream, and the block pointers and
   sizes of x0 and b) replay
   it, which removes the launch overhead of the many small kernels (in MVM
   assembly and in tomography and DM fitting at each step, where it matters
   most in WSL, whose kernel launches are slow). The operators must then keep
   their work arrays and only use stream operations, and drop the graph
   (cusolve_cg::graph_reset()) when they change otherwise than in the values
   of their arrays. The result is the same as without the graph.
   @return Normalized residual after the last iteration.
*/
Real pcg(curcell& x0, cusolve_cg* Amul, cusolve_cgpre* Mmul,
	const curcell& b, cgtmp_t& cg_data, int warm, int maxiter,
	stream_t& stream, Real cgthres){
	int ntot=maxiter*2+4;
	if(!cg_data.store || cg_data.store.N()<ntot){//pcg may be temporarily called with more iterations
		cg_data.store.init(ntot, 1);
	}
	if(!cg_data.diff || cg_data.diff.N()<maxiter+1){ //Only this enables async transfer
		cg_data.diff.init(maxiter+1, 1);
	}
	cg_data.diff.Zero();
	if(!x0){
		x0=b.New();
	}
	int kres=-1;
#if CUDART_VERSION >= 11040
	//The reductions allocate in the stream order (memory nodes in graphs since CUDA 11.4).
	if(cg_data.use_graph&&cgthres<=0&&!NULL_STREAM&&has_stream_ordered_alloc()){
		kres=pcg_graph_run(x0, Amul, Mmul, b, cg_data, warm, maxiter, stream);
	}
#endif
	if(kres<0){
		kres=pcg_do(x0, Amul, Mmul, b, cg_data, warm, maxiter, stream, cgthres);
	}
	/* Instead of check in the middle, we only copy the last result. Improves performance by 20 nm !!!*/
	CUDA_SYNC_STREAM;
	Real* diff=cg_data.diff;
#if PRINT_RES == 1
	info("GPU %sCG %2d: %.5f ==> %.5f\n", Mmul?"P":"", maxiter, diff[0], diff[kres]);
#elif PRINT_RES==2
	info("\n");
#endif
	return diff[kres];
}
