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
 * 
 * Wraps cuda cusparse, cusolver routines
 * */
#include <cusolverDn.h>
#include "cublas.h"
#include "curmat.h"
int NULL_STREAM=0;
#if CUDA_VERSION < 10000
static cusparseMatDescr_t spdesc=NULL;
#endif
/**
   Library constructor. Creates the cusparse matrix descriptor for old CUDA
   versions and enables NULL_STREAM if CUDA_LAUNCH_BLOCKING is set.
*/
static __attribute((constructor)) void init(){
#if CUDA_VERSION < 10000
	DO(cusparseCreateMatDescr(&spdesc));
	cusparseSetMatType(spdesc, CUSPARSE_MATRIX_TYPE_GENERAL);
	cusparseSetMatIndexBase(spdesc, CUSPARSE_INDEX_BASE_ZERO);
#endif	
	char *tmp=getenv("CUDA_LAUNCH_BLOCKING");
	if(tmp){
		int blocking=strtol(tmp, NULL, 10);
		if(blocking){
			warning("CUDA_LAUNCH_BLOCKING is enabled. Use only NULL stream\n");
			NULL_STREAM=1; //Use only default stream
		}
	}
}


static const char *scsrmv_err[]={
	"Success",
	"Not initialized",
	"Allocation failed",
	"Invalid value",
	"Archtecture mismatch",
	"Mapping error",
	"Execution failed",
	"Internal error",
	"Matrix type not supported"
};

/**
   Sparse matrix multiplication y+=alpha*op(A)*x where A is sparse. x, y are
   vectors or matrices. (Slow for GS0.) Uses the cuSparse generic API for CUDA
   version 10 and later (CUDA 11 removed the old API).

   The product is always done without transpose on a CSR matrix: the CSR of A
   (SP_CSR) for y+=A*x, or the CSC of A (SP_CSC), which is the CSR of A', for
   y+=A'*x. With the deterministic algorithms (CSR_ALG2 for vectors, CSR_ALG3
   for matrices), the result does not change between runs, unlike a transposed
   product.

   @param[in,out] y Output vector or matrix, accumulated into. Its dense
   descriptor is created and cached if not yet existing.
   @param[in] A Sparse matrix. It must store the CSR (SP_CSR) for 'n' or the
   CSC (SP_CSC) for 't'. Its SpMV/SpMM work buffer is allocated or enlarged as
   needed.
   @param[in] x Input vector or matrix. Its dense descriptor is created and
   cached if not yet existing.
   @param[in] ncolvec Number of columns in x and y. 1 for vector.
   @param[in] trans 't' or 1 to use transpose of A, otherwise use A.
   @param[in] alpha Scaling factor of the product.
   @param[in] stream Stream whose cusparse handle is used.
*/
void cuspmul(curmat &y, const cusp &A, const curmat &x, long ncolvec, char trans, Real alpha, stream_t &stream){
	const int istrans=(trans=='t'||trans==1);
	const cusp_ref* ref=A.ref;
	if(!(ref->type&(istrans?SP_CSC:SP_CSR))){
		error("A does not store the %s needed for op=%c. Create it with %s.\n", 
			istrans?"CSC":"CSR", istrans?'t':'n', istrans?"SP_CSC":"SP_CSR");
	}
	const int ia=istrans?1:0;//index of the descriptor and buffers
	if(ref->stream[ia]!=(cudaStream_t)stream){
		if(ref->stream[ia]){
			//the work buffer is shared: results vary if the streams run concurrently.
			warning_once("A %ldx%ld sparse matrix is multiplied in more than one stream. Make sure the streams do not run concurrently or use cuspmv_csr().\n", ref->nx, ref->ny);
		}
		ref->stream[ia]=(cudaStream_t)stream;
	}
	const long ny=istrans?ref->ny:ref->nx;//rows of op(A)
	const long nx=istrans?ref->nx:ref->ny;//columns of op(A)
	int status;
	Real one=1.f;
	if(ncolvec==1){
		if(nx>x.N() || ny>y.N()){
			error("Data overflow: (%ld)=(%ld,%ld)x(%ld)\n",  y.N(), ny, nx, x.N());
		}else if(nx<x.N() || ny<y.N()){
			dbg_once("Dimension mismatch: (%ld)=(%ld,%ld)x(%ld)\n",  y.N(), ny, nx, x.N());
		}
	}else{
		if(x.N()<ncolvec*nx){
			error("x[%ldx%ld] is smaller than %ldx%ld\n", x.Nx(), x.Ny(), nx, ncolvec);
		}else if(x.N()>ncolvec*nx){
			warning_once("x[%ldx%ld] is larger than %ldx%ld\n", x.Nx(), x.Ny(), nx, ncolvec);
		}
		if(y.N()<ncolvec*ny){
			error("y[%ldx%ld] is smaller than %ldx%ld\n", y.Nx(), y.Ny(), ny, ncolvec);
		}else if(y.N()>ncolvec*ny){
			warning_once("y[%ldx%ld] is larger than %ldx%ld\n", y.Nx(), y.Ny(), ny, ncolvec);
		}
	}
#if CUDA_VERSION >= 10000
	const cusparseOperation_t opr=CUSPARSE_OPERATION_NON_TRANSPOSE;
	size_t bsize;
	if(ncolvec==1){
		//Descriptors of the vectors are made for each product: cheap, and not shared between threads.
		cusparseDnVecDescr_t xdesc=NULL, ydesc=NULL;
		DO(cusparseCreateDnVec(&xdesc, nx, (void*)x(), CUDA_R));
		DO(cusparseCreateDnVec(&ydesc, ny, (void*)y(), CUDA_R));
#if CUDA_VERSION > 11010 
		cusparseSpMVAlg_t alg=CUSPARSE_SPMV_CSR_ALG2;//deterministic
#else
		cusparseSpMVAlg_t alg=CUSPARSE_CSRMV_ALG2;
#endif
		if(!ref->bspmv[ia]){
			DO(status=cusparseSpMV_bufferSize(stream.sparse(), opr, &alpha, ref->desc[ia], xdesc, &one, ydesc, CUDA_R, alg, &bsize));
			DO(cudaMalloc(&ref->bspmv[ia], bsize));
		}
		DO(status=cusparseSpMV(stream.sparse(), opr, &alpha, ref->desc[ia], xdesc, &one, ydesc, CUDA_R, alg, ref->bspmv[ia]));
		DO(cusparseDestroyDnVec(xdesc));
		DO(cusparseDestroyDnVec(ydesc));
	} else{
		cusparseDnMatDescr_t xdesc=NULL, ydesc=NULL;
		DO(cusparseCreateDnMat(&xdesc, nx, ncolvec, nx, (void*)x(), CUDA_R, CUSPARSE_ORDER_COL));
		DO(cusparseCreateDnMat(&ydesc, ny, ncolvec, ny, (void*)y(), CUDA_R, CUSPARSE_ORDER_COL));
		cusparseOperation_t opB=CUSPARSE_OPERATION_NON_TRANSPOSE;
#if CUDA_VERSION > 11010
		cusparseSpMMAlg_t alg=CUSPARSE_SPMM_CSR_ALG3;//deterministic
#else
		cusparseSpMMAlg_t alg=CUSPARSE_MM_ALG_DEFAULT;
#endif
		if(x.Ny()>ref->nbspmm[ia]){
			DO(status=cusparseSpMM_bufferSize(stream.sparse(), opr, opB, &alpha,  ref->desc[ia], xdesc, &one, ydesc, CUDA_R, alg, &bsize));
			if(ref->nbspmm[ia]) DO(cudaFree(ref->bspmm[ia]));
			DO(cudaMalloc(&ref->bspmm[ia], bsize));
			ref->nbspmm[ia]=x.Ny();
		}
		DO(status=cusparseSpMM(stream.sparse(), opr, opB, &alpha, ref->desc[ia], xdesc, &one, ydesc, CUDA_R, alg, ref->bspmm[ia]));
		DO(cusparseDestroyDnMat(xdesc));
		DO(cusparseDestroyDnMat(ydesc));
	}
#else
	//CSR of op(A) without transpose
	const Real* px=istrans?ref->x:ref->xt;
	const Spint* pp=istrans?ref->p:ref->pt;
	const Spint* pi=istrans?ref->i:ref->it;
	if(ncolvec==1){
		DO(status=CUSP(csrmv)(stream.sparse(), CUSPARSE_OPERATION_NON_TRANSPOSE,
			ny, nx, ref->nzmax, &alpha, spdesc, px, pp, pi, x, &one, y));
	} else{
		DO(status=CUSP(csrmm)(stream.sparse(), CUSPARSE_OPERATION_NON_TRANSPOSE,
			ny, ncolvec, nx, ref->nzmax, &alpha, spdesc, px, pp, pi, x, nx, &one, y, ny));
	}
#endif
	if(status!=0){
		error("cuspmul failed with status '%s'\n", scsrmv_err[status]);
	}
}

/**
   y+=alpha*A*x for a vector x, with the CSR of A (SP_CSR), one thread per row.
*/
__global__ static void cuspmv_csr_do(Real* restrict y, const Spint* restrict pt, const Spint* restrict it,
	const Real* restrict xt, const Real* restrict x, Real alpha, long nrow){
	for(long i=threadIdx.x+blockIdx.x*blockDim.x; i<nrow; i+=blockDim.x*gridDim.x){
		Real sum=0;
		for(Spint k=pt[i]; k<pt[i+1]; k++){
			sum+=xt[k]*x[it[k]];
		}
		y[i]+=alpha*sum;
	}
}
/**
   Sparse matrix vector multiplication y+=alpha*A*x with a simple kernel, one
   thread per row of the CSR of A (SP_CSR). Unlike cuspmul(), it uses no work
   buffer or descriptor of A, so the same A can be used concurrently in several
   streams (cuspmul() shares the work buffer of A between calls). Deterministic.
   Suited to matrices with few nonzeros per row.

   @param[in,out] y Output vector, accumulated into.
   @param[in] A Sparse matrix. It must store the CSR (SP_CSR).
   @param[in] x Input vector.
   @param[in] alpha Scaling factor of the product.
   @param[in] stream CUDA stream.
*/
void cuspmv_csr(curmat &y, const cusp &A, const curmat &x, Real alpha, cudaStream_t stream){
	if(!(A.Type()&SP_CSR)){
		error("A does not store the CSR. Create it with SP_CSR.\n");
	}
	if(y.N()<A.Nx()||x.N()<A.Ny()){
		error("Data overflow: (%ld)=(%ld,%ld)x(%ld)\n", y.N(), A.Nx(), A.Ny(), x.N());
	}
	cuspmv_csr_do<<<DIM(A.Nx(), 256), 0, stream>>>(y(), A.Ppt(), A.Pit(), A.Pxt(), x(), alpha, A.Nx());
}
/**
   Template specialization of cublas dgmm for float: C=A*diag(x) (mode is
   CUBLAS_SIDE_RIGHT) or C=diag(x)*A (mode is CUBLAS_SIDE_LEFT).

   @param[in] handle cublas handle.
   @param[in] mode Side of the diagonal matrix.
   @param[in] m Number of rows of A and C.
   @param[in] n Number of columns of A and C.
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] x Diagonal vector.
   @param[in] incx Stride of x.
   @param[out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGdgmm(cublasHandle_t handle, cublasSideMode_t mode,
						  int m, int n,
						  const float *A, int lda,
						  const float *x, int incx,
						  float *C, int ldc){
	return cublasSdgmm(handle, mode, m, n, A, lda, x, incx, C, ldc);
}
/**
   Template specialization of cublas dgmm for double: C=A*diag(x) (mode is
   CUBLAS_SIDE_RIGHT) or C=diag(x)*A (mode is CUBLAS_SIDE_LEFT).

   @param[in] handle cublas handle.
   @param[in] mode Side of the diagonal matrix.
   @param[in] m Number of rows of A and C.
   @param[in] n Number of columns of A and C.
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] x Diagonal vector.
   @param[in] incx Stride of x.
   @param[out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGdgmm(cublasHandle_t handle, cublasSideMode_t mode,
						  int m, int n,
						  const double *A, int lda,
						  const double *x, int incx,
						  double *C, int ldc){
	return cublasDdgmm(handle, mode, m, n, A, lda, x, incx, C, ldc);
}
/**
   Template specialization of cublas dgmm for single precision complex: C=A*diag(x) (mode is
   CUBLAS_SIDE_RIGHT) or C=diag(x)*A (mode is CUBLAS_SIDE_LEFT).

   @param[in] handle cublas handle.
   @param[in] mode Side of the diagonal matrix.
   @param[in] m Number of rows of A and C.
   @param[in] n Number of columns of A and C.
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] x Diagonal vector.
   @param[in] incx Stride of x.
   @param[out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGdgmm(cublasHandle_t handle, cublasSideMode_t mode,
						  int m, int n,
						  const float2 *A, int lda,
						  const float2 *x, int incx,
						  float2 *C, int ldc){
	return cublasCdgmm(handle, mode, m, n, A, lda, x, incx, C, ldc);
}
/**
   Template specialization of cublas dgmm for double precision complex: C=A*diag(x) (mode is
   CUBLAS_SIDE_RIGHT) or C=diag(x)*A (mode is CUBLAS_SIDE_LEFT).

   @param[in] handle cublas handle.
   @param[in] mode Side of the diagonal matrix.
   @param[in] m Number of rows of A and C.
   @param[in] n Number of columns of A and C.
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] x Diagonal vector.
   @param[in] incx Stride of x.
   @param[out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGdgmm(cublasHandle_t handle, cublasSideMode_t mode,
						  int m, int n,
						  const double2 *A, int lda,
						  const double2 *x, int incx,
						  double2 *C, int ldc){
	return cublasZdgmm(handle, mode, m, n, A, lda, x, incx, C, ldc);
}
/**
   Template specialization of cublas gemm for float:
   C=alpha*op(A)*op(B)+beta*C.

   @param[in] handle cublas handle.
   @param[in] transa Operation on A.
   @param[in] transb Operation on B.
   @param[in] m Number of rows of op(A) and C.
   @param[in] n Number of columns of op(B) and C.
   @param[in] k Number of columns of op(A) and rows of op(B).
   @param[in] alpha Scaling factor of the product (host or device pointer).
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] B Input matrix.
   @param[in] ldb Leading dimension of B.
   @param[in] beta Scaling factor of C (host or device pointer).
   @param[in,out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGgemm(cublasHandle_t handle,
						   cublasOperation_t transa, cublasOperation_t transb,
						   int m, int n, int k,
						   const float *alpha,
						   const float *A, int lda,
						   const float *B, int ldb,
						   const float *beta,
						   float *C, int ldc){
	return cublasSgemm(handle, transa, transb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
}
/**
   Template specialization of cublas gemm for double:
   C=alpha*op(A)*op(B)+beta*C.

   @param[in] handle cublas handle.
   @param[in] transa Operation on A.
   @param[in] transb Operation on B.
   @param[in] m Number of rows of op(A) and C.
   @param[in] n Number of columns of op(B) and C.
   @param[in] k Number of columns of op(A) and rows of op(B).
   @param[in] alpha Scaling factor of the product (host or device pointer).
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] B Input matrix.
   @param[in] ldb Leading dimension of B.
   @param[in] beta Scaling factor of C (host or device pointer).
   @param[in,out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGgemm(cublasHandle_t handle,
						   cublasOperation_t transa, cublasOperation_t transb,
						   int m, int n, int k,
						   const double *alpha,
						   const double *A, int lda,
						   const double *B, int ldb,
						   const double *beta,
						   double *C, int ldc){
	return cublasDgemm(handle, transa, transb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
}

/**
   Template specialization of cublas gemm for single precision complex:
   C=alpha*op(A)*op(B)+beta*C.

   @param[in] handle cublas handle.
   @param[in] transa Operation on A.
   @param[in] transb Operation on B.
   @param[in] m Number of rows of op(A) and C.
   @param[in] n Number of columns of op(B) and C.
   @param[in] k Number of columns of op(A) and rows of op(B).
   @param[in] alpha Scaling factor of the product (host or device pointer).
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] B Input matrix.
   @param[in] ldb Leading dimension of B.
   @param[in] beta Scaling factor of C (host or device pointer).
   @param[in,out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGgemm(cublasHandle_t handle,
						   cublasOperation_t transa, cublasOperation_t transb,
						   int m, int n, int k,
						   const float2 *alpha,
						   const float2 *A, int lda,
						   const float2 *B, int ldb,
						   const float2 *beta,
						   float2 *C, int ldc){
	return cublasCgemm(handle, transa, transb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
}
/**
   Template specialization of cublas gemm for double precision complex:
   C=alpha*op(A)*op(B)+beta*C.

   @param[in] handle cublas handle.
   @param[in] transa Operation on A.
   @param[in] transb Operation on B.
   @param[in] m Number of rows of op(A) and C.
   @param[in] n Number of columns of op(B) and C.
   @param[in] k Number of columns of op(A) and rows of op(B).
   @param[in] alpha Scaling factor of the product (host or device pointer).
   @param[in] A Input matrix.
   @param[in] lda Leading dimension of A.
   @param[in] B Input matrix.
   @param[in] ldb Leading dimension of B.
   @param[in] beta Scaling factor of C (host or device pointer).
   @param[in,out] C Output matrix.
   @param[in] ldc Leading dimension of C.
   @return cublas status.
*/
template<>
cublasStatus_t cublasGgemm(cublasHandle_t handle,
						   cublasOperation_t transa, cublasOperation_t transb,
						   int m, int n, int k,
						   const double2 *alpha,
						   const double2 *A, int lda,
						   const double2 *B, int ldb,
						   const double2 *beta,
						   double2 *C, int ldc){
	return cublasZgemm(handle, transa, transb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
}
