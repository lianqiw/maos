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
#include <unistd.h>
#include "mathdef.h"
#include "defs.h" //Defines T, X, etc 
#include "gpu_ext.h"
#include "blas.h" //defines blas headers
/**
   Data of X(mulvec_do).
*/
typedef struct{
	T *y;
	const X(mat) *A;
	const T *x;
	T alpha;
}X(mulvec_t);
/**
   y+=A*x*alpha for the rows of a thread partition. Each element of y is
   summed in the same order for any partition.
   @param[in,out] info The thread partition of the rows.
   @return NULL.
*/
static void *X(mulvec_do)(thread_t *info){
	const X(mulvec_t) *data=(const X(mulvec_t) *)info->data;
	T *restrict y=data->y;
	const X(mat) *restrict A=data->A;
	const T *restrict x=data->x;
	for(long iy=0; iy<A->ny; iy++){
		const T xi=x[iy]*data->alpha;
		OMP_SIMD()
		for(long ix=info->start; ix<info->end; ix++){
			y[ix]+=xi*P(A, ix, iy);
		}
	}
	return NULL;
}
/**
   multiply a X(mat) matrix with a vector and accumulate to y:
   y+=A*x*alpha

   A matrix of 2^20 elements or more (e.g., the MVM control matrix) is split by
   rows among threads, with the same result.

   @param[in,out] y The output vector of length A->nx, accumulated into.
   @param[in] A The matrix.
   @param[in] x The input vector of length A->ny.
   @param[in] alpha The scaling factor.
*/
void X(mulvec)(T* restrict y, const X(mat)* restrict A, const T* restrict x, const T alpha){
	if(!check(y&&x&&A)){
		warning("input is not valid\n");
		return;
	}
	X(mulvec_t) data={y, A, x, alpha};
	//memory bound: one thread per 2^20 elements, with 64 rows at least
	long nthread=MIN(A->nx/64, PN(A)>>20)+1;
	nthread=MIN(nthread, (long)NTHREAD);
	if(nthread>1){
		thread_t *tdata=thread_prep(0, A->nx, nthread, X(mulvec_do), &data);
		CALL_THREAD(tdata, 1);
		free(tdata);
	}else{
		thread_t info={.start=0, .end=A->nx, .data=&data};
		X(mulvec_do)(&info);
	}
}
/**
   Matrix vector multiply optimized for 3x3 matrix. y=A*x;

   @param[out] y The output vector of length 3.
   @param[in] A The 3x3 matrix.
   @param[in] x The input vector of length 3.
*/
void X(mulvec3)(T* y, const X(mat)* A, const T* x){
	if(!check_mat(A)||!check(A->nx==3&&A->ny==3)){
		warning("Input is not valid");
		return;
	}
	/*calculate y=A*x for 3. */
	y[0]=P(A, 0, 0)*x[0]+P(A, 0, 1)*x[1]+P(A, 0, 2)*x[2];
	y[1]=P(A, 1, 0)*x[0]+P(A, 1, 1)*x[1]+P(A, 1, 2)*x[2];
	y[2]=P(A, 2, 0)*x[0]+P(A, 2, 1)*x[1]+P(A, 2, 2)*x[2];
}
/**
   Compute (A'*W*A), where diag(W)=wt. No conjugation is applied.

   @param[in] A The matrix.
   @param[in] wt The weighting vector of length A->nx.
   @return The A->ny by A->ny result, or NULL if input is invalid. Newly allocated; the caller frees it.
*/
X(mat)* X(mcc)(const X(mat)* A, const X(mat)* wt){
	if(!check_mat(A)||!check(A->nx==wt->nx&&wt->ny==1)) return NULL;
	long nmod=A->ny;
	long nsa2=A->nx;
	X(mat)* ata=X(new)(nmod, nmod);;
	for(long imod=0; imod<nmod; imod++){
		for(long jmod=imod; jmod<nmod; jmod++){
			T tmp=0;
			OMP_SIMD_R(reduction(+:tmp))
			for(long ik=0; ik<nsa2; ik++){
				tmp+=P(A, ik, imod)*P(A, ik, jmod)*P(wt, ik);
			}
			P(ata, jmod, imod)=tmp;
			if(imod!=jmod){
				P(ata, imod, jmod)=P(ata, jmod, imod);
			}
		}
	}
	return ata;
}
/**
   Compute (A*W*A'), where diag(W)=wt. No conjugation is applied.

   @param[in] A The matrix.
   @param[in] wt The weighting vector of length A->ny.
   @return The A->nx by A->nx result, or NULL if input is invalid. Newly allocated; the caller frees it.
*/
X(mat)* X(tmcc)(const X(mat)* A, const X(mat)* wt){
	if(!check_mat(A)||!check(A->ny==wt->nx&&wt->ny==1)) return NULL;
	long nmod=A->nx;
	long nsa2=A->ny;
	X(mat)* ata=X(new)(nmod, nmod);;
	for(long imod=0; imod<nmod; imod++){
		for(long jmod=imod; jmod<nmod; jmod++){
			T tmp=0;
			OMP_SIMD_R(reduction(+:tmp))
			for(long k=0; k<nsa2; k++){
				tmp+=P(A, imod, k)*P(A, jmod, k)*P(wt, k);
			}
			P(ata, jmod, imod)=tmp;
			if(imod!=jmod)
				P(ata, imod, jmod)=P(ata, jmod, imod);
		}
	}
	return ata;
}
/**
   OrthNormalize column vector in Mod, with weighting from vector amp.
   <Mod|wt|Mod> is equal to sum(wt).
   2010-07-21: Bug found: The result was not orthonormal. cause: nonvalid was not initialized to 0.

   @param[in,out] Mod The column vectors, orthonormalized in place.
   @param[in] amp The weighting vector of length Mod->nx. Can be NULL for uniform weighting.
*/
void X(gramschmidt)(X(mat)*restrict Mod, R* restrict amp){
	if(isempty(Mod)) return;//also avoids a VLA of size 0
	const long nmod=Mod->ny;
	const long nx=Mod->nx;
	R wtsum=(R)nx;
	if(amp){
		wtsum=XR(vecsum)(amp, nx);
	}
	int nonvalid[nmod];
	memset(nonvalid, 0, sizeof(int)*nmod);
	/*A column is dependent when orthogonalization removes all but the
	  rounding error of its original norm.*/
	const real reltol=(sizeof(R)==sizeof(float)?FLT_EPSILON:DBL_EPSILON)*1e3;
	for(long imod=0; imod<nmod; imod++){
		if(nmod>10){
			info("Gramschmidt: %ld of %ld\n", imod, nmod);
		}
		real norm20=0;/*<imod|wt|imod> before orthogonalization*/
		for(long ix=0; ix<nx; ix++){
			const R mag=ABS(P(Mod, ix, imod));
			norm20+=mag*mag*(amp?amp[ix]:1);
		}
		if(imod>0){/*orthogonalize */
			/*compute dot product. */
			for(long jmod=0; jmod<imod; jmod++){
				if(nonvalid[jmod]) continue;
				TD dot=0;/*<jmod|wt|imod>, conjugated for complex*/
				for(long ix=0; ix<nx; ix++){
					dot+=CONJ(P(Mod, ix, jmod))*P(Mod, ix, imod)*(amp?amp[ix]:1);
				}
				const T cross=(T)(-dot/(double)wtsum);
				OMP_SIMD()
				for(long ix=0; ix<nx; ix++){
					P(Mod, ix, imod)+=cross*P(Mod, ix, jmod);
				}
			}
		}
		/*normalize*/
		real norm2=0;/*<imod|wt|imod>*/
		for(long ix=0; ix<nx; ix++){
			const R mag=ABS(P(Mod, ix, imod));
			norm2+=mag*mag*(amp?amp[ix]:1);
		}
		R norm=(R)sqrt(norm2/wtsum);
		if(norm2>0&&sqrt(norm2)>reltol*sqrt(norm20)){
			norm=1./norm;
			OMP_SIMD()
			for(long ix=0; ix<nx; ix++){
				P(Mod, ix, imod)*=norm;
			}
		} else{
			nonvalid[imod]=1;
			warning("Column %ld is not independent on other columns\n", imod);
		}
	}
}
/*
  Group operations related to BLAS/LAPACK to this file.
*/
//#if !defined(COMP_SINGLE) && !defined(COMP_COMPLEX)
//If an external declaration is marked weakandthat symbol does not exist during linking(possibly dynamic) the address of the symbol will evaluate to NULL.
//#endif
/**
   compute matrix product using blas dgemm.;
   C=beta*C+ alpha *trans(A)*trans(B); if C exist.

   @param[in,out] C0 Output matrix; allocated if NULL, otherwise scaled by beta and accumulated into.
   @param[in] beta Scaling of the existing C.
   @param[in] A First matrix.
   @param[in] B Second matrix.
   @param[in] trans Operation on A and B: 'n' for none, 't' for transpose, 'c' for conjugate transpose.
   @param[in] alpha Scaling of the product.
*/
void X(mm)(X(mat)** C0, const T beta, const X(mat)* A, const X(mat)* B,
	const char trans[2], const T alpha){
	if(!A||!B||A->nx==0||B->nx==0) return;
//#if !defined(COMP_SINGLE) && !defined(COMP_COMPLEX)
	if(NX(A)>500&&NY(A)>500&&NY(B)>100&&!XG(gemm)(C0, beta, A, B, trans, alpha)){//GPU if enabled
		return;
	}
//#endif
	ptrdiff_t m, n, k, lda, ldb, ldc, k2;
	if(trans[0]=='T'||trans[0]=='t'||trans[0]=='C'||trans[0]=='c'){
		m=A->ny; k=A->nx;
	} else{
		m=A->nx; k=A->ny;
	}
	if(trans[1]=='T'||trans[1]=='t'||trans[1]=='C'||trans[1]=='c'){
		n=B->nx;
		k2=B->ny;
	} else{
		n=B->ny;
		k2=B->nx;
	}
	if(k!=k2){
		error("dmm: Matrix doesn't match: A: %tdx%td, B: %tdx%td, trans=%s\n",
			m, k, k2, n, trans);
		return;
	}
	if(X(init)(C0, m, n)) return;
	X(mat)* C=*C0;
	lda=A->nx;
	ldb=B->nx;
	ldc=C->nx;
	Z(gemm)(&trans[0], &trans[1], &m, &n, &k, &alpha,
		P(A), &lda, P(B), &ldb, &beta, P(C), &ldc);
}
/**
   Compute 3 matrix multipliation: out=out*beta+alpha*op(A)*op(B)*op(C)

   @param[in,out] pout Output matrix; allocated if NULL, otherwise scaled by beta and accumulated into.
   @param[in] beta Scaling of the existing out.
   @param[in] A First matrix.
   @param[in] B Second matrix.
   @param[in] C Third matrix.
   @param[in] trans Operation on A, B and C (first 3 characters), as in X(mm).
   @param[in] alpha Scaling of the product.
*/
void X(mm3)(X(mat) **pout, T beta, const X(mat) *A, const X(mat) *B, const X(mat) *C, const char trans[4], T alpha){
	X(mat) *tmp=0;
	X(mm)(&tmp, 0, A, B, trans, 1);
	char trans2[3]; trans2[0]='n'; trans2[1]=trans[2]; trans2[2]=0;
	X(mm)(pout, beta, tmp, C, trans2, alpha);
	X(free)(tmp);
}
/**
   inplace invert a small square SPD matrix using lapack dposv_, usually
   (A'*w*A).  by solving Ax=I; copy x to A.  dposv_ modifies A also. be
   careful

   @param[in,out] A The SPD matrix; replaced by its inverse. Nothing is done if NULL or empty.
   Its content is undefined if the inversion fails.
*/
void X(invspd_inplace)(X(mat)* A){
	if(!A||!A->nx||!A->ny) return;
	if(A->nx!=A->ny){
		error("Must be a square matrix, but is %ldx%ld\n", A->nx, A->ny);
		return;
	}
	ptrdiff_t info=0, N=A->nx;
	const char uplo='U';
	/* B is identity matrix */
	T* B=mycalloc(N*N, T);
	for(long i=0;i<N;i++){
		B[i+i*N]=1;
	}
	Z(posv)(&uplo, &N, &N, P(A), &N, B, &N, &info);
	if(info!=0){
		error("posv_ failed, info=%td.\n", info);
	}else{
		memcpy(P(A), B, sizeof(T)*N*N);
	}
	free(B);
}
/**
   out of place version of dinvspd_inplace

   @param[in] A The SPD matrix.
   @return Newly allocated inverse; the caller frees it. NULL if A is NULL.
*/
X(mat)* X(invspd)(const X(mat)* A){
	if(!A) return NULL;
	X(mat)* out=NULL;
	X(cp)(&out, A);
	X(invspd_inplace)(out);
	return out;
}
/**
   inplace invert a general square matrix using lapack dgesv_

   @param[in,out] A The square matrix; replaced by its inverse. Nothing is done if NULL or empty.
   Its content is undefined if the inversion fails.
*/
void X(inv_inplace)(X(mat)* A){
	if(!A||!A->nx||!A->ny) return;
	if(A->nx!=A->ny){
		error("Must be a square matrix, but is %ldx%ld\n", A->nx, A->ny);
		return;
	}
	ptrdiff_t info=0, N=A->nx;
	T* B=mycalloc(N*N, T);
	for(int i=0;i<N;i++){
		B[i+i*N]=1;
	}
	ptrdiff_t* ipiv=mycalloc(N, ptrdiff_t);
	Z(gesv)(&N, &N, P(A), &N, ipiv, B, &N, &info);
	if(info!=0){
		error("dgesv_ failed, info=%td.\n", info);
	}else{
		memcpy(P(A), B, sizeof(T)*N*N);
	}
	free(B);
	free(ipiv);
}
/**
   out of place version of dinv

   @param[in] A The square matrix.
   @return Newly allocated inverse; the caller frees it. NULL if A is NULL.
*/
X(mat)* X(inv)(const X(mat)* A){
	if(!A) return NULL;
	X(mat)* out=NULL;
	X(cp)(&out, A);
	X(inv_inplace)(out);
	return out;
}
//A' is the conjugate transpose for complex types
#ifdef COMP_COMPLEX
#define TRANS_HN "cn"
#define TRANS_NH "nc"
#else
#define TRANS_HN "tn"
#define TRANS_NH "nt"
#endif
/**
   Compute A'*W, where W is either a diagonal weighting stored as a vector or a full (dense or sparse) matrix.

   @param[out] pAtW The result A'*W. Must point to NULL.
   @param[in] A The matrix.
   @param[in] W_ The weighting: a vector of length NX(A) for diagonal weighting, or a square matrix.
*/
static void X(applyAtW)(X(mat)**pAtW, const X(mat)*A, const_anyarray W_){
	if(!A) return;
	const cell *W=W_.c;
	if(ismat(W) && PN(W)==A->nx){//dense
		const X(mat) *wt=(X(mat) *)W;
		*pAtW=X(new)(A->ny, A->nx);
		for(long iy=0; iy<A->ny; iy++){
			for(long ix=0;ix<A->nx; ix++){
				P(*pAtW, iy, ix)=CONJ(P(A, ix, iy))*P(wt, ix);
			}
		}
	}else if(NY(W)==NX(W)){
		X(cellmm)(pAtW, A, W, TRANS_HN, 1);
	}else{
		error("Invalid format: A is %ldx%ld, W is %ldx%ld\n", NX(A), NY(A), NX(W), NY(W));
	}
}
/**
   compute the pseudo inverse of matrix A with weigthing of full matrix W or
   sparse matrix weighting Wsp.  For full matrix, wt can be either W or diag (W)
   for diagonal weighting.  B=inv(A'*W*A)*A'*W, where A' is the conjugate transpose for complex types.
   thres1 and thres2 are the thresholds to truncate eigenvalues, see X(svd_pow_thres).

   @param[in] A The matrix to pseudo invert.
   @param[in] W_ The weighting, dense vector (diagonal), dense or sparse matrix. NULL for identity.
   @param[in] thres1 Drop eigenvalues smaller than thres1 times the maximum eigenvalue.
   @param[in] thres2 Drop eigenvalues smaller than thres2 times the previous eigenvalue.
   @return Newly allocated pseudo inverse; the caller frees it. NULL if A is NULL.
*/
X(mat)* X(pinv_thres)(const X(mat)* A, const_anyarray W_, R thres1, R thres2){
	if(!A) return NULL;
	X(mat)* AtW=NULL;
	/*Compute cc=A'*W*A */
	X(mat) *cc=NULL;
	if(W_.c){/*Compute AtW=A'*W */
		X(applyAtW)(&AtW, A, W_);
		X(mm)(&cc, 0, AtW, A, "nn", 1);
	}else{
		X(mm)(&cc, 0, A, A, TRANS_HN, 1);
	}
	if(X(hasnan)(cc)){
		writebin(cc, "cc_isnan");
		writebin(A, "A_isnan");
		writebin(AtW, "AtW_isnan");
		writebin(W_, "W_isnan");
	}
	/*Compute inv of cc */
	X(svd_pow_thres)(cc, -1, thres1, thres2);/*invert the matrix using SVD. safe with small eigen values. */
	X(mat)* out=NULL;
	/*Compute (A'*W*A)*A'*W */
	if(AtW){
		X(mm) (&out, 0, cc, AtW, "nn", 1);
		X(free)(AtW);
	}else{
		X(mm) (&out, 0, cc, A, TRANS_NH, 1);
	}
	X(free)(cc);
	return out;
}
/**
   Wrap dpinv_thres with default parameters thres1=1e-7 and thres2=1e-3.

   @param[in] A The matrix to pseudo invert.
   @param[in] W The weighting, dense vector (diagonal), dense or sparse matrix. NULL for identity.
   @return Newly allocated pseudo inverse; the caller frees it. NULL if A is NULL.
*/
X(mat) *X(pinv)(const X(mat) *A, const_anyarray W){
	return X(pinv_thres)(A, W, 1e-7, 1e-3);
}
/**
   computes out=out*alpha+exp(A*beta) using scaling and squaring method.
   Larger scaling is more accurate but slower. Tested against matlab expm

   First, scaling the matrix by 2^-n times so it is smaller than 1/threshold.
   Then compute exp(A*beta*2^-n) using Tylor expansion.
   Then compute the final answer by taking exponential of 2^n.

   Here threshold is 10 and n=ceil(log2(10*|beta|*max(absmax(A), ||A||_F))) (at least 0), where ||A||_F
   is the Frobenius norm, an upper bound of the 2-norm. The
   Taylor series is truncated after the term of power 9, and the result is squared n times.

   @param[in,out] out Output matrix; allocated if NULL, otherwise scaled by alpha and accumulated into.
   @param[in] alpha Scaling of the existing out.
   @param[in] A The matrix.
   @param[in] beta Scaling of A inside the exponential.
*/
void X(expm)(X(mat)** out, R alpha, const X(mat)* A, R beta){
	const int accuracy=10;//How many terms in Taylor expansion to evaluate
	const R threshold=10;
	X(mat)* m_small=0;
	X(mat)* m_exp1=0, * m_power=0, * m_power1=0;
	//first determine the scaling needed
	int scaling=0;
	{
		R norm=X(norm)(A)*sqrt((R)A->ny);//Frobenius norm
		R max2=X(absmax)(A);
		if(norm<max2){
			norm=max2;
		}
		double s=ceil(log2(fabs(norm*beta*threshold)));//-inf for a zero matrix
		scaling=(s>0&&s<INT_MAX)?(int)s:0;
	}
	X(add)(&m_small, 0, A, beta*exp2(-scaling));
	X(mat)* result=X(new)(A->nx, A->ny);
	X(addI)(result, 1);
	X(cp)(&m_power, m_small);
	//Compute the exponential using Taylor expansion.
	R factorial_i=1.0;
	for(int i=1; i<accuracy; i++){
		factorial_i*=i;
		//m_exp += M_power/factorial(i)
		X(add)(&result, 1., m_power, 1./(factorial_i));
		//m_power *= m_small;
		X(mm)(&m_power1, 0, m_power, m_small, "nn", 1);
		X(cp)(&m_power, m_power1);
	}
	//squaring step
	for(int i=0; i<scaling; i++){
		X(cp)(&m_exp1, result);
		X(mm)(&result, 0, m_exp1, m_exp1, "nn", 1);
	}
	X(add)(out, alpha, result, 1);
	if(X(hasnan)(*out)){
		dbg("scaling=%d. exp2=%g\n", scaling, exp2(-scaling));
		writebin(A, "error_expm_%f", beta);
		error("expm returns NaN\n");
	}
	X(free)(m_small);
	X(free)(m_exp1);
	X(free)(m_power);
	X(free)(m_power1);
	X(free)(result);
}
/**
   compute inv(dmcc(A, wt))

   @param[in] A The matrix.
   @param[in] wt The diagonal weighting.
   @return Newly allocated inverse of A'*diag(wt)*A; the caller frees it.
*/
X(mat)* X(imcc)(const X(mat)* A, const X(mat)* wt){
	X(mat)* mcc=X(mcc)(A, wt);
	X(invspd_inplace)(mcc);
	return mcc;
}
/**
   Compute the cholesky decomposition of a symmetric semi-definit dense matrix.

   @param[in] A The symmetric matrix.
   @return Newly allocated lower triangular factor L with A=L*L'; the caller frees it. NULL if A is NULL.
*/
X(mat)* X(chol)(const X(mat)* A){
	if(!A) return NULL;
	if(A->nx!=A->ny){
		error("dchol requires square matrix\n");
		return NULL;
	}
	X(mat)* B=X(dup)(A);
	if(A->nx==1){
		P(B,0)=sqrt(P(B,0));
		return B;
	}
	ptrdiff_t n=B->nx;
	ptrdiff_t info=0;//some take 4 byte, some take 8 byte in 64 bit machine.
	Z(potrf)("L", &n, P(B), &n, &info);
	if(info){
		writebin(A, "error_chol_A");
		if(A->nx+A->ny<20){
			X(show)(A, "chol_A");
		}
		if(info<0){
			error("The %td-th parameter has an illegal value\n", -info);
		} else{
			error("The leading minor of order %td is not posite definite\n", info);
		}
	} else{/*Zero out the upper diagonal. For some reason they are not zero. */
		X(mat)* Bp=B;
		for(long iy=0; iy<A->ny; iy++){
			for(long ix=0; ix<iy; ix++){
				P(Bp, ix, iy)=0;
			}
		}
	}
	return B;
}
DEF_ENV_FLAG(SVD_SDD_THRES, 0);//Set the threshold to enable using SDD stead of SVD
/**
   Compute SVD of a general matrix A.
   A=U*diag(S)*V';
   diag(S) is returned.

   @param[out] U Newly allocated left singular vectors; the caller frees it. May be NULL to skip.
   @param[out] Sdiag Newly allocated singular values in descending order; the caller frees it. May be NULL to
   skip.
   @param[out] VT Newly allocated transpose of right singular vectors; the caller frees it. May be NULL to
   skip.
   @param[in] A The matrix.
*/
void X(svd)(X(mat)** U, XR(mat)** Sdiag, X(mat)** VT, const X(mat)* A){
	if(isempty(A)){
		if(U) *U=0;
		if(VT) *VT=0;
		if(Sdiag) *Sdiag=0;
		return;
	}
//#if !defined(COMP_SINGLE) && !defined(COMP_COMPLEX)
	if(NX(A)>500&&NX(A)>=NY(A)&&!XG(svd)(U, Sdiag, VT, A)){//GPU if enabled; it requires nx>=ny
		return;
	}
//#endif
	int fd=-1;
	if(A->nx>2048&&OMP_IN_PARALLEL){
	//Prevent multiple processes class gesvd simultaneously.
		char fnlock[PATH_MAX];
		snprintf(fnlock, PATH_MAX, "%s/%s", TEMP, "svd");
		fd=lock_file(fnlock, 1);
	}
	ptrdiff_t M=(ptrdiff_t)A->nx;
	ptrdiff_t N=(ptrdiff_t)A->ny;
	/*if((Sdiag&&*Sdiag)||(U&&*U)||(VT&&*VT)){
	warning("Sdiag,U,VT should all be NULL. discard their value\n");
	}*/
	X(mat)* tmp=X(dup)(A);
	ptrdiff_t nsvd=M<N?M:N;
	XR(mat)* s=XR(new)(nsvd, 1);
	X(mat)* u=X(new)(M, nsvd);
	X(mat)* vt=X(new)(nsvd, N);
	ptrdiff_t lwork=-1;
	T work0[1];
	ptrdiff_t info=0;
	
	char jobuv='S';
	if(SVD_SDD_THRES&&M>SVD_SDD_THRES){
		ptrdiff_t nmax=M<N?N:M;
		ptrdiff_t* iwork=mymalloc(nmax*8, ptrdiff_t);
		info("(dgesdd)");
#ifdef COMP_COMPLEX
		R* rwork=0;
		Z(gesdd)(&jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work0, &lwork, rwork, iwork, &info);
#else
		Z(gesdd)(&jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work0, &lwork, iwork, &info);
#endif
		lwork=(ptrdiff_t)REAL(work0[0]);
		T* work1=mymalloc(lwork, T);
#ifdef COMP_COMPLEX
		rwork=mymalloc(nsvd*MAX(5*nsvd+7, 2*nmax+2*nsvd+1), R);
		Z(gesdd)(&jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work1, &lwork, rwork, iwork, &info);
		free(rwork);
#else
		Z(gesdd)(&jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work1, &lwork, iwork, &info);
#endif
		free(work1);
		free(iwork);
	} else{
#ifdef COMP_COMPLEX
		R* rwork=0;
		Z(gesvd)(&jobuv, &jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work0, &lwork, rwork, &info);
#else
		Z(gesvd)(&jobuv, &jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work0, &lwork, &info);
#endif
		lwork=(ptrdiff_t)REAL(work0[0]);
		T* work1=mymalloc(lwork, T);
#ifdef COMP_COMPLEX
		rwork=mymalloc(nsvd*5, R);
		Z(gesvd)(&jobuv, &jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work1, &lwork, rwork, &info);
		free(rwork);
#else
		Z(gesvd)(&jobuv, &jobuv, &M, &N, P(tmp), &M, P(s), P(u), &M, P(vt), &nsvd, work1, &lwork, &info);
#endif
		free(work1);
	}
	if(info){
		writebin(A, "A_svd_failed");
		if(info<0){
			error("The %td-th argument has an illegal value\n", info);
		} else{
			error("svd: dbdsqr doesn't converge. info is %td\n", info);
		}
	}
	if(Sdiag) *Sdiag=s; else XR(free)(s);
	if(U) *U=u; else X(free)(u);
	if(VT) *VT=vt; else X(free)(vt);
	X(free)(tmp);
	if(fd>=0){
		close(fd);
	}
}
/**
   Compute SVD with caching. The result is cached in svd/ when A has more than 512 rows.

   @param[out] U Newly allocated left singular vectors; the caller frees it.
   @param[out] Sdiag Newly allocated singular values; the caller frees it.
   @param[out] VT Newly allocated transpose of right singular vectors; the caller frees it.
   @param[in] A The matrix.
*/
void X(svd_cache)(X(mat)** U, XR(mat)** Sdiag, X(mat)** VT, const X(mat)* A){
	char fnsvd[PATH_MAX];
	int do_cache=0;
	if(A->nx>512){
		//Cache the result
		uint32_t key=0;
		key=hashlittle(P(A), A->nx*A->ny*sizeof(T), key);
		do_cache=1;
		snprintf(fnsvd, sizeof(fnsvd), "svd/svd_%ld_%u.bin", A->nx, key);
	}
	if(!do_cache){
		X(svd)(U, Sdiag, VT, A);
	} else{
		cell* in=0;
		CACHE_FILE(in, fnsvd, readbin, 
				({X(svd)(U, Sdiag, VT, A);
					in=cellnew(3, 1);
					P(in,0)=(cell *)*U;
					P(in,1)=(cell *)*Sdiag;
					P(in,2)=(cell *)*VT;}),
				writebin);
		*U=X(mat_cast)(P(in,0)); P(in,0)=0;
		*Sdiag=XR(mat_cast)(P(in,1)); P(in,1)=0;
		*VT=X(mat_cast)(P(in,2)); P(in,2)=0;
		cellfree(in);
	}
}
/**
   computes pow(A,power) in place using svd.
   Eigenvalues that are smaller than thres1 * max eigen value or smaller than thres2 * previous eigen value
   (sorted descendantly) are dropped together with all smaller ones. A zero threshold is disabled.

   With A=U*S*V', the result is V*S^power*U' (conjugate transpose for complex), using the singular values
   in place of the eigenvalues. This is the (truncated) pseudo inverse for power=-1 for any square A, but is
   pow(A,power) for other powers only if A is symmetric (Hermitian) positive semi-definite, where U=V.

   @param[in,out] A The square matrix.
   @param[in] power power of eigen values. usually -1 for inverse
   @param[in] thres1 SVD inverse threshold relative to the maximum eigen value.
   @param[in] thres2 SVD inverse threshold relative to the previous eigen value.
*/
void X(svd_pow_thres)(X(mat)* A, R power, R thres1, R thres2){
	if(isempty(A)) return;
	//dbg("svd_pow: thresholds are %g, %g\n", thres1, thres2);
//#if !defined(COMP_SINGLE) && !defined(COMP_COMPLEX)
	if(NX(A)>500&&!XG(svd_pow)(A, power, thres1, thres2)){//GPU if enabled
		return;
	}
//#endif
	XR(mat)* Sdiag=NULL;
	X(mat)* U=NULL;
	X(mat)* VT=NULL;
	X(svd)(&U, &Sdiag, &VT, A);

	/*eigen values below the threshold will not be used. the first is the biggest. */
	R maxeig=P(Sdiag,0);
	R thres10=fabs(thres1)*maxeig;
	R thres20=(thres2)*maxeig;
	for(long i=0; i<NX(Sdiag); i++){
		if((!thres1 || P(Sdiag, i)>thres10) && (!thres2 || P(Sdiag, i)>thres20)){
			thres20=P(Sdiag,i)*(thres2);
			P(Sdiag,i)=pow(P(Sdiag,i), power);
		} else{
			//dbg("cpu: crop at %ld out of %ld singular values. Values are %g %g %g %g. Thresholds are %g, %g\n", i, NX(Sdiag), maxeig, pow(P(Sdiag, i-2), 1./power),pow(P(Sdiag, i-1),1./power), P(Sdiag, i), thres1, thres2);
			for(; i<NX(Sdiag); i++){
				P(Sdiag,i)=0;
			}
			break;
		}
	}
	X(muldiag)(U, Sdiag);
#ifdef COMP_COMPLEX
	X(mm)(&A, 0, VT, U, "cc", 1);
#else
	X(mm)(&A, 0, VT, U, "tt", 1);
#endif
	X(free)(U);
	X(free)(VT);
	XR(free)(Sdiag);
}
/**
   Wrap svd_pow2 with default parameters thres1=1e-7 and thres2=1e-3.

   @param[in,out] A The square matrix.
   @param[in] power power of eigen values. usually -1 for inverse
*/
void X(svd_pow)(X(mat) *A, R power){
	return X(svd_pow_thres)(A,power,1e-7,1e-3);
}	
