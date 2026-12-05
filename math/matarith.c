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
#include <float.h>
#include "random.h"
#include "mathdef.h"
#include "defs.h"/*Defines T, X, etc */
/**
   \file matarith.c
   Element-wise arithmetic, scaling, norms, and conversions between real and complex arrays.
*/

/*
	Math routines that are not applicable to integers and therefore not included in mat.c
*/
/**
   Scale each element of A by w.

   @param[in,out] A The matrix to scale in place.
   @param[in] w The scaling factor.
*/
void X(scale)(X(mat)* A, R w){
	if(!A || !check_mat(A)) return;
	if(w==(T)0){
		if(P(A)) memset(P(A), 0, sizeof(T)*A->nx*A->ny);
	} else{
		OMP_SIMD()
		for(long i=0; i<A->nx*A->ny; i++){
			P(A, i)*=w;
		}
	}
}
/**
   Normalize the sum of A to sum.

   @param[in,out] A The matrix to normalize in place.
   @param[in] sum The target sum.
*/
void X(normalize_sum)(X(mat) *A, T sum){
	if(A) X(scale)(A, REAL(sum/X(sum)(A)));
}
/**
   Normalize the sum of abs(A) to sum.

   @param[in,out] A The matrix to normalize in place.
   @param[in] sum The target sum of absolute values.
*/
void X(normalize_sumabs)(X(mat) *A, R sum){
	if(A) X(scale)(A, sum/X(sumabs)(A));
}
/**
   Check for NaN in elements.

   @param[in] A The matrix.
   @return 1 if any element (real part) is NaN, 0 otherwise or if A is invalid.
*/
int X(hasnan)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	for(long i=0; i<A->nx*A->ny; i++){
		if(isnan(REAL(P(A, i)))){
			return 1;
		}
	}
	return 0;
}
/**
   Compute the 2-norm of A divided by sqrt of number of columns, i.e., sqrt(sum(abs(A).^2)/ny).

   @param[in] A The matrix.
   @return sqrt(sum(abs(A).^2)/ny), or 0 if A is invalid.
*/
R X(norm)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	return sqrt(X(sumsq)(A)/A->ny);
}
/**
   Compute the (sample) standard deviation of all elements of A.

   @param[in] A The matrix.
   @return The standard deviation, or 0 if A is invalid or has fewer than 2 elements.
*/
R X(std)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	long N=PN(A);
	if(N<2) return 0;
	T mean=X(sum)(A)/(R)N;
	RD var=0;//two pass to avoid cancellation
	for(long i=0; i<N; i++){
		var+=ABS2(P(A, i)-mean);
	}
	return (R)sqrt(var/(N-1));
}
/**
   Fill A with random uniform numbers between [0, 1)*max.

   @param[out] A The matrix to fill.
   @param[in] max The upper bound.
   @param[in,out] rstat The random stream.
*/
void X(randu)(X(mat)* A, const T max, rand_t* rstat){
	if(!check_mat(A)){
		warning("Input is not valid");
		return;
	}
	for(long i=0; i<A->nx*A->ny; i++){
		P(A, i)=RANDU(rstat)*max;
	}
}
/**
   Fill A with random normal distribution numbers with
   standard deviation of sigma.

   @param[out] A The matrix to fill.
   @param[in] sigma The standard deviation.
   @param[in,out] rstat The random stream.
*/
void X(randn)(X(mat)* A, const T sigma, rand_t* rstat){
	if(!check_mat(A)){
		warning("Input is not valid");
		return;
	}
	for(long i=0; i<A->nx*A->ny; i++){
		P(A, i)=RANDN(rstat)*sigma;
	}
}
/**
   Compute the dot product (inner product) of A and B without conjugation.

   @param[in] A The first matrix.
   @param[in] B The second matrix. Must have the same size as A.
   @return sum(A.*B), or 0 if A or B is NULL or empty, or if they do not match (error is raised).
*/
T X(dot)(const X(mat)* A, const X(mat)* B){
	if(!A||!B||!PN(A)||!PN(B)||!check_match(A, B)) return 0;
	TD out=0;
	OMP_SIMD_R(reduction(+:out))
	for(long i=0; i<A->nx*A->ny; i++){
		out+=P(A, i)*P(B, i);
	}
	if(isnan(REAL(out))){
		X(show)(A, "inn_A");
		X(show)(B, "inn_B");
		error("X(dot): NaN found\n");
	}
	return (T)out;
}
/**
   Compute weighted dot product a'*(w*b).

   @param[in] a The left vector of length w->nx.
   @param[in] w The weighting matrix.
   @param[in] b The right vector of length w->ny.
   @return a'*w*b, or 0 if input is invalid.
*/
T X(wdot)(const T* a, const X(mat)* w, const T* b){
	if(!check_mat(w)||!a||!b) return 0;
	TD res=0;
	for(long j=0; j<w->ny; j++){
		OMP_SIMD_R(reduction(+:res))
		for(long i=0; i<w->nx; i++){
			res+=P(w, i, j)*a[i]*b[j];
		}
	}
	if(isnan(REAL(res))){
		writebin(w, "wdot_w");
		writearr("wdot_a", 1, sizeof(T), M_T, NULL, a, w->nx, 1);
		writearr("wdot_b", 1, sizeof(T), M_T, NULL, b, w->ny, 1);
		error("NaN found.\n");
	}
	return (T)res;
}
/**
   Compute component wise multiply A=A.*B

   @param[in,out] A The matrix to multiply in place.
   @param[in] B The multiplier. Must match A in size.
*/
void X(cwm)(X(mat)* restrict A, const X(mat)* restrict B){
	if(!check_mat(A, B)||!check_match(A, B)){
		error("Input is not valid\n");
		return;
	}
OMP_SIMD()
	for(long i=0; i<B->nx*B->ny; i++){
		P(A, i)*=P(B, i);
	}
}
/**
   Compute component wise multiply A=A.*(B1*wt1+B2*wt2)
*/
/*
void X(cwm2)(X(mat)* restrict A, const X(mat)* B1, R wt1, const X(mat)* B2, R wt2){
	if(!check_mat(A)){
		warning("A is not valid\n");
		return;
	}
	int has_b1=B1&&wt1&&check_match(A, B1);
	int has_b2=B2&&wt2&&check_match(A, B2);
	if(has_b1&&has_b2){
OMP_SIMD()
		for(long i=0; i<B1->nx*B1->ny; i++){
			P(A, i)*=(P(B1, i)*wt1+P(B2, i)*wt2);
		}
	} else if(has_b1){
OMP_SIMD()
		for(long i=0; i<B1->nx*B1->ny; i++){
			P(A, i)*=P(B1, i)*wt1;
		}
	} else if(has_b2){
OMP_SIMD()
		for(long i=0; i<B2->nx*B2->ny; i++){
			P(A, i)*=P(B2, i)*wt2;
		}
	}
}
*/

/**
   component-wise multiply of three matrices.
   A=A.*W.*(B1*wt1+B2*wt2)
*/
/*void X(cwm3)(X(mat)* restrict A, const X(mat)* restrict W,
	const X(mat)* restrict B1, R wt1, const X(mat)* restrict B2, R wt2){
	if(!check_mat(A)){
		warning("A is not valid\n");
		return;
	}
	if(!W){
		X(cwm2)(A, B1, wt1, B2, wt2);
	} else{
		int has_b1=B1&&wt1&&check_match(A, B1);
		int has_b2=B2&&wt2&&check_match(A, B2);
		if(has_b1&&has_b2){
			OMP_SIMD()
			for(long i=0; i<B1->nx*B1->ny; i++){
				P(A, i)*=P(W, i)*(P(B1, i)*wt1+P(B2, i)*wt2);
			}
		} else if(has_b1){
			OMP_SIMD()
			for(long i=0; i<B1->nx*B1->ny; i++){
				P(A, i)*=P(W, i)*P(B1, i)*wt1;
			}
		} else if(has_b2){
			OMP_SIMD()
			for(long i=0; i<B2->nx*B2->ny; i++){
				P(A, i)*=P(W, i)*P(B2, i)*wt2;
			}
		}
	}
}
*/
/**
   Component-wise multiply each column of A with B
   A(:,i)=A(:,i).*B;

   @param[in,out] A The matrix to multiply in place.
   @param[in] B The column vector. Must have A->nx rows. Nothing is done if it does not match.
*/
void X(cwmcol)(X(mat)* restrict A, const X(mat)* restrict B){
	if(check_mat(A, B)&&A->nx==B->nx&&B->ny==1){
		T* B1=P(B);
		for(long iy=0; iy<A->ny; iy++){
			OMP_SIMD()
			for(long ix=0; ix<A->nx; ix++){
				P(A, ix, iy)*=B1[ix];
			}
		}
	}
}
/**
   component-wise multiply of columns of A with combination of B1 and B2:
   A(:,i)=A(:,i)*(B1*wt1+B2*wt2);
*/
/*void X(cwmcol2)(X(mat)* restrict A,
	const X(mat)* restrict B1, const R wt1,
	const X(mat)* restrict B2, const R wt2){
	if(!check_mat(A)){
		warning("A is not valid\n");
		return;
	}
	int has_b1=check_mat(B1)&&wt1&&(A->nx==B1->nx)&&(B1->ny==1);
	int has_b2=check_mat(B2)&&wt2&&(A->nx==B2->nx)&&(B2->ny==1);
	if(has_b1&&has_b2){
		for(long ix=0; ix<A->nx; ix++){
			T junk=P(B1, ix)*wt1+P(B2, ix)*wt2;
			//OMP_SIMD()
			for(long iy=0; iy<A->ny; iy++){
				P(A, ix, iy)*=junk;
			}
		}
	} else if(has_b1){
		for(long ix=0; ix<A->nx; ix++){
			T junk=P(B1, ix)*wt1;
			//OMP_SIMD()
			for(long iy=0; iy<A->ny; iy++){
				P(A, ix, iy)*=junk;
			}
		}
	} else if(has_b2){
		X(cwmcol2)(A, B2, wt2, B1, wt1);
	}
}
*/
/**
   component wise multiply of 2d complex matrix A,W and 1d vector B.
   A(:,i)=A(:,i).*W(:,i).*B;
*/
/*void X(cwm3col)(X(mat)* restrict A, const X(mat)* restrict W,
	const X(mat)* restrict B1, const R wt1,
	const X(mat)* restrict B2, const R wt2){

	if(!W){
		X(cwmcol2)(A, B1, wt1, B2, wt2);
	} else{
		int has_b1=check_mat(B1)&&wt1&&(A->nx==B1->nx)&&(B1->ny==1);
		int has_b2=check_mat(B2)&&wt2&&(A->nx==B2->nx)&&(B2->ny==1);
		if(has_b1&&has_b2){
			T* B1p=P(B1);
			T* B2p=P(B2);
			for(long iy=0; iy<A->ny; iy++){
				OMP_SIMD()
				for(long ix=0; ix<A->nx; ix++){
					P(A, ix, iy)=P(A, ix, iy)*P(W, ix, iy)*(B1p[ix]*wt1+B2p[ix]*wt2);
				}
			}
		} else if(has_b1){
			T* B1p=P(B1);
			for(long iy=0; iy<A->ny; iy++){
				OMP_SIMD()
				for(long ix=0; ix<A->nx; ix++){
					P(A, ix, iy)=P(A, ix, iy)*P(W, ix, iy)*B1p[ix]*wt1;
				}
			}
		} else if(has_b2){
			X(cwm3col)(A, W, B2, wt2, B1, wt1);
		}
	}
}*/
/**
   Component wise multiply each row of A with B.
   A(i,:)=A(i,:).*B'

   @param[in,out] A The matrix to multiply in place.
   @param[in] B The column vector with A->ny elements. Element i multiplies column i of A.
*/
void X(cwmrow)(X(mat)* restrict A, const X(mat)* restrict B){
	if(!A||!B||!check(A->ny==B->nx&&B->ny==1)){
		warning("Input is not valid\n");
		return;
	}
	T* B1=P(B);
	for(long iy=0; iy<A->ny; iy++){
		T junk=B1[iy];
		OMP_SIMD()
		for(long ix=0; ix<A->nx; ix++){
			P(A, ix, iy)*=junk;
		}
	}
}
/**
   component-wise multiply of rows of A with combination of B1 and B2:
   A(i,:)=A(i,:).*(B1*wt1+B2*wt2);
*/
/*void X(cwmrow2)(X(mat)* restrict A,
	const X(mat)* restrict B1, const R wt1,
	const X(mat)* restrict B2, const R wt2){
	if(!check_mat(A)){
		warning("A is not valid\n");
		return;
	}
	int has_b1=check_mat(B1)&&wt1&&check(A->nx==B1->ny&&B1->nx==1);
	int has_b2=check_mat(B2)&&wt2&&check(A->nx==B2->ny&&B2->nx==1);

	if(has_b1&&has_b2){
		for(long iy=0; iy<A->ny; iy++){
			T junk=P(B1, iy)*wt1+P(B2, iy)*wt2;
			OMP_SIMD()
			for(long ix=0; ix<A->nx; ix++){
				P(A, ix, iy)*=junk;
			}
		}
	} else if(has_b1){
		for(long iy=0; iy<A->ny; iy++){
			T junk=P(B1, iy)*wt1;
			OMP_SIMD()
			for(long ix=0; ix<A->nx; ix++){
				P(A, ix, iy)*=junk;
			}
		}
	} else if(has_b2){
		X(cwmrow2)(A, B2, wt2, B1, wt1);
	}
}
*/
/**
   Component wise division B=B./A. NaN results (e.g., 0/0) are replaced by 'value'.

   @param[in,out] B The numerator, replaced by the result.
   @param[in] A The denominator.
   @param[in] value The value to use when the result is NaN (e.g., 0/0).
*/
void X(cwdiv)(X(mat)* B, const X(mat)* A, T value){
	if(!check_match(A, B)){
		warning("Input does not match\n");
		return;
	}
	OMP_SIMD()
	for(long i=0; i<A->nx*A->ny; i++){
		P(B, i)/=P(A, i);
		if(isnan(REAL(P(B, i)))) P(B, i)=value;
	}
}
/**
   Compute the relative difference between two matrices as
   sqrt(sum(abs(A-B).^2)*2/(X(norm)(A)+X(norm)(B))). For debugging purpose.

   @param[in] A The first matrix.
   @param[in] B The second matrix.
   @return The relative difference, or -1 if A and B do not match or the result is NaN.
*/
T X(reldiff)(const X(mat)* A, const X(mat)* B){
	if(!check_match(A, B)) return -1;
	T d=sqrt(X(sumdiffsq)(A, B)*2/(X(norm)(A)+X(norm)(B)));
	return isnan(REAL(d))?-1:d;
}
/**
   Limit numbers in A to within [min, max]. used for DM clipping.

   @param[in,out] A The matrix to clip in place. Only the real part is compared.
   @param[in] min The lower limit.
   @param[in] max The upper limit.
   @return The number of elements clipped.
*/
int X(clip)(X(mat)* restrict A, R min, R max){
	if(!A) return 0;
	if(isinf(min)&&isinf(max)) return 0;
	if(max<=min){
		error("upper light should be larger than lower limit\n");
		return 0;
	}
	T* restrict Ap=P(A);
	int nclip=0;
	OMP_SIMD_R(reduction(+:nclip))
	for(long i=0; i<A->nx*A->ny; i++){
		R Ar=REAL(Ap[i]);
		if(Ar>max){
			Ap[i]=max;
			nclip++;
		} else if(Ar<min){
			Ap[i]=min;
			nclip++;
		}
	}
	return nclip;
}
/**
   A=A*B, where diag(B)=s.

   @param[in,out] A The matrix to multiply in place.
   @param[in] s The diagonal of B with A->ny elements.
*/
void X(muldiag)(X(mat) *restrict A, const XR(mat) *restrict s){
	assert(A->ny==s->nx&&s->ny==1);
	const R *restrict ps=P(s);
	for(long iy=0; iy<A->ny; iy++){
		OMP_SIMD()
			for(long ix=0; ix<A->nx; ix++){
				P(A, ix, iy)*=ps[iy];
			}
	}
}
/**
   Raise all elements to power 'power'.

   @param[in,out] A The matrix, modified in place.
   @param[in] power The exponent.
*/
void X(cwpow)(X(mat)* A, R power){
	if(!A) return;
	OMP_SIMD()
	for(long i=0; i<A->nx*A->ny; i++){
		P(A, i)=POW(P(A, i), power);
	}
}
/**
   Compute exponential of all elements after scaling by alpha.

   @param[in,out] A The matrix, modified in place.
   @param[in] alpha The scaling factor.
*/
void X(cwexp)(X(mat)* A, R alpha){
	if(!A) return;
	OMP_SIMD()
	for(long i=0; i<A->nx*A->ny; i++){
		P(A, i)=EXP(P(A, i)*alpha);
	}
}
/**
   Raise all elements above thres*maxabs(A) to pow power. Set others to zero.

   @param[in,out] A The matrix, modified in place.
   @param[in] power The exponent.
   @param[in] thres The threshold relative to the maximum absolute value.
*/
void X(cwpow_thres)(X(mat)* restrict A, R power, R thres){
	thres*=X(absmax)(A);
	//OMP_SIMD()
	for(long i=0; i<A->nx*A->ny; i++){
		if(ABS(P(A, i))>thres){
			P(A, i)=POW(P(A, i), power);
		} else{
			P(A, i)=0;
		}
	}
}
/**
   Add val to diagonal values of A.

   @param[in,out] A The matrix, modified in place.
   @param[in] val The value to add.
*/
void X(addI)(X(mat)*restrict A, T val){
	if(!A) return;
	if(A->nx!=A->ny)
		warning("daddI: A is not square\n");
	long M=A->nx<A->ny?A->nx:A->ny;
	OMP_SIMD()
	for(long i=0; i<M; i++){
		P(A, i, i)+=val;
	}
}
/**
   compute B=bc*B+ac*A
   behavior changed on 2009-11-02. if A is NULL, don't do anything.

   @param[in,out] B0 The matrix B. Allocated if NULL.
   @param[in] bc The scaling factor of B.
   @param[in] A The matrix to add. Nothing is done if it is NULL or empty.
   @param[in] ac The scaling factor of A. If it is 0, B is only scaled by bc.
*/
void X(add)(X(mat)** B0, T bc, const X(mat)* A, const T ac){
	if(A&&A->nx){
		if(!*B0){
			bc=0;/*no bother to accumulate. */
			X(init)(B0, A->nx, A->ny);
		}else if(PN(A) != PN(*B0)){
			error("A is %ldx%ld, B is %ldx%ld. They should match in size.\n",
				NX(A), NY(A), NX(*B0), NY(*B0));
			return;
		}
		if(ac!=(T)0){
			X(mat) * restrict B=*B0;
			if(bc!=(T)0){
				OMP_SIMD()
				for(long i=0; i<PN(A); i++){
					P(B, i)=P(B, i)*bc+P(A, i)*ac;
				}
			} else{
				if(ac==(T)1){
					X(cp)(B0, A);
				} else{/*just assign */
					OMP_SIMD()
					for(long i=0; i<PN(A); i++){
						P(B, i)=P(A, i)*ac;
					}
				}
			}
		}else if(bc!=(T)1){/*B=bc*B */
			X(mat) * restrict B=*B0;
			OMP_SIMD()
			for(long i=0; i<PN(B); i++){
				P(B, i)*=bc;
			}
		}
	}
}
/**
   Compute B[:,icol]=bc*B[:,icol]+ac*A where A is vector.

   @param[in,out] B The matrix B. Must already exist.
   @param[in] icol The column index of B.
   @param[in] bc The scaling factor of B[:,icol].
   @param[in] A The column vector with B->nx elements.
   @param[in] ac The scaling factor of A. Nothing is done if it is zero.
*/
void X(addcol)(X(mat) *B, long icol, T bc, const X(mat) *A, const T ac){
	if(NX(A)&&ac!=(T)0){
		if(!B||NY(A)>1||icol<0){
			error("only support adding a vector to an existing matrix\n");
			return;
		}else if(NX(A)!=NX(B)||NY(B)<=icol){
			error("Mismatch: A is %ldx%ld, B is %ldx%ld. icol is %ld.\n",
				NX(A), NY(A), NX(B), NY(B), icol);
			return;
		}
		if(bc!=(T)0){
			OMP_SIMD()
				for(long i=0; i<NX(A); i++){
					P(B, i, icol)=P(B, i, icol)*bc+P(A, i)*ac;
				}
		} else{
			if(ac==(T)1){
				OMP_SIMD()
					for(long i=0; i<NX(A); i++){
						P(B, i, icol)=P(A, i);
					}
			} else{/*just assign */
				OMP_SIMD()
					for(long i=0; i<NX(A); i++){
						P(B, i, icol)=P(A, i)*ac;
					}
			}
		}
	}
}
/**
   Compute B=bc*B+ac*A. Use smallest dimension of both.
   behavior changed on 2009-11-02. if A is NULL or ac is 0, don't do anything.

   @param[in,out] B0 The matrix B. Allocated if NULL.
   @param[in] bc The scaling factor of B.
   @param[in] A The matrix to add.
   @param[in] ac The scaling factor of A.
*/
void X(add_relax)(X(mat)** B0, T bc, const X(mat)* A, const T ac){
	if(A&&A->nx&&ac!=(T)0){
		if(!*B0){
			bc=0;/*no bother to accumulate. */
			X(init)(B0, A->nx, A->ny);
		}
		X(mat)* restrict B=*B0;
		long nx=MIN(A->nx, B->nx);
		long ny=MIN(A->ny, B->ny);
		for(long iy=0; iy<ny; iy++){
			OMP_SIMD()
			for(long ix=0; ix<nx; ix++){
				P(B, ix, iy)=P(B, ix, iy)*bc+P(A, ix, iy)*ac;
			}
		}
	}
}
/**
   Add a scalar to each element of matrix.

   @param[in,out] A The matrix, modified in place.
   @param[in] ac The scalar to add.
*/
void X(adds)(X(mat)*restrict A, const T ac){
	if(!A||!A->nx||ac==(T)0) return;
	OMP_SIMD()
	for(long i=0; i<A->nx*A->ny; i++){
		P(A, i)+=ac;
	}
}
/**
   Do a component wise log10 on each element of A.

   @param[in,out] A The matrix, modified in place.
*/
void X(cwlog10)(X(mat)* A){
	R ratio=1./log(10);
	OMP_SIMD()
	for(long i=0; i<A->nx*A->ny; i++){
		P(A, i)=LOG(P(A, i))*ratio;
	}
}
/**
   Do a component wise natural log on each element of A.

   @param[in,out] A The matrix, modified in place.
*/
void X(cwlog)(X(mat)* A){
	OMP_SIMD()
	for(long i=0; i<A->nx*A->ny; i++){
		P(A, i)=LOG(P(A, i));
	}
}

/*
   The following are functions that are only useful for complex mat only

   notice that fma and modf are slower than native functions.
 */

#ifdef COMP_COMPLEX
/*The following are for complex types only*/
/**
   component-wise multiply A with conjugate of B: A=A.*conj(B);

   @param[in,out] A Matrix multiplied in place.
   @param[in] B Matrix whose conjugate multiplies A.
*/
void X(cwmc)(X(mat)* restrict A, const X(mat)* restrict B){
	if(!check_mat(A, B) || !B) return;
	const long ntot=A->nx*A->ny;
	for(long i=0; i<ntot; i++){
		P(A,i)*=conj(P(B,i));
	}
}
/**
   component multiply X(mat) A with XR(mat) B. A=A.*B;

   @param[in,out] A Matrix multiplied in place.
   @param[in] B Real matrix with the same number of elements as A.
*/
void X(cwmd)(X(mat)* restrict A, const XR(mat)* restrict B){
	if(!check_mat(A) || !B) return;
	const long ntot=A->nx*A->ny;
	for(long i=0; i<ntot; i++){
		P(A,i)*=P(B,i);
	}
}
/**
   Put abs square of each element into its realpart.
   A=abs(A).^2*scale;

   @param[in,out] A Matrix modified in place.
   @param[in] scale Scaling factor.
*/
void X(abs2_inplace)(X(mat)* A, R scale){
	if(!check_mat(A)) return;
	for(long i=0; i<A->nx*A->ny; i++){
		P(A,i)=ABS2(P(A,i))*scale;
	}
}
/**
   Put abs of each elemnt into its realpart. A=abs(A);

   @param[in,out] A Matrix modified in place.
*/
void X(abs_inplace)(X(mat)* A){
	if(!check_mat(A)) return;
	/*put abs to real */
	for(long i=0; i<A->nx*A->ny; i++){
		P(A,i)=ABS(P(A,i));
	}
}
/**
   Copy a XR(mat) into real part of X(mat).

   @param[in,out] A0 Output matrix. Allocated if NULL; otherwise must have the same dimension as B.
   @param[in] B Input real matrix.
*/
void X(cp_real)(X(mat)** restrict A0, const XR(mat)* restrict B){
	if(!B) return;
	X(mat)* restrict A=*A0;

	if(!A){
		*A0=A=X(new)(B->nx, B->ny);
	} else{
		assert((A->nx==B->nx&&A->ny==B->ny));
	}
	for(long i=0; i<B->nx*B->ny; i++){
		P(A,i)=P(B,i);
	}
}
/**
   Copy real part of a X(mat) to XR(mat) with optional scaling:
   A0=A0.*alpha+real(B)*beta
   The macro generates X(real_to), X(imag_to), X(abs2_to) and X(arg_to) for the
   real part, imaginary part, absolute value squared, and phase respectively.
*/

#define CMAT_TO_DMAT(name, opt)\
void X(name)(XR(mat)** restrict A0, R alpha, const X(mat)* restrict B, R beta){\
	if(!check_mat(B)) return;\
	XR(init)(A0, B->nx,B->ny);\
	XR(mat)* restrict A=*A0;\
	if(fabs(alpha)<EPS){\
		for(long i=0; i<B->nx*B->ny; i++){\
			P(A,i)=opt(P(B,i))*beta;\
		}\
	} else{\
		for(long i=0; i<B->nx*B->ny; i++){\
			P(A,i)=P(A,i)*alpha+opt(P(B,i))*beta;\
		}\
	}\
}
CMAT_TO_DMAT(real_to, REAL)
CMAT_TO_DMAT(imag_to, IMAG)
CMAT_TO_DMAT(abs2_to, ABS2)
CMAT_TO_DMAT(arg_to, CARG)
#endif //COMP_COMPLEX
