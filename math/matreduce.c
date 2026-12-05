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
#include "mathdef.h"
#include "defs.h"/*Defines T, X, etc */
/**
   \file matreduce.c
   Reductions of arrays: sum, mean, trace, minimum and maximum, sorting.
*/

#define check_vec(p,N) (p?(N?1:0):(N?(error("p is null but N is not 0\n"),0):0))

/**
   sum of a vector using pointer and length

   @param[in] p Pointer to the vector.
   @param[in] nx Number of elements.
   @return Sum of the elements.
*/
T X(vecsum)(const T *restrict p, long nx){
    TD sum=0;
    if(check_vec(p, nx)){
        for(long ix=0; ix<nx; ix++){
            sum+=p[ix];
        }
    }
    return (T)sum;
}
/**
   normalize vector so that the sum is norm.

   @param[in,out] p Pointer to the vector, scaled in place.
   @param[in] nx Number of elements.
   @param[in] norm Target sum.
*/
void X(vecnormalize_sum)(T *restrict p, long nx, T norm){
    if(!check_vec(p, nx)) return;
    T ss=norm/X(vecdot)(p,NULL,NULL,nx);
    for(int i=0; i<nx; i++){
		p[i]*=ss;
    }
}
/**
   normalize vector so that the sum of abs is norm.

   @param[in,out] p Pointer to the vector, scaled in place.
   @param[in] nx Number of elements.
   @param[in] norm Target sum of absolute values.
*/
void X(vecnormalize_sumabs)(T *restrict p, long nx, T norm){
    if(!check_vec(p, nx)) return;
    TD ss=0;
    for (long i=0; i<nx; i++){
		ss+=ABS(p[i]);
    }
    ss=norm/(T)ss;
    for(int i=0; i<nx; i++){
		p[i]*=ss;
    }
}
/**
   Compute max and min. NAN values are skipped except for the first element.
   Complex values are converted into magnitude during comparison.

   @param[in] p Pointer to the vector.
   @param[in] N Number of elements.
   @param[out] max Maximum value. May be NULL.
   @param[out] min Minimum value. May be NULL.
*/
void X(vecmaxmin)(const T *restrict p, long N, R *max, R *min){
    if(!check_vec(p, N)) return; 
    R a,b;
    long i;
#ifdef COMP_COMPLEX
    a=b=ABS(p[0]);
#else
    a=b=p[0];
#endif    
    for(i=1; i<N; i++){
#ifdef COMP_COMPLEX
	    R tmp=ABS(p[i]);
#else
	    R tmp=p[i];
#endif
#ifndef COMP_INTEGER	
	    if(!isnan(tmp))
#endif
	    {
	        if(tmp>a) a=tmp;
	        if(tmp<b) b=tmp;
	    }
    }
    if(max)*max=a; 
    if(min)*min=b; 
}
/**
   compute sum(p1.*p2.*p3). A NULL vector is treated as all ones.

   @param[in] p1 First vector. May be NULL.
   @param[in] p2 Second vector. May be NULL.
   @param[in] p3 Third (real) vector. May be NULL.
   @param[in] n Number of elements.
   @return The weighted dot product.
*/
T X(vecdot)(const T *restrict p1, const T *restrict p2, const R *restrict p3, long n){
    TD ans=0;
    if(p1 && p2 && p3){
	for(long i=0; i<n; i++) ans+=p1[i]*p2[i]*p3[i];
    }else if(!p1 && p2 && p3){
	for(long i=0; i<n; i++) ans+=p2[i]*p3[i];
    }else if(p1 && !p2 && p3){
	for(long i=0; i<n; i++) ans+=p1[i]*p3[i];
    }else if(!p1 && !p2 && p3){
	for(long i=0; i<n; i++) ans+=p3[i];
    }else if(p1 && p2 && !p3){
	for(long i=0; i<n; i++) ans+=p1[i]*p2[i];
    }else if(!p1 && p2 && !p3){
	for(long i=0; i<n; i++) ans+=p2[i];
    }else if(p1 && !p2 && !p3){
	for(long i=0; i<n; i++) ans+=p1[i];
    }else if(!p1 && !p2 && !p3){
	ans=(T)n;/*assume all ones. */
    }
    return  (T)ans;
}
/**
   find the maximum of abs of all elements using pointer and count.

   @param[in] p Pointer to the vector.
   @param[in] n Number of elements.
   @return Maximum absolute value. 0 if empty.
*/
R X(vecabsmax)(const T*restrict p, long n){
    if(!check_vec(p, n)) return 0;
    R max,min;
    X(vecmaxmin)(p, n, &max, &min);
    max=FABS(max);
    min=FABS(min);
    return max>min?max:min;
}
/**
   Calculate sum of all the elements in A.

   @param[in] A The matrix.
   @return The sum; 0 if A is invalid.
*/
T X(sum)(const X(mat)* A){
	T v=0;
	if(check_mat(A)){
		v=X(vecsum)(P(A), PN(A));
	}
	return v;
}
/**
   Calculate average of all the elements in A.

   @param[in] A The matrix.
   @return The average; 0 if A is NULL.
*/
T X(mean)(const X(mat) *A){
	if(!A) return 0;
	return X(sum)(A)/(R)PN(A);
}
/**
   compute the trace (sum of diagonal elements)

   @param[in] A The matrix.
   @return The trace; 0 if A is invalid.
*/
T X(trace)(const X(mat)* A){
	TD trace=0;
	if(check_mat(A)){
		long n=MIN(A->nx, A->ny);
		for(long i=0; i<n; i++){
			trace+=P(A, i, i);
		}
	}
	return (T)trace;
}
#ifndef COMP_COMPLEX
/**
   qsort comparison function for ascending order.

   @param[in] pA The first value.
   @param[in] pB The second value.
   @return 1, 0, or -1 if *A is greater than, equal to, or less than *B.
*/
static int sort_ascend(const void* pA, const void* pB){
	const T A=*(const T*)pA;
	const T B=*(const T*)pB;
	return (A>B)-(A<B);
}
/**
   qsort comparison function for descending order.

   @param[in] pA The first value.
   @param[in] pB The second value.
   @return -1, 0, or 1 if *A is greater than, equal to, or less than *B.
*/
static int sort_descend(const void* pA, const void* pB){
	const T A=*(const T*)pA;
	const T B=*(const T*)pB;
	return (A<B)-(A>B);
}
/**
  Sort all columns of A, in ascending order if ascend is non zero, otherwise in descending order.

  @param[in,out] A The matrix sorted in place.
  @param[in] ascend Non zero for ascending order, otherwise descending.
*/
void X(sort)(X(mat)* A, int ascend){
	if(!check_mat(A)) return;
	for(int i=0; i<A->ny; i++){
		qsort(PCOL(A, i), A->nx, sizeof(R), ascend?sort_ascend:sort_descend);
	}
}
/**
   Find unique values and sort them.

   @param[in] input Input array.
   @param[in] ascend Non zero for ascending order, otherwise descending.
   @return Newly allocated vector of unique values; the caller frees it.
*/
X(mat) *X(unique)(const X(mat) *input, int ascend){
	X(mat) *output=X(new)(PN(input), 1);//unique dtrats
	int nout=0;
	for(int ix=0; ix<PN(input); ix++){
		int found=0;
		for(int jx=0; jx<nout; jx++){
			if(P(output,jx)==P(input,ix)){
				found=1; break;
			}
		}
		if(!found){
			P(output,nout)=P(input,ix);
			nout++;
		}
	}
	X(resize)(output, nout, 1);
	X(sort)(output, ascend);//from fast to slow
	return output;
}
#endif //!defined(COMP_COMPLEX)
/**
   find the maximum and minimum value

   @param[in] A The matrix.
   @param[out] max The maximum value. May be NULL.
   @param[out] min The minimum value. May be NULL.
*/
void X(maxmin)(const X(mat)*A, R*max, R*min){
	if(!check_mat(A)) return ;
	X(vecmaxmin)(P(A), PN(A), max, min);
}
/**
   find the maximum value

   @param[in] A The matrix.
   @return The maximum value; 0 if A is invalid or empty.
*/
R X(max)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	R max=0, min=0;//returned if A is empty
	X(vecmaxmin)(P(A), PN(A), &max, &min);
	return max;
}
/**
   find the minimum value

   @param[in] A The matrix.
   @return The minimum value; 0 if A is invalid or empty.
*/
R X(min)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	R max=0, min=0;//returned if A is empty
	X(vecmaxmin)(P(A), PN(A), &max, &min);
	return min;
}
/**
   find the maximum of abs of all elements

   @param[in] A The matrix.
   @return The maximum absolute value; 0 if A is invalid.
*/
R X(absmax)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	return X(vecabsmax)(P(A), PN(A));
}
/**
   compute the sum of abs of all elements

   @param[in] A The matrix.
   @return The sum of absolute values; 0 if A is invalid.
*/
R X(sumabs)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	RD out=0;//accumulate in double
	for(long i=0; i<PN(A); i++){
		out+=ABS(P(A, i));
	}
	return (R)out;
}
/**
   compute the sum of A.*A

   @param[in] A The matrix.
   @return The sum of squared absolute values; 0 if A is invalid.
*/
R X(sumsq)(const X(mat)* A){
	if(!check_mat(A)) return 0;
	RD out=0;//accumulate in double
	for(long i=0; i<PN(A); i++){
		out+=ABS2(P(A, i));
	}
	return (R)out;
}
/**
   compute the sum of (A-B)^2

   @param[in] A The first matrix.
   @param[in] B The second matrix with the same dimension.
   @return The sum of squared absolute differences; -1 if the inputs are invalid.
*/
R X(sumdiffsq)(const X(mat)* A, const X(mat)* B){
	if(!check_mat(A)||!check_mat(B)||!check_match(A, B)) return -1;
	RD out=0;
	for(long i=0; i<PN(A); i++){
		out+=ABS2(P(A, i)-P(B, i));
	}
	return (R)out;
}
/**
   create sum of all the elements in A.

   @param[in] A The cell.
   @return The sum of all elements of all matrices; 0 if A is empty.
*/
T X(cellsum)(const X(cell)* A){
	if(isempty(A)) return 0;
	T v=0;
	for(long i=0; i<PN(A); i++){
		v+=X(sum)(P(A, i));
	}
	return v;
}
/**
   return sum of each cell in a X(mat)

   @param[in] A The cell.
   @return Newly allocated matrix of the same shape as A with the sum of each element; the caller frees it. NULL if A is empty.
*/
X(mat)* X(cellsum_each)(const X(cell)* A){
	if(isempty(A)) return 0;
	X(mat) *B=X(new)(NX(A), NY(A));
	for(long i=0; i<PN(A); i++){
		P(B,i)+=X(sum)(P(A, i));
	}
	return B;
}
