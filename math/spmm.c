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
#include "defs.h"

typedef struct mm_t{
	long nx, ny, nz;
	long ax, az;
	long bz, by;
}mm_t;
/**
  determine parameters to perform for loop based on trans

   @param[in] A_ Left array (matrix or cell).
   @param[in] B_ Right array (matrix or cell).
   @param[in] trans Operation on A and B: 'n' for none, 't' or 'c' for transpose.
   @return Loop dimensions and strides.
*/
static mm_t parse_trans(const_anyarray A_, const_anyarray B_, const char trans[2]){
	const cell *A=A_.c;
	const cell *B=B_.c;
	long ax, az;//stride for A
	long nx, ny, nz;
	long bz, by;//stride for B
	int bad=0;
	if(trans[0]=='n'||trans[0]=='N'){
		nx=A->nx;
		ax=1; az=A->nx;
		nz=A->ny;
	} else if(trans[0]=='c'||trans[0]=='t'){
		nx=A->ny;
		az=1; ax=A->nx;
		nz=A->nx;
	} else{
		error("Invalid trans[0]=%c\n", trans[0]);
		nx=0; az=0; ax=0; nz=0; bad=1;
	}
	if(trans[1]=='n'||trans[1]=='N'){
		ny=B->ny;
		bz=1; by=B->nx;
		if(nz!=B->nx){
			if(B->nx==1 && nz==B->ny){//vector case
				ny=B->nx;
				by=B->ny;
			}else{
				error("mismatch: trans=%s, A is %ldx%ld, B is %ldx%ld\n", trans, A->nx, A->ny, B->nx, B->ny);
				bad=1;
			}
		}
	} else if(trans[1]=='c'||trans[1]=='t'){
		ny=B->nx;
		by=1; bz=B->nx;
		if(nz!=B->ny){
			if(B->ny==1 && nz==B->nx){//vector case
				ny=B->ny;
				bz=B->ny;
			}else{
				error("mismatch: trans=%s, A is %ldx%ld, B is %ldx%ld\n", trans, A->nx, A->ny, B->nx, B->ny);
				bad=1;
			}
		}
	} else{
		error("Invalid trans[1]=%c\n", trans[1]);
		ny=0; by=0; bz=0; bad=1;
	}
	if(bad){//invalid input: skip the computation
		nx=0; ny=0; nz=0;
	}
	mm_t out={nx, ny, nz, ax, az, bz, by};
	return out;
}
/**
  Handling multiplication between sparse and dense matrix/vector.
*/
typedef struct sp_thread_t{
	const X(sp)* A;
	const T* x;
	T** ytmp;
	T* y;
	T alpha;
	long nthread;
}sp_thread_t;
/**
   Multiply a sparse matrix with the real part of a complex vector: y=y+A*creal(x)*alpha

   @param[in,out] y Output vector, accumulated into.
   @param[in] A Sparse matrix.
   @param[in] x Complex input vector.
   @param[in] alpha Scaling factor.
*/
void X(spmulcreal)(T* restrict y, const X(sp)* A, const RC* restrict x, R alpha){
	if(A&&x&&y){
		for(long icol=0; icol<A->ny; icol++){
			for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
				y[A->pi[ix]]+=alpha*A->px[ix]*REALC(x[icol]);
			}
		}

	}
}
/**
   sparse matrix multiply with a vector: y=y+op(A)*x*alpha
   op(A)=A  if trans=='n'
   op(A)=A' if trans=='t'
   op(A)=conj(A') if trans=='c'

   @param[in,out] y Output vector, accumulated into. Must be preallocated.
   @param[in] A Sparse matrix.
   @param[in] x Input vector.
   @param[in] trans Operation on A: 'n', 't', or 'c'.
   @param[in] alpha Scaling factor.
*/
void X(spmv)(X(mat)* y, const X(sp)* A, const X(mat)* restrict x, char trans, T alpha){
	if(A&&x&&y){
		assert(y);
		if(trans=='n'){
			if(PN(x)!=NY(A)||PN(y)!=NX(A)){
				error("Invalid dimension in y+=op(A)*x*alpha with op=%c: y is %ldx%ld, A is %ldx%ld, x is %ldx%ld", 
				trans, NX(y),NY(y),NX(A),NY(A),NX(x),NY(x));
				return;
			}
			for(long icol=0; icol<A->ny; icol++){
				for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
					P(y,A->pi[ix])+=alpha*A->px[ix]*P(x,icol);
				}
			}
		} else if(trans=='t'){
			if(PN(x)!=NX(A)||PN(y)!=NY(A)){
				error("Invalid dimension in y+=op(A)*x*alpha with op=%c: y is %ldx%ld, A is %ldx%ld, x is %ldx%ld",
				trans, NX(y), NY(y), NX(A), NY(A), NX(x), NY(x));
				return;
			}
OMP_FOR(4)
			for(long icol=0L; icol<A->ny; icol++){			
				T tmp=0;
				for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
					tmp+=alpha*(A->px[ix])*P(x,A->pi[ix]);
				}
				P(y,icol)+=tmp;
			}
		} else if(trans=='c'){
			if(PN(x)!=NX(A)||PN(y)!=NY(A)){
				error("Invalid dimension in y+=op(A)*x*alpha with op=%c: y is %ldx%ld, A is %ldx%ld, x is %ldx%ld",
				trans, NX(y), NY(y), NX(A), NY(A), NX(x), NY(x));
				return;
			}
OMP_FOR(4)			
			for(long icol=0L; icol<A->ny; icol++){
				T tmp=0;
				for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
					tmp+=alpha*CONJ(A->px[ix])*P(x,A->pi[ix]);
				}
				P(y,icol)+=tmp;
			}
		} else{
			error("Invalid trans=%c\n", trans);
		}
	}
}
/**
   Unified sparse matrix multiply with dense matrix to handle sparse*dense or dense*sparse with flexibility.
   op(y)=op(y)+op(A)*op(x)*alpha
   op(A)=A  if trans=='n'
   op(A)=A' if trans=='t'
   op(A)=conj(A') if trans=='c'
   'N' means conjugate without transpose.

   @param[in,out] yout Output matrix, allocated if NULL, otherwise accumulated into.
   @param[in] A Sparse matrix.
   @param[in] x Dense matrix.
   @param[in] trans Operation on A and x respectively: 'n', 'N', 't', or 'c'.
   @param[in] transy If nonzero, the result is accumulated into the transpose of y.
   @param[in] alpha Scaling factor.
*/
static void X(spmm_do)(X(mat)** yout, const X(sp)* A, const X(mat)* x, const char trans[2], const int transy, const T alpha){
	if(!A||!x||!PN(A) ||!PN(x)) return;
	mm_t D=parse_trans(A, x, trans);
	if(!D.nz || X(init)(yout, transy?D.ny:D.nx, transy?D.nx:D.ny)) return;//invalid input
	X(mat)* y=*yout;
	if(x->ny==1&&trans[1]=='n'&&trans[0]!='N'&&transy==0){//spmv does not handle 'N'
		X(spmv)(y, A, x, trans[0], alpha);
	} else{

#define no_conj(A) (A)
#define do_conj(A) CONJ(A)
#define no_trans(A,i,j) P(A,i,j)
#define do_trans(A,i,j) P(A,j,i)
#define LOOP_NORMA(ppy, yny,  conjA, ppx, conjx)				\
	for(long icol=0; icol<A->ny; icol++){				\
	    for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){		\
		for(long jcol=0; jcol<yny; jcol++){			\
		    ppy(y, A->pi[ix], jcol)+=alpha*conjA(A->px[ix])*conjx(ppx(x, icol, jcol)); \
		}							\
	    }								\
	}

//y not transposed: by columns of y, which are independent; the same order of the sums.
#define LOOP_NORMA_YCOL(ppy, yny,  conjA, ppx, conjx)				\
	{								\
		OMP_FOR(4)\
		for(long jcol=0; jcol<yny; jcol++){			\
			for(long icol=0; icol<A->ny; icol++){				\
				for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){		\
					ppy(y, A->pi[ix], jcol)+=alpha*conjA(A->px[ix])*conjx(ppx(x, icol, jcol)); \
				}							\
			}								\
		}								\
	}

#define LOOP_TRANSA(ppy, yny, conjA, ppx, conjx)				\
	{								\
		OMP_FOR(4)\
		for(long icol=0; icol<A->ny; icol++){\
			for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){		\
				for(long jcol=0; jcol<yny; jcol++){			\
				ppy(y, icol, jcol)+=alpha*conjA(A->px[ix])*conjx(ppx(x, A->pi[ix], jcol)); \
				}							\
			}							\
	    }								\
	}
		if(transy){
			if(trans[0]=='n'){
				switch(trans[1]){
				case 'n':
					LOOP_NORMA(do_trans, y->nx, no_conj, no_trans, no_conj);break;
				case 'N'://conjuate, but not transpose
					LOOP_NORMA(do_trans, y->nx, no_conj, no_trans, do_conj);break;
				case 't':
					LOOP_NORMA(do_trans, y->nx, no_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_NORMA(do_trans, y->nx, no_conj, do_trans, do_conj);break;
				}
			} else if(trans[0]=='N'){//conjuate, but not transpose
				switch(trans[1]){
				case 'n':
					LOOP_NORMA(do_trans, y->nx, do_conj, no_trans, no_conj);break;
				case 'N'://conjuate, but not transpose
					LOOP_NORMA(do_trans, y->nx, do_conj, no_trans, do_conj);break;
				case 't':
					LOOP_NORMA(do_trans, y->nx, do_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_NORMA(do_trans, y->nx, do_conj, do_trans, do_conj);break;
				}
			} else if(trans[0]=='t'){
				switch(trans[1]){
				case 'n':
					LOOP_TRANSA(do_trans, y->nx, no_conj, no_trans, no_conj);break;
				case 'N':
					LOOP_TRANSA(do_trans, y->nx, no_conj, no_trans, do_conj);break;
				case 't':
					LOOP_TRANSA(do_trans, y->nx, no_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_TRANSA(do_trans, y->nx, no_conj, do_trans, do_conj);break;
				}
			} else if(trans[0]=='c'){
				switch(trans[1]){
				case 'n':
					LOOP_TRANSA(do_trans, y->nx, do_conj, no_trans, no_conj);break;
				case 'N':
					LOOP_TRANSA(do_trans, y->nx, do_conj, no_trans, do_conj);break;
				case 't':
					LOOP_TRANSA(do_trans, y->nx, do_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_TRANSA(do_trans, y->nx, do_conj, do_trans, do_conj);break;
				}
			} else{
				error("Invalid trans=%s\n", trans);
			}
		} else{
			if(trans[0]=='n'){
				switch(trans[1]){
				case 'n':
					LOOP_NORMA_YCOL(no_trans, y->ny, no_conj, no_trans, no_conj);break;
				case 'N'://conjuate, but not transpose
					LOOP_NORMA_YCOL(no_trans, y->ny, no_conj, no_trans, do_conj);break;
				case 't':
					LOOP_NORMA_YCOL(no_trans, y->ny, no_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_NORMA_YCOL(no_trans, y->ny, no_conj, do_trans, do_conj);break;
				}
			} else if(trans[0]=='N'){//conjuate, but not transpose
				switch(trans[1]){
				case 'n':
					LOOP_NORMA_YCOL(no_trans, y->ny, do_conj, no_trans, no_conj);break;
				case 'N'://conjuate, but not transpose
					LOOP_NORMA_YCOL(no_trans, y->ny, do_conj, no_trans, do_conj);break;
				case 't':
					LOOP_NORMA_YCOL(no_trans, y->ny, do_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_NORMA_YCOL(no_trans, y->ny, do_conj, do_trans, do_conj);break;
				}
			} else if(trans[0]=='t'){
				switch(trans[1]){
				case 'n':
					LOOP_TRANSA(no_trans, y->ny, no_conj, no_trans, no_conj);break;
				case 'N':
					LOOP_TRANSA(no_trans, y->ny, no_conj, no_trans, do_conj);break;
				case 't':
					LOOP_TRANSA(no_trans, y->ny, no_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_TRANSA(no_trans, y->ny, no_conj, do_trans, do_conj);break;
				}
			} else if(trans[0]=='c'){
				switch(trans[1]){
				case 'n':
					LOOP_TRANSA(no_trans, y->ny, do_conj, no_trans, no_conj);break;
				case 'N':
					LOOP_TRANSA(no_trans, y->ny, do_conj, no_trans, do_conj);break;
				case 't':
					LOOP_TRANSA(no_trans, y->ny, do_conj, do_trans, no_conj);break;
				case 'c':
					LOOP_TRANSA(no_trans, y->ny, do_conj, do_trans, do_conj);break;
				}
			} else{
				error("Invalid trans=%s\n", trans);
			}
		}
	}
}
/**
   sparse matrix multiply with dense matrix: y=y+op(A)*op(x)*alpha

   @param[in,out] yout Output matrix, allocated if NULL, otherwise accumulated into.
   @param[in] A Sparse matrix.
   @param[in] x Dense matrix.
   @param[in] trans Operation on A and x respectively: 'n', 't', or 'c'.
   @param[in] alpha Scaling factor.
*/
void X(spmm)(X(mat)** yout, const X(sp)* A, const X(mat)* x, const char trans[2], const T alpha){
	X(spmm_do)(yout, A, x, trans, 0, alpha);
}
/**
   Return the trans character for the transposed operand.

   @param[in] in Original trans character: 'n', 't', or 'c'.
   @return 't' for 'n', 'n' for 't', and 'N' (conjugate only) for 'c'.
*/
static char reverse_trans(char in){
	switch(in){
	case 'n':
		return 't';
	case 't':
		return 'n';
	case 'c':
		return 'N';
	default:
		error("Invalid\n");
		return 'a';
	}
}
/**
   dense matrix multiply with sparse matrix, implemented by transpose all:
   y=x*A-->y'=A'*x'; conjugation is handled carefully.
   y=y+op(x)*op(A)*alpha

   @param[in,out] yout Output matrix, allocated if NULL, otherwise accumulated into.
   @param[in] x Dense matrix.
   @param[in] A Sparse matrix.
   @param[in] trans Operation on x and A respectively: 'n', 't', or 'c'.
   @param[in] alpha Scaling factor.
*/
void X(mulsp)(X(mat)** yout, const X(mat)* x, const X(sp)* A, const char trans[2], const T alpha){
	char trans2[2];
	trans2[1]=reverse_trans(trans[0]);
	trans2[0]=reverse_trans(trans[1]);
	X(spmm_do)(yout, A, x, trans2, 1, alpha);
}
/**
   Multiply two sparse arrays and add to the third: C0=C0+op(A)*op(B)*scale

   @param[in,out] C0 Output sparse matrix, allocated if NULL, otherwise accumulated into.
   @param[in] A Left sparse matrix.
   @param[in] B Right sparse matrix.
   @param[in] trans Operation on A and B respectively: 'n', 't', or 'c'.
   @param[in] scale Scaling factor.
*/
void X(spmulsp_add)(X(sp)** C0, const X(sp)* A, const X(sp)* B, const char trans[2], const T scale){
	/*return C=C+ alpha*(A*B) */
	if(!A||!B) return;
	X(sp)* At=0;
	X(sp)* Bt=0;
	/*X(sptrans) is the conjugate transpose for complex, so conjugate back for 't'.*/
	if(trans[0]=='t'||trans[0]=='c'){
		At=X(sptrans)(A);
		if(trans[0]=='t'){
			X(spconj)(At);
		}
	}
	if(trans[1]=='t'||trans[1]=='c'){
		Bt=X(sptrans)(B);
		if(trans[1]=='t'){
			X(spconj)(Bt);
		}
	}
	X(sp)* res=X(ss_multiply)(At?At:A, Bt?Bt:B);
	X(spsort)(res);
	if(ABS(scale-(T)1.)>EPS){
		X(spscale)(res, scale);
	}
	if(!*C0)
		*C0=res;
	else{
		X(spadd)(C0, 1, res, 1);
		X(spfree)(res);
	}
	X(spfree)(At);
	X(spfree)(Bt);
	X(ss_dropzeros)(*C0);
}
/**
   Multiply two sparse arrays and return the result op(A)*op(B)

   @param[in] A Left sparse matrix.
   @param[in] B Right sparse matrix.
   @param[in] trans Operation on A and B respectively: 'n', 't', or 'c'.
   @return Newly allocated sparse matrix; the caller frees it.
*/
X(sp)* X(spmulsp)(const X(sp)* A, const X(sp)* B, const char trans[2]){
	X(sp)* res=0;
	X(spmulsp_add)(&res, A, B, trans, 1);
	X(ss_dropzeros)(res);
	return res;
}
