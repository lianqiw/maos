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
#include <search.h>
#include "../sys/sys.h" 
#include "mathmisc.h"
#include "type.h"
#include "mathdef.h"
#include "defs.h"
#include "suitesparse.c"
#define assert_sp(A) assert(!A || A->id==M_SPT)
/**
   Create a nx*ny sparse matrix with memory for nzmax max
   elements allocated.

   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] nzmax Number of nonzero elements to allocate.
   @return Newly allocated sparse matrix; the caller frees it.
*/
X(sp)* X(spnew)(long nx, long ny, long nzmax){
	if(nx<0) nx=0;
	if(ny<0) ny=0;
	X(sp)* sp=mycalloc(1, X(sp));
	sp->id=M_SPT;
	sp->pp=mycalloc((ny+1), spint);//zero so that pp[ny] (number of nonzeros) is valid
	if(nzmax>0){
		sp->pi=mymalloc(nzmax, spint);
		sp->px=mymalloc(nzmax, T);
	}else if(nzmax<0){
		error("Negative nzmax in X(spnew): %ld\n", nzmax);
	}
	sp->nx=nx;
	sp->ny=ny;
	sp->nzmax=nzmax;
	sp->nref=mycalloc(1, unsigned int);
	sp->nref[0]=1;	
	return sp;
}
/**
   Free the content of a sparse matrix (but not the struct itself) when the
   reference count reaches zero. If the matrix is bound to a file, it is
   written first.

   @param[in,out] sp Sparse matrix.
*/
static void X(spfree_content)(X(sp)* sp){
	if(!sp) return;
	assert(issp(sp));
	if(sp->fp){
		writedata(sp->fp, sp, 0);
		zfclose(sp->fp);
		sp->fp=NULL;
	}
	if(sp->nref && !atomic_sub_fetch(sp->nref, 1)){
		free(sp->px);
		free(sp->pp);
		free(sp->pi);
		free(sp->nref);
		free(sp->keywords);
	}
}
/**
   free a sparse matrix

   @param[in] sp Sparse matrix to free. May be NULL.
*/
void X(spfree_do)(X(sp)* sp){
	if(sp){
		X(spfree_content)(sp);
		free(sp);
	}
}

/**
   reference a sparse object.

   @param[in] A Sparse matrix. Its reference count is incremented.
   @return New header sharing the data of A, or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(spref)(const X(sp)* A){
	if(!A) return NULL;
	assert_sp(A);
	X(sp)* out=mycalloc(1, X(sp));
	if(!A->nref){
		warning_once("Referencing not owned data. This may cause error.\n");
	} else{
		atomic_add_fetch(A->nref,1);
	}
	memcpy(out, A, sizeof(X(sp)));
	out->fp=NULL;//only the owner writes to and closes the file
	return out;
}
/**
   move the matrix from res to A without change value of A itself. The old
   content of A is freed and res is zeroed.

   @param[in,out] A Destination sparse matrix.
   @param[in,out] res Source sparse matrix. Emptied on return; the caller still frees the struct.
*/
void X(spmove)(X(sp)* A, X(sp)* res){
	if(res&&A){
		assert(issp(res)&&issp(A));
		X(spfree_content)(A);
		memcpy(A, res, sizeof(X(sp)));
		memset(res, 0, sizeof(X(sp)));
	} else{
		if(!(!res&&!A)){
			error("Trying to move an NULL matrix\n");
		}
	}
}

/**
   copy a sparse matrix to another.

   @param[in] A Sparse matrix.
   @return Newly allocated deep copy, or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(spdup)(const X(sp)* A){
	if(!A) return NULL;
	assert_sp(A);
	long nmax=A->pp[A->ny];
	X(sp)* out;
	out=X(spnew)(A->nx, A->ny, nmax);
	memcpy(out->pp, A->pp, sizeof(spint)*(A->ny+1));
	if(nmax){
		memcpy(out->pi, A->pi, sizeof(spint)*nmax);
		memcpy(out->px, A->px, sizeof(T)*nmax);
	}
	return out;
}

/**
   Create a new sparse matrix of the same size as A.

   @param[in] A Sparse matrix.
   @return Newly allocated sparse matrix with the same dimension and capacity as A
   (content uninitialized), or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(spnew_like)(const X(sp)* A){
	if(!A) return NULL;
	assert_sp(A);
	return X(spnew)(A->nx, A->ny, A->pp[A->ny]);
}
/**
   Create a new sparse matrix and fill in uniform random
   numbers with filling factor of 'fill'

   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] mean Scaling of the uniform random values.
   @param[in] fill Filling factor between 0 and 1.
   @param[in,out] rstat Random number generator state.
   @return Newly allocated sparse matrix; the caller frees it.
*/
X(sp)* X(spnewrandu)(long nx, long ny, const T mean, R fill, rand_t* rstat){
	if(fill>1) fill=1.;
	if(fill<0) fill=0.;
	const long nzmax=nx*ny;
	long nz1=nx*ny*fill*4;
	if(nz1>nzmax) nz1=nzmax;
	X(sp)* A=X(spnew)(nx, ny, nz1);
	spint* pp=A->pp;
	spint* pi=A->pi;
	T* px=A->px;
	long count=0;
	R thres=1.-fill;
	for(int icol=0; icol<A->ny; icol++){
		pp[icol]=count;
		for(int irow=0; irow<A->nx; irow++){
			if(randu(rstat)>thres){
				if(count>=nz1){
					/*check out of bound; */
					nz1=nz1*2+1; if(nz1>nzmax) nz1=nzmax;
					X(spsetnzmax)(A, nz1);
					/*the pointers may change */
					pp=A->pp;
					pi=A->pi;
					px=A->px;
				}
				pi[count]=irow;
				px[count]=RANDU(rstat)*mean;
				count++;
			}
		}
	}
	pp[A->ny]=count;
	X(spsetnzmax)(A, count);
	return A;
}
/**
   Cast a pointer to sparse array.

   @param[in] A Array object.
   @return A as sparse matrix if it is a nonempty sparse matrix, otherwise NULL. Not a copy.
*/
X(sp)* X(sp_cast)(const cell* A){
	return (A&&A->nx&&A->ny&&issp(A))?(X(sp)*)A:NULL;
}
/**
   resize a sparse matrix

   @param[in,out] sp Sparse matrix.
   @param[in] nzmax New number of nonzero elements to allocate.
*/
void X(spsetnzmax)(X(sp)* sp, long nzmax){
	if(!sp) return;
	if(!issp(sp)){
		warning("Not a sparse matrix\n");
		return;
	}
	if(sp->nzmax!=nzmax){
		sp->pi=myrealloc(sp->pi, nzmax, spint);
		sp->px=myrealloc(sp->px, nzmax, T);
		sp->nzmax=nzmax;
	}
}

/**
   Display a sparse array

   @param[in] sp Sparse matrix.
*/
void X(spdisp)(const X(sp)* sp){
	long ic, ir;
	long imax;
	assert(issp(sp));
	if(sp->nzmax==0){
		dbg("X(spdisp): All zeros\n");
	} else{
		dbg("X(spdisp):\n");
		for(ic=0; ic<sp->ny; ic++){
			imax=-1;
			for(ir=sp->pp[ic];ir<sp->pp[ic+1];ir++){
#ifdef COMP_COMPLEX
				printf("(%ld,%ld)=(%g,%g)\n",
					(long)sp->pi[ir], (long)ic, REAL(sp->px[ir]), IMAG(sp->px[ir]));
#else		
				printf("(%ld,%ld)=%g\n", (long)sp->pi[ir], (long)ic, sp->px[ir]);
#endif
				if(sp->pi[ir]>imax){
					imax=sp->pi[ir];
				} else{
					warning("Wrong order");
				}
			}
		}
	}
}
/**
   Check a sparse array for wrong orders.

   @param[in] sp Sparse matrix.
   @return 1 if is lower triangle, 2 if upper triangle, 3 if diagonal, and 0 otherwise.
*/
int X(spcheck)(const X(sp)* sp){
	assert(!sp||issp(sp));
	int not_lower=0;
	int not_upper=0;
	if(sp){
		long ic, ir;
		long imax;
		for(ic=0; ic<sp->ny; ic++){
			imax=-1;
			if(sp->pp[ic+1]<sp->pp[ic]){
				error("p in column %ld is smaller than %ld\n", ic+1, ic);
			}
			for(ir=sp->pp[ic];ir<sp->pp[ic+1];ir++){
				if(sp->pi[ir]>imax){
					imax=sp->pi[ir];
				} else{
					warning("Wrong order at column %ld", ic);
				}
				if(sp->pi[ir]<ic) not_lower=1;
				if(sp->pi[ir]>ic) not_upper=1;
			}
			if(imax>=sp->nx){
				error("imax=%ld exceeds column size at column %ld\n", imax, ic);
			}
		}
		if(sp->pp[sp->ny]!=sp->nzmax){
			warning("real nzmax is %ld, allocated is %ld\n", (long)sp->pp[sp->ny], (long)sp->nzmax);
		}
	}
	return (not_lower?0:1)|(not_upper?0:2);
}
/**
   inplace scale sparse matrix elements.

   @param[in,out] A Sparse matrix.
   @param[in] beta Scaling factor.
*/
void X(spscale)(X(sp)* A, const T beta){
	if(!A) return;
	assert_sp(A);
	if(A->nref&&A->nref[0]>1){
		warning("spscale on referenced dsp\n");
	}
	for(long i=0; i<A->pp[A->ny]; i++){
		A->px[i]*=beta;
	}
}

/**
   inplace scale sparse matrix rows: A(i,j)*=xs(i).

   @param[in,out] A Sparse matrix.
   @param[in] xs Vector of length A->nx.
*/
void X(spscalex)(X(sp)* A, const X(mat)* xs){
	if(!A) return;
	assert_sp(A);
	if(!xs||A->nx!=PN(xs)){
		error("sparse matrix[%ldx%ld] does not match vector [%ldx%ld]\n",
			A->nx, A->ny, NX(xs), NY(xs));
		return;
	}
	for(long iy=0; iy<A->ny; iy++){
		for(long i=A->pp[iy]; i<A->pp[iy+1]; i++){
			long ix=A->pi[i];
			A->px[i]*=P(xs,ix);
		}
	}
}

/**
   inplace scale sparse matrix columns: A(i,j)*=ys(j).

   @param[in,out] A Sparse matrix.
   @param[in] ys Vector of length A->ny.
*/
void X(spscaley)(X(sp)* A, const X(mat)* ys){
	if(!A) return;
	assert_sp(A);
	if(!ys||A->ny!=PN(ys)){
		error("sparse matrix[%ldx%ld] does not match vector [%ldx%ld]\n",
			A->nx, A->ny, NX(ys), NY(ys));
		return;
	}
	for(long iy=0; iy<A->ny; iy++){
		for(long i=A->pp[iy]; i<A->pp[iy+1]; i++){
			A->px[i]*=P(ys,iy);
		}
	}
}
/**
   Reference a spcell array.

   @param[in] A Sparse cell array.
   @return Newly allocated cell array whose elements reference those of A; the caller frees it.
*/
X(spcell)* X(spcellref)(const X(spcell)* A){
	if(!A) return NULL;
	X(spcell)* out=(X(spcell*))cellnew(A->nx, A->ny);
	for(long i=0; i<A->nx*A->ny; i++){
		P(out, i)=X(spref)(P(A, i));
	}
	return out;
}
/**
   cast a cell object to X(spcell) after checking

   @param[in] A Cell array.
   @return A cast to sparse cell if all its elements are sparse or NULL, otherwise NULL. Not a copy.
*/
X(spcell)* X(spcell_cast)(const cell* A){
	if(!A) return NULL;
	for(long iy=0; iy<NY(A); iy++){
		for(long ix=0; ix<NX(A); ix++){
			if(P(A,ix, iy)&&!issp(P(A,ix, iy))){
				dbg("A(%ld,%ld) is not sparse, return NULL.\n", ix,iy);
				return NULL;
			}
		}
	}
	return (X(spcell)*)A;
}
/**
   inplace scale a sparse cell array

   @param[in,out] A Sparse cell array.
   @param[in] beta Scaling factor.
*/
void X(spcellscale)(X(spcell)* A, const T beta){
	for(int i=0; i<A->nx*A->ny; i++){
		X(spscale)(P(A,i), beta);
	}
}
/**
   Create a new sparse matrix with diagonal elements set to vec*alpha

   @param[in] N Dimension of the square matrix.
   @param[in] vec Diagonal values of length N. If NULL, all are 1.
   @param[in] alpha Scaling factor.
   @return Newly allocated sparse matrix; the caller frees it.
*/
X(sp)* X(spnewdiag)(long N, T* vec, T alpha){
	X(sp)* out=X(spnew)(N, N, N);
	spint* pp=out->pp;
	spint* pi=out->pi;
	T* px=out->px;
	long count=0;
	if(vec){
		for(long icol=0; icol<out->ny; icol++){
			pp[icol]=count;
			pi[count]=icol;
			px[count]=vec[icol]*alpha;
			count++;
		}
	} else{
		for(long icol=0; icol<out->ny; icol++){
			pp[icol]=count;
			pi[count]=icol;
			px[count]=alpha;
			count++;
		}
	}
	pp[out->ny]=count;
	return out;
}
/**
   Extract diagonal element of A and return

   @param[in] A Square sparse matrix.
   @return Newly allocated column vector of the diagonal, or NULL if A is NULL; the caller frees it.
*/
X(mat)* X(spdiag)(const X(sp)* A){
	if(!A) return NULL;
	if(A->nx!=A->ny){
		error("Only implemented for square matrix\n");
		return NULL;
	}
	assert_sp(A);
	X(mat)* out=X(new)(A->nx, 1);
	for(long icol=0; icol<A->ny; icol++){
		for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
			long row=A->pi[irow];
			if(row==icol){
				P(out,icol)=A->px[irow];
			}
		}
	}
	return out;
}
/**
   Multiply a sparse matrix inplace with a diagonal weighting matrix whose
   diagonal values are stored in w.
   W_ii=w_i; W_ij=0 if i!=j
   A=A*W*alpha;
   W is a diagonal sparse matrix. diag(W) is w
   multiply w[i] to all numbers in column[i]

   @param[in,out] A Sparse matrix.
   @param[in] w Diagonal weights of length A->ny.
   @param[in] alpha Scaling factor.
*/
void X(spmuldiag)(X(sp)* restrict A, const T* w, T alpha){
	if(A&&w){
		assert_sp(A);
		for(long icol=0; icol<A->ny; icol++){
			const T wi=w[icol]*alpha;
			for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
				A->px[ix]*=wi;
			}
		}
	}
}

/**
   Multiply two vectors with weighting by sparse matrix.

   @param[in] y Left vector.
   @param[in] A Sparse weighting matrix. If NULL, identity is used.
   @param[in] x Right vector.
   @return y'*(A*x).
*/
T X(spwdot)(const X(mat)* y, const X(sp)* A, const X(mat)* x){
	/*X(sp) weighted ddot. */
	/*computes y'*(A*x). x,y are vectors */
	T res=0;
	if(x&&y){
		if(A){
			if(!(issp(A) &&x->ny==1&&y->ny==1&&A->nx==y->nx&&A->ny==x->nx)){
				error("Parameters mismatch\n");
				return 0;
			}
			for(int icol=0; icol<A->ny; icol++){
				for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
					res+=P(y, A->pi[ix])*A->px[ix]*P(x, icol);
				}
			}
		} else{
			res=X(dot)(x, y);
		}
	}
	return res;
}
/**
   Multiply two cell arrays with weighting by sparse matrix

   @param[in] y Left cell vector.
   @param[in] A Sparse cell weighting matrix. If NULL, identity is used.
   @param[in] x Right cell vector.
   @return y'*(A*x).
*/
T X(spcellwdot)(const X(cell)* y, const X(spcell)* A, const X(cell)* x){
	/*computes y'*(A*x) */
	T res=0;
	if(x&&y){
		if(A){
			if(!(x->ny==1&&y->ny==1&&A->nx==y->nx&&A->ny==x->nx)){
				error("Parameters mismatch\n");
			}
			/*PSX(cell)* Ap=A; */
			for(int iy=0; iy<A->ny; iy++){
				for(int ix=0; ix<A->nx; ix++){
					res+=X(spwdot)(P(y, ix), P(A, ix, iy), P(x, iy));
				}
			}
		} else{
			res=X(celldot)(x, y);
		}
	}
	return res;
}

/**
   Convert sparse matrix into dense matrix and add to output:
   out0=out0+op(full(A))*alpha. A may also be a dense matrix.

   @param[in,out] out0 Output dense matrix, allocated if NULL, otherwise accumulated into.
   @param[in] A Sparse (or dense) matrix.
   @param[in] trans 'n' for A, 't' for A'.
   @param[in] alpha Scaling factor.
*/
void X(spfull)(X(mat)** out0, const X(sp)* A, const char trans, const T alpha){
	if(!A) return;
		/**
		   add A*f to dense matrix located in p;
		*/
	if(trans=='n'){
		if(issp(A)){//sparse
			long nx=A->nx;
			long icol, ix, irow;
			if(!*out0){
				*out0=X(new)(A->nx, A->ny);
			}
			X(mat)* out=*out0;
			if(out->nx!=A->nx||out->ny!=A->ny){
				error("Mismatch: out is %ldx%ld, A is %ldx%ld\n", out->nx, out->ny, A->nx, A->ny);
				return;
			}
			for(icol=0; icol<A->ny; icol++){
				for(ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
					irow=A->pi[ix];
					if(irow>=nx){
						error("invalid row:%ld, %ld", irow, nx);
						continue;
					}
					P(out, irow, icol)+=alpha*A->px[ix];
				}
			}
		} else{
			X(add)(out0, 1, (X(mat)*)A, alpha);
		}
	} else if(trans=='t'){
		if(issp(A)){
			long nx=A->nx;
			long icol, ix, irow;
			if(!*out0){
				*out0=X(new)(A->ny, A->nx);
			}
			X(mat)* out=*out0;
			if(out->nx!=A->ny||out->ny!=A->nx){
				error("Mismatch: out is %ldx%ld, A' is %ldx%ld\n", out->nx, out->ny, A->ny, A->nx);
				return;
			}
			for(icol=0; icol<A->ny; icol++){
				for(ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
					irow=A->pi[ix];
					if(irow>=nx){
						error("invalid row:%ld, %ld", irow, nx);
						continue;
					}
					P(out, icol, irow)+=alpha*A->px[ix];
				}
			}
		} else{
			X(mat)* tmp=X(trans)((X(mat)*)A);
			X(add)(out0, 1, tmp, alpha);
			X(free)(tmp);
		}
	} else{
		error("trans=%c is invalid\n", trans);
	}
}
/**
   Convert dense matrix A to sparse matrix with threshold.

   @param[in] A Dense matrix.
   @param[in] thres Elements with absolute value not above thres are dropped.
   @return Newly allocated sparse matrix, or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(2sp)(X(mat)* A, R thres){
	if(!A) return 0;
	assert(ismat(A));
	X(sp)* out=X(spnew)(A->nx, A->ny, A->nx*A->ny);
	long count=0;
	for(long icol=0; icol<A->ny; icol++){
		out->pp[icol]=count;
		for(long irow=0; irow<A->nx; irow++){
			T val=P(A, irow, icol);
			if(ABS(val)>thres){
				out->pi[count]=irow;
				out->px[count]=val;
				count++;
			}
		}
	}
	out->pp[A->ny]=count;
	X(spsetnzmax)(out, count);
	return out;
}

/**
   Added two sparse matrices: return A*a+B*b

   @param[in] A First sparse matrix.
   @param[in] a Scaling of A.
   @param[in] B Second sparse matrix, same size as A.
   @param[in] b Scaling of B.
   @return Newly allocated sparse matrix; the caller frees it.
*/
X(sp)* X(spadd_new)(const X(sp)* A, T a, const X(sp)* B, T b){
	assert(issp(A)&&issp(B));
	if(A->nx!=B->nx||A->ny!=B->ny){
		error("X(sp) matrix mismatch: (%ldx%ld) vs (%ldx%ld\n",
			A->nx, A->ny, B->nx, B->ny);
		return NULL;
	}
	X(sp)* C=X(ss_add)(A, B, a, b);
	if(!C){
		warning("ss_add returned null\n");
	}
	X(ss_dropzeros)(C);
	return C;
}
/**
   Add a sparse matrix to another: A0=A0*alpha+B*beta

   @param[in,out] A0 Sparse matrix, allocated as B*beta if NULL (alpha is then ignored).
   @param[in] alpha Scaling of A0.
   @param[in] B Sparse matrix to add. Nothing is done if NULL.
   @param[in] beta Scaling of B.
*/
void X(spadd)(X(sp)** A0, T alpha, const X(sp)* B, T beta){
	/*add B to A. */
	if(B){
		if(!*A0){
			*A0=X(spdup)(B);
			if(beta!=(T)1){
				X(spscale)(*A0, beta);
			}
		} else{
			X(sp)* res=X(spadd_new)(*A0, alpha, B, beta);
			X(spmove)(*A0, res);
			free(res);
		}
	}
}

/**
   Add alpha times identity to a sparse matrix.
   If X(sp) is not symmetric, only add diagonal to first nm*nm block for nm=min(nx,ny)

   @param[in] A Sparse matrix.
   @param[in] alpha Value to add to the diagonal.
   @return Newly allocated sparse matrix, or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(spaddI)(const X(sp)* A, T alpha){
	if(!A) return NULL;
	//First check for missing diagonal elements
	long nm=MIN(A->nx, A->ny);
	long nmissing=0;
	for(long icol=0; icol<nm; icol++){
		int found=0;
		for(long ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
			if(A->pi[ix]==icol){
				found=1;
				break;
			}
		}
		if(!found) nmissing++;
	}
	long nzmax=A->pp[A->ny];
	X(sp)* out=X(spnew)(A->nx, A->ny, nzmax+nmissing);
	long offset=0;
	for(long icol=0; icol<A->ny; icol++){
		out->pp[icol]=A->pp[icol]+offset;
		int found=0;//whether diagonal value is found
		int exist=-1;//whether diagonal value exists
		long ix;
		for(ix=A->pp[icol]; ix<A->pp[icol+1]; ix++){
			//copy over
			out->px[ix+offset]=A->px[ix];
			out->pi[ix+offset]=A->pi[ix];
			if(found) continue;//already handled
			if(A->pi[ix]==icol){
				found=1;
				out->px[ix+offset]+=alpha;
			} else if(A->pi[ix]>icol){
				if(exist==-1){//not checked yet
					exist=0;//set to 0
					for(long ix2=ix+1; ix2<A->pp[icol+1]; ix2++){
						if(A->pi[ix2]==icol){
							exist=1;
							break;
						}
					}
				}
				if(!exist){//insert here
					found=1;
					out->px[ix+offset]=alpha;
					out->pi[ix+offset]=icol;
					offset++;
				}
				out->px[ix+offset]=A->px[ix];
				out->pi[ix+offset]=A->pi[ix];
			}
		}
		if(!found&&icol<nm){//only the first nm*nm block has a diagonal
			out->px[ix+offset]=alpha;
			out->pi[ix+offset]=icol;
			offset++;
		}
	}
	out->pp[A->ny]=A->pp[A->ny]+offset;
	if(offset!=nmissing){
		error("missing=%ld, should equal to nmissing=%ld\n", offset, nmissing);
	}
	return out;
}
/**
   Transpose a sparse array (conjugate transpose for complex).

   @param[in] A Sparse matrix.
   @return Newly allocated transpose, or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(sptrans)(const X(sp)* A){
	if(!A) return NULL;
	assert_sp(A);
	X(sp)* res=X(ss_transpose)(A, 1);
	X(ss_dropzeros)(res);
	return res;
}
/**
   Take conjugation elementwise in place. No-op for real types.

   @param[in,out] A Sparse matrix.
*/
void X(spconj)(X(sp)* A){
#ifdef COMP_COMPLEX
	const long nzmax=A->pp[A->ny];
	for(long i=0; i<nzmax; i++){
		A->px[i]=conj(A->px[i]);
	}
#else
	(void)A;
#endif
}
/**
   Expand sparse matrix cell to dense matrix cell: out0=out0+op(full(A))*alpha.

   @param[in,out] out0 Output dense cell array, allocated if NULL, otherwise accumulated into.
   @param[in] A Sparse cell array.
   @param[in] trans 'n' for A, 't' for A'.
   @param[in] alpha Scaling factor.
*/
void X(spcellfull)(X(cell)** out0, const X(spcell)* A, const char trans, const T alpha){
	if(!A) return;
	if(!*out0){
		if(trans=='n'){
			*out0=X(cellnew)(A->nx, A->ny);
		} else if(trans=='t'){
			*out0=X(cellnew)(A->ny, A->nx);
		} else{
			error("trans=%c is invalid\n", trans);
			return;
		}
	}
	for(int iy=0; iy<A->ny; iy++){
		for(int ix=0; ix<A->nx; ix++){
			if(trans=='n'){
				X(spfull)(&P((*out0), ix, iy), P(A, ix, iy), trans, alpha);
			} else{
				X(spfull)(&P((*out0), iy, ix), P(A, ix, iy), trans, alpha);
			}
		}
	}
}
/**
   Transpose a sparse cell

   @param[in] spc Sparse cell array.
   @return Newly allocated transposed cell array, or NULL if spc is NULL; the caller frees it.
*/
X(spcell)* X(spcelltrans)(const X(spcell)* spc){
	if(!spc) return NULL;
	long nx, ny;
	nx=spc->nx;
	ny=spc->ny;
	X(spcell)* spct=(X(spcell*))cellnew(ny, nx);

	for(int iy=0; iy<ny; iy++){
		for(int ix=0; ix<nx; ix++){
			P(spct, iy, ix)=X(sptrans)(P(spc, ix, iy));
		}
	}
	return spct;
}

/**
   Concatenate two sparse array along dim dimension. Only dim==1 (side by
   side) is implemented.

   @param[in] A First sparse matrix.
   @param[in] B Second sparse matrix.
   @param[in] dim Dimension to concatenate along.
   @return Newly allocated sparse matrix, or NULL if both are empty; the caller frees it.
*/
X(sp)* X(spcat)(const X(sp)* A, const X(sp)* B, int dim){
	X(sp)* C=NULL;
	if(!B){
		C=X(spdup)(A);
	} else if(!A){
		C=X(spdup)(B);
	} else if(dim==0){
		error("Not implemented\n");
		/*
		  |A|
		  |B|
		*/
	} else if(dim==1){
	/*|AB|*/
		assert(issp(A)&&issp(B));
		if(A->nx!=B->nx){
			error("X(sp) matrix doesn't match\n");
			return NULL;
		}
		const long nzmax=A->pp[A->ny]+B->pp[B->ny];
		if(nzmax==0){
			return 0;
		}
		C=X(spnew)(A->nx, A->ny+B->ny, nzmax);
		memcpy(C->pp, A->pp, A->ny*sizeof(spint));
		memcpy(C->pi, A->pi, A->pp[A->ny]*sizeof(spint));
		memcpy(C->px, A->px, A->pp[A->ny]*sizeof(T));
		memcpy(C->pi+A->pp[A->ny], B->pi, B->pp[B->ny]*sizeof(spint));
		memcpy(C->px+A->pp[A->ny], B->px, B->pp[B->ny]*sizeof(T));
		const long Anzmax=A->pp[A->ny];
		for(long i=0; i<B->ny+1; i++){
			C->pp[i+A->ny]=Anzmax+B->pp[i];
		}
	} else{
		error("Wrong dimension\n");
	}
	return C;
}
/**
   Concatenate a sparse cell array to sparse array. Dense blocks in A are
   converted to sparse temporarily; A is not modified.

   @param[in] A Sparse cell array.
   @return Newly allocated sparse matrix (a reference if A has a single sparse cell); the caller frees it. NULL if A is NULL.
*/
X(sp)* X(spcell2sp)(const X(spcell)* A){
	/*convert X(spcell) to sparse. */
	if(!A) return NULL;
	const long nA=A->nx*A->ny;
	X(sp)* Ac[nA?nA:1];//dense blocks converted to sparse. The input is not modified.
	const X(sp)* As[nA?nA:1];//sparse blocks to use.
	for(long i=0; i<nA; i++){
		Ac[i]=NULL;
		if(P(A, i)&&!issp(P(A, i))){
			X(mat) *tmp=X(mat_cast)(P(A, i));
			Ac[i]=X(2sp)(tmp, 1e-12);
			dbg("A(%ld) is not sparse, trying to convert. Fill factor is %.2f.\n", 
				i, (R)Ac[i]->nzmax/PN(tmp));
		}
		As[i]=Ac[i]?Ac[i]:P(A, i);
	}
#define PA(ix,iy) As[(ix)+(iy)*A->nx]
	if(nA==1){/*There is a single cell */
		return Ac[0]?Ac[0]:X(spref)(As[0]);
	}
	long nx=0, ny=0, nzmax=0;
	int bad=0;
	long nnx[A->nx];//number of rows of each row block
	long nny[A->ny];//number of cols for each column block
	for(long ix=0; ix<A->nx; ix++){
		nnx[ix]=0;
		for(long iy=0; iy<A->ny; iy++){
			if(PA(ix, iy)){
				if(!nnx[ix]){
					nnx[ix]=PA(ix, iy)->nx;
					nx+=PA(ix, iy)->nx;
				} else if(nnx[ix]!=PA(ix, iy)->nx){
					error("A(%ld, %ld) has wrong number of rows. expect %ld got %ld\n",
					ix, iy, nnx[ix], PA(ix, iy)->nx);
					bad=1;
				}
			}
		}
	}
	for(long iy=0; iy<A->ny; iy++){
		nny[iy]=0;
		for(long ix=0; ix<A->nx; ix++){
			if(PA(ix, iy)){
				if(!nny[iy]){
					nny[iy]=PA(ix, iy)->ny;
					ny+=PA(ix, iy)->ny;
				} else if(nny[iy]!=PA(ix, iy)->ny){
					error("block (%ld, %ld) has wrong number of cols. expect %ld got %ld\n",
					ix, iy, nny[iy], PA(ix, iy)->ny);
					bad=1;
				}
			}
		}
	}
	if(bad){
		for(long i=0; i<nA; i++){
			X(spfree)(Ac[i]);
		}
		return NULL;
	}
	for(long i=0; i<A->nx*A->ny; i++){
		if(As[i]){
			nzmax+=As[i]->pp[As[i]->ny];
		}
	}
	X(sp)* out=X(spnew)(nx, ny, nzmax);
	long count=0;
	long jcol=0;
	for(long iy=0; iy<A->ny; iy++){
		for(long icol=0; icol<nny[iy]; icol++){
			out->pp[jcol+icol]=count;
			long kr=0;
			for(long ix=0; ix<A->nx; ix++){
				if(PA(ix, iy)){
					for(long ir=PA(ix, iy)->pp[icol];
						ir<PA(ix, iy)->pp[icol+1]; ir++){
						out->px[count]=PA(ix, iy)->px[ir];
						out->pi[count]=PA(ix, iy)->pi[ir]+kr;
						count++;
					}
				}
				kr+=nnx[ix];
			}
		}
		jcol+=nny[iy];
	}
	out->pp[ny]=count;
	if(count!=nzmax){
		error("X(spcell2sp) gets Wrong results. count=%ld, nzmax=%ld\n", count, nzmax);
	}
	/*nzmax maybe smaller than A->pp[A->n]  */
	/*because nzmax simply show the slots available. */
	for(long i=0; i<nA; i++){
		X(spfree)(Ac[i]);
	}
#undef PA
	return out;
}

/**
   Sum elements of sparse array along dimension dim

   @param[in] A Sparse matrix.
   @param[in] dim 1: sum each column into a 1*ny vector. 2: sum each row into a nx*1 vector.
   @return Newly allocated vector, or NULL if A is NULL; the caller frees it.
*/
X(mat)* X(spsum)(const X(sp)* A, int dim){
	if(!A) return 0;
	/*Sum sparse matrix along col or row to form a vector */
	X(mat)* v=NULL;
	assert_sp(A);
	T* p;
	switch(dim){
	case 1:/*sum along col */
		v=X(new)(1, A->ny);
		p=P(v);
		for(int icol=0; icol<A->ny; icol++){
			for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
				p[icol]+=A->px[irow];
			}
		}
		break;
	case 2:/*sum along row */
		v=X(new)(A->nx, 1);
		p=P(v);
		for(int icol=0; icol<A->ny; icol++){
			for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
				p[A->pi[irow]]+=A->px[irow];
			}
		}
		break;
	default:
		error("Invalid\n");
	}
	return v;
}
/**
   Sum abs of elements of sparse array along dimension axis

   @param[in] A Sparse matrix.
   @param[in] axis 1: sum each column into a 1*ny vector. 2: sum each row into a nx*1 vector.
   @return Newly allocated vector, or NULL if A is NULL; the caller frees it.
*/
X(mat)* X(spsumabs)(const X(sp)* A, int axis){
	if(!A) return 0;
	assert_sp(A);
	X(mat)* v=NULL;
	T* p;
	switch(axis){
	case 1:/*sum along col */
		v=X(new)(1, A->ny);
		p=P(v);
		for(int icol=0; icol<A->ny; icol++){
			for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
				p[icol]+=ABS(A->px[irow]);
			}
		}
		break;
	case 2:/*sum along row */
		v=X(new)(A->nx, 1);
		p=P(v);
		for(int icol=0; icol<A->ny; icol++){
			for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
				p[A->pi[irow]]+=ABS(A->px[irow]);
			}
		}
		break;
	default:
		error("Invalid\n");
	}
	return v;
}
/**
   Compute the sum of diagonal items (trace) with power. For complex types,
   the magnitude is used.

   @param[in] A Sparse matrix.
   @param[in] power Power applied to each nonzero diagonal element.
   @return sum(diag(A).^power).
*/
R X(sptrace)(const X(sp)*A, R power){
	if(!A) return 0;
	assert_sp(A);
	R sum=0;
	for(int icol=0; icol<A->ny; icol++){
		for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
			if(A->pi[irow]==icol && A->px[irow]!=(T)0){
#ifdef COMP_COMPLEX				
				sum+=pow(ABS2(A->px[irow]), power*0.5);
#else
				sum+=pow(A->px[irow], power);
#endif				
			}
		}
	}
	return sum;
}
/**
   Clean up a sparse array by dropping zeros

   @param[in,out] A Sparse matrix.
*/
void X(spclean)(X(sp)* A){
	if(!A) return;
	assert_sp(A);
	X(ss_dropzeros)(A);
}

/**
   Drop elements that are not above thres times the largest absolute value.

   @param[in,out] A Sparse matrix.
   @param[in] thres Relative threshold. At least EPS.
*/
void X(spdroptol)(X(sp)* A, R thres){
	if(!A) return;
	assert_sp(A);
	if(thres<EPS) thres=EPS;
	R maxv=X(vecabsmax)(A->px, A->pp[A->ny]);
	X(ss_droptol)(A, maxv*thres);
}
/**
   Drop elements that are not above thres times the largest value of each block.

   @param[in,out] A Sparse cell array.
   @param[in] thres Relative threshold. At least EPS.
*/
void X(spcelldroptol)(X(spcell)* A, R thres){
	for(int i=0; i<A->nx*A->ny; i++){
		X(spdroptol)(P(A,i), thres);
	}
}
/**
   Drop empty columns in place. Returns a lmat that maps the new column index to
   the original column index.

   @param[in,out] A Sparse matrix.
   @return Newly allocated column index map, or NULL if A is NULL; the caller frees it.
*/
lmat *X(spdropemptycol)(X(sp)*A){
	if (!A) return NULL;
	lmat *pmap=lnew(A->ny, 1);
	long jcol=0;
	for(long icol=0; icol<A->ny; icol++){
		if(icol!=jcol){//there are skipped cols
			A->pp[jcol]=A->pp[icol];
		}
		P(pmap, jcol)=icol;
		if(A->pp[icol+1]>A->pp[icol]){//valid col
			jcol++;
		}
	}
	A->pp[jcol]=A->pp[A->ny];
	A->ny=jcol;
	lresize(pmap, jcol, 1);
	//no need to modify A->pp vector
	return pmap;
}
typedef struct spelem{
	spint pi;
	T px;
}spelem;
/**
   Compare two sparse elements by row index for qsort.

   @param[in] pA First element.
   @param[in] pB Second element.
   @return Negative, zero, or positive if A's row index is less than, equal to, or greater than B's.
*/
static int spelemcmp(const void *pA, const void *pB){
	const spelem *A=(const spelem *)pA;
	const spelem *B=(const spelem *)pB;
	return (A->pi>B->pi)-(A->pi<B->pi);
}
/**
   Make sure the elements are sorted correctly. Does not change the location of
   data. can be done without harm.

   @param[in,out] A Sparse matrix. Row indices in each column are sorted in place.
*/
void X(spsort)(X(sp)* A){
	if(!A||A->ny==0||A->nx==0) return;
	assert_sp(A);
	long nelem_max=A->nzmax/A->ny*2;
	spelem* col=mymalloc(nelem_max, spelem);
	for(long i=0; i<A->ny; i++){
		long nelem=(A->pp[i+1]-A->pp[i]);
		if(nelem==0) continue;
		if(nelem>nelem_max){
			nelem_max=nelem;
			col=myrealloc(col, nelem_max, spelem);
		}
		for(long j=0; j<nelem; j++){
			col[j].pi=A->pi[A->pp[i]+j];
			col[j].px=A->px[A->pp[i]+j];
		}
		qsort(col, nelem, sizeof(spelem), spelemcmp);
		for(long j=0; j<nelem; j++){
			A->pi[A->pp[i]+j]=col[j].pi;
			A->px[A->pp[i]+j]=col[j].px;
		}
	}
	free(col);

}
/**
   Make sure the elements are sorted correctly.

   @param[in,out] A Sparse cell array.
*/
void X(spcellsort)(X(spcell)* A){
	for(int i=0; i<A->nx*A->ny; i++){
		X(spsort)(P(A,i));
	}
}
/**
   symmetricize a sparse matrix and drop values below a
   threshold.

   @param[in,out] A Sparse matrix, replaced by (A+A')/2.
*/
void X(spsym)(X(sp)** A){
	X(sp)* B=X(sptrans)(*A);
	X(spadd)(A, (T)1, B, (T)1);
	X(spscale)(*A, 0.5);
	X(spfree)(B);
	X(spdroptol)(*A, EPS);
	X(spsort)(*A);/*This is important to make chol work. */
}
/**
   symmetricize a sparse cell and drop values below a
   threshold.

   @param[in,out] A Sparse cell array, replaced by (A+A')/2.
*/
void X(spcellsym)(X(spcell)** A){
	X(spcell)* B=X(spcelltrans)(*A);
	X(celladd)(A, 1, B, 1);
	X(spcellfree)(B);
	X(spcellscale)(*A, 0.5);
	X(spcelldroptol)(*A, EPS);
	X(spcellsort)(*A);
}

/**
   Create a sparse convolution operator C with
   C(i,j)=A(i-j);
   A must be very sparse with only a view non-zero value otherwise C will be too full.
   Indices wrap around periodically.

   @param[in] A Dense convolution kernel.
   @return Newly allocated sparse matrix of size (nx*ny)*(nx*ny); the caller frees it.
*/
X(sp)* X(spconvolvop)(X(mat)* A){
	/*First collect statistics on A. */
	long nini=10;
	T* vals=mycalloc(nini, T);
	spint* sepx=mycalloc(nini, spint);
	spint* sepy=mycalloc(nini, spint);
	long count=0;
	const long nx=A->nx;
	const long ny=A->ny;
	const long nn=nx*ny;
	X(mat)* PA=A;
	for(long iy=0; iy<A->ny; iy++){
		for(long ix=0; ix<A->nx; ix++){
			if(ABS(P(PA, ix, iy))>0){
				vals[count]=P(PA, ix, iy);
				sepx[count]=ix;
				sepy[count]=iy;
				count++;
			}
			if(count>=nini){
				nini*=2;
				vals=myrealloc(vals, nini, T);
				sepx=myrealloc(sepx, nini, spint);
				sepy=myrealloc(sepy, nini, spint);
			}
		}
	}
	if(count>10){
		warning("Number of coupled points %ld is too large\n", count);
	}
	long nsep=count;
	X(sp)* out=X(spnew)(nn, nn, nn*count);
	spint* pp=out->pp;
	spint* pi=out->pi;
	T* px=out->px;
	count=0;
	long icol=0;
	for(long iiy=0; iiy<A->ny; iiy++){
		for(long iix=0; iix<A->nx; iix++){
			pp[icol]=count;
			icol++;
			for(int irow=0; irow<nsep; irow++){
				long jix=(iix+sepx[irow])%nx;
				long jiy=(iiy+sepy[irow])%ny;
				pi[count]=jix+jiy*nx;
				px[count]=vals[irow];
				count++;
			}
		}
	}
	pp[nn]=count;
	free(vals);
	free(sepx);
	free(sepy);
	X(spsort)(out);
	return out;
}
/**
   Permute rows of sparse matrix A;
   let pi be the inverse order of p. pi=invperm(p);
   if reverse is 0
   B(:,i)=A(p,i); or B(pi,i)=A(:,i)
   if reverse is 1
   B(p,i)=A(:,i); or B(:,i)=A(pi,i);

   @param[in] A Sparse matrix.
   @param[in] reverse Direction of permutation.
   @param[in] p Permutation vector of length A->nx. If NULL, A is copied.
   @return Newly allocated sparse matrix; the caller frees it.
*/
static X(sp)* X(sppermcol)(const X(sp)* A, int reverse, long* p){
	if(!p) return X(spdup)(A);
	X(sp)* B=X(spnew)(A->nx, A->ny, A->nzmax);
	long* perm;
	if(reverse){
		perm=p;
	} else{
		perm=invperm(p, A->nx);
	}

	for(long icol=0; icol<A->ny; icol++){
		B->pp[icol]=A->pp[icol];
		for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
			long row=A->pi[irow];
			B->pi[irow]=perm[row];
			B->px[irow]=A->px[irow];
		}
	}
	B->pp[A->ny]=A->pp[A->ny];
	if(!reverse){
		free(perm);
	}
	return B;
}
/**
   Permute rows and columns of sparse matrix A; See X(sppermcol) for the meaning of reverse.

   @param[in] A Sparse matrix.
   @param[in] reverse Direction of permutation.
   @param[in] pcol Permutation applied by X(sppermcol) to A. May be NULL.
   @param[in] prow Permutation applied by X(sppermcol) to the transpose. May be NULL.
   @return Newly allocated (or referenced) sparse matrix, or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(spperm)(X(sp)* A, int reverse, long* pcol, long* prow){
	if(!A) return 0;
	assert_sp(A);
	X(sp)* out;
	if(pcol){
		out=X(sppermcol)(A, reverse, pcol);
	} else{
		out=X(spref)(A);
	}
	if(prow){
		X(sp)* Ap=X(sptrans)(out);
		X(sp)* App=X(sppermcol)(Ap, reverse, prow);
		X(spfree)(Ap);
		X(spfree)(out);
		out=X(sptrans)(App);
		X(spfree)(App);
	}
	return out;
}

/**
   Invert a SPD sparse matrix that is block diagonal with
   block sizes of bs.

   @param[in] A Square block diagonal sparse matrix.
   @param[in] bs Block size. Must divide the size of A.
   @return Newly allocated sparse inverse, or NULL if A is NULL; the caller frees it.
*/
X(sp)* X(spinvbdiag)(const X(sp)* A, long bs){
	if(!A) return 0;
	assert_sp(A);
	if(A->nx!=A->ny||bs<=0||A->nx%bs){
		error("Must be a square matrix and bs must be positive and divide the size\n");
		return NULL;
	}
	long nb=A->nx/bs;
	X(sp)* B=X(spnew)(A->nx, A->ny, nb*bs*bs);
	X(mat)* bk=X(new)(bs, bs);
	X(mat)* pbk=bk;
	for(long ib=0;ib<nb; ib++){
		long is=ib*bs;/*starting col */
		X(zero)(bk);

		for(long icol=is; icol<is+bs; icol++){
			for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
				long row=A->pi[irow];
				long ind=row-is;
				if(ind<0||ind>=bs){
					dbg("solving block %ld\n", ib);
					error("The array is not block diagonal matrix or not calculated properly.\n");
				}
				P(pbk, ind, icol-is)=A->px[irow];
			}
		}
		X(inv_inplace)(bk);
		for(long icol=is; icol<is+bs; icol++){
			B->pp[icol]=icol*bs;
			for(long irow=0; irow<bs; irow++){
				B->pi[B->pp[icol]+irow]=irow+is;
				B->px[B->pp[icol]+irow]=P(pbk, irow, icol-is);
			}
		}
	}
	B->pp[A->ny]=nb*bs*bs;
	X(free)(bk);
	return B;
}
/**
   Extract the diagonal blocks of size bs into cell arrays.

   @param[in] A Square block diagonal sparse matrix.
   @param[in] bs Block size. Must divide the size of A.
   @return Newly allocated cell array of nx/bs dense blocks, or NULL if A is NULL; the caller frees it.
*/
X(cell)* X(spblockextract)(const X(sp)* A, long bs){
	if(!A) return 0;
	assert_sp(A);
	if(A->nx!=A->ny||bs<=0||A->nx%bs){
		error("Must be a square matrix and bs must be positive and divide the size\n");
		return NULL;
	}
	long nb=A->nx/bs;
	X(cell)* out=X(cellnew_same)(nb, 1, bs, bs);
	for(long ib=0;ib<nb; ib++){
		long is=ib*bs;/*starting col */
		//P(out,ib)=X(new)(bs, bs);
		X(mat)* pbk=P(out,ib);
		for(long icol=is; icol<is+bs; icol++){
			for(long irow=A->pp[icol]; irow<A->pp[icol+1]; irow++){
				long row=A->pi[irow];
				long ind=row-is;
				if(ind<0||ind>=bs){
					dbg("solving block %ld\n", ib);
					error("The array is not block diagonal matrix or not calculated property\n");
				}
				P(pbk, ind, icol-is)=A->px[irow];
			}
		}
	}
	return out;
}
