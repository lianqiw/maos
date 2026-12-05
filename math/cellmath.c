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
   \file cellmath.c
   Arithmetic and linear algebra of cell arrays (which may hold dense or sparse arrays).
*/
/**
   Sum of X(norm) of each cell element.

   @param[in] A The cell.
   @return The sum of X(norm) of each block.
*/
R X(cellnorm)(const X(cell)* A){
	R out=0;
	for(int i=0; i<A->nx*A->ny; i++){
		out+=X(norm)(P(A, i));
	}
	return out;
}
/**
   Compute the dot product of two cells.

   @param[in] A The first cell, a column.
   @param[in] B The second cell, a column.
   @return The sum of X(dot) of each block, or 0 if A or B is NULL.
*/
T X(celldot)(const X(cell)* A, const X(cell)* B){
	if(!A||!B) return 0;
	if(A->nx!=B->nx||A->ny!=1||B->ny!=1){
		error("mismatch: A is %ldx%ld, B is %ldx%ld\n", A->nx, A->ny, B->nx, B->ny);
		return 0;
	}
	T out=0;
	for(int i=0; i<A->nx; i++){
		out+=X(dot)(P(A, i), P(B, i));
	}
	return out;
}
/**
   Component wise multiply of two cells.
   B=A.*B

   @param[in,out] B The cell B, modified in place.
   @param[in] A The cell A.
*/
void X(cellcwm)(X(cell)* B, const X(cell)* A){
	if(!A||!B) return;
	if(A->nx!=B->nx||A->ny!=B->ny){
		error("mismatch\n");
		return;
	}
	for(int i=0; i<A->nx*A->ny; i++){
		X(cwm)(P(B, i), P(A, i));
	}
}
/**
   Drop empty blocks (zero). Size of B is not modified.

   @param[in,out] B The cell. Blocks with all absolute values not above thres are freed.
   @param[in] thres The threshold.
*/
void X(celldropzero)(X(cell)* B, R thres){
	X(cell)* Bp=B;
	for(long iy=0; iy<B->ny; iy++){
		for(long ix=0; ix<B->nx; ix++){
			X(mat)* tmp=P(Bp, ix, iy);
			if(!tmp) continue;
			int hasnonzero=0;
			for(long ixy=0; ixy<tmp->nx*tmp->ny; ixy++){
				if(ABS(P(tmp, ixy))>thres){
					hasnonzero=1;
					break;
				}
			}
			if(!hasnonzero){
				X(free)(P(Bp, ix, iy));
				P(Bp, ix, iy)=NULL;
				/*warning("Dropped block (%ld, %ld)\n", ix, iy); */
			}
		}
	}
}
/**
   Compute the relative difference of two cells as
   sqrt(X(cellnorm)(A-B)*2/(X(cellnorm)(A)+X(cellnorm)(B))).

   @param[in] A The first cell.
   @param[in] B The second cell.
   @return The relative difference, or 0 if it is NaN.
*/
R X(cellreldiff)(const X(cell)* A, const X(cell)* B){
	X(cell)* C=NULL;
	X(cellcp)(&C, A);
	X(celladd)(&C, 1, B, -1);
	R d=sqrt(X(cellnorm)(C)*2/(X(cellnorm)(A)+X(cellnorm)(B)));
	X(cellfree)(C);
	return isnan(d)?0:d;
}
/**
   Clip a cell array to max at 'max', min at 'min'.

   @param[in,out] Ac The cell, clipped in place.
   @param[in] min The lower limit.
   @param[in] max The upper limit.
   @return The number of elements clipped.
*/
int X(cellclip)(X(cell)* Ac, R min, R max){
	if(!Ac||!P(Ac)) return 0;
	if(isinf(min)&&isinf(max)) return 0;
	int nclip=0;
	for(long i=0; i<Ac->nx*Ac->ny; i++){
		nclip+=X(clip)(P(Ac, i), min, max);
	}
	return nclip;
}
/**
   Raise each element of each block in the cell array to power of power.

   @param[in,out] A The cell, modified in place.
   @param[in] power The exponent.
*/
void X(cellcwpow)(X(cell)* A, R power){
	if(!A) return;
	for(long ib=0; ib<A->nx*A->ny; ib++){
		X(cwpow)(P(A, ib), power);
	}
}
/**
   Invert a SPD matrix. It is treated as a block matrix

   @param[in] A The SPD block matrix.
   @return Newly allocated inverse with the same block layout; the caller frees it. NULL if A is empty.
*/
X(cell)* X(cellinvspd)(X(cell)* A){
	X(mat)* Ab=X(cell2m)(A);
	if(!Ab) return NULL;
	X(invspd_inplace)(Ab);
	X(cell)* B=NULL;
	X(2cell)(&B, Ab, A);
	X(celldropzero)(B, 0);
	X(free)(Ab);
	return B;
}
/**
   Invert a matrix. It is treated as a block matrix.

   @param[in] A The square block matrix.
   @return Newly allocated inverse with the same block layout; the caller frees it.
*/
X(cell)* X(cellinv)(X(cell)* A){
	X(mat)* Ab=X(cell2m)(A);
	X(inv_inplace)(Ab);
	X(cell)* B=NULL;
	X(2cell)(&B, Ab, A);
	X(celldropzero)(B, 0);
	X(free)(Ab);
	return B;
}
/**
   invert each component of the dcell. Each cell is treated
   as an individual matrix.

   @param[in] A Cell array of SPD matrices.
   @return Newly allocated cell array of the inverses; the caller frees it.
*/
X(cell)* X(cellinvspd_each)(X(cell)* A){
	X(cell)* out=NULL;
	X(cellcp)(&out, A);
	if(!out) return NULL;
	for(int i=0; i<PN(out); i++){//empty blocks are skipped by X(invspd_inplace)
		X(invspd_inplace)(P(out,i));
	}
	return out;
}
/**
   compute the pseudo inverse of block matrix A.  A is n*p cell, wt n*n cell or
   sparse cell.  \f$B=inv(A'*W*A)*A'*W\f$

   @param[in] A The matrix to pseudo invert
   @param[in] W_ The weighting matrix. dense or sparse. Either n*n cell or with the same layout as A for
   blockwise weighting. NULL for identity.
   @param[in] thres1 SVD inverse threshold relative to the maximum eigen value, see X(svd_pow_thres).
   @param[in] thres2 SVD inverse threshold relative to the previous eigen value, see X(svd_pow_thres).
   @return Newly allocated pseudo inverse; the caller frees it. NULL if A is NULL.
*/
X(cell)* X(cellpinv_thres)(const X(cell)* A, const_anyarray W_, R thres1, R thres2){
	if(!A) return NULL;
	X(cell)* AtW=NULL;
	X(cell) *ata=NULL;
	const cell *W=W_.c;
	if(W){
		if(NX(A)==NY(W) && NX(W)==NY(W) && NX(A)!=1){//matrix
			X(cellmm)(&AtW, A, W, TRANS_HN, 1);
		}else if(NX(A)==NX(W)){//component wise
			AtW=X(cellnew)(NY(A), NX(A));
			for(long iy=0; iy<NY(A); iy++){
				for(long ix=0; ix<NX(A); ix++){
					X(applyAtW)(&P(AtW,iy,ix),P(A,ix,iy),PR(W,ix,iy));
				}
			}
			//X(cellcwm)(wA, (X(cell)*)W);
		}else{
			error("W is in invalid format.\n");
		}
		X(cellmm)(&ata, AtW, A, "nn", 1);
	}else{
		X(cellmm)(&ata, A, A, TRANS_HN, 1);
	}
	X(cellsvd_pow_thres)(ata, -1, thres1, thres2);
	X(cell)* out=NULL;
	
	if(AtW){
		X(cellmm)(&out, ata, AtW, "nn", 1);
		X(cellfree)(AtW);
	}else{
		X(cellmm)(&out, ata, A, TRANS_NH, 1);
	}
	X(cellfree)(ata);
	return out;
}
/**
   Wrap cellpinv2 with default parameters thres1=1e-7 and thres2=1e-3.

   @param[in] A The matrix to pseudo invert
   @param[in] W The weighting matrix, see X(cellpinv_thres). NULL for identity.
   @return Newly allocated pseudo inverse; the caller frees it. NULL if A is NULL.
*/
X(cell)* X(cellpinv)(const X(cell) *A, const_anyarray W){
	return X(cellpinv_thres)(A,W,1e-7,1e-3);
}
/**
   compute the power of a block matrix using svd method. First convert it do
   X(mat), do the power, and convert back to block matrix. If A is block diagonal, each diagonal block is
   processed independently.

   @param[in,out] A The square block matrix; replaced by the result.
   @param[in] power power of eigen values. usually -1 for inverse
   @param[in] thres1 SVD inverse threshold relative to the maximum eigen value, see X(svd_pow_thres).
   @param[in] thres2 SVD inverse threshold relative to the previous eigen value, see X(svd_pow_thres).
*/
void X(cellsvd_pow_thres)(X(cell)* A, R power, R thres1, R thres2){
	if(cell_is_diag(A)){
		for(int iy=0; iy<MIN(NX(A),NY(A)); iy++){
			X(svd_pow_thres)(P(A,iy,iy), power, thres1, thres2);
		}
	}else{
		X(mat)* Ac=X(cell2m)(A);
		X(svd_pow_thres)(Ac, power, thres1, thres2);
		X(2cell)(&A, Ac, NULL);
		X(celldropzero)(A, 0);
		X(free)(Ac);
	}
}
/**
   Compute A=A^power using SVD by calling X(cellsvd_pow_thres) with default
   thresholds thres1=1e-7 and thres2=1e-3.

   @param[in,out] A The square block matrix; replaced by the result.
   @param[in] power power of eigen values. usually -1 for inverse
*/
void X(cellsvd_pow)(X(cell) *A, R power){
	X(cellsvd_pow_thres)(A,power,1e-7,1e-3);
}
/**
   Compute A*B and add to C0.

   C0=C0+op(A)*op(B)*alpha;
   op(A)=A  if trans[0]=='n'
   op(A)=A' if trans[0]=='t'
   op(A)=conj(A') if trans[0]=='c'

   op(B)=B  if trans[1]=='n'
   op(B)=B' if trans[1]=='t'
   op(B)=conj(B') if trans[1]=='c'

   A may be dense or sparse matrix.

   2009-11-09: There was initially a beta parameter It was implemented wrongly
   for beta!=1 because for every call to dmm, the already accumulated ones are
   scaled.  removed beta.

   @param[in,out] C0_ Output array, allocated if NULL, otherwise accumulated into.
   @param[in] A_ Left operand: dense, sparse, or cell array of them.
   @param[in] B_ Right operand: dense, sparse, or cell array of them.
   @param[in] trans Operation on A and B respectively: 'n', 't', or 'c'.
   @param[in] alpha Scaling factor.
*/
void X(cellmm)(panyarray C0_, const_anyarray A_, const_anyarray B_, const char trans[2], const R alpha){
	cell **C0=C0_.c;
	const cell *A=A_.c;
	const cell *B=B_.c;
	if(!A||!B||!PN(A)||!PN(B)) return;
	if(iscell(A)!=iscell(B) || (*C0 && iscell(A)!=iscell(*C0))){
		if(iscell(A) && PN(A)==1){
			A=P(A,0);
		}
		if(iscell(B) && PN(B)==1){
			B=P(B,0);
		}
		cell **C=C0;
		if(*C0 && iscell(*C0) && PN(*C0)==1){
			C=&P(*C0, 0);
		}
		if(A==A_.c && B==B_.c && C==C0){//no progress: avoid infinite recursion
			error("Mismatch: A is %s, B is %s, C is %s; cannot multiply.\n", 
				iscell(A)?"cell":"array", iscell(B)?"cell":"array", *C0?(iscell(*C0)?"cell":"array"):"NULL");
			return;
		}
		X(cellmm)(C, A, B, trans, alpha);
		return;
	}else if(iscell(A)&&iscell(B)){//multiplication of cells.
		mm_t D=parse_trans(A, B, trans);
		if(!D.nz || cellinit(C0, D.nx, D.ny)) return;
		cell* C=*C0;
OMP_FOR_COLLAPSE(2, 8)
		for(long iy=0; iy<D.ny; iy++){
			for(long ix=0; ix<D.nx; ix++){
				for(long iz=0; iz<D.nz; iz++){
					X(cellmm)(P(C)+ix+iy*D.nx, A->p[ix*D.ax+iz*D.az], B->p[iz*D.bz+iy*D.by], trans, alpha);
				}
			}
		}
	} else{//multiplication between dense or sparse 
		if(ismat(B)){//dense B
			if(ismat(A)){ //dense A
				X(mm)((X(mat)**)C0, 1, (X(mat)*)A, (X(mat)*)B, trans, alpha);
			} else if(issp(A)){//sparse A
				X(spmm)((X(mat)**)C0, (X(sp)*)A, (X(mat)*)B, trans, alpha);
			} else{
				error("Invalid A type, id=%u.\n", A->id);
			}
		} else if(issp(B)){//sparse B
			if(ismat(A)){//dense A
				X(mulsp)((X(mat)**)C0, (X(mat)*)A, (X(sp)*)B, trans, alpha);
			} else if(issp(A)){//sparse A
				if(!*C0||issp(*C0)){//result is sparse
					X(spmulsp_add)((X(sp)**)C0, (X(sp)*)A, (X(sp)*)B, trans, alpha);
				} else if(ismat(*C0)){//result is dense
					X(mat)* Afull=0; X(spfull)(&Afull, (X(sp)*)A, 'n', 1);
					X(mat)* Bfull=0; X(spfull)(&Bfull, (X(sp)*)B, 'n', 1);
					X(mm)((X(mat)**)C0, 1, Afull, Bfull, trans, alpha);
					X(free)(Afull);
					X(free)(Bfull);
				} else{
					error("Invalid C type, id=%u. \n", (*C0)->id);
				}
			} else{
				error("Invalid A type, id=%u.\n", A->id);
			}
		} else{
			error("Invalid B type, id=%u.\n", B->id);
		}
	}
}
/**
   C0=C0+op(A)*op(B)*alpha where A is a cell (often sparse) and B, C0 are
   matrices. Typed wrapper of X(cellmm).

   @param[in,out] C0 Output matrix, allocated if NULL, otherwise accumulated into.
   @param[in] A Left operand.
   @param[in] B Right matrix.
   @param[in] trans Operation on A and B respectively: 'n', 't', or 'c'.
   @param[in] alpha Scaling factor.
*/
void X(mm_cell)(X(mat)** C0, const cell* A, const X(mat)* B, const char trans[2], const R alpha){
	if(!A||!B||!C0) return;
	X(cellmm)((cell**)C0, A, B, trans, alpha);
}
/*void X(cellmm)(X(cell)** C0, const X(cell)* A, const X(cell)* B, const char trans[2], const R alpha){
	if(!A || !B || !C0) return;
	X(cellmm)((cell**)C0, A, B, trans, alpha);
}*/
/**
   a different interface for multiplying cells: returns op(A)*op(B).

   @param[in] A Left cell array.
   @param[in] B Right cell array.
   @param[in] trans Operation on A and B respectively: 'n', 't', or 'c'.
   @return Newly allocated cell array; the caller frees it.
*/
X(cell)* X(cellmm_new)(const X(cell)* A, const X(cell)* B, const char trans[2]){
	X(cell)* res=0;
	X(cellmm)(&res, A, B, trans, 1);
	return res;
}
/**
   Add alpha to diagonal elements of A_. A_ is a square cell array whose
   diagonal blocks can be matrix or sparse matrix.

   @param[in,out] A_ Cell array, modified in place.
   @param[in] alpha Value to add to the diagonal.
*/
void X(celladdI)(anyarray A_, T alpha){
	cell* A=A_.c;
	if(!A) return;
	assert(A->nx==A->ny);
OMP_FOR(8)
	for(long ii=0; ii<A->ny; ii++){
		if(!P(A, ii, ii)){
		} else if(ismat(P(A, ii, ii))){
			X(addI)(X(mat_cast)(P(A, ii, ii)), alpha);
		} else if(issp(P(A, ii, ii))){
			X(sp)* tmp=X(spaddI)(X(sp_cast)(P(A, ii, ii)), alpha);
			cellfree(P(A,ii,ii));
			P(A,ii,ii)=(cell*)tmp;
		} else{
			error("Invalid id=%u", P(A, ii, ii)->id);
		}
	}
}
/**
   Calculate A_=A_*ac+B_*bc;

   Takes parameters of matrix, sparse matrix, or cell array of them. A non-cell B added to a cell A is
   added to its first block.

   @param[in,out] pA_ Array A, allocated if NULL (except for sparse B).
   @param[in] ac Scaling of A.
   @param[in] B_ Array B. If NULL, only A is scaled.
   @param[in] bc Scaling of B.
*/
void X(celladd)(panyarray pA_, R ac, const_anyarray B_, R bc){
	const cell* B=B_.c;
	cell** pA=pA_.c;
	if(!pA){
		error("pA is null\n");
		return; 
	}
	if(!B){
		if(ac!=1){
			X(cellscale)(*pA, ac);
		}
		return;
	}
	if(iscell(B) && PN(B)==1 && *pA && !iscell(*pA)){
		B=P(B, 0);//convert single cell to num array if A is num array
	}else if(!iscell(B) && iscell(*pA)){//B is added to the first block; the others are scaled by ac
		if(!PN(*pA)){
			error("A is an empty cell\n");
			return;
		}
		X(celladd)(&P(*pA, 0), ac, B, bc);
		if(ac!=1){
			for(long i=1; i<PN(*pA); i++){
				X(cellscale)(P(*pA, i), ac);
			}
		}
		return;
	}
	if(iscell(B)){//cell add to cell
		cellinit2(pA, B);
		cell* A=*pA;
OMP_FOR(8)
		for(long i=0; i<B->nx*B->ny; i++){
			X(celladd)(&P(A,i), ac, P(B,i), bc);
		}
	} else{//non cell
		if(ismat(B)){//Add dense to dense
			if(!*pA||ismat(*pA)){//A is dense
				X(add)((X(mat)**)pA, ac, (X(mat)*)B, bc);
			}else{
				error("Unsupported A (id=%u) for dense B (id=%u)\n", (*pA)->id, B->id);
			}
		}else if(issp(B)){
			if(!*pA){
				error("Ambiguity operation. Please initialize A first.\n");
			}else if(ismat(*pA)){//add sparse to dense
				if(ac!=1) X(scale)((X(mat*))*pA, ac);
				X(spfull)((X(mat)**)(pA), (X(sp)*)B, 'n', bc);
			} else if(issp(*pA)){//add sparse to sparse
				X(sp)* tmp=X(spadd_new)((X(sp)*)(*pA), ac, (X(sp)*)B, bc);
				X(spmove)((X(sp)*)(*pA), (X(sp)*)tmp);
				free(tmp);
			} else{
				error("Unsupported A (id=%u) for sparse B (id=%u)\n", (*pA)->id, B->id);
			}
		} else{
			error("Invalid operand B (id=%u\n", B->id);
		}
	}
}
/**
   Copy B to A.

   Takes parameters of matrix, sparse matrix, or cell array of them.

   @param[in,out] A_ Destination, allocated if NULL. Zeroed if B_ is NULL.
   @param[in] B_ Source.
*/
void X(cellcp)(X(cell)** A_, const X(cell)* B_){
	if(!B_){
		if(A_ && *A_) X(cellzero)(*A_);
	} else{
		X(celladd)(A_, 0, B_, 1);
	}
}
/**
   scale each element of A.

   @param[in,out] A_ Matrix, sparse matrix, or cell array of them, scaled in place.
   @param[in] w Scaling factor.
*/
void X(cellscale)(anyarray A_, R w){
	cell* A=A_.c;
	if(!A) {
		return;
	}else if(iscell(A)){
OMP_FOR(8)
		for(long i=0; i<A->nx*A->ny; i++){
			X(cellscale)(P(A,i), w);
		}
	} else{
		if(ismat(A)){
			X(scale)((X(mat*))A, w);
		} else if(issp(A)){
			X(spscale)((X(sp*))A, w);
		} else if(A){
			error("Invalid type: id=%u\n", A->id);
		}
	}
}
/**
   Setting all elements of a cell to zero.

   @param[in,out] dc Cell array to zero.
*/
void X(cellzero)(X(cell)* dc){
	if(dc) X(cellscale)(dc, 0);
}
/**
   Convert dense or sparse matrix cell to matrix.

   @param[in] A_ Cell array of dense or sparse matrices.
   @return Newly allocated matrix, or NULL if A_ is NULL; the caller frees it.
*/
X(mat)* X(cell2m)(const_anyarray A_){
	const cell* A=A_.c;
	if(!A) return 0;
	long nx=0, ny=0, *nxs=NULL, *nys=NULL;
	celldim(A, &nx, &ny, &nxs, &nys);
	if(!nxs||!nys){//empty or invalid
		free(nxs); free(nys);
		return PN(A)?NULL:X(new)(0, 0);
	}
	X(mat)* out=X(new)(nx, ny);
	long jcol=0;
	for(long iy=0; iy<A->ny; iy++){
		for(long icol=0; icol<nys[iy]; icol++){
			long kr=0;
			for(long ix=0; ix<A->nx; ix++){
				if(!isempty(P(A, ix, iy))){
					T* pout=&P(out, kr, icol+jcol);
					if(ismat(P(A, ix, iy))){
						memcpy(pout, PCOL(((X(mat*))P(A, ix, iy)), icol), nxs[ix]*sizeof(T));
					} else if(issp(P(A, ix, iy))){//convert sparse col to full
						X(sp*)Asp=(X(sp*))P(A, ix, iy);
						for(long j=Asp->pp[icol]; j<Asp->pp[icol+1]; j++){
							pout[Asp->pi[j]]=Asp->px[j];
						}
					}
				}
				kr+=nxs[ix];
			}
		}
		jcol+=nys[iy];
	}
	free(nxs);
	free(nys);
	return out;
}
