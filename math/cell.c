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
#include <limits.h>
#include "mathdef.h"

/**
   Create a generic cell array.

   @param[in] nx Number of rows. Negative is treated as 0.
   @param[in] ny Number of columns. Negative is treated as 0.
   @return Newly allocated cell array with NULL elements; the caller frees it with cellfree().
*/
cell* cellnew(long nx, long ny){
	cell* dc;
	if(nx<0) nx=0;
	if(ny<0) ny=0;
	dc=mycalloc(1, cell);
	dc->id=MCC_ANY;
	dc->nx=nx;
	dc->ny=ny;
	if(nx&&ny&&(ny>LONG_MAX/(long)sizeof(cell*)/nx||!(P(dc)=mycalloc(nx*ny, cell*)))){
		error("cellnew for %ldx%ld failed.\n", nx, ny);
		dc->nx=0; dc->ny=0;//empty if error() returns
	}
	return dc;
}

/**
   check the size of cell array if exist. Otherwise create it

   @param[in,out] A_ Pointer to the cell array. Created if NULL, otherwise its type and size are checked.
   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @return 0 on success, -1 if the existing cell array does not match.
*/
int cellinit(panyarray A_, long nx, long ny){
	cell** A=A_.c;
	if(!A) return -1;
	if(*A){
		if(!(iscell(*A)&&(*A)->nx==nx&&(*A)->ny==ny)){
			error("type or size mismatch: id=%u, require (%ld, %ld), A is (%ld, %ld)\n",
				(*A)->id, nx, ny, (*A)->nx, (*A)->ny);
			return -1;
		}
	} else{
		*A=cellnew(nx, ny);
	}
	return 0;
}
/**
   check the size of cell array if exist. Otherwise create it with the same layout as B. m is created for
   dcell

   @param[in,out] A_ Pointer to the cell array. Created if NULL, otherwise its type and size are checked.
   @param[in] B_ The reference cell array. Must be a cell.
*/
void cellinit2(panyarray A_, const_anyarray B_){
	const cell* B=B_.c;
	cell** A=A_.c;
	if(!iscell(B)){
		error("Invalid usage. B must be cell\n");
		return;
	}
	if(*A){
		cellinit(A, B->nx, B->ny);
	} else if(iscell(B)){
		M_ID magic=(M_ID)0;
		for(int ib=0; ib<B->nx*B->ny; ib++){
			if(P(B, ib)){
				if(!magic){
					magic=P(B, ib)->id;
				} else{
					if(magic!=P(B, ib)->id){
						error("Mixed type is not supported: %u vs %u\n",
							magic, P(B, ib)->id);
					}
				}
			}
		}
		if(magic==M_REAL){
			*A=(cell*)dcellnew_like((const dcell*)B);
		} else if(magic==M_COMP){
			*A=(cell*)ccellnew_like((const ccell*)B);
		} else{
			*A=(cell*)cellnew(B->nx, B->ny);
		}
	}
}
/**
   Construct a reference base on type. Cell arrays are recreated with each element referenced.

   @param[in] in Array or cell array to reference.
   @return Newly allocated reference sharing the data with in; the caller frees it. NULL if in is NULL.
*/
cell* cellref(const_anyarray in){
	if(!in.c) return NULL;
	if(iscell(in.c)){
		const cell *A=in.c;
		cell *out=cellnew(A->nx, A->ny);
		for(long i=0; i<PN(A); i++){
			P(out, i)=cellref(P(A, i));
		}
		if(A->keywords) out->keywords=strdup(A->keywords);
		if(A->m) out->m=cellref(A->m);
		return out;
	}else switch(in.c->id&0xFFFF){//loc_t/map_t are referenced as dmat
		case M_DBL: return (cell*)dref(in.dm); break;
		case M_CMP: return (cell*)cref(in.cm); break;
		case M_FLT: return (cell*)sref(in.sm); break;
		case M_ZMP: return (cell*)zref(in.zm); break;
		case M_LONG: return (cell*)lref(in.lm); break;
#if LONG_MAX!=INT_MAX
		case M_INT: return (cell*)iref(in.im); break;
#endif
		case M_DSP: return (cell*)dspref(in.ds); break;
		case M_CSP: return (cell*)cspref(in.cs); break;
		case M_SSP: return (cell*)sspref(in.ss); break;
		case M_ZSP: return (cell*)zspref(in.zs); break;
		default:error("Unknown id: %u\n", in.c->id);
		return NULL;
	}
}
/**
   Compute a hash of the numerical content of array or cell array in (recursively)
   using key as the seed. Returns the updated key. Sparse arrays are skipped.

   @param[in] in Array or cell array.
   @param[in] key Seed of the hash.
   @return The updated hash key.
*/
uint32_t cellhash(const_anyarray in, uint32_t key){
	if(!in.c) return key;
	if(iscell(in.c)){
		const cell *A=in.c;
		for(long i=0; i<PN(A); i++){
			key=cellhash(P(A,i), key);
		}
	}else switch(in.c->id&0xFFFF){
		case M_DBL: key=dhash(in.dm, key); break;
		case M_CMP: key=chash(in.cm, key); break;
		case M_FLT: key=shash(in.sm, key); break;
		case M_ZMP: key=zhash(in.zm, key); break;
		case M_LONG: key=lhash(in.lm, key); break;
#if LONG_MAX!=INT_MAX
		case M_INT: key=ihash(in.im, key); break;
#endif
		default: 
			warning("Hash is skipped: to implement\n");
	}
	return key;
}
/**
   Convert elements of cell array in place.

   @param[in,out] A Array or cell array whose (non-cell) elements are replaced by the result of fun_convert.
   @param[in] fun_convert Conversion function. It takes ownership of its input and returns the converted
   array.
   @return The converted array (A itself if A is a cell array). NULL if A is NULL.
*/
cell *cellconvert(cell *A, cell* (*fun_convert)(cell*)){
	if(!A) return NULL;
	if(iscell(A)){
		for(long i=0; i<PN(A); i++){
			P(A, i)=cellconvert(P(A,i), fun_convert);
		}
	}else{
		A=fun_convert(A);
	}
	return A;
}

/**
   Obtain the dimensions of the dense matrix assembled from cell array A. nx, ny
   are the total rows and columns. *nxs and *nys are allocated (caller frees) to
   contain the number of rows of each cell row and columns of each cell column.
   Cells along a row (column) must have the same number of rows (columns).

   @param[in] A_ The cell array.
   @param[out] nx Total number of rows.
   @param[out] ny Total number of columns.
   @param[out] nxs Newly allocated number of rows of each cell row; the caller frees it. NULL if A is empty.
   @param[out] nys Newly allocated number of columns of each cell column; the caller frees it. NULL if A is
   empty.
*/
void celldim(const_anyarray A_, long* nx, long* ny, long** nxs, long** nys){
	const cell* A=A_.c;
	*nx=0;
	*ny=0;
	if(!A || !iscell(A) || !A->nx || !A->ny){
		*nxs=*nys=NULL;
		return;
	} 
	*nxs=mycalloc(A->nx, long);
	*nys=mycalloc(A->ny, long);
	
	for(long ix=0; ix<A->nx; ix++){
		for(long iy=0; iy<A->ny; iy++){
			if(!isempty(P(A, ix, iy))){
				if(!(*nxs)[ix]){
					*nx+=P(A, ix, iy)->nx;
					(*nxs)[ix]=P(A, ix, iy)->nx;
				} else if(P(A, ix, iy)->nx != (*nxs)[ix]){
					error("Cells along a row has different number of rows\n");
					goto fail;
				}
			}
		}
	}
	for(long iy=0; iy<A->ny; iy++){
		for(long ix=0; ix<A->nx; ix++){
			if(!isempty(P(A, ix, iy))){
				if(!(*nys)[iy]){
					*ny+=P(A, ix, iy)->ny;
					(*nys)[iy]=P(A, ix, iy)->ny;
				} else if((*nys)[iy]!=P(A, ix, iy)->ny){
					error("Cells along a column has different number of columns\n");
					goto fail;
				}
			}
		}
	}
	return;
fail:
	free(*nxs); *nxs=NULL;
	free(*nys); *nys=NULL;
	*nx=0; *ny=0;
}
/**
   Resize a generic cell array. Elements outside of the new size are freed and new elements are NULL.

   @param[in,out] A_ The cell array. Must be valid and with m unset.
   @param[in] nx New number of rows.
   @param[in] ny New number of columns.
*/
void cellresize(anyarray A_, long nx, long ny){
	cell* A=A_.c;
	if(!A || A->m){ 
		error("Can only resize a valid cell array with m unset.\n");
		return;
	}
	if(A->nx==nx||(A->ny==1&&(ny==1||nx>=A->nx))){//layout is preserved by linear realloc
		long nold=A->nx*A->ny;
		long nnew=nx*ny;
		if(nnew<nold&&iscell(A)){
			for(long i=nnew; i<nold; i++){
				cellfree_do(P(A,i));
			}
		}
		P(A)=myrealloc(P(A), nnew, cell*);
		if(nnew>nold){
			memset(A->p+nold, 0, (nnew-nold)*sizeof(cell*));
		}
	} else{
		cell** p=mycalloc(nx*ny, cell*);
		long minx=A->nx<nx?A->nx:nx;
		long miny=A->ny<ny?A->ny:ny;
		for(long iy=0; iy<miny; iy++){
			for(long ix=0; ix<minx; ix++){
				p[ix+iy*nx]=P(A,ix,iy);
				P(A,ix,iy)=0;
			}
		}
		if(iscell(A)){
			for(long i=0; i<A->nx*A->ny; i++){
				cellfree_do(P(A,i));
			}
		}
		free(A->p);
		A->p=p;
	}
	A->nx=nx;
	A->ny=ny;
}

/**
   Check whether the cell has only diagonal entries.

   @param[in] A_ The cell array.
   @return 1 if all off diagonal elements are empty, 0 otherwise or if A_ is not a cell array.
*/
int cell_is_diag(const_anyarray A_){
	const cell *A=A_.c;
	if(!iscell(A)) return 0;
	for(int iy=0; iy<NY(A); iy++){
		for(int ix=0; ix<NX(A); ix++){
			if(ix!=iy){//off diagonal should be empty.
				if(P(A, ix, iy) && PN(A, ix, iy)){
					return 0;
				}
			}
		}
	}
	return 1;
}
/**
   free a mat or cell object.

   @param[in,out] A_ The object to free (recursively for cell arrays). May be NULL.
*/
void cellfree_do(anyarray A_){
	cell* A=A_.c;
	if(!A) return;
	M_ID id=A->id;
	switch(id&0xFFFF){
	case MCC_ANY:{
		cell* dc=A;
		if(dc->fp && !zfisasync(dc->fp)){//async writing is not supported for fits or compressed files. write all data now.
			writedata(dc->fp, dc, 0);
		}
		if(dc->fft){//created by XR(cell_fft2plan) for a 2 element real cell
#if HAS_FFTWF==1
			if(PN(dc)&&P(dc,0)&&(P(dc,0)->id&0xFFFF)==M_FLT){
				sfft_free_plan(dc->fft);
			}else
#endif
			{
				dfft_free_plan(dc->fft);
			}
			dc->fft=NULL;
		}
		for(int ix=0; ix<PN(dc); ix++){
			cellfree_do(P(dc,ix));
		}
		free(P(dc));P(dc)=0;
		if(dc->keywords){
			free(dc->keywords); dc->keywords=NULL;		
		}
		if(dc->m){
			cellfree_do(dc->m);dc->m=NULL;		
		}
		if(dc->fp) zfclose(dc->fp);
		free(dc);
	}break;
	case M_DBL:
		dfree_do(A_.dm);break;
	case M_CMP:
		cfree_do(A_.cm);break;
	case M_FLT:
		sfree_do(A_.sm);break;
	case M_ZMP:
		zfree_do(A_.zm);break;
	case M_LONG:
		lfree_do(A_.lm);break;
#if LONG_MAX!=INT_MAX
	case M_INT:
		ifree_do(A_.im);break;
#endif
	case M_DSP:
		dspfree_do(A_.ds);break;
	case M_SSP:
		sspfree_do(A_.ss);break;
	case M_CSP:
		cspfree_do(A_.cs);break;
	case M_ZSP:
		zspfree_do(A_.zs);break;
	default:
		warning("Unknown id=%x, A=%p\n", id, A);
		print_backtrace();
	}
}




