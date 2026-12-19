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
/**
   Routines for input/output to bin/fits file.
*/

/**
   Function to write dense matrix data into a file pointer. Generally used by
   library developer.

   When ncol==-1, initializes asynchronous writing of A. When ncol>0 and async
   is initialized, writes the first ncol columns (or elements for a row vector)
   asynchronously. Otherwise writes A normally to fp. Asynchronous writing is
   not supported for fits or compressed files: initialization does nothing and the data is
   written synchronously when A is freed (see X(free_content)).

   @param[in] fp File to write to.
   @param[in] A Matrix to write. Its keywords and async state may be updated.
   @param[in] ncol -1 to initialize async writing, >0 to write the first ncol columns asynchronously, 0 for normal write.
*/
void X(writedata)(file_t* fp, const X(mat)* A, long ncol){
	int ans=0;
	if(ncol==-1){//initialize async data
		if(A){
			if(!zfisasync(fp)){
				//not supported for fits or compressed files. data is written when A is freed.
			}else if(!A->async){
				if(A->make_keywords) A->make_keywords((cell*)A);
				((X(mat)*)A)->async=async_init(fp, sizeof(T), M_T, A->keywords, P(A), A->nx, A->ny);
			}else{
				dbg("%s: async is already initialized or A=%p is empty\n", zfname(fp), A);
			}
		}else{
			dbg("Invalid usage: when ncol==-1, A should not be null.\n");
		}
	}else if(A && ncol>0 && A->async){//write async data
		long nx=A->nx;
		long ny=A->ny;
		if(ny==1){//for row vectors, allow saving by row instead.
			ny=nx;
			nx=1;
		}
		if(nx && ny){
			if(ncol>ny){
				warning("ncol=%ld>ny=%ld\n", ncol, ny);
				ncol=ny;
			}
			ans=async_write(A->async, nx*ncol*sizeof(T), 0);
		}
	}else if(A && ncol>0 && !fp){
		//async writing is not initialized (fits or compressed file). data is written when A is freed.
	}else if(fp){//normal writing
		if(A && A->make_keywords) A->make_keywords((cell*)A);
		ans=(int)writearr(fp, 0, sizeof(T), M_T, A?A->keywords:NULL, A?P(A):NULL, A?A->nx:0, A?A->ny:0);
	}else{
		dbg("writedata called with invalid fp(%p) or async (ncol=%ld) information, canceled.\n", fp, ncol);
		print_backtrace();
	}
	if(ans){
		error("writedata failed\n");
	}
}

/**
   Function to read dense matrix into memory from file pointer. Generally used
   by library developer.

   @param[in] fp File to read from.
   @param[in,out] header Header of the array. Read from fp if NULL or its id is 0. Its keywords are taken over and it is reset after reading.
   @return Newly allocated matrix; the caller frees it.
*/
X(mat)* X(readdata)(file_t* fp, header_t* header){
	header_t header2={0,0,0,0};
	if(!header){
		header=&header2;
	}
	if(header->id==0){
		read_header(header, fp);
	}
	uint64_t nx, ny;
	nx=header->nx;
	ny=header->ny;

	X(mat)* out=X(new)((long)nx, (long)ny);
	out->keywords=header->str; header->str=NULL;
	if(PN(out)){//empty if the allocation failed
		readvec(P(out), M_T, header->id, sizeof(T), nx*ny, fp);
	}
	header->id=0; header->nx=0; header->ny=0;//prevent reuse.
	return out;
}

