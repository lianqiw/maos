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
#include "type.h"
#include "spbin.h"
#include "defs.h"
/**
   Function to write sparse matrix data into file pointed using a file
   pointer. Generally used by library developer.  We do not convert data during
   saving, but rather do the conversion during reading. The matrix is sorted
   in place before writing.

   @param[in] fp File to write to.
   @param[in] sp Sparse matrix to write. NULL or empty writes an empty header.
*/
void X(spwritedata)(file_t* fp, const X(sp)* sp){
	header_t header={M_SPT, 0, 0, NULL};
	if(sp&&sp->nzmax&&sp->nx&&sp->ny){//must match the condition in X(spreaddata)
		header.nx=sp->nx;
		header.ny=sp->ny;
		header.str=sp->keywords;
	}
	write_header(&header, fp);
	if(sp&&sp->nzmax&&sp->nx&&sp->ny){//must match the condition in X(spreaddata)
		X(spsort)((X(sp)*)sp);/*sort the matrix to have the right order */
		uint64_t nzmax;
		nzmax=sp->pp[sp->ny];/*don't use sp->nzmax, which maybe larger than actual */
		zfwrite(&nzmax, sizeof(uint64_t), 1, fp);
		zfwrite(sp->pp, sizeof(spint), sp->ny+1, fp);
		zfwrite(sp->pi, sizeof(spint), nzmax, fp);
		zfwrite(sp->px, sizeof(T), nzmax, fp);
	}
}


/**
   Function to read sparse matrix data from file pointer into memory. Used by
   library developer.

   @param[in] fp File to read from.
   @param[in,out] header Header of the data. If NULL or its id is 0, the header
   is read from fp. Its keywords are taken over and its fields reset on return.
   @return Newly allocated sparse matrix, or NULL if empty; the caller frees it.
*/
X(sp)* X(spreaddata)(file_t* fp, header_t* header){
	header_t header2={0,0,0,0};
	if(!header){
		header=&header2;
	}
	if(header->id==0){
		read_header(header, fp);
	}
	long m=header->nx;
	long n=header->ny;
	uint64_t nzmax=0;
	X(sp)* out=NULL;
	if(m!=0&&n!=0){
		uint32_t magic2=0;
		uint32_t magic1=0;
		switch(header->id){
		case M_DSP64:
			magic1=M_DBL;
			magic2=M_INT64;
			break;
		case M_SSP64:
			magic1=M_FLT;
			magic2=M_INT64;
			break;
		case M_DSP32:
			magic1=M_DBL;
			magic2=M_INT32;
			break;
		case M_SSP32:
			magic1=M_FLT;
			magic2=M_INT32;
			break;
#ifdef COMP_COMPLEX
		case M_CSP64:
			magic1=M_CMP;
			magic2=M_INT64;
			break;
		case M_ZSP64:
			magic1=M_ZMP;
			magic2=M_INT64;
			break;
		case M_CSP32:
			magic1=M_CMP;
			magic2=M_INT32;
			break;
		case M_ZSP32:
			magic1=M_ZMP;
			magic2=M_INT32;
			break;
#endif
		default:
			error("This is not a valid sparse matrix file. magic=%x\n", header->id);
			free(header->str); header->str=NULL;
			return NULL;
		}
		zfread(&nzmax, sizeof(uint64_t), 1, fp);
		{//check the sizes against overflow and the data left in the file (see read_header())
			const uint64_t nidx=magic2==M_INT64?8:4, nval=(magic1==M_CMP?16:(magic1==M_DBL||magic1==M_ZMP?8:4));
			const uint64_t nmax=(uint64_t)LONG_MAX/32;
			const long avail=zfavail(fp);
			if(nzmax>nmax||(uint64_t)n>nmax||(avail>=0&&(n+1)*nidx+nzmax*(nidx+nval)>(uint64_t)avail)){
				error("Invalid sparse matrix %llux%llu with %llu nonzeros (corrupt or truncated file).\n",
					(unsigned long long)m, (unsigned long long)n, (unsigned long long)nzmax);
				free(header->str); header->str=NULL;
				header->id=0; header->nx=0; header->ny=0;
				return NULL;
			}
		}
		if(nzmax!=0){
			out=X(spnew)(m, n, nzmax);
			out->keywords=header->str; header->str=NULL;
			readvec(out->pp, M_SPINT, magic2, sizeof(spint), n+1, fp);
			readvec(out->pi, M_SPINT, magic2, sizeof(spint), nzmax, fp);
			readvec(out->px, M_T, magic1, sizeof(T), nzmax, fp);
		}else{//the column pointers are still present
			size_t nbyte=(magic2==M_INT64?sizeof(int64_t):sizeof(int32_t))*(n+1);
			void *pp=malloc(nbyte);
			zfread(pp, 1, nbyte, fp);
			free(pp);
		}
	}
	free(header->str); header->str=NULL;
	header->id=0; header->nx=0; header->ny=0;//prevent reuse.
	return out;
}
