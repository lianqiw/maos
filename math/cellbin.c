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
   \file cellbin.c
   Reading and writing arrays and cell arrays of any type from and to files and sockets, with conversion of the
   element type when the type requested differs from the type in the file.
*/
#include <unistd.h>
#include <limits.h>
#include "mathdef.h"
/**
   Write array or cell array to file.

   @param[in] fp File to write to. Must be NULL when ncol>0.
   @param[in] A_ Array or cell array to write.
   @param[in] ncol 0: normal writing. -1: initialize async data. >0: async writing of the first ncol columns.
*/
void writedata(file_t* fp, const_anyarray A_, long ncol){
	if(fp&&ncol>0){
		error("writedata_by_id should be called with either fp or ncol, but not both, aborted.\n");
		return;
	}
	if(!A_.c || iscell(A_.c)){//empty data is treated as cell
		const cell* A=A_.c;
		if(ncol==-1 && fp && !zfisasync(fp)){
			//async writing is not supported for fits or compressed files. data is written when A is freed (see cellfree_do).
			return;
		}
		if(ncol<=0){//not async write.
			header_t header={MCC_ANY, (uint64_t)NX(A), (uint64_t)NY(A), A?A->keywords:NULL};
			write_header(&header, fp);
		}
		uint32_t id=0;//find the type
		for(long ix=0; ix<PN(A); ix++){
			if(P(A,ix)){
				id=P(A,ix)->id;
				break;
			}
		}
		for(long ix=0; ix<PN(A); ix++){
			if(P(A,ix)){
				writedata(fp, P(A,ix), ncol);
			}else if(ncol<=0){//write empty (not for async writing, where fp is NULL)
				header_t header={id, (uint64_t)0, (uint64_t)0, NULL};
				write_header(&header, fp);
			}
		}
	}else switch(A_.c->id&0xFFFF){
		case M_DBL:
			dwritedata(fp, A_.dm, ncol);break;
		case M_CMP:
			cwritedata(fp, A_.cm, ncol);break;
		case M_FLT:
			swritedata(fp, A_.sm, ncol);break;
		case M_ZMP:
			zwritedata(fp, A_.zm, ncol);break;
		case M_LONG:
			lwritedata(fp, A_.lm, ncol);break;
#if LONG_MAX!=INT_MAX
		case M_INT:
			iwritedata(fp, A_.im, ncol);break;
#endif
		case M_DSP:
			dspwritedata(fp, A_.ds);break;
		case M_SSP:
			sspwritedata(fp, A_.ss);break;
		case M_CSP:
			cspwritedata(fp, A_.cs);break;
		case M_ZSP:
			zspwritedata(fp, A_.zs);break;
		default:{
			const cell *A=A_.c;
			const int id=A->id&0xFFFF;
			if(id==M_INT64||id==M_INT32||id==M_INT16||id==M_UINT8){//other integer arrays (16 and 8 bit, or with another id), e.g., from python
				const size_t size=id==M_INT64?8:(id==M_INT32?4:(id==M_INT16?2:1));
				if(ncol<=0) writearr(fp, 0, size, A->id, A->keywords, P(A), NX(A), NY(A));
			}else{
				error("Unknown id=%u\n", A->id);
			}
		}
	}
}
/**
   Write array or cell array A to file with name given by the printf-style
   format. Does nothing if the file name is empty or cannot be opened.

   @param[in] A Array or cell array to write.
   @param[in] format printf-style format of the file name.
*/
void writebin(const_anyarray A, const char* format, ...){
	format2fn;
	if(!fn) return;
	file_t* fp=zfopen(fn, "wb");
	if(!fp) return;
	writedata(fp, A, 0);
	zfclose(fp);
}
/**
   Asynchronously write data to the file previously initialized with writedata() with ncol=-1.

   @param[in] A Array or cell array to write.
   @param[in] ncol Number of columns that are ready to write. Must not be 0.
*/
void writecell_async(const_anyarray A, long ncol){
	if(ncol==0){
		dbg("writecell_async should not be called with ncol=0.\n");
	}else{
		writedata(NULL, A, ncol);
	}
}
/**
   A generic routine for write data to file with separate keywords

   @param[in,out] Ac_ Array or cell array to write; its keywords are replaced by keywords if not NULL.
   @param[in] keywords Keywords to write.
   @param[in] format printf-style format of the file name.
*/
void writebin_header(anyarray Ac_, const char* keywords, const char* format, ...){
	format2fn;
	cell* Ac=Ac_.c;
	if(Ac && keywords){
		free(Ac->keywords);
		Ac->keywords=strdup(keywords);
	}
	writebin(Ac, "%s", fn);
}
/**
	Read a block which may be cell array or basic arrys. do not scan.  id is
	intended only for the fundamental data. header is read first if header==0 or header->id==0.

   @param[in] fp File to read from.
   @param[in] id Requested type of the fundamental data. 0 to use the type in the file
   (64 bit integer arrays are read as lmat, and 32, 16, and 8 bit ones as imat).
   @param[in,out] header Header of the block. May be NULL. Its str is taken by the returned cell array.
   @return Newly allocated data; the caller frees it. NULL if empty or if reading fails.
*/
cell *readdata(file_t *fp, M_ID id, header_t *header){
	header_t header2={0,0,0,0};
	if(!header){//header is not yet read
		header=&header2;
	}
	if(!header->id){
		if(read_header(header, fp)) return NULL;
	}
	if(!header->nx || !header->ny){
		if(!header->str){
			return NULL;
		}
	}
	long nx=header->nx;
	long ny=header->ny;
	cell *res=NULL;
	//dbg("calling readdata_cell with dimension %ldx%ld\n", nx, ny);
	if(iscell(&header->id)){
		cell *dcout=cellnew(nx, ny);
		dcout->keywords=header->str; header->str=0;
		header_t headerc={0,0,0,0};
		int ans=0;
		
		for(long i=0; i<PN(dcout); i++){
			if((ans=read_header(&headerc, fp))){
				dbg3("read_header failed:%s, err=%d, i=%ld\n", zfname(fp), ans, i);
				break;
			}
			//Avoid calling readdata_auto to avoid scan. 
			P(dcout, i)=readdata(fp, id, &headerc);
		}
		res=dcout;
	}else{
		void *out=NULL;
		
		if(!id){
			id=header->id;
			switch(id&0xFFFF){//64 bit integers are read as lmat, and smaller ones as imat
			case M_INT64:
				id=M_LONG;break;
			case M_INT32: case M_INT16: case M_UINT8:
				id=M_INT;break;
			}
		}
		switch(id&0xFFFF){
		case M_DBL:
			out=dreaddata(fp, header);break;
		case M_FLT:
			out=sreaddata(fp, header);break;
		case M_CMP:
			out=creaddata(fp, header);break;
		case M_ZMP:
			out=zreaddata(fp, header);break;
		case M_LONG:
			out=lreaddata(fp, header);break;
#if LONG_MAX!=INT_MAX
		case M_INT:
			out=ireaddata(fp, header);break;
#endif
		case M_DSP32: case M_DSP64: /**Possible to read mismatched integer*/
			out=dspreaddata(fp, header);break;
		case M_SSP32: case M_SSP64:
			out=sspreaddata(fp, header);break;
		case M_CSP32: case M_CSP64:
			out=cspreaddata(fp, header);break;
		case M_ZSP64: case M_ZSP32:
			out=zspreaddata(fp, header);break;
		default:
			warning("data type id=%ux not supported\n", id);
			out=NULL;
		}
	
		res=(cell*)out;
	}
	return res;
}
/**
   scan file for next set of data. first header is already read.

   @param[in] fp File to read from.
   @param[in] id Requested type of the fundamental data. 0 to use the type in the file.
   @param[in,out] header The already read header. Used to read the following headers.
   @return Newly allocated nx*1 cell array containing all the blocks; the caller frees it. NULL if none.
*/
static cell *readdata_scan(file_t *fp, M_ID id, header_t *header){
	cell *dcout=0;
	int maxlen=10;
	cell **tmp=mymalloc(maxlen, cell*);
	int nx=0;
	do{
		cell *tmp2=readdata(fp, id, header);
		free(header->str);header->str=0;
		if(tmp2){
			if(nx>=maxlen){
				maxlen*=2;
				tmp=myrealloc(tmp, maxlen, cell*);
			}
			tmp[nx++]=tmp2;
		} else{
			break;
		}
	} while(!read_header(header, fp));
	
	if(nx>0){
		dcout=cellnew(nx, 1);
		memcpy(P(dcout), tmp, sizeof(cell*)*nx);
	}
	free(tmp);
	return dcout;
}
/**
   Read data from file. level indicate intention, which may not match the file, in which case conversion is done.

   There are two cases the file may be scanned to real all data, only at the top level though
   1. Found array of fundamental data but level is not 0. Used to wrap mat to cell or read fits file extension
   2. Found cell array with zero dimension.

   Function should be called at the top level only (right after opening file or socket)

   @param[in] fp File to read from.
   @param[in] id Magic number of request fundamental data. data is converted if it does not match magic
   number from the file.
   @param[in] level 0: array of fundamental data. 1: cell of fundamental data. >1: cell of cell ... -1:
   automatically identify and read all data; top level non-cell data will be combined to a cell (e.g.,
   fits). <-1: only from recursive calling when the initial level is -1.
   @param[in,out] header Header that is already read. May be NULL. It is reset on return.
   @return Newly allocated data; the caller frees it. NULL if reading fails.
*/
static cell* readdata_auto(file_t* fp, M_ID id, int level, header_t* header){
	//dbg("level=%d\n", level);
	header_t header2={0,0,0,0};
	if(!header){
		header=&header2;
	}
	//if header is not supplied, read from file
	if(header->id==0 && read_header(header, fp)){
		return NULL;//read header failed
	}
	void* out=0;
	//scan file in automatic mode or when cell dimension is 0 or when request cell but data is not cell.
	
	if(!iscell(&header->id)){//data is not cell
		if(level==0||level<-1){// and no scan is desired
			out=readdata(fp, id, header);
		}else{//want to scan or want cell array
			out=readdata_scan(fp, id, header);
		}
	}else if(header->nx && header->ny){//cell with deterministic size
		out=readdata(fp, id, header);
	}else if(!read_header(header, fp)){//cell with unknown size (0). scan. 
		out=readdata_scan(fp, id, header);
	}
	
	if(level==0){//want mat, but found cell
	 	while(out && iscell(out)){
			cell *dcout=(cell*)out;
			if(PN(dcout)==0){
				out=NULL;
				cellfree(dcout);
			}else if(PN(dcout)>=1){
				if(PN(dcout)>1){
					warning("%s: using the first cell when multiple is found\n", zfname(fp));
				}
				out=P(dcout,0);
				P(dcout,0)=0;
				cellfree(dcout);
			}
		}
	}else if (level==-1&&!iscell(&header->id)&&out&&iscell(out)&&PN((cell*)out)==1){
		//automatic scan mode with only one element, do not wrap into array
		//dbg("level=%d, scan mode find only a single element.\n", level);
		cell* out2=P((cell*)out, 0);
		P((cell*)out, 0)=0;
		cellfree(out);
		out=out2;
	}
	free(header->str);header->str=0;
	header->id=0; header->nx=0; header->ny=0;//prevent reuse.
	return (cell*)out;
}
/**
   Read array or cell array from an opened file, socket, or pipe, like readbin_id().

   @param[in] fp File to read from, e.g., from zfdopen_as().
   @param[in] id Requested fundamental data type. 0 for native.
   @param[in] level Cell nesting level, see readdata_auto(). -1 to detect automatically.
   @return Newly allocated data; the caller frees it. NULL if empty or if reading fails.
*/
cell* readbin_fp(file_t* fp, M_ID id, int level){
	return fp?readdata_auto(fp, id, level, 0):NULL;
}
/**
   Read array or cell array from file with name given by the printf-style format.
   id is the requested fundamental data type (converted if necessary, 0 for
   native), level is the cell nesting level, see readdata_auto(). Returns NULL
   if the file cannot be opened. The caller owns the result.

   @param[in] id Requested fundamental data type. 0 for native.
   @param[in] level Cell nesting level, see readdata_auto().
   @param[in] format printf-style format of the file name.
   @return Newly allocated data; the caller frees it. NULL if the file cannot be opened.
*/
cell* readbin_id(M_ID id, int level, const char* format, ...){
	format2fn;
	file_t* fp=NULL;
	if(!fn||!(fp=zfopen(fn, "rb"))){
		dbg("Unable to read from file %s (empty).\n", fn);
		return NULL;
	}
	cell* out=readdata_auto(fp, id, level, 0);
	zfclose(fp);
	return out;
}
/**
   Read any data from file with automatic type and nesting detection. The
   caller needs to cast the result and free it.

   @param[in] format printf-style format of the file name.
   @return Newly allocated data; the caller frees it. NULL if the file cannot be opened.
*/
cell* readbin(const char* format, ...){
	format2fn;
	return readbin_id(M_0, -1, "%s", fn);
}
/**
   A generic routine for reading data from socket. User need to cast the result.
   We dup the fd to avoid close it after read.

   @param[in] sock The socket.
   @return Newly allocated data; the caller frees it. NULL on failure.
*/
cell* readsock(int sock){
	file_t* fp=zfdopen(dup(sock));
	cell* out=fp?readdata_auto(fp, (M_ID)0, -1, 0):NULL;
	zfclose(fp);
	return out;
}
/**
   A generic routine for write data to socket.
   We dup the fd to avoid close it after read.

   @param[in] A Array or cell array to write.
   @param[in] sock The socket.
*/
void writesock(const_anyarray A, int sock){
	file_t* fp=zfdopen(dup(sock));
	if(fp) writedata(fp, A, 0);
	zfclose(fp);
}
/**
   Read spint array of size nx*ny from file and do optional data conversion.

   @param[in,out] fp The file to read from.
   @param[out] nx Number of rows read. Can be NULL.
   @param[out] ny Number of columns read. Can be NULL.
   @return The array, or NULL if reading failed. Newly allocated; the caller frees it.
*/
spint* readspint(file_t* fp, long* nx, long* ny){
	header_t header={0};
	if(read_header(&header, fp)){
		free(header.str);
		if(nx) *nx=0;
		if(ny) *ny=0;
		return NULL;
	}
	free(header.str);
	spint* out=NULL;
	size_t len=(size_t)header.nx*header.ny;
	if(nx) *nx=len?(long)header.nx:0;
	if(ny) *ny=len?(long)header.ny:0;
	if(len){
		out=mymalloc(len, spint);
		if(readvec(out, M_SPINT, header.id, sizeof(spint), len, fp)){
			free(out);
			return NULL;
		}
	}
	return out;
}
/**
   Read nmemb elements of type magic from file. Complex numbers are read as
   pairs of real numbers so that the byte swapping for fits files is done on
   each real component.

   @param[out] p The output array.
   @param[in] magic Magic number (data type) of the data in the file and p.
   @param[in] size Size in bytes of each element.
   @param[in] nmemb Number of elements to read.
   @param[in,out] fp The file to read from.
   @return 0 if succeeded, nonzero if failed.
*/
static int readvec_do(void* p, uint32_t magic, size_t size, size_t nmemb, file_t* fp){
	if(magic_iscomplex(magic)){
		return zfread(p, size/2, nmemb*2, fp);
	}else{
		return zfread(p, size, nmemb, fp);
	}
}
/**
   Read a vector from file and convert it if the type in the file differs from the type of p.

   Real and integer types (double, float, and 64, 32, 16, and 8 bit integers) are converted to each other and to
   complex types; single and double precision complex are converted to each other. Complex data is not converted
   to a real or integer type (the imaginary part would be lost).

   @param[out] p The output array.
   @param[in] magic_p Magic number (data type) of p.
   @param[in] magic_file Magic number (data type) of data in the file.
   @param[in] size Size in bytes of each element of p. Only used if no conversion is needed.
   @param[in] nmemb Number of elements to read.
   @param[in,out] fp The file to read from.
   @return 0 if succeeded, nonzero if failed.
*/
int readvec(void* p, uint32_t magic_p, uint32_t magic_file, size_t size, size_t nmemb, file_t* fp){
	if(!p||!fp) return -1;
	if(nmemb==0) return 0;
	magic_p&=0xFFFF;
	magic_file&=0xFFFF;
	if(magic_p==magic_file){
		return readvec_do(p, magic_file, size, nmemb, fp);
	}
	int ans=0;
	int done=0;
	//types that are read from the file (M2, T2) and converted to (M1, T1)
#define FOR_REAL(F, M1, T1)\
	F(M1, T1, M_DBL, double) F(M1, T1, M_FLT, float)\
	F(M1, T1, M_INT64, int64_t) F(M1, T1, M_INT32, int32_t) F(M1, T1, M_INT16, int16_t) F(M1, T1, M_UINT8, uint8_t)
#define CONVERT(M1, T1, M2, T2)\
	if(!done && magic_p==M1 && magic_file==M2){\
		T2 *p2=mymalloc(nmemb,T2);\
		if(!(ans=readvec_do(p2, M2, sizeof(T2), nmemb, fp))){\
			for(size_t i=0; i<nmemb; i++){\
				((T1*)p)[i]=(T1)(p2[i]);\
			}\
		}\
		free(p2);\
		done=1;\
	}
	FOR_REAL(CONVERT, M_DBL, double)
	FOR_REAL(CONVERT, M_FLT, float)
	FOR_REAL(CONVERT, M_INT64, int64_t)
	FOR_REAL(CONVERT, M_INT32, int32_t)
	FOR_REAL(CONVERT, M_INT16, int16_t)
	FOR_REAL(CONVERT, M_UINT8, uint8_t)
	FOR_REAL(CONVERT, M_CMP, dcomplex)
	FOR_REAL(CONVERT, M_ZMP, fcomplex)
	CONVERT(M_CMP, dcomplex, M_ZMP, fcomplex)
	CONVERT(M_ZMP, fcomplex, M_CMP, dcomplex)
#undef CONVERT
#undef FOR_REAL
	if(!done){
		warning("%s: unable to convert data of type %x to type %x\n", zfname(fp), magic_file, magic_p);
		ans=-1;
	}
	return ans;
}
