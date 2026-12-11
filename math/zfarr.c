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
#include "zfarr.h"
#include "mathdef.h"
/**
  Routines for streaming data to file.
*/
struct zfarr{
	file_t* fp;     /**<pointer to file*/
	long cur;       /**<Current element*/
	long tot;       /**<Total number of elements*/
	uint32_t id;
	char *keywords; /**<Keywords to rewrite the header with when tot is not known*/
};

/**
   Initializing an zfarray object that contains arrays of dmat, cmat, dcell or ccell

   @param[in] nx Number of rows of the cell array. 0 if unknown.
   @param[in] ny Number of columns of the cell array. 0 if unknown.
   @param[in] keywords Keywords written to the header. May be NULL.
   @param[in] format printf style format of the file name.
   @return Newly allocated zfarr, or NULL if the file name is empty or saving is disabled; close it with zfarr_close().
*/
zfarr* zfarr_init2(long nx, long ny, const char *keywords, const char* format, ...){
	format2fn;
	if(!fn) return NULL;
	if(nx<0) nx=0;
	if(ny<0) ny=0;
	file_t* fp=zfopen(fn, "wb");
	if(!fp) return NULL;//saving is disabled (no output folder). zfarr_push() and zfarr_close() accept NULL.
	zfarr* ca=mycalloc(1, zfarr);
	ca->fp=fp;
	ca->cur=0;
	if(!zfisfits(ca->fp)){
		ca->tot=nx*ny;
	}
	if(!ca->tot && keywords) ca->keywords=strdup(keywords);//header is rewritten with the same size in zfarr_close
	header_t header={MCC_ANY, (uint64_t)nx, (uint64_t)ny, (char*)keywords};
	write_header(&header, ca->fp);
	return ca;
}
/**
   Same as zfarr_init2() without keywords.

   @param[in] nx Number of rows of the cell array. 0 if unknown.
   @param[in] ny Number of columns of the cell array. 0 if unknown.
   @param[in] format printf style format of the file name.
   @return Newly allocated zfarr, or NULL if the file name is empty or saving is disabled; close it with zfarr_close().
*/
zfarr *zfarr_init(long nx, long ny, const char *format, ...){
	format2fn;
	return zfarr_init2(nx, ny, NULL, "%s", fn);
}
/**
   Write A into the zfarr ca at location i. Skipped locations are filled with
   empty data if the total size is known. Append at the current location if
   i<=0.

   @param[in,out] ca The zfarr object.
   @param[in] i Location to write to, or <=0 to append.
   @param[in] A_ Array to write. May be NULL.
*/
void zfarr_push(zfarr* ca, long i, const_anyarray A_){
	const cell* A=A_.c;
	if(!ca){
		warning_once("zfarr is NULL\n");
		return;
	}
	if(i>0&&ca->cur>i){
		warning("Invalid. %s, cur=%ld, i=%ld, skip.\n", zfname(ca->fp), ca->cur, i);
		print_backtrace();
		return;
	}
	/*
	if(ca->tot && i>=ca->tot){
		warning_once("zfarr %s overflow. Size is %ld, current position is %ld\n", zfname(ca->fp), ca->tot, ca->cur);
		print_backtrace();
		return;
	}*/
	M_ID id=(M_ID)0;
	if(A){
		id=A->id;
		if(!ca->id){
			ca->id=id;
		}else if(ca->id!=id){
			warning("Data mismatch: %s, existing data is %x, new data is %x", zfname(ca->fp), ca->id, id);
		}
	}
	while(i>0 && ca->cur<i && ca->tot){//fill blank
		writedata(ca->fp, 0, 0);
		ca->cur++;
	}
	if(A || ca->tot){
		writedata(ca->fp, A, 0);
		ca->cur++;
	}
}

/**
   Close the zfarr. Fills unwritten elements with empty data if the total size
   was specified, or updates the header with the actual count otherwise. Frees ca.

   @param[in,out] ca The zfarr object. Freed on return.
*/
void zfarr_close(zfarr* ca){
	if(!ca) return;
	if(ca->tot){//total is specified
		if(ca->cur>ca->tot){//overflow
			warning("zfarr %s is initialized with %ld elements, "
				"but %ld elements were written\n",
				zfname(ca->fp), ca->tot, ca->cur);
		} else if(ca->cur<ca->tot){//under fill
			zfarr_push(ca, ca->tot-1, NULL);
		}
	}else if(zfisasync(ca->fp)){//total is not specified for uncompressed bin file
		zfrewind(ca->fp);
		header_t header={MCC_ANY, (uint64_t)ca->cur, (uint64_t)1, ca->keywords};
		write_header(&header, ca->fp);
	}else if(!zfisfits(ca->fp)){//compressed file cannot be rewound for writing
		warning("zfarr %s: cannot update the number of elements in a compressed file.\n", zfname(ca->fp));
	}
	zfclose(ca->fp);
	free(ca->keywords);
	free(ca);
}
/**
   Close an array of zfarr and free the array.

   @param[in,out] ca Array of zfarr objects. Each and the array itself are freed.
   @param[in] nc Number of elements in ca.
*/
void zfarr_close_n(zfarr** ca, int nc){
	if(!ca) return;
	for(int ic=0; ic<nc; ic++){
		zfarr_close(ca[ic]);
	}
	free(ca);
}
