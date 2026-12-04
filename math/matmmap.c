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
#include "mathdef.h"
#include "defs.h"

/**
   Create a new X(mat) matrix object, mmapped from file. The file is truncated if already exists in rw mode. If the
   file name is empty, starts with '-', or saving is disabled (except for shared memory), anonymous memory is used.

   @param[in] nx Number of rows.
   @param[in] ny Number of columns.
   @param[in] keywords Keywords to save in the header. Can be NULL.
   @param[in] format printf style format of the file name, followed by its arguments.
   @return The zero initialized matrix, or NULL if nx or ny is 0 or mmap failed. Newly allocated; the caller frees it.
*/
X(mat)* X(new_mmap)(long nx, long ny, const char* keywords, const char* format, ...){
	if(!nx||!ny) return NULL;
	format2fn;
	if(fn&&fn[0]=='-') fn=NULL;//leading - disables filename.
	if(fn&&disable_save&&!IS_SHM(fn)){
		//dbg("File saving is disabled\n");
		fn=NULL;
		//return X(new)(nx, ny);
	}
	size_t metasize=3*8+bytes_header(keywords);//size of meta data. 
	size_t msize=nx*ny*sizeof(T)+metasize;//total size of file/memory
	mem_t* mem=mmap_open(fn, msize, 1);
	if(!mem){
		dbg("mmap_open failed\n");
		return NULL;
	}
	char* map=(char*)mem_p(mem);//save value of map
	mmap_write_header(&map, M_T, nx, ny, keywords);
	X(mat)* out=X(new_do)(nx, ny, (T*)map, mem);
	memset(map, 0, nx*ny*sizeof(T));//Is this necessary?
	if(keywords) out->keywords=strdup(keywords);
	return out;
}
/**
   Create a new dense matrix cell object, mmapped from file. The file is
   truncated if already exists.

   @param[in] nx Number of rows of the cell.
   @param[in] ny Number of columns of the cell.
   @param[in] nnx Number of rows of each block. If the pointer value is negative, its negation is used for all blocks.
   @param[in] nny Number of columns of each block, with the same convention as nnx. If NULL, 1 is used.
   @param[in] keywords Keywords to save in the header. Can be NULL.
   @param[in] format printf style format of the file name, followed by its arguments.
   @return The cell with zero initialized blocks, or NULL if nx or ny is 0 or mmap failed. Newly allocated; the
   caller frees it.
*/
X(cell)* X(cellnew_mmap)(long nx, long ny, long* nnx, long* nny, const char* keywords, const char* format, ...){
	if(!nx||!ny) return NULL;
	format2fn;
	if(fn&&fn[0]=='-') fn=NULL;//leading - disables filename.
	if(disable_save&&!IS_SHM(fn)){
		//dbg("File saving is disabled\n");
		fn=NULL;
		//return X(cellnew_dims)(nx, ny, nnx, nny);
	}
	
	long metasize=3*8;
	long msize=metasize+bytes_header(keywords);
	for(long ix=0; ix<nx*ny; ix++){
		long mx=(long)nnx>0?nnx[ix]:(-(long)nnx);
		long my=nny?((long)nny>0?nny[ix]:(-(long)nny)):1;
		msize+=metasize+mx*my*sizeof(T);
	}
	mem_t* mem=mmap_open(fn, msize, 1);
	if(!mem){
		dbg("mmap_open failed\n");
		return NULL;
	}
	char* map=(char*)mem_p(mem);
	mmap_write_header(&map, MCC_ANY, nx, ny, keywords);
	X(cell)* out=X(cellnew)(nx, ny);
	if(keywords) out->keywords=strdup(keywords);

	for(long ix=0; ix<nx*ny; ix++){
		long mx=(long)nnx>0?nnx[ix]:(-(long)nnx);
		long my=nny?((long)nny>0?nny[ix]:(-(long)nny)):1;
		mmap_write_header(&map, M_T, mx, my, NULL);
		if(mx&&my){
			P(out,ix)=X(new_do)(mx, my, (T*)map, mem);
		}
		memset(map, 0, mx*my*sizeof(T));//Is this necessary?
		map+=mx*my*sizeof(T);
	}

	return out;
}
/**
   Create a new dense matrix cell object, with identical blocks, mmapped from
   file. be aware that the data is not 8-byte aligned. The file is truncated if
   already exists.

   @param[in] nx Number of rows of the cell.
   @param[in] ny Number of columns of the cell.
   @param[in] mx Number of rows of each block.
   @param[in] my Number of columns of each block.
   @param[in] keywords Keywords to save in the header. Can be NULL.
   @param[in] format printf style format of the file name, followed by its arguments.
   @return The cell with zero initialized blocks, or NULL if nx or ny is 0 or mmap failed. Newly allocated; the
   caller frees it.
*/
X(cell)* X(cellnew_same_mmap)(long nx, long ny, long mx, long my, const char* keywords, const char* format, ...){
	format2fn;
	return X(cellnew_mmap)(nx, ny, (long*)-mx, (long*)-my, keywords, fn?"%s":NULL, fn);
}
/**
   Create a matrix that references data in a mmapped file at the current position and advance the position.

   @param[in,out] map Pointer to the current position in the mapped memory. Advanced past the matrix.
   @param[in] mem The memory handle of the mapping, referenced by the matrix.
   @return The matrix referencing the mapped data. Newly allocated; the caller frees it.
*/
static X(mat*) X(readdata_mmap)(char** map, mem_t* mem){
	long nx, ny;
	uint32_t magic;
	const char* keywords;
	mmap_read_header(map, &magic, &nx, &ny, &keywords);
	if(magic!=M_T){
		error("File has magic %d, we want %d\n", (int)magic, M_T);
		return NULL;
	}
	X(mat)* out=X(new_do)(nx, ny, (T*)(*map), mem);
	*map+=nx*ny*sizeof(T);
	if(out&&keywords){
		out->keywords=strdup(keywords);
	}
	return out;
}
/**
   Map the file to memory in read only, shared mode.

   @param[in] format printf style format of the file name, followed by its arguments.
   @return The matrix referencing the mapped data, or NULL if mmap failed. Newly allocated; the caller frees it.
*/
X(mat*) X(read_mmap)(const char* format, ...){
	format2fn;
	mem_t* mem=mmap_open(fn, 0, 0);
	if(!mem){
		dbg("mmap_open failed\n");
		return NULL;
	}
	char* map=(char*)mem_p(mem);
	X(mat)* out=X(readdata_mmap)(&map, mem);
	return out;
}

/**
   Map the file to memory in read only, shared mode.

   @param[in] format printf style format of the file name, followed by its arguments.
   @return The cell array with blocks referencing the mapped data, or NULL if mmap failed. Newly allocated; the
   caller frees it.
*/
X(cell)* X(cellread_mmap)(const char* format, ...){
	format2fn;
	mem_t* mem=mmap_open(fn, 0, 0);
	if(!mem){
		dbg("mmap_open failed\n");
		return NULL;
	}
	char* map=(char*)mem_p(mem);
	long nx, ny;
	uint32_t magic;
	const char* keywords;
	mmap_read_header(&map, &magic, &nx, &ny, &keywords);
	if(!iscell(&magic)){
		error("We want a cell array, File has %x\n", (int)magic);
		mem_unref(&mem);
		return NULL;
	}
	X(cell)* out=X(cellnew)(nx, ny);
	if(keywords) out->keywords=strdup(keywords);
	for(long ix=0; ix<nx*ny; ix++){
		P(out,ix)=X(readdata_mmap)(&map, mem);
	}
	return out;
}
