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
   \file aolib.c
   Wrappers exported by aolib.so and aolib.mex (see aolib.h). Compiled into
   each of them (not in libaos); with AOLIB_SO for aolib.so, which then also
   has the library constructor and destructor.
*/
#include "aos.h"
#include "aolib.h"
/**
   Read an array or cell array from file fn (readbin()).

   @param[in] fn File name.
   @return Newly allocated data; the caller frees it.
*/
cell* aolib_read(const char* fn){
	return readbin("%s", fn);
}
/**
   Write an array or cell array to file fn (writebin()).

   @param[in] A Array or cell array.
   @param[in] fn File name.
*/
void aolib_write(const cell* A, const char* fn){
	writebin(A, "%s", fn);
}
/**
   Write an array or cell array to file fn with the keywords given (writebin_header()).

   @param[in,out] A Array or cell array. Its keywords are replaced by keywords.
   @param[in] keywords The keywords.
   @param[in] fn File name.
*/
void aolib_write_header(cell* A, const char* keywords, const char* fn){
	writebin_header(A, keywords, "%s", fn);
}
/**
   Read an array or cell array from socket sock (readsock()).

   @param[in] sock The socket.
   @return Newly allocated data; the caller frees it.
*/
cell* aolib_readsock(int sock){
	return readsock(sock);
}
/**
   Write an array or cell array to socket sock (writesock()).

   @param[in] A Array or cell array.
   @param[in] sock The socket.
*/
void aolib_writesock(const cell* A, int sock){
	writesock(A, sock);
}
/**
   Add a folder to the search path of input files (addpath()).

   @param[in] path The folder.
*/
void aolib_addpath(const char* path){
	addpath(path);
}
/**
   Remove a folder from the search path of input files (rmpath()).

   @param[in] path The folder.
*/
void aolib_rmpath(const char* path){
	rmpath(path);
}
/**
   Size in bytes of real: 8, or 4 when compiled with --disable-double. Used by the Python bindings to pass real
   numbers and arrays of dmat, cmat, dsp, and csp in the right precision.

   @return sizeof(real).
*/
int aolib_real_size(void){
	return (int)sizeof(real);
}
#ifdef AOLIB_SO
/**
   Library constructor of aolib.so: print a message and handle error()
   (SIGUSR2) so that it does not quit Python. The other signals are left to
   Python (KeyboardInterrupt, faulthandler). Not in aolib.mex, which registers
   its own (mex/interface.h).
*/
static __attribute__((constructor)) void aolib_init(){
	fprintf(stdout, "aolib loaded\n");
	register_error_handler(dummy_signal_handler);
}
/**
   Library destructor of aolib.so: print a message when it is unloaded.
*/
static __attribute__((destructor)) void aolib_deinit(){
	fprintf(stdout, "aolib unloaded\n");
}
#endif
