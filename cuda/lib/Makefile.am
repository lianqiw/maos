AM_CFLAGS=-I $(top_srcdir)
AM_LDFLAGS=$(CUDA_LDFLAGS)
HEADER_LIB=accphi.h pywfs.h shwfs.h noise.h evl.h atm.h

EXTRA_DIST=$(HEADER_LIB) 
SRCS=accphi.cu pywfs.cu shwfs.cu noise.cu evl.cu atm.cu aolib_gpu.cu

if USE_CUDA
lib_LTLIBRARIES=libcuaos.la
libcuaos_la_SOURCES=$(SRCS) $(EXTRA_DIST)
libcuaos_la_LIBADD=../math/libcumath.la

#aolib.so for Python and Matlab with the GPU routines of lib/wfs_gpu.h (built in lib/ without CUDA;
#not built in C++ mode, see lib/Makefile.am).
if !USE_CPP
bin_PROGRAMS=../../bin/aolib.so
endif
______bin_aolib_so_SOURCES=aolib_so.c
______bin_aolib_so_LDADD=libcuaos.la ../../lib/libaos.la $(CUDA_LIBS) $(EXEFULL_LIBS)
______bin_aolib_so_LDFLAGS=-static -Xcompiler -shared $(LDSO)
#Linker flags depends on system type (native linker is used)
if LINUX
______bin_aolib_so_LDFLAGS+=-lrt -Wl,--whole-archive,.libs/libcuaos.a,../math/.libs/libcumath.a,../../lib/.libs/libaos.a,../../math/.libs/libaomath.a,../../sys/.libs/libaosys.a,--no-whole-archive
else
if DARWIN
______bin_aolib_so_LDFLAGS+=-Wl,-force_load,.libs/libcuaos.a,../math/.libs/libcumath.a,../../lib/.libs/libaos.a,../../math/.libs/libaomath.a,../../sys/.libs/libaosys.a
endif
endif
endif

include $(top_srcdir)/cuda/cuda.am
