AM_CFLAGS=-I $(top_srcdir)
AM_LDFLAGS=$(CUDA_LDFLAGS)
HEADER_LIB=cpu.h prop_map.h accphi.h draw.h pywfs.h shwfs.h noise.h evl.h atm.h pcg.h solve.h fdpcg.h tomo.h fit.h moao.h phase.h

EXTRA_DIST=$(HEADER_LIB) 
SRCS=prop_map.cu accphi.cu draw.cu pywfs.cu shwfs.cu noise.cu evl.cu atm.cu pcg.cu solve.cu fdpcg.cu tomo.cu fit.cu moao.cu phase.cu aolib_gpu.cu

if USE_CUDA
lib_LTLIBRARIES=libcuaos.la
libcuaos_la_SOURCES=$(SRCS) $(EXTRA_DIST)
libcuaos_la_LIBADD=../math/libcumath.la
endif

include $(top_srcdir)/cuda/cuda.am
