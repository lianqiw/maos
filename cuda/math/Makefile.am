AM_CFLAGS=-I $(top_srcdir)
AM_LDFLAGS=$(CUDA_LDFLAGS)
#In the order of include:
HEADER_LIB=common.h runtime.h fft.h memcache.h cublas.h curmat.h gpu_math.h kernel.h types.h copy.h cumath.h

EXTRA_DIST=$(HEADER_LIB) 
SRCS=runtime.cu fft.cu memcache.cu cublas.cu curmat.cu kernel.cu types.cu copy.cu gpu_math.cu

if USE_CUDA
lib_LTLIBRARIES=libcumath.la
libcumath_la_SOURCES=$(SRCS) $(EXTRA_DIST)
libcumath_la_LIBADD=$(CUDA_LIBS)
endif

include $(top_srcdir)/cuda/cuda.am
