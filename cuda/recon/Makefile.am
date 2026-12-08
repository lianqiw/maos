AM_CFLAGS=-I $(top_srcdir)
AM_LDFLAGS=$(CUDA_LDFLAGS)
#In the order of include:
HEADER_LIB=gpu_recon.h  recon.h  recon_geom.h
#cuwfs.cu cuwfs.h
EXTRA_DIST=$(HEADER_LIB)
SRCS=mvm_direct.cu  mvm_trans.cu  recon.cu  recon_geom.cu  moao.cu

if USE_CUDA
lib_LTLIBRARIES=libcurecon.la
libcurecon_la_SOURCES=$(SRCS) $(EXTRA_DIST)
libcurecon_la_LIBADD=../sim/libcusim.la
endif

include $(top_srcdir)/cuda/cuda.am
