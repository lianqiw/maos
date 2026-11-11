AM_CFLAGS=-I $(top_srcdir) #Compiler flags for each target that doesn't specify per target CFLAGS. Supplements CFLAGS
AM_LDFLAGS=$(CUDA_LDFLAGS)
#the libs can not be in AM_LDFLAGS otherwise in mac the binary will not be updated when the libs change (in MAC)#Notice the order. previous dependent on later
nobase_include_HEADERS=common.h maos.h parms.h types.h utils.h powfs.h \
	aper.h recon.h  sim.h fdpcg.h recon_utils.h powfs_utils.h petal_utils.h segment_utils.h dither_utils.h plot_utils.h twfs.h ahst.h sim_utils.h surf.h save.h mvm_client.h moao.h 
	
SRCS=setup.c parms.c utils.c powfs.c aper.c	sim.c fdpcg.c wfsgrad.c perfevl.c wfsints.c	\
    recon_setup.c recon_geom.c recon_fit.c recon_tomo.c recon_mvst.c recon_lsr.c recon_mvm.c recon.c recon_utils.c powfs_utils.c petal_utils.c segment_utils.c dither_utils.c plot_utils.c twfs.c\
    cachedm.c filter.c ahst.c sim_utils.c surf.c \
    moao.c save.c mvm_client.c

lib_LTLIBRARIES=libmaos.la
libmaos_la_SOURCES=$(SRCS)
libmaos_la_LIBADD=../lib/libaos.la
if USE_CUDA
libmaos_la_LIBADD+=../cuda/recon/libcurecon.la
endif

bin_PROGRAMS=../bin/maos
___bin_maos_SOURCES=maos.c
___bin_maos_LDADD=libmaos.la $(EXEFULL_LIBS)
