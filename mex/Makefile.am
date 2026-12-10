AM_CFLAGS=$(MEXOPT) -I$(SRC_DIR)/aos -I$(SRC_DIR)/math 
AM_LDFLAGS=$(LDMEX) $(LDSO)
#LDFLAGS goes before LDADD. Must put maos libraries before matlab libraries.
#The following should be in LDADD instead of AM_LDFLAGS to recompile exes when they are updated
LDADD=../aos/libaos.la $(LIBMEX) 
EXTRA_DIST=io.h interface.h Makefile.mex compile.sh 
EXEEXT=.$(MEXEXT) #Automatic add suffix

.NOTPARALLEL:io.c
if USE_MEX
bin_PROGRAMS=read write aolib maos 

#.c.o:
#	$(MEX) $(AM_CFLAGS) -c $< 

#Two special ones that does not depend on aos library
#read$(EXEEXT):read.c io.c
#	$(MEX) $(SRC_DIR)/mex/read.c $(SRC_DIR)/mex/io.c -lz
#write$(EXEEXT):write.c io.c
#	$(MEX) $(SRC_DIR)/mex/write.c $(SRC_DIR)/mex/io.c -lz

read_SOURCES=read.c io.c soversion.c
read_CFLAGS=$(MEXOPT)
read_LDADD=$(MEXIO_LIBS) -lz

write_SOURCES=write.c io.c soversion.c
write_CFLAGS=$(MEXOPT)
write_LDADD=$(MEXIO_LIBS) -lz

maos_SOURCES=maos.c soversion.c
maos_LDADD=../maos/libmaos.la 
if USE_CUDA
maos_LDADD+=$(LIBCUDA) #must be before LIBMEX, otherwise linking error in debug mode
endif
maos_LDADD+=$(MEXCHOL_LIBS) $(LIBMEX) 
endif

BUILT_SOURCES=maos2mex.h aolib.c
#The generators parse the aos headers and the declarations of the math routines
MEX_PARSED=$(top_srcdir)/aos/*.h $(top_srcdir)/math/*.h $(top_srcdir)/sys/scheduler_client.h $(top_srcdir)/maos/parms.h $(top_srcdir)/maos/types.h
maos2mex.h: $(top_srcdir)/scripts/maos2mex.py $(top_srcdir)/scripts/maos_parse.py $(MEX_PARSED)
	@$(SRC_DIR)/scripts/maos2mex.py $(SRC_DIR) maos2mex.h
aolib.c: $(top_srcdir)/scripts/lib2mex.py $(top_srcdir)/scripts/maos_parse.py $(MEX_PARSED)
	@$(SRC_DIR)/scripts/lib2mex.py $(SRC_DIR) aolib.c
aolib_SOURCES=soversion.c
aolib_LDADD=../aos/libaolib.la $(LDADD)
nodist_aolib_SOURCES=maos2mex.h aolib.c

CLEANFILES=aolib.c maos2mex.h
