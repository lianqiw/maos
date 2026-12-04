AM_CFLAGS=-I$(top_srcdir)

nobase_include_HEADERS=blas.h defs.h fft.h matbin.h mathdef.h matmath.h random.h spbin.h type.h zmath.h\
 cell.h cmath.h dmath.h lmath.h mat.h mathmisc.h numtype.h smath.h sp.h zfarr.h 

#Templates included by the per-type sources (dmath.c, smath.c, cmath.c, zmath.c, lmath.c) instead of being compiled
MATH_TEMPLATES=vec.c mat.c matmath.c blas.c matbin.c fft.c matcomp.c amoeba.c bessik.c sp.c spmm.c spbin.c suitesparse.c matmmap.c
EXTRA_DIST=$(MATH_TEMPLATES)

AOMATH_SRC= dmath.c cmath.c smath.c zmath.c lmath.c mathmisc.c random.c zfarr.c cell.c
#Rebuild the per-type objects when a template changes, also when the dependency files are missing or out of date
dmath.lo smath.lo cmath.lo zmath.lo lmath.lo: $(MATH_TEMPLATES)

lib_LTLIBRARIES=libaomath.la
libaomath_la_SOURCES=$(AOMATH_SRC)
libaomath_la_LIBADD=../sys/libaosys.la 
# $(FFTW_LIB) $(LAPACK) don't put fft or lapack here for flexibility when compiling for mex routines
