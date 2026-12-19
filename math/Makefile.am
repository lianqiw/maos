AM_CFLAGS=-I$(top_srcdir)

nobase_include_HEADERS=blas.h defs.h mathdef.h numtype.h type.h random.h zfarr.h mathmisc.h cell.h cellbin.h\
 dmath.h smath.h cmath.h zmath.h lmath.h imath.h\
 mat.h matreduce.h matarith.h linalg.h gpu_ext.h geomtype.h matinterp.h matimage.h matfft.h cellmath.h sp.h matbin.h spbin.h

#Templates included by the per-type sources (dmath.c, smath.c, cmath.c, zmath.c, lmath.c, imath.c) instead of being compiled
MATH_TEMPLATES=mat.c matreduce.c matarith.c linalg.c matinterp.c matimage.c matfft.c cellmath.c matbin.c matmmap.c\
 amoeba.c bessik.c sp.c spmm.c spbin.c suitesparse.c
EXTRA_DIST=$(MATH_TEMPLATES)

AOMATH_SRC= dmath.c cmath.c smath.c zmath.c lmath.c imath.c mathmisc.c random.c zfarr.c cell.c cellbin.c gpu_ext.c
#Rebuild the per-type objects when a template changes, also when the dependency files are missing or out of date
dmath.lo smath.lo cmath.lo zmath.lo lmath.lo imath.lo: $(MATH_TEMPLATES)

lib_LTLIBRARIES=libaomath.la
libaomath_la_SOURCES=$(AOMATH_SRC)
libaomath_la_LIBADD=../sys/libaosys.la 
# $(FFTW_LIB) $(LAPACK) don't put fft or lapack here for flexibility when compiling for mex routines
