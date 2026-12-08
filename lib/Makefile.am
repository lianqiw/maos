AM_CFLAGS=-I$(top_srcdir) $(CHOL_CFLAGS)
#if set LDCHOL here instead of in configure.ac compiles "No rule to make target ..."

nobase_include_HEADERS=accphi.h aos.h loc.h map.h cn2est.h cure.h draw.h fractal.h genotf.h gensei.h hyst.h kalman.h laplacian.h locfft.h \
		       libmisc.h mkdtf.h mkg.h mkh.h mkw.h mkz.h mtch.h chol.h muv.h pcg.h proj.h psd.h readcfg.h servo.h actuator.h stfun.h \
			   turbulence.h zernike.h petal.h phase.h pywfs.h shwfs.h shwfs_utils.h beam.h nea.h dither.h fdpcg.h comb.h bessel_mode.h rayleigh.h segment.h sodium_fit.h dmfit.h dmclip.h turbreg.h wfs_gpu.h evl_gpu.h atm_gpu.h aolib.h

EXTRA_DIST=fractal_do.c accphi_grid_do.c 
#Templates included by the sources
fractal.lo: fractal_do.c
accphi.lo: accphi_grid_do.c

AOS_SRC=loc.c map.c readcfg.c turbulence.c mkg.c mkh.c mkz.c mkw.c accphi.c proj.c		\
laplacian.c chol.c pcg.c muv.c draw.c genotf.c gensei.c fractal.c stfun.c servo.c hyst.c	\
actuator.c mkdtf.c psd.c kalman.c cn2est.c libmisc.c locfft.c zernike.c cure.c mtch.c petal.c phase.c  pywfs.c shwfs.c beam.c nea.c dither.c fdpcg.c comb.c bessel_mode.c rayleigh.c segment.c sodium_fit.c shwfs_ints.c shwfs_utils.c dmfit.c dmclip.c turbreg.c wfs_gpu.c evl_gpu.c atm_gpu.c aolib.c

lib_LTLIBRARIES=libaos.la
libaos_la_SOURCES=$(AOS_SRC)
libaos_la_LIBADD=../math/libaomath.la $(CHOL_LIBS) #do not include EXEFULL_LIBS here so that it can be loaded in matlab

#With CUDA, aolib.so is built in cuda/lib to include the GPU routines. In C++ mode
#(CC=g++ or clang++), aolib.so and its Python bindings are not built: the functions
#have C++ symbol names, which ctypes cannot load.
if !USE_CUDA
if !USE_CPP
bin_PROGRAMS=../bin/aolib.so
endif
endif
___bin_aolib_so_SOURCES=aolib_so.c
___bin_aolib_so_LDADD=libaos.la $(EXEFULL_LIBS)
___bin_aolib_so_LDFLAGS=-static -Xcompiler -shared $(LDSO)
#Linker flags depends on system type (native linker is used)
if LINUX
___bin_aolib_so_LDFLAGS+=-lrt -Wl,--whole-archive,.libs/libaos.a,../math/.libs/libaomath.a,../sys/.libs/libaosys.a,--no-whole-archive
else
if DARWIN
___bin_aolib_so_LDFLAGS+=-Wl,-force_load,.libs/libaos.a,../math/.libs/libaomath.a,../sys/.libs/libaosys.a
endif
endif

#Python bindings of aolib.so (scripts/libaos.py in the source tree, ignored by git), generated
#from the headers when they change. It does not depend on the configuration, so build folders share it.
#It is written to a temporary file first, as several build folders may generate it at the same time.
LIBAOS_PY=$(SRC_DIR)/scripts/libaos.py
if !USE_CPP
all-local: $(LIBAOS_PY)
endif
$(LIBAOS_PY): $(nobase_include_HEADERS) $(top_srcdir)/math/*.h $(top_srcdir)/sys/scheduler_client.h $(top_srcdir)/scripts/lib2py.py $(top_srcdir)/scripts/maos_parse.py
	@echo "  GEN      scripts/libaos.py"; \
	if command -v python3 >/dev/null 2>&1; then \
		tmp=$@.$$$$; \
		if python3 $(SRC_DIR)/scripts/lib2py.py $(SRC_DIR) $$tmp >/dev/null && mv -f $$tmp $@; then :; else \
			rm -f $$tmp; echo "Warning: failed to generate $@"; \
		fi; \
	else \
		echo "Warning: python3 is not found. $@ is not generated"; \
	fi
