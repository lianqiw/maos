ACLOCAL_AMFLAGS=-I m4 --install
AM_MAKEFLAGS=--no-print-directory
AM_DISTCHECK_CONFIGURE_FLAGS=--enable-release 
#cuda is built before lib so that bin/aolib.so (lib/) includes the GPU routines.
SUBDIRS=sys math cuda lib maos skyc tools test mex

# include doxygen definition.
include $(top_srcdir)/aminclude.am

#dist-hook:
#	rm -rf $(distdir)/configure.ac 


#all-local:$(srcdir)/math/dtmp.c
#For documentation only. | enforces ordering in parallel build
.NOTPARALLEL:doc
doc:| tmp clear-doc conf-doc unittest-doc doxygen-run coverage-doc clear-tmp
#List and show the configuration files (docs/34_conf.md in the source folder, which is committed).
conf-doc:
	@$(SHELL) $(srcdir)/scripts/conf2doc.sh $(abs_top_srcdir)
#Run the unit tests and generate the unit test status and coverage report
#docs/unittest_status.md in the build folder. It replaces the placeholder
#docs/96_unittest.md of the source folder in the documentation. With gcov, the
#detailed line coverage report of sys, math, and lib is generated in
#docs/coverage by scripts/gcov.sh (requires lcov) and linked from the report.
unittest-doc:
if GCOV
	@for dir in sys math lib test; do find $$dir -name "*.gcda" -exec rm -f {} \; ;done
endif
	-@$(MAKE) $(AM_MAKEFLAGS) check
if GCOV
	-@$(SHELL) $(srcdir)/scripts/gcov.sh $(abs_top_builddir) $(abs_top_builddir)/docs/coverage \
		$(abs_top_srcdir)/sys $(abs_top_srcdir)/math $(abs_top_srcdir)/lib
endif
	@$(SHELL) $(srcdir)/test/unittest_report.sh $(abs_top_srcdir) $(abs_top_builddir) --coverage
#Copy the coverage report to the html output, which doxygen-run recreates.
#The lcov data and command line (with local paths) are not published.
coverage-doc:
	@if [ -f docs/coverage/index.html ];then rm -rf $(DX_DOCDIR)/html/coverage && cp -R docs/coverage $(DX_DOCDIR)/html/coverage \
		&& rm -f $(DX_DOCDIR)/html/coverage/coverage.info $(DX_DOCDIR)/html/coverage/cmd_line ;fi
DX_ENV+=UNITTEST_DOC='$(abs_top_builddir)/docs/unittest_status.md' UNITTEST_EXCLUDE='$(abs_top_srcdir)/docs/96_unittest.md'
#The following tmp files are used to by pass two doxygen limitations
#1. files included in c files are only expanded for dependencies, not original definitions
#2. macros in C files are only expanded once.
tmp:
	@cd $(srcdir)/math && cat defs.h mat.c matreduce.c matarith.c linalg.c matinterp.c matimage.c matfft.c cellmath.c \
		matbin.c matmmap.c amoeba.c bessik.c sp.c spmm.c spbin.c > dtmp.c \
	&& printf '#define COMP_COMPLEX\n' > ctmp.c && cat dtmp.c | sed 's/X(/CX(/g' >>ctmp.c \
	&& printf '#define COMP_SINGLE\n' > stmp.c && cat dtmp.c | sed 's/X(/SX(/g'>> stmp.c \
	&& printf '#define COMP_COMPLEX\n#define COMP_SINGLE\n' > ztmp.c && cat dtmp.c | sed 's/X(/ZX(/g' >> ztmp.c \
	&& printf '#define COMP_LONG\n' >ltmp.c && cat defs.h mat.c matreduce.c matbin.c matmmap.c | sed 's/X(/LX(/g' >> ltmp.c \
	&& printf '#define COMP_INT\n' >itmp.c && cat defs.h mat.c matreduce.c matbin.c matmmap.c | sed 's/X(/IX(/g' >> itmp.c

clear-tmp:
	@cd $(srcdir)/math && rm dtmp.c ctmp.c stmp.c ztmp.c ltmp.c itmp.c

clear-doc:
	@rm -rf doxygen-doc docs/unittest_status.md docs/coverage

EXTRA_DIST = doxygen.cfg docs scripts config 
BUILT_SOURCES=bin/Makefile
if LIBTOOL_FIX_OPENMP
BUILT_SOURCES+=fixlibtool
endif
fixlibtool:libtool
	@sed 's/|-fopenmp|/|/g' libtool > libtool.new
	@mv libtool.new libtool

bin/Makefile:Makefile
	@mkdir -p bin/
	@printf "all:\n\t@+make --no-print-directory -C .." > bin/Makefile

CLEANFILES=bin/Makefile
#docs/unittest_status.md is written by make check (test/unittest_report.sh)
DISTCLEANFILES=docs/unittest_status.md
distclean-local:
	-rm -rf docs/coverage

clean-local:
	-rm -rf external

#- before command means ignore error
