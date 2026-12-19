AM_CFLAGS=-I $(top_srcdir) -g -O0
LDADD=../aos/libaos.la $(EXEFULL_LIBS)
EXTRA_DIST=unittest.h unittest_driver.sh unittest_report.sh unittest_coverage.sh \
	scheduler/run.sh scheduler/common.py scheduler/test_commands.py scheduler/test_auth.py scheduler/test_websocket.py \
	python_wfs python_wfs.py

#All unit tests use cmocka. They must not depend on temporary input or output files.
if HAS_CMOCKA
bin_PROGRAMS=cmocka_sys cmocka_threadpool cmocka_readstr cmocka_fits \
	cmocka_mat cmocka_matmath cmocka_matops cmocka_cmat cmocka_fft cmocka_blas \
	cmocka_rand cmocka_sparse cmocka_chol cmocka_loc cmocka_locfft cmocka_psd \
	cmocka_accphi cmocka_proj cmocka_fdpcg cmocka_atm cmocka_fractal cmocka_rayleigh \
	cmocka_sock cmocka_sysutil cmocka_map cmocka_cell cmocka_mathmisc \
	cmocka_wfs cmocka_recon cmocka_modes cmocka_pywfs \
	cmocka_servo cmocka_cfg cmocka_libmisc cmocka_scheduler cmocka_shwfs cmocka_wfsutil cmocka_dither
LDADD+=$(CMOCKA_LIBS)
AM_CFLAGS+=$(CMOCKA_CFLAGS)
#The tests of sys and math link only them (unittest.h includes math; the tests of libaos include aos.h)
MATH_LDADD=../math/libaomath.la $(EXEFULL_LIBS) $(CMOCKA_LIBS)
cmocka_blas_LDADD=$(MATH_LDADD)
cmocka_cmat_LDADD=$(MATH_LDADD)
cmocka_fft_LDADD=$(MATH_LDADD)
cmocka_fits_LDADD=$(MATH_LDADD)
cmocka_mat_LDADD=$(MATH_LDADD)
cmocka_mathmisc_LDADD=$(MATH_LDADD)
cmocka_rand_LDADD=$(MATH_LDADD)
cmocka_readstr_LDADD=$(MATH_LDADD)
cmocka_scheduler_LDADD=$(MATH_LDADD)
cmocka_sock_LDADD=$(MATH_LDADD)
cmocka_sparse_LDADD=$(MATH_LDADD)
cmocka_sys_LDADD=$(MATH_LDADD)
cmocka_sysutil_LDADD=$(MATH_LDADD)
cmocka_threadpool_LDADD=$(MATH_LDADD)
cmocka_cell_LDADD=$(MATH_LDADD)
cmocka_matmath_LDADD=$(MATH_LDADD)
if USE_CUDA
#The GPU functions of aos/*_gpu.h (cuda/aos) compared with the CPU (skipped without a GPU).
bin_PROGRAMS+=cmocka_gpu_wfs cmocka_gpu_recon
GPU_LDADD=../cuda/aos/libcuaos.la $(LDADD) $(CUDA_LIBS)
cmocka_gpu_wfs_LDADD=$(GPU_LDADD)
cmocka_gpu_recon_LDADD=$(GPU_LDADD)
endif
endif
#python_wfs: the Python WFS classes and bindings with aolib.so (skipped without numpy and scipy; PYTHON selects the interpreter).
TESTS=$(bin_PROGRAMS) python_wfs
#The driver also updates the unit test status report docs/unittest_status.md in the
#build folder after each test. make doc includes it in the documentation.
LOG_DRIVER=$(SHELL) $(srcdir)/unittest_driver.sh "$(top_srcdir)" "$(top_builddir)"

#Tests of the scheduler protocol (docs/94_scheduler.md). They start a scheduler
#and use the network, so they are not part of make check. Run make check-scheduler.
EXTRA_PROGRAMS=scheduler_probe
scheduler_probe_SOURCES=scheduler/probe.c
scheduler_probe_LDADD=../aos/libaos.la $(EXEFULL_LIBS)
if HAS_LWS
SCHEDULER_LWS=1
endif
check-scheduler: scheduler_probe$(EXEEXT)
	$(SHELL) $(srcdir)/scheduler/run.sh "$(abs_top_srcdir)" "$(abs_top_builddir)/bin" "$(abs_builddir)/scheduler_probe$(EXEEXT)" $(SCHEDULER_LWS)
.PHONY: check-scheduler

CLEANFILES=maos_check_GPU_5.all maos_check_GPU_5.res maos_check_GPU_5.cur \
	maos_check_CPU_5.all maos_check_CPU_5.res maos_check_CPU_5.cur
clean-local:
	@rm -rf *.bin *.fits unittest_report.lock
if GCOV
	@rm -fr coverage
	@find . -name "*.gcda" -exec rm {} \;
	@if command -v lcov >/dev/null ;then lcov --directory . --zerocounters ;fi
endif

if GCOV
check-local: check-TESTS #collect coverage after the tests, also with parallel make
	@if command -v lcov >/dev/null && command -v genhtml >/dev/null ;then \
		mkdir -p coverage && \
		lcov --compat-libtool --directory .. --capture --output-file coverage/app.info && \
		genhtml -o coverage/ coverage/app.info ;\
	fi
endif
