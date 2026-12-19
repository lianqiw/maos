AC_DEFUN([MY_CHECK_MEX], [AS_IF([test "$USE_CPP" = 1], [
	AS_IF([test -n "$with_matlab" -a "$with_matlab" != "no"], [AC_MSG_WARN([The MATLAB/Octave bindings are not built with a C++ compiler. --with-matlab is ignored.])])
	with_matlab=no], [test $enable_single = 1], [
	AS_IF([test -n "$with_matlab" -a "$with_matlab" != "no"], [AC_MSG_WARN([MATLAB linking is only possible in double precision. --with-matlab is ignored.])])
	with_matlab=no],[
	#Compile mex routines if MATLAB (or else octave) is detected and single is not enabled
	MEXDIR_AUTO=
	if command -v matlab >/dev/null 2>&1;then
		MEX="$(command -v matlab)"
		if test -L "$MEX" ;then
			MEX="$(readlink "$MEX")"
		fi
		MEXDIR_AUTO="$(dirname "$MEX")"
		echo MEXDIR_AUTO=$MEXDIR_AUTO
		unset MEX
	else
		for i in /Applications/MATLAB*.app $HOME/Applications/MATLAB*.app /opt/MATLAB/* /usr/local/share/MATLAB/* ;do
			if test -x "$i/bin/mex" ;then
				MEXDIR_AUTO="${i}/bin"
				echo "Matlab found at ${i}"
				break;
			fi
		done
	fi
	AC_ARG_WITH(matlab, AS_HELP_STRING([--with-matlab[=DIR]],[Enable compiling mex routines for matlab. Falls back to octave (mkoctfile) if matlab is not found. Use --with-matlab=octave to force octave.]), [MEXDIR=${withval}], [MEXDIR=${MEXDIR_AUTO}])
	AC_ARG_VAR([MKOCTFILE], [Octave mkoctfile used when matlab is not found])
	if test -z "$MEXDIR" -o "$MEXDIR" = "octave" ;then #fall back to octave
		if test -z "$MKOCTFILE" ;then
			MKOCTFILE=mkoctfile
		fi
		if command -v "$MKOCTFILE" >/dev/null 2>&1 ;then
			MEXDIR=octave
		elif test "$MEXDIR" = "octave" ;then
			AC_MSG_ERROR([mkoctfile not found. Set MKOCTFILE or reconfigure with --without-matlab])
		fi
	fi
	if test -z "$MEXDIR" -o "$MEXDIR" = "no" ;then
		with_matlab=no
	elif test "$MEXDIR" = "octave" ;then
		with_matlab=octave
	else
		with_matlab=yes
	fi

	if test "$with_matlab" = "octave" ;then
		OCT_INCFLAGS="$($MKOCTFILE -p INCFLAGS)"
		OCT_LIBDIR="$($MKOCTFILE -p OCTLIBDIR)"
		if ls "$OCT_LIBDIR"/liboctmex.* >/dev/null 2>&1 ;then #octave>=7 puts the mex API in liboctmex
			OCT_LIBS="-loctmex"
		else
			OCT_LIBS="$($MKOCTFILE -p OCTAVE_LIBS)"
		fi
		save_CPPFLAGS="$CPPFLAGS"
		CPPFLAGS="$CPPFLAGS $OCT_INCFLAGS"
		AC_CHECK_HEADER([mex.h], [mex_lib="yes"], [mex_lib="no"])
		CPPFLAGS="$save_CPPFLAGS"
		if test x$mex_lib = xyes ;then
			MEXEXT=mex
			MEXOPT="-fPIC -fexceptions $OCT_INCFLAGS -DMATLAB_MEX_FILE $OPENMP_CFLAGS"
			#Read __octave_mex_soversion__ from a mex file built by mkoctfile.
			AC_MSG_CHECKING([octave mex soversion])
			mkdir -p conftest_mex
			printf '#include <mex.h>\nvoid mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs){(void)nlhs;(void)plhs;(void)nrhs;(void)prhs;}\n' > conftest_mex/x.c
			OCT_SOVERSION=
			if (cd conftest_mex && $MKOCTFILE --mex x.c) >/dev/null 2>&1 ;then
				save_LIBS="$LIBS"
				LIBS="$LIBS -ldl"
				AC_RUN_IFELSE([AC_LANG_PROGRAM([[#include <dlfcn.h>
#include <stdio.h>]], [[void *h=dlopen("./conftest_mex/x.mex", RTLD_LAZY);
const int *v=h?(const int*)dlsym(h, "__octave_mex_soversion__"):NULL;
FILE *fp=v?fopen("conftest_mex/soversion", "w"):NULL;
if(!fp) return 1;
fprintf(fp, "%d", *v);
fclose(fp);]])], [OCT_SOVERSION="$(cat conftest_mex/soversion)"], [:], [:])
				LIBS="$save_LIBS"
			fi
			rm -rf conftest_mex
			if test -n "$OCT_SOVERSION" ;then
				AC_MSG_RESULT([$OCT_SOVERSION])
				MEXOPT+=" -DOCTAVE_MEX_SOVERSION=$OCT_SOVERSION"
			else
				AC_MSG_RESULT([none])
			fi
			#Octave provides its own blas/lapack, but the static maos libraries need cholmod, fftw and lapack.
			LIBMEX="$CHOL_LIBS $FFTW_LIBS $LAPACK $OCT_LIBS"
			LDMEX="-L${OCT_LIBDIR} -Wl,-rpath,${OCT_LIBDIR} -no-fast-install -static -Xcompiler -shared -Wl,-Bsymbolic"
			MEXIO_LIBS="$OCT_LIBS"
			MEXCHOL_LIBS=""
		else
			with_matlab="no"
			AC_MSG_NOTICE([octave mex.h not found. Disable mex])
		fi
		AC_SUBST(MEXEXT)
		AC_SUBST(LIBMEX)
		AC_SUBST(LDMEX)
		AC_SUBST(MEXOPT)
		AC_SUBST(MEXIO_LIBS)
		AC_SUBST(MEXCHOL_LIBS)
	elif test "$with_matlab" != "no" ;then
		if test ${MEXDIR:0:1} = '~' ;then
			MEXDIR=$HOME${MEXDIR:1}
		fi
		if test -x "${MEXDIR}/mex" ;then
			MEXDIR="${MEXDIR}"
		elif test -x "${MEXDIR}/bin/mex" ;then
			MEXDIR="${MEXDIR}/bin"
		else
			AC_MSG_ERROR([mex not found at $MEXDIR. Please reconfigure with --with-matlab=DIR to specify MATLAB location or --without-matlab to disable])
		fi
		echo MEXDIR=$MEXDIR
		MEXEXT="$($MEXDIR/mexext)"
		if test -z "$MEXEXT" ;then
			AC_MSG_ERROR([Unable to determine mex extension. reconfigure with --without-matlab to disable mex.])
		fi
		case $MEXEXT in
		mexglx)
			MEXLIB=glnx86
			MEXOPT="-fPIC -m32 -fexceptions -D_FILE_OFFSET_BITS=64"
			#MEXOPT="${MEXOPT} -D_BSD_SOURCE -D_POSIX_C_SOURCE=200809L"
			mex_cpu=x86
			;;
		mexa64)
			MEXLIB=glnxa64
			MEXOPT="-fPIC -m64 -fexceptions -fno-omit-frame-pointer"
			#MEXOPT="${MEXOPT} -D_BSD_SOURCE -D_POSIX_C_SOURCE=200809L"
			mex_cpu=x86_64
			;;
		mexmaci)
			MEXLIB=maci
			MEXOPT="-fPIC -m32 -fexceptions"
			mex_cpu=x86
			;;
		mexmaci64)
			MEXLIB=maci64
			MEXOPT="-fPIC -m64 -fexceptions"
			mex_cpu=x86_64
			;;
		mexmaca64) #Apple silicon
			MEXLIB=maca64
			MEXOPT="-fPIC -fexceptions"
			mex_cpu=aarch64
			;;
		mexw64)
			MEXLIB=win64
			MEXOPT=""
			mex_cpu=x86_64
			;;
		mexw32)
			MEXLIB=win32
			MEXOPT=""
			mex_cpu=x86
			;;
		*)
			AC_MSG_ERROR([Unknown mex extension "$MEXEXT"])
			;;
		esac
		if test "$mex_cpu" != "$host_cpu" ;then
			echo mex_cpu=$mex_cpu
			echo host_cpu=$host_cpu
			echo Architecture mismatch, disable mex support.
			mex_lib="no"
		else
			LDMEX="-L${MEXDIR}/${MEXLIB} -Wl,-rpath,${MEXDIR}/${MEXLIB} "
			AC_CHECK_LIB([mx], [mxGetPr], [mex_lib="yes"], [mex_lib="no"], [$LDMEX -shared])
		fi
		if test x$mex_lib = xyes ;then
			MEXOPT+=" -I${MEXDIR}/../extern/include -DMATLAB_MEX_FILE $OPENMP_CFLAGS"
			#2021-05-24: Linking with mwfftw3 crashes matlab. (mwfftw3 contains thread support)
			LIBMEX="$CHOL_LIBS -lmwlapack -lmwblas -lmx -lmex -lmat -lut -lstdc++ $LDEXE $FFTW_LIBS"
			LDMEX+="-no-fast-install -static -Xcompiler -shared"
			MEXIO_LIBS="-lmx -lmex"
			MEXCHOL_LIBS="-lmwcholmod"
		else
			with_matlab="no"
			AC_MSG_NOTICE([mex library test failed. Disable mex])
		fi
		AC_SUBST(MEXEXT)
		AC_SUBST(LIBMEX)
		AC_SUBST(LDMEX)
		AC_SUBST(MEXOPT)
		AC_SUBST(MEXIO_LIBS)
		AC_SUBST(MEXCHOL_LIBS)
	fi
	])
	AM_CONDITIONAL(USE_MEX, [test "$with_matlab" != "no"])
	if test "$with_matlab" != "no" ;then
		echo "MEXDIR=$MEXDIR"
		echo "LIBMEX=$LIBMEX"
		echo "LDMEX=$LDMEX"
		echo "MEXOPT=$MEXOPT"
	fi
])
