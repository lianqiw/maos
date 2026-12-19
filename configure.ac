AC_INIT(maos, 3.5)
#configure uses bash (+=, ${!var}, arrays, ${var:0:1}, ${var/a/b}). Require it, so that configure runs itself
#with bash if /bin/sh is another shell (e.g., dash in Debian and Ubuntu), in which these lines fail silently.
m4_ifdef([_AS_DETECT_REQUIRED], [_AS_DETECT_REQUIRED([test -n "${BASH_VERSION+set}"])])
#An --enable-*, --disable-*, --with-*, or --without-* option that is not declared (e.g., a typo) is an error at
#once, instead of a warning at the end. --disable-option-checking turns it off.
AS_IF([test -n "$ac_unrecognized_opts" && test "x$enable_option_checking" != "xno"],
	[AC_MSG_ERROR([unrecognized options: $ac_unrecognized_opts. Run configure --help for the options.])])
AC_PREREQ(2.69)
AC_CONFIG_AUX_DIR([m4]) #for autoconf
AC_CONFIG_MACRO_DIR([m4]) #for aclocal
AC_PREFIX_DEFAULT(${HOME}/.aos) #do not use variable set in this file.
AM_INIT_AUTOMAKE([1.9.6 foreign -Wall no-define subdir-objects ])
#silent building
m4_ifdef([AM_SILENT_RULES],[AM_SILENT_RULES([yes])])
#The URL where misc supportive libaries are located.
BASEURL="https://github.com/lianqiw/files/raw/master/"

test "x$prefix" = xNONE && prefix=$ac_default_prefix #prefix is set too late in configure.ac by default
export PATH+=":${prefix}/bin" #add to PATH for doxygen if downloaded
CPPFLAGS+=" -I${prefix}/include " #use CPPFLAGS is used for preprocessor. Use it for -D, -I flags
SRC_DIR=$(cd "$srcdir" && pwd) #top_srcdir and abs_top_srcdir is empty. no idea why. but srcdir sometimes is the full path.
BUILD_DIR=$(pwd)
TMP_DIR="${BUILD_DIR}/external" #temporary directory for compiling
DOWNLOAD_DIR="${TMP_DIR}/downloads"

#Discover default download method. command -v (POSIX) instead of which, which may not be installed.
if command -v curl >/dev/null 2>&1;then
	wget="curl --retry 1 -L -s -f " #-f: fail on HTTP errors instead of saving the error page
	wgetoutput="--output"
elif command -v wget >/dev/null 2>&1;then
	wget="wget -t1 --no-check-certificate"
	wgetoutput="-O"
else
	AC_MSG_WARN([Neither curl nor wget is found. Libraries cannot be downloaded.])
	wget="false" #downloads fail
	wgetoutput=
fi

#If user does not supply any CFLAGS, set something so that AC_PROG_CC won't put a -g -O2 to CFLAGS
if test -z "$CFLAGS" ;then
	CFLAGS=" "
fi
CFLAGS="$CFLAGS -fPIC"
if test -z "$LIBS" ;then
	LIBS=" "
fi
if test -z "$CC" && test -n "$MAOS_CC" && command -v "$MAOS_CC" >/dev/null 2>&1;then
	CC="$MAOS_CC"
fi
AC_CONFIG_HEADERS([config.h]) #contains package name.
AC_CANONICAL_HOST #defines host host_os host_cpu host_vendor etc
AC_LANG([C])
#Autoconf>=2.70 dropped the extern "C" guard from the prototype used by
#AC_CHECK_LIB/AC_CHECK_FUNC. Restore it so that link checks work when CC is a
#C++ compiler (e.g., CC=g++), which compiles conftest.c as C++.
m4_define([AC_LANG_CALL(C)],
[AC_LANG_PROGRAM([$1
m4_if([$2], [main], ,
[/* Override any GCC internal prototype to avoid an error.
   Use char because int might match the return type of a GCC
   builtin and then its argument prototype would still apply.  */
#ifdef __cplusplus
extern "C"
#endif
char $2 ();])], [return $2 ();])])
AC_TYPE_SIZE_T #it sets CC if empty
AC_PROG_CC([$CC]) #overrides CC
#AC_LANG([C++]) #uncomment this line to use C++ compiler (for compatibility checking)
#The following must be after AC_PROG_CC
AC_PROG_MAKE_SET
AC_PROG_INSTALL
AC_CHECK_HEADERS([unistd.h])
m4_ifdef([AM_PROG_AR], [AM_PROG_AR])
LT_INIT([disable-shared, static]) #prefer static internal linking.
AC_C_BIGENDIAN([BIGENDIAN=1], [BIGENDIAN=0], [AC_MSG_ERROR([Unknown Endianness])])
AC_DEFINE_UNQUOTED(BIGENDIAN, [$BIGENDIAN], [Endianness])
AC_DEFINE_UNQUOTED(SRCDIR,  ["$SRC_DIR"], [SOURCE folder])
AC_DEFINE_UNQUOTED(BUILDDIR,["$BUILD_DIR"],[BUILD folder])

#CFLAGS are for C compiler
#CXXFLAGS are for C++ compiler
#Variables that are appended to below, so that the environment does not leak into them.
LDOPTS=
EXE_LIBS=
OPTS=
OPTSprof=
COMMON_GCC=
OPTIM_GCC=
OPTIM_CLANG=
OPTIM_ICC=
DEBUG_CLANG=
DEBUG_ICC=

case "x$CC $CFLAGS" in
	x*++*)
		USE_CPP=1
		;;
	*)
		USE_CPP=0
esac
#find the real flavor of CC
case `$CC --version 2>&1` in
	*clang*)
		CN=CLANG
		;;
	*DPC++*) #New intel compiler with clang backend
	  	CN=CLANG
		EXE_LIBS="$EXE_LIBS -limf"
		INTEL=1
		;;
	*icpc*|*icc*) #Old intel compiler
		CN=ICC
		;;
	*g++*|*gcc*|*GCC*) #cc --version prints "cc (GCC) ..."
		CN=GCC
		;;
	*)
		CN=GCC
		AC_MSG_ERROR([Compiler $CC is unknown])
esac

AC_DEFINE_UNQUOTED(USE_CPP, [$USE_CPP], [Compile using C++ compiler])
#In C++ mode, aolib.so and the Python and MATLAB bindings are not built (C++ symbol names).
AM_CONDITIONAL(USE_CPP, [test "$USE_CPP" = 1])
AM_CONDITIONAL(GCC, [test x$CN = xGCC])
AM_CONDITIONAL(ICC, [test x$CN = xICC])
AM_CONDITIONAL(CLANG, [test x$CN = xCLANG])
CC_VERSION=$($CC -dumpversion)
AC_DEFINE_UNQUOTED(COMPILER, ["$CN (v$CC_VERSION)"], [Compiler name and version])

#Common configure options.
AC_ARG_ENABLE(debug, AS_HELP_STRING([--enable-debug],[Turn on debug]))
AC_ARG_ENABLE(gcov, AS_HELP_STRING([--enable-gcov],[Enable gcov for code coverage analysis.]))
AC_ARG_ENABLE(double, AS_HELP_STRING([--disable-double],[Use single precision for CPU and cuda.]))
AC_ARG_ENABLE(single, AS_HELP_STRING([--enable-single],[Use single precision for CPU and cuda.]))
AC_ARG_ENABLE(scheduler, AS_HELP_STRING([--disable-scheduler],[Disable built in scheduler. Disabled by default if a cluster job scheduler (e.g., Slurm) is found]))
AC_ARG_ENABLE(release, AS_HELP_STRING([--enable-release], [Compile for enhanced compatibility]))
AC_ARG_ENABLE(doxygen, AS_HELP_STRING([--enable-doxygen], [Force enable doxygen. It will download doxygen binary if not available in the system]))
AC_ARG_ENABLE(binary, AS_HELP_STRING([--disable-binary], [Compile libomp (macOS) from source instead of downloading the pre-compiled library. Other libraries are always compiled from source]))
AC_ARG_ENABLE(download, AS_HELP_STRING([--disable-download], [Disable downloading library. --enable-download=force compiles the libraries from source (or downloads MKL) instead of using the system ones, e.g., to test them]))
AC_ARG_ENABLE(threadlib, AS_HELP_STRING([--disable-threadlib], [Do not use the threaded BLAS and FFTW libraries]))
AC_ARG_ENABLE(vector-math, AS_HELP_STRING([--enable-vector-math], [Vectorize the loops with sin and cos using the vector math library of glibc (libmvec). Faster, but the results differ by a few ulp]))
AC_ARG_ENABLE(native, AS_HELP_STRING([--disable-native], [Do not optimize for the CPU of this machine (-march=native, or -mcpu=native, which use its instruction set, e.g., AVX2 and FMA). Enabled by default except with --enable-release or when cross compiling: the binaries may not run on other CPUs, and the results differ slightly from those of a portable build]))
AC_ARG_ENABLE(werror, AS_HELP_STRING([--enable-werror], [Treat compiler warnings as errors (used by CI)]))

#Check for inconsistent options
case "$enable_download" in
	""|yes|no|force) ;;
	*) AC_MSG_ERROR([--enable-download=$enable_download is invalid. Use yes, no, or force.]);;
esac
if { test "$enable_double" = "yes" && test "$enable_single" = "yes"; } || { test "$enable_double" = "no" && test "$enable_single" = "no"; } ;then
	AC_MSG_ERROR([--enable-double/--disable-double conflicts with --enable-single/--disable-single])
fi
if test "$enable_double" = "no" -o "$enable_single" = "yes" ;then
	enable_single=1
else
	enable_single=0
fi
AC_DEFINE_UNQUOTED(CPU_SINGLE, $enable_single, [Single precision CPU mode])
AM_CONDITIONAL(GCOV, [ test x$enable_gcov = "xyes" ])
if test x$enable_gcov = "xyes" ;then
	OPTSprof+="  -fprofile-arcs -ftest-coverage --coverage"
	if test "$enable_debug" = "no" ;then
		AC_MSG_WARN([--enable-gcov implies --enable-debug. --disable-debug is ignored.])
	fi
	enable_debug="yes"
fi
if test -z "$enable_scheduler" ;then #disable the scheduler by default on clusters with their own job scheduling
	MY_CHECK_CLUSTER
	if test -n "$cluster" ;then
		AC_MSG_NOTICE([$cluster job scheduling is found. The built-in scheduler is disabled. Use --enable-scheduler to enable it.])
		enable_scheduler="no"
	fi
fi
if test "$enable_release" = "yes" ;then
	if test "$enable_scheduler" = "yes" ;then
		AC_MSG_WARN([--enable-release disables the scheduler. --enable-scheduler is ignored.])
	fi
	enable_scheduler="no"
fi
AM_CONDITIONAL(USE_SCHEDULER, [test "$enable_scheduler" != "no"])
if test "$enable_scheduler" = "no" ;then
	AC_DEFINE(MAOS_DISABLE_SCHEDULER, [1], [Disable built-in scheduler])
	if test "$enable_libwebsockets" = "yes" ;then
		AC_MSG_WARN([libwebsockets serves the scheduler, which is disabled. --enable-libwebsockets is ignored.])
	fi
	enable_libwebsockets="no" #used by MY_CHECK_LWS
fi
#Specifying both -O3 and -g in mac produces internal error in gcc 4.2
#-all-static will produce a static exe if all libraries are available in static linking mode.
#use -Wno-error=xxxx to disable certain warnings from being treated as errors.
#use -Wno-xxxx to disable certain warnings entirely.
OPTScommon=

#OPTScommon+=" -Werror -Wno-error=unknown-pragmas -Wformat=2 -Wno-error=deprecated-declarations -Wno-error=narrowing"

COMMON_ALL="-Wall -Wshadow -Wextra -Wno-missing-braces -Wno-missing-field-initializers "
COMMON_ICC="-wd193 -wd1418 -wd2259 -wd1372 -wd981 -wd1292 -wd10237 -wd858 -wd1478 -wd1786 -wd3180 -diag-disable remark -vec-report=3"
COMMON_CLANG=" -Wno-pass-failed -Wno-sign-compare -Wno-gnu-folding-constant"  #CLANG has false positive in detecting sign comparison.
#Complex multiplication and division without the C99 recovery of infinities from NaN (a call to __muldc3), with
#the same results for finite numbers (division keeps the range reduction, which -fcx-limited-range drops). It lets
#loops over complex numbers vectorize: about twice as fast (e.g., dtf_otf2ints). Checked as older clang does not
#know it; clang warns that it is unused on the link lines, which also get CFLAGS.
save_CFLAGS="$CFLAGS"
CFLAGS="$CFLAGS -fcx-fortran-rules"
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([],[])], [
	COMMON_GCC+=" -fcx-fortran-rules"
	COMMON_CLANG+=" -fcx-fortran-rules -Wno-unused-command-line-argument"
])
CFLAGS="$save_CFLAGS"
if test "$enable_vector_math" = "yes" ;then
	#The vector sin and cos of libmvec (glibc, in -lm on x86_64), declared with omp declare simd in
	#math/numtype.h for gcc. The calls vectorize only if they need not set errno.
	save_CFLAGS="$CFLAGS"
	if test "$CN" = "CLANG" ;then
		vecmath_flags="-fno-math-errno -fveclib=libmvec"
	else
		vecmath_flags="-fno-math-errno"
	fi
	CFLAGS="$CFLAGS $vecmath_flags -fopenmp-simd -O3" #the loop calls the vector cos
	save_LIBS="$LIBS"
	LIBS="$LIBS -lm"
	AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <math.h>
#pragma omp declare simd notinbranch
extern double cos(double);
double x[64], y[64];]], [[
#pragma omp simd
for(int i=0; i<64; i++) y[i]=cos(x[i]);]])], [
		COMMON_GCC+=" $vecmath_flags"
		COMMON_CLANG+=" $vecmath_flags"
		AC_DEFINE([USE_VECTOR_MATH], [1], [Use the vector math library (libmvec) for sin and cos])
	], [AC_MSG_ERROR([--enable-vector-math needs a vector math library (libmvec of glibc)])])
	LIBS="$save_LIBS"
	CFLAGS="$save_CFLAGS"
fi
#Set optimize flags for different compilers
OPTIM_ALL="-g -O3 -mtune=native "
#Optimize for the CPU of this machine (--enable-native, the default except for release builds or cross compilation)
if test -z "$enable_native" ;then
	if test "$enable_release" = "yes" -o "$cross_compiling" = "yes" ;then
		enable_native=no
	else
		enable_native=yes
	fi
fi
if test "$enable_native" = "yes" ;then
	native_flags=
	save_CFLAGS="$CFLAGS"
	for flag in -march=native -mcpu=native ;do
		CFLAGS="$save_CFLAGS $flag -Werror"
		AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[]], [[]])], [native_flags="$flag"; break])
	done
	CFLAGS="$save_CFLAGS"
	if test -n "$native_flags" ;then
		OPTIM_ALL+=" $native_flags"
		AC_MSG_NOTICE([Optimize for the CPU of this machine with $native_flags])
	else
		AC_MSG_WARN([The compiler accepts neither -march=native nor -mcpu=native. --enable-native is ignored.])
	fi
fi

if test "$INTEL" = "1" ;then
	OPTIM_CLANG+=" -fp-model=precise"
fi

DEBUG_ALL="-g3 -O0" #-og
DEBUG_GCC="-ggdb -fno-omit-frame-pointer -fno-inline-functions -fno-inline-functions-called-once -fno-optimize-sibling-calls " #-fsanitize=address"
if test "$USE_CPP" = "1" ;then
	COMMON_GCC+=" -Wno-changes-meaning -Wno-class-memaccess -Wno-error=use-after-free -Wno-format-truncation -Wno-error=int-in-bool-context -fpermissive"
	COMMON_CLANG+=" -Wno-vla-cxx-extension  -Wno-deprecated -Wno-address-of-temporary"
	COMMON_ALL+=" -Wno-deprecated-declarations " #do not emit warning
fi
#inline definition:

#in GCC, extern inline will use the inline and not emit function definition.
#in GCC, inline will cause use the inline, but also emit function deminition, causing multiple definitions if put in header.
#in C99, extern inline will cause use the inline, but also emit function deminition, causing multiple definitions if put in header. This is equivalent to GCC inline
#in C99, inline will use the inline and not emit function definition. This is equivalent to GCC extern inline
#GCC mode can be forced on using __attribute__((gnu_inline))
#always_inline causes inline to be done in debug mode.

if test "x$enable_debug" = "xyes" ;then
	AC_DEFINE(DEBUG,[1],[Compile maos with debug information])
	CPPFLAGS+=" -DDEBUG_TRACE"
	ccprefix=DEBUG
else
	AC_DEFINE(DEBUG,[0],[Compile maos with optimization])
	ccprefix=OPTIM
fi
AM_CONDITIONAL(DEBUG, [test "x$enable_debug" = "xyes"])
optname1=COMMON_ALL
optname2=COMMON_${CN}
optname3=${ccprefix}_ALL
optname4=${ccprefix}_${CN}
#echo OPTS_CC from "${optname1} ${optname2} ${optname3} ${optname4}"
OPTS_CC="${!optname1} ${!optname2} ${!optname3} ${!optname4}"
#echo OPTS_CC=$OPTS_CC
unset optname1 optname2 optname3 optname4

#Check operating system.
AM_CONDITIONAL(LINUX,  false)
AM_CONDITIONAL(BSD,    false)
AM_CONDITIONAL(DARWIN, false)
AM_CONDITIONAL(WIN,    false)

#echo host_os=$host_os
case "$host_os" in
	*linux*)
		AM_CONDITIONAL(LINUX, true)
		EXE_LIBS="$EXE_LIBS -lrt" #need real time library.
		#RUNPATH is not used for dlopen or secondary dependencies. RPATH is. disable-new-dtags uses RPATH instead of RUNPATH
		#RUNPATH is searched after LD_LIBRARY_PATH while RPATH is searched before LD_LIBRARY_PATH. Both are before the default paths.
		LDOPTS+=" -Wl,--no-as-needed,--disable-new-dtags" #as-needed is default in some system (ubuntu) and cause mkl library checking to fail
		CPPFLAGS+=" -D_DEFAULT_SOURCE" #this is needed to compile libwebsockets and to use certain symbols
		case ${host_cpu} in
			aarch64|arm64)
				libsuffix="arm64"
			;;
			arm*) #e.g., armv7l
				libsuffix="arm32"
			;;
			x86_64|amd64)
				libsuffix="64"
			;;
			*86|*32)
				libsuffix="32"
			;;
			*)
				libsuffix="${host_cpu}"
			;;
		esac

		system="linux"
		ldsuffix="so"
		LDSO="-Wl,--no-undefined" #force an error if symbols are not resolved.
	;;
	*darwin*)
		AM_CONDITIONAL(DARWIN, true)
		system="apple"
		ldsuffix="dylib"
		if test "$enable_release" = "yes" ;then
			CFLAGS+=" -mmacosx-version-min=11.0" #_open_memstream is only available on macos 10.13 and later
		fi
		if test "$host_cpu" = "aarch64" || test "$host_cpu" = "arm64" ;then
			libsuffix=a64 #arm mac
		else
			libsuffix=fat #intel mac
		fi
		LDSO="-Wl,-undefined,error" #force an error if symbols are not resolved.
	;;
	*bsd*)
		AM_CONDITIONAL(BSD, true)
		system="bsd"
		ldsuffix="so"
	;;
	*cygwin*|*mingw*)
		AM_CONDITIONAL(WIN, true)
		system="win"
		ldsuffix="dll"
	;;
	*)
		AC_MSG_ERROR([Unrecognized OS])
esac

AC_CHECK_SIZEOF([void *]) #32 or 64 bit, which the name of host_cpu does not always tell (e.g., armv7l, ppc64le)
if test "$ac_cv_sizeof_void_p" = 4 ;then
	CPPFLAGS+=" -D_FILE_OFFSET_BITS=64" #to fix error about stat() in 32bit.
fi

AC_DEFINE_UNQUOTED(LDSUFFIX, ["$ldsuffix"], [Suffix of dynamic load library])
libdir="${prefix}/lib${libsuffix}" #external library installation location
mkdir -p "${libdir}"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}${libdir}" #no empty entry, which means the current folder. avoid using rpath in configure since it will be hard coded into 3rd library during compilation
LDFLAGS+=" -L${libdir} "
m4_ifdef([PKG_PROG_PKG_CONFIG], [PKG_PROG_PKG_CONFIG])
AC_LANG_PUSH([C]) #always use C linkage for checking libraries

#Check for zlib
if test "$enable_download" = "force" ;then
	MY_COMPILE([ZLIB], [https://github.com/madler/zlib/releases/download/v1.4/zlib-1.4.tar.xz zlib-1.4.tar.xz]) #a fixed version so that the build is reproducible
fi
AC_CHECK_LIB([z],[gzopen],[:],[
	MY_COMPILE([ZLIB], [https://github.com/madler/zlib/releases/download/v1.4/zlib-1.4.tar.xz zlib-1.4.tar.xz]) #a fixed version so that the build is reproducible
	unset ac_cv_lib_z_gzopen
	AC_CHECK_LIB([z],[gzopen],[:],[AC_MSG_ERROR([Please install zlib.])])
])
MY_CHECK_OPENMP([:],[AC_MSG_NOTICE([OpenMP not found])])

#Must be before FFT and cholmod checking
MY_CHECK_LAPACK(
	[AC_MSG_NOTICE([Found blas/lapack])],
	[AC_MSG_ERROR([Please install blas/lapack])]
)
AX_CHECK_OPENSSL(
	[AC_DEFINE([HAVE_OPENSSL], [1], [Define if OpenSSL is available])
		has_ssl=1],
	[AC_MSG_NOTICE([OpenSSL library not found])
		has_ssl=0]
)
MY_CHECK_FFT([:],[AC_MSG_ERROR([FFTW library is not found])]) #must be before CHECK_MEX
MY_CHECK_CHOLMOD([:],[AC_MSG_ERROR([CHOLMOD library is not found])])
MY_CHECK_LWS([AC_DEFINE(HAS_LWS, [1], [libwebsockets is found])],[:])
MY_CHECK_CMOCKA([AC_DEFINE(HAS_CMOCKA, [1], [Enable unit testing with cmocka])],[:])
MY_CHECK_MEX()
MY_CHECK_CUDA()
MY_CHECK_GTK()
MY_CHECK_ZSTD()
AC_LANG_POP([C])
#Doxygen Features
if test "$enable_doxygen" = "yes" ;then
	if ! command -v doxygen >/dev/null 2>&1 ;then
		MY_DOWNLOAD([DOXYGEN], [doxygen${libsuffix}.tar.bz2], [${prefix}], [1])
	fi
	#LaTeX is not needed: PDF output is disabled and formulas use MathJax (doxygen.cfg).
fi
DX_HTML_FEATURE(ON)
DX_CHM_FEATURE(OFF)
DX_CHI_FEATURE(OFF)
DX_MAN_FEATURE(OFF)
DX_RTF_FEATURE(OFF)
DX_XML_FEATURE(OFF)
DX_PDF_FEATURE(OFF)
DX_PS_FEATURE(OFF)
DX_INIT_DOXYGEN($PACKAGE_NAME, doxygen.cfg)
AC_CONFIG_FILES( [Makefile
	sys/Makefile
	math/Makefile
	aos/Makefile
	cuda/math/Makefile
	cuda/aos/Makefile
	cuda/sim/Makefile
	cuda/recon/Makefile
	cuda/test/Makefile
	cuda/Makefile
	maos/Makefile
	skyc/Makefile
	tools/Makefile
	test/Makefile
	mex/Makefile
])
OPTS+=" $OPTScommon $OPTS_CC $OPTSprof "
if test "x$enable_werror" = "xyes" ;then
	OPTS+=" -Werror" #added here so that it is not used by the configure checks or passed to nvcc (CCBIN_CFLAGS)
fi
#put rpath here to avoid using it when compiling 3rd party library
LDFLAGS+=" $LDOPTS -Wl,-rpath,${libdir}" #to run artifacts from github workflow avoid using rpath
CFLAGS+=" $FFTW_CFLAGS $OPTS $OPENMP_CFLAGS $OPENMP_SIMD_CFLAGS" #do not replace
EXE_LIBS+=" $OPENMP_LIBS -lz -lm -ldl "
EXEFULL_LIBS="$FFTW_LIBS $LAPACK $EXE_LIBS" #Make sure FFTW_LIBS is before LAPACK to avoid MKL providing FFTW functions.
#echo LIBS=$LIBS
LIBS="" #somehow LIBS contain -fftw3 -lnvidia-smlA
AC_SUBST(ldsuffix)
AC_SUBST(CN)
AS_UNSET(OPTS)
AC_SUBST(EXE_LIBS)
AC_SUBST(EXEFULL_LIBS)
AC_SUBST(SRC_DIR)
AC_SUBST(BUILD_DIR)
AC_SUBST(LIBS)
if test "$CN" = "CLANG" && echo "$CFLAGS $LDFLAGS" | grep -q -- "-fsanitize" ;then
	#clang does not link the sanitizer runtime into shared libraries, which then have unresolved symbols. Link the shared runtime.
	LDSO+=" -shared-libsan -Wl,-rpath,$($CC -print-runtime-dir)"
fi
AC_SUBST(LDSO) #to link .so with all symbols resolved
AC_OUTPUT
echo SRC_DIR=$SRC_DIR
echo BUILD_DIR=$BUILD_DIR
echo BIGENDIAN=$BIGENDIAN
echo CC=$CC
echo USE_CPP=$USE_CPP
echo CPPFLAGS=$CPPFLAGS
echo CFLAGS=$CFLAGS
echo EXE_LIBS=$EXE_LIBS
echo LDFLAGS=$LDFLAGS

yesno=("no" "yes")
FP=("FP64" "FP32")
echo
echo Compiling options:
echo
echo "host_os:         ${host_os}"
echo "host_cpu:        ${host_cpu}"
echo "CC:              ${CN} ($CC_VERSION)"
echo "Debug:           ${enable_debug:-no}"
echo "Scheduler:       ${enable_scheduler:-yes}${cluster:+ ($cluster is found)} (SSL=$has_ssl)"
echo "CMOCKA:          ${has_cmocka}"
echo "Coverage:        ${enable_gcov:-no}"
echo "OpenMP:          ${has_omp}"
echo "FFTW Threads:    ${yesno[[${fftw_threads:-0}]]}"
echo "Precision:       ${FP[[${enable_single:-0}]]}"
echo "CUDA:            ${cudaver:-no} ${cudaver:+ (${FP[[1-${cuda_double:-0}]]}, arch: $cuarch)}"
echo "GTK:             ${gtk_ver}"
echo "MATLAB MEX:      ${with_matlab}"
echo "Doxygen:         ${DX_DOXYGEN:-no}${DX_DOXYGEN:+ (make doc)}"
echo

echo "*************************************************************************"
echo "*** MAOS Documentation can be found at https://lianqiw.github.io/maos ***"
echo "*** MAOS Source can be obtained at https://github.com/lianqiw/maos    ***"
echo "*************************************************************************"
