AC_DEFUN([MY_CHECK_CUDA],[
	if test "${CN}" = "CLANG" -a "$system" = "apple" ;then
		CUDA_CFLAGS="-stdlib=libc++"
	else
		CUDA_CFLAGS= #CFLAGS for CUDA
	fi

	#AUTO detect libraries in the system
	#Try to discover CUDA install in the system

	NVCC="$(command -v nvcc 2>/dev/null)"
	if test -z "$NVCC" ;then
		NVCC="/usr/local/cuda/bin/nvcc"
	fi
	if test -x "$NVCC" ;then
		if test -L "$NVCC" ;then
			NVCC="$(readlink "$NVCC")"
		fi
		CUDADIR_AUTO="$(dirname "$(dirname "${NVCC}")")"
	fi
	AC_ARG_ENABLE(cuda-double, AS_HELP_STRING([--enable-cuda-double],[Enable cuda double precision]), [cuda_double="$enableval"],[cuda_double="no"])
	AC_ARG_ENABLE(nvcc, AS_HELP_STRING([--enable-nvcc],[Always use nvcc to compile cu files]))
	AC_ARG_WITH(cuda, AS_HELP_STRING([--with-cuda[=DIR]],[With cuda support]), [CUDADIR=${withval}], [CUDADIR=])
	AC_ARG_WITH(ccbin, AS_HELP_STRING([--with-ccbin=CC,],[Specify CCBIN for nvcc]), [CCBIN=${withval}], [CCBIN=${CC}])

	if test -z "$CUDADIR" ;then #default value
		CUDADIR=$CUDADIR_AUTO
	elif test -n "$CUDADIR" ;then #user supplied options
		if test "$CUDADIR" != "no" ;then #user specified
			user_enabled_cuda=yes
			if test "$CUDADIR" = "yes" ;then #--with-cuda without a directory: find nvcc as by default
				CUDADIR=$CUDADIR_AUTO
			fi
		else
			user_enabled_cuda=no
		fi
	fi
	
	if test -z "$CUDADIR" -o "$CUDADIR" = "no" ;then
		with_cuda=no
	else
		with_cuda=yes
	fi
	if test "$with_cuda" != "no" ;then #test CUDA availability
		if test "$enable_single" = 1 -a "$cuda_double" = "yes" ;then
			AC_MSG_ERROR([--enable-cuda-double requires double precision (no --enable-single or --disable-double)])
		fi
		#if test "$enable_allstatic" = "yes"; then
		#AC_MSG_ERROR("all-static conflicts with cuda support. Please disable all-static")
		#fi
		AC_MSG_NOTICE([Checking CUDA])
		#Check for nvcc executable
		if test ${CUDADIR:0:1} = '~' ;then
			CUDADIR=$HOME${CUDADIR:1}
		fi
		NVCC="$CUDADIR/bin/nvcc"
		if test ! -x "$NVCC" -a -x "$CUDADIR/nvcc"; then
			NVCC="$CUDADIR/nvcc"
			CUDADIR="$(dirname $CUDADIR)"
		fi
		if test ! -x "$NVCC" ;then
			AC_MSG_NOTICE([nvcc not found])
			with_cuda="no"
		else
			cudaver="$($NVCC -V |grep release |cut -d ',' -f 2 |cut -d ' ' -f 3)" #e.g., 12.8 or 13.10
			echo CUDA toolkit version is $cudaver
			cudamajor="${cudaver%%.*}"
			cudaminor="${cudaver#*.}"
			cudaminor="${cudaminor%%.*}"
			#Same format as CUDA_VERSION of cuda.h (e.g., 12080 for 12.8) for comparison.
			cudanum=$((cudamajor*1000+cudaminor*10))
			if test "$cudanum" -lt 7000 ;then
				#CUDA 4.0 supports compute_20
				#CUDA 7.0 supports C++11.
				AC_MSG_ERROR([Require at least CUDA toolkit 7.0])
			fi
			if test "$cudanum" -lt 6050 ;then
				cuarchmin=10 #minimum arch version supported.
			elif test "$cudanum" -lt 7000 ;then
				cuarchmin=11
			elif test "$cudanum" -lt 9000 ;then
				cuarchmin=20
			elif test "$cudanum" -lt 11000 ;then
				cuarchmin=30
			elif test "$cudanum" -lt 12000 ;then
				cuarchmin=35
			elif test "$cudanum" -lt 13000 ;then
				cuarchmin=50
			else #CUDA 13 removed Maxwell, Pascal, and Volta (compute capability below 7.5)
				cuarchmin=75
			fi
			if test "$cudanum" -lt 3020 ;then
				cuarchmax=20 #maximum arch version supported.
			elif test "$cudanum" -lt 5000 ;then
				cuarchmax=21
			elif test "$cudanum" -lt 6050 ;then
				cuarchmax=35
			elif test "$cudanum" -lt 8000 ;then
				cuarchmax=50
			elif test "$cudanum" -lt 9000 ;then
				cuarchmax=60
			elif test "$cudanum" -lt 10000 ;then
				cuarchmax=70
			elif test "$cudanum" -lt 11000 ;then
				cuarchmax=75
			elif test "$cudanum" -lt 11080 ;then
				cuarchmax=80
			elif test "$cudanum" -lt 12080 ;then
				cuarchmax=90
			elif test "$cudanum" -lt 12090 ;then
				cuarchmax=120 #CUDA 12.8 added Blackwell (10.0, 12.0)
			else #CUDA 12.9 and 13.x support up to 12.1 (DGX Spark)
				cuarchmax=121
			fi
			nvsmi=`command -v nvidia-smi`
			if test -z "$nvsmi" && test -x /usr/lib/wsl/lib/nvidia-smi ;then
				nvsmi=/usr/lib/wsl/lib/nvidia-smi #WSL: not in the PATH of non-interactive shells
			fi
			if test -n "$nvsmi" ;then
				devarch=`$nvsmi  --query-gpu=compute_cap --format=csv,noheader,nounits 2>/dev/null`
			else
				false
			fi
			if test "$?" -ne 0 ;then
				AC_MSG_NOTICE([Unable to detect GPU architecture. Assume $cuarchmin])
				devarch=$cuarchmin
			else
				devarch=`echo $devarch |tr ' ' '\n' |sed 's/\.//g' |sort -n |head -1`
			fi
			
			if test -z "$devarch" ; then
				devarch=$cuarchmin
			fi
			if test $devarch -lt $cuarchmin ;then
				#e.g., configure on a machine with an older GPU for another machine
				AC_MSG_WARN([CUDA $cudaver supports compute capability $cuarchmin - $cuarchmax, but the GPU is at $devarch. The GPU code is compiled for $cuarchmin, which this GPU cannot run.])
				cuarch=$cuarchmin
			elif test $devarch -gt $cuarchmax ;then
				cuarch=$cuarchmax
			else
				cuarch=$devarch
			fi
		fi
	fi
	if test "$with_cuda" != "no" ;then
		AC_CHECK_LIB([cudart], [cudaSetDevice], [], [
			#Check cor cuda library
			if test -f "${CUDADIR}/lib${libsuffix}/libcudart.$ldsuffix" ;then
				CUDA_L="${CUDADIR}/lib${libsuffix}"
			elif test -f "${CUDADIR}/lib/libcudart.$ldsuffix" ;then
				CUDA_L="${CUDADIR}/lib"
			elif test -f "${CUDADIR}/lib/x64/cudart.lib" ;then
				CUDA_L="${CUDADIR}/lib/x64"
			else
				CUDA_L=""
			fi
			if test -d "$CUDA_L" ;then
				CUDA_LDFLAGS="-L$CUDA_L -Wl,-rpath,$CUDA_L"
			else
				CUDA_LDFLAGS=
				AC_MSG_NOTICE([CUDA toolkit not found])
				with_cuda="no"
			fi
			unset ac_cv_lib_cudart_cudaSetDevice
			AC_CHECK_LIB([cudart], [cudaSetDevice], [], [AC_MSG_NOTICE([libcudart not found]); with_cuda="no"], [$CUDA_LDFLAGS])
		])
		CUDA_CFLAGS=
		CUDA_LIBS=
		AC_CHECK_HEADERS([cuda.h], [] ,[
			#Check for cuda header
			if test -f "${CUDADIR}/include/cuda.h" ;then
				CUDA_CFLAGS+=" -I${CUDADIR}/include"
			else
				unset ac_cv_header_cuda_h
				AC_CHECK_HEADERS([cuda.h], [] ,[AC_MSG_NOTICE([Header not found]); with_cuda="no"])
			fi
		])
		if test "$with_cuda" != "no" ;then
			CUDA_LIBS+=" -lcurand -lcusolver -lcusparse -lcufft -lcublas -lcudart -lstdc++"
			if test "$enable_debug" = "yes" ;then
				CUDA_CFLAGS+=" -O0 -g"
			else
				CUDA_CFLAGS+=" -O3 -g"
			fi
			CUDA_CFLAGS+=" -DHAVE_CONFIG_H -I$BUILD_DIR "

			#CCBIN_CFLAGS is what NVCC passes to C++ compiler
			CCBIN_CFLAGS="$OPTScommon $OPTSprof $OPTS_CC $CPPFLAGS $OPENMP_CFLAGS ${CFLAGS/-std=c11/} -Wno-unused-parameter"
			CCBIN_CFLAGS="${CCBIN_CFLAGS/-fpermissive/}"
			case `$CCBIN --version 2>&1` in
			*clang*|*DPC++*)
				CCN=CLANG
				;;
			*icc*) #Old intel compiler
				CCN=ICC
				;;
			*)
				CCN=GCC
				CCBIN_CFLAGS+=" -Wno-unused-value -D__STRICT_ANSI__ "
			esac
		fi
	fi
	if test "$with_cuda" != "no"  ;then
		if test $CN = CLANG -a x${enable_nvcc} != xyes ;then #use clang to compile GPU code. Which is as fast as nvcc but more tolerant.
			NVCC=$CC
			AC_MSG_NOTICE([Use $CC with cuda in directory $CUDADIR])
			if test "${CC_VERSION%%.*}" -ge 5 ;then #CC_VERSION is like 21.1.8
				CUDA_CFLAGS+=" --std=c++17" #fix __float128 error. see https://discourse.llvm.org/t/error-float128-is-not-supported-on-this-target/72397
			fi
			CUDA_CFLAGS+=" --cuda-gpu-arch=sm_${cuarch} $CCBIN_CFLAGS --cuda-path=$CUDADIR"
			CUDA_CFLAGS+=" --no-cuda-version-check -Wno-unknown-cuda-version -Wno-format-nonliteral"
		else
			AC_MSG_NOTICE([Use nvcc with cuda in directory $CUDADIR])
			#NVCC+=" $CFLAGS_CPU"
			if test -n "$CCBIN" -a "$with_ccbin" != "no" ;then
				CCBIN="${CCBIN%% *}"
				NVCC+=" -ccbin ${CCBIN%% *}"
			fi

			#virtual GPUs are used here to allow JIT compilation during runtime
			#set env CUDA_CACHE_MAXSIZE to a large number to cache JIT
			CUDA_CFLAGS+=" -lineinfo "
			CUDA_CFLAGS+=" -Wno-deprecated-gpu-targets"
			#To specify multiple architectures, use
			CUDA_CFLAGS+=" -arch=sm_${cuarch}" #with arch options, minimal arch is generated.

			if test -n "$CCBIN_CFLAGS" ;then
				CUDA_CFLAGS="$CUDA_CFLAGS --compiler-options \"$CCBIN_CFLAGS\""
			fi
		fi
		if test "$cuda_double" = "yes" ;then
			cuda_double=1
		else
			cuda_double=0		
		fi
		CCBIN_CFLAGS= #no need for this
		AC_SUBST(CUDA_CFLAGS)
		AC_SUBST(CUDA_LIBS)
		AC_SUBST(CUDA_LDFLAGS)
		AC_SUBST(NVCC)
	else
		cuda_double=0
		if test "$user_enabled_cuda" = "yes" ;then #requested: do not build without it silently
			AC_MSG_ERROR([CUDA is requested by --with-cuda but the CUDA toolkit is not found${CUDADIR:+ in $CUDADIR} (or is not usable, see config.log). Give its directory with --with-cuda=DIR or use --without-cuda.])
		elif test "$user_enabled_cuda" = "no" ;then
			AC_MSG_NOTICE([User disabled CUDA.])
		else
			AC_MSG_NOTICE([CUDA toolkit is not found.])
		fi
		cudaver=
	fi
	AC_DEFINE_UNQUOTED(CUDA_DOUBLE, [$cuda_double], [Use double precision mode in CUDA])
	if test -n "$cudaver" ;then
		AC_DEFINE_UNQUOTED(USE_CUDA, [1], [CUDA is enabled])
		AC_DEFINE_UNQUOTED(CUDA_TOOLKIT, ["$cudaver"], [CUDA toolkit version for display. Use CUDA_VERSION of cuda.h for comparison.])
	else
		AC_DEFINE_UNQUOTED(USE_CUDA, [0], [CUDA is enabled])
	fi
	AC_DEFINE_UNQUOTED(CUDA_ARCH, [${cuarch}0], [CUDA Architecture])
	AM_CONDITIONAL(CUDA_DOUBLE, [test "$cuda_double" = "1" ])
	AM_CONDITIONAL(USE_CUDA, [test "$with_cuda" != "no"])
	if test "$with_cuda" != "no" ;then
		echo "NVCC=$NVCC"
		echo "CUDA_CFLAGS=$CUDA_CFLAGS"
		#echo "CUDA_LIBS=$CUDA_LIBS"
		echo "CUDA_LDFLAGS=$CUDA_LDFLAGS"
	fi
])
