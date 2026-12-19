AC_DEFUN([MY_CHECK_CHOLMOD],[
	save_CFLAGS="$CFLAGS"
	has_chol="no"
	m4_ifdef([PKG_PROG_PKG_CONFIG], [
		AS_IF([test "$enable_download" != "force"], [PKG_CHECK_MODULES([CHOL], [cholmod], [CFLAGS="$CFLAGS $CHOL_CFLAGS" has_chol="yes"],[:])])
	])
	AC_ARG_ENABLE(dlong, AS_HELP_STRING([--enable-dlong], [Use sparse matrix with long index]))
	#Check for cholmod: 1) system library, 2) compiled from the latest SuiteSparse, 3) compiled from
	#the older CHOLMOD package (with its own configure script) in the files repository as a fall back.
	if test "$enable_download" = "force" ;then
		steps="2 3" #skip the system library
	else
		steps="1 2 3"
	fi
	for step in $steps ;do
		case $step in
		1)
			;;
		2) #only the projects needed by CHOLMOD. CHOLMOD is built for both int32 and int64 (DLONG).
			#Use the BLAS/LAPACK found by configure (MY_CHECK_LAPACK) so that CHOLMOD and maos use the same library.
			ss_blas=`echo $LAPACK | tr ' ' ';'`
			MY_COMPILE([SUITESPARSE], [https://github.com/DrTimothyAldenDavis/SuiteSparse/archive/refs/tags/v7.14.1.tar.gz SuiteSparse-7.14.1-cholmod.tar.xz],
				[-DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;camd;colamd;ccolamd;cholmod" -DBLA_VENDOR=Generic -DBLAS_LIBRARIES="$ss_blas" -DLAPACK_LIBRARIES="$ss_blas" -DSUITESPARSE_USE_CUDA=OFF -DSUITESPARSE_USE_FORTRAN=OFF -DSUITESPARSE_DEMOS=OFF -DBUILD_TESTING=OFF])
			;;
		3) #-DDLONG builds the long index version. It is only for compiling the package: maos uses
			#-DDLONG only if the library provides it (checked below).
			save_CPPFLAGS="$CPPFLAGS"
			if test "$enable_dlong" != "no"; then
				CPPFLAGS="$CPPFLAGS -DDLONG"
			fi
			MY_COMPILE([CHOLMOD], [cholmod.tar.bz2])
			CPPFLAGS="$save_CPPFLAGS"
			;;
		esac
		unset ac_cv_lib_cholmod_cholmod_factorize
		unset ac_cv_lib_cholmod_cholmod_l_factorize
		if test "$enable_dlong" != "no"; then
			AC_CHECK_LIB([cholmod], [cholmod_l_factorize], [has_chol="yes" CPPFLAGS="$CPPFLAGS -DDLONG"], [has_chol="no"], [$CHOL_LIBS $LAPACK])
		fi
		if test "$has_chol" = "no" ;then : #do the test at once to set CPPFLAGS
			AC_CHECK_LIB([cholmod], [cholmod_factorize], [has_chol="yes"], [has_chol="no"], [$CHOL_LIBS $LAPACK])
		fi
		if test "$has_chol" = "yes" ;then : #do the test at once to set CPPFLAGS
			break;
		fi
	done
	unset ac_cv_header_cholmod_h ac_cv_header_suitesparse_cholmod_h
	AC_CHECK_HEADERS([cholmod.h], [], [AC_CHECK_HEADERS([suitesparse/cholmod.h], [], [has_chol="no"])])
	if test -z "$CHOL_LIBS" ;then
		CHOL_LIBS="-lcholmod"
	fi
	if test "$has_chol" = "yes" ;then
		AC_SUBST(CHOL_CFLAGS)
		AC_SUBST(CHOL_LIBS)
		$1
	else :
		$2
	fi
	echo CHOL_CFLAGS=$CHOL_CFLAGS
	echo CHOL_LIBS=$CHOL_LIBS
	CFLAGS=${save_CFLAGS}
])
