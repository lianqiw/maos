AC_DEFUN([MY_COMPILE],[
	echo Download and compile $1
	stop=0
	name="$1"
	file="$2" #may be a list of candidates
	opts='$3' #may contain quotes (e.g., a cmake list)
	rm -rf "${TMP_DIR:?}/$name"
	MY_DOWNLOAD([$name], [$file], [${TMP_DIR}/$name], [1])
	fnlog=${TMP_DIR}/compile.log
	fnlog2=${TMP_DIR}/compile_${name}.log
	njobs=`getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4` #make -j without a number is unlimited
	(
		echo Compiling $name with $3
		srcdir_pkg=`ls -d "${TMP_DIR}/$name"/*/ 2>/dev/null | head -n 1` #the folder extracted from the archive
		if test -n "$srcdir_pkg" && cd "$srcdir_pkg" ;then
			export CFLAGS="${CFLAGS/-std=c11/} -O3 -Wno-error" #-std=c11 causes error in compiling libwebsockets 4.4.1 on macos
			export CPPFLAGS="$CPPFLAGS"
			export LDFLAGS="$LDFLAGS" #e.g., -L${libdir} for libraries installed in prefix
			ans=0
			#Use cmake if the options are for cmake (-D) as some packages provide both.
			#opts is not expanded: pass -D options literally, not in a variable.
			case " $opts" in
				*" -D"*) usecmake=1;;
				*) usecmake=0;;
			esac
			if test -f configure -a $usecmake = 0 ;then
				(./configure --prefix=${prefix} --libdir=${libdir} $3 && make -j$njobs install) > $fnlog2 2>&1|| ans=1
			elif test -f CMakeLists.txt ;then #a separate build folder as some packages have one named build
				(mkdir -p build_maos && cd build_maos && cmake .. -DCMAKE_INSTALL_PREFIX:PATH=${prefix} -DCMAKE_INSTALL_LIBDIR=lib${libsuffix} -DLIB_SUFFIX=${libsuffix} $3 && make -j$njobs install) >$fnlog2 2>&1|| ans=1
			else
				echo "Unknown compile system." 
				ans=1
			fi
			if test $ans = 0 ;then
				echo "Compiled $name successfully."
			else
				echo "Failed to compile $name. Please check $fnlog and $fnlog2 for details." 
				if test "$enable_download" = "force" ;then
					echo "WARNING: the system $name library is used instead if available."
				fi
			fi
		fi
	) | tee -a $fnlog
])
