AC_DEFUN([MY_CHECK_LWS],[
	AC_ARG_ENABLE(libwebsockets, AS_HELP_STRING([--enable-libwebsockets],[Also serve the browser monitor with libwebsockets (on PORT+100)]))
	#Check for libwebsocket
	has_lws=no
	if test "$enable_libwebsockets" = "yes" ;then
		save_CFLAGS="$CFLAGS"
		LWS_LIBS="-lwebsockets"
		m4_ifdef([PKG_PROG_PKG_CONFIG], [
			AS_IF([test "$enable_download" != "force"], [PKG_CHECK_MODULES([LWS], [libwebsockets], [has_lws="yes" CFLAGS="$CFLAGS $LWS_CFLAGS"],[:])])
		])
		if test "$has_lws" = "no" ;then
			if test "$enable_download" != "force" ;then #skip the system library
				AC_CHECK_LIB([websockets], [lws_service], [has_lws="yes"], [has_lws="no"], [])
			fi
			if test "$has_lws" = "no" ;then #compile from source. Needs cmake
				#With TLS for https (using the certificate of the built-in server) if OpenSSL is found.
				#Without TLS if that fails (e.g., cmake does not find the OpenSSL that configure found).
				#HTTP3 is disabled as it requires GnuTLS instead of OpenSSL.
				lws_ssl_list="OFF"
				if test "$has_ssl" = 1 ;then
					lws_ssl_list="ON OFF"
				fi
				for lws_ssl in $lws_ssl_list ;do
					MY_COMPILE([LIBWEBSOCKETS], [https://github.com/warmcat/libwebsockets/archive/refs/tags/v5.1.0.tar.gz libwebsockets-5.1.0.tar.xz], [-DLWS_WITH_SSL=$lws_ssl -DLWS_WITH_HTTP3=OFF -DLWS_IPV6=OFF -DLWS_WITHOUT_TESTAPPS=ON -DLWS_WITHOUT_DAEMONIZE=ON -DLWS_WITHOUT_CLIENT=ON -DLWS_WITH_SHARED=ON -DLWS_WITH_STATIC=ON -DLWS_WITH_EXTERNAL_POLL=ON])
					unset ac_cv_lib_websockets_lws_service
					AC_CHECK_LIB([websockets], [lws_service], [has_lws="yes"], [has_lws="no"], [])
					if test "$has_lws" = "yes" ;then
						break
					fi
				done
			fi
		fi
		CFLAGS="$CFLAGS $OPENSSL_INCLUDES" #system libwebsockets needs OPENSSL
		AC_CHECK_HEADERS([libwebsockets.h], [], [has_lws="no"])
		if test "$has_lws" = "yes" ;then
			AC_SUBST(LWS_LIBS)
			AC_SUBST(LWS_CFLAGS)
			$1
		else
			$2
		fi
		CFLAGS=${save_CFLAGS}
		echo LWS_CFLAGS=$LWS_CFLAGS
		echo LWS_LIBS=$LWS_LIBS
	fi
	AM_CONDITIONAL(HAS_LWS, [test "$has_lws" = "yes"])
])
