#MY_DOWNLOAD([NAME], [CANDIDATES], [OUTDIR], [ALWAYS])
#Download and extract a tar file to OUTDIR. CANDIDATES is a space separated
#list of URLs or file names in ${BASEURL}, tried in turn until one is
#downloaded and extracted (e.g., the original location, then the files
#repository as a fall back). Downloads are cached in ${DOWNLOAD_DIR}.
#Pre-built binaries (ALWAYS empty) are skipped with --disable-binary.
AC_DEFUN([MY_DOWNLOAD],[
	stop=0
	candidates="$2"
	OUTDIR="$3"
	if test "$enable_download" = "no" ;then
		AC_MSG_NOTICE([Download is disabled])
		stop=1
	fi
	if test -z "$OUTDIR" ;then
		AC_MSG_NOTICE([Download folder is not specified])
		stop=1
	else
		mkdir -p "${OUTDIR}" || stop=1
	fi
	mkdir -p "${DOWNLOAD_DIR}" || stop=1
	if test ${stop} = 0 -a "$enable_binary" = "no" -a -z "$4" ;then
		AC_MSG_NOTICE([Download pre-built binary is disabled])
		stop=1
	fi
	if test ${stop} = 0 ;then
		stop=1 #until a candidate succeeds
		for fn in $candidates ;do
			case "$fn" in
			http*)
				url="$fn"
				fn=`basename $fn`
				;;
			*)
				url=${BASEURL}/${fn}
				;;
			esac
			if ! test -f "${DOWNLOAD_DIR}/${fn}" ;then
				echo $wget "$url" "$wgetoutput" "${DOWNLOAD_DIR}/${fn}"
				if ! $wget "$url" "$wgetoutput" "${DOWNLOAD_DIR}/${fn}" ;then
					AC_MSG_NOTICE([Failed to download $url])
					rm -f "${DOWNLOAD_DIR}/${fn}"
					continue
				fi
			fi
			if ! tar -xf "${DOWNLOAD_DIR}/${fn}" -C "${OUTDIR}" ;then
				AC_MSG_NOTICE([Failed to extract the file from $url])
				rm -f "${DOWNLOAD_DIR}/${fn}"
				if test "${OUTDIR}" != "${prefix}" ;then #remove partially extracted files before the next candidate
					rm -rf "${OUTDIR:?}"/*
				fi
				continue
			fi
			stop=0
			break
		done
	fi
])
