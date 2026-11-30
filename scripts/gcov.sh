#!/bin/sh
#Generate an HTML line coverage report with lcov and genhtml.
#Usage: gcov.sh [BUILDDIR [OUTDIR [SRCDIR ...]]]
#  BUILDDIR: root of a build configured with --enable-gcov (default: .).
#  OUTDIR: output folder (default: out). Open OUTDIR/index.html.
#  SRCDIR: limit the report to these source folders (absolute paths, e.g.
#          the sys, math, and lib folders of the source tree). Default: all.
#To assess the coverage of a maos run:
#1. configure maos with --enable-gcov and compile
#2. run maos
#3. run this script at the root of the build directory
#4. view out/index.html
#make doc uses it to include the coverage of sys, math, and lib by the unit
#tests in the manual.
builddir=${1:-.}
outdir=${2:-out}
[ $# -gt 2 ] && shift 2 || set --
if ! command -v lcov >/dev/null 2>&1 || ! command -v genhtml >/dev/null 2>&1 ;then
	echo "gcov.sh: lcov and genhtml are required." >&2
	exit 1
fi
mkdir -p "$outdir" || exit
info="$outdir/coverage.info"
lcov --quiet --compat-libtool --capture --directory "$builddir" --output-file "$info" || exit
if [ $# -gt 0 ];then
	patterns=
	for dir in "$@" ;do
		#lcov records resolved paths. Resolve dir (e.g., build/../src/sys) to match them.
		absdir=$(cd "$dir" 2>/dev/null && pwd -P) || { echo "gcov.sh: $dir is not a folder" >&2; exit 1; }
		patterns="$patterns $absdir/*"
	done
	#patterns are not quoted so that each is a separate argument; the * is kept as lcov expands it.
	set -f
	lcov --quiet --extract "$info" $patterns --output-file "$info.tmp" || exit
	set +f
	mv "$info.tmp" "$info"
fi
genhtml --quiet --output-directory "$outdir" "$info" || exit
