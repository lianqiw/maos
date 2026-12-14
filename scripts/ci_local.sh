#!/bin/bash
#Run the checks of the CI workflows (.github/workflows/linux.yml and macos.yml) locally, before
#pushing. The configure options are taken from the workflow files, so they cannot drift apart.
#Usage: scripts/ci_local.sh [job ...]
#Jobs (default: all but d10):
#  gen        the generated files are up to date (maos/parms_yaml_gen.h, docs/34_conf.md)
#  single     linux single: gcc --disable-double, make check
#  ubsan      linux ubsan: clang with address and undefined behavior sanitizers, make check, scheduler tests
#  mac        macos: clang++ (the C code compiled as C++), make check
#  mac_single macos: clang++ --disable-double, make check
#  cuda       linux cuda: release build with CUDA, maos_check.sh 5 on CPU (as CI, which has no GPU)
#  d10        maos_check.sh 10 on GPU and CPU in the build of cuda (not in CI)
#The builds are kept in $CI_LOCAL_DIR/<job> (default: ci next to the source directory), so that
#later runs only rebuild what changed. The log of each job is $CI_LOCAL_DIR/<job>.log.
#macOS has no CUDA: the mac jobs add --without-cuda. macOS specific problems (libc++) are not
#reproduced: they need the macOS CI.

src=$(cd "$(dirname "$0")/.." && pwd)
dir=${CI_LOCAL_DIR:-$(dirname "$src")/ci}
ncpu=$(nproc 2>/dev/null || echo 8)
mkdir -p "$dir" || exit 1

#configure options of a job in a workflow file: the configure line in the job (and its continuation
#lines), without the configure command, the --prefix, and the CUDA path of the CI image.
function yml_conf(){ #file job [pattern to select one of several configure lines] [pattern to exclude]
	awk -v job="  $2:" '$0 ~ "^"job {on=1; next} on && /^  [a-z_]+:/ {on=0} on' "$src/.github/workflows/$1" |
	awk '/\/configure/ {c=1} c {print; if(!/\\$/) {c=0; print "@@"}}' | tr -d '\\' | tr '\n' ' ' | sed 's/@@/\n/g' |
	grep -e "${3:-.}" | grep -v -e "${4:-@@}" | head -n1 |
	sed -e 's|.*configure||' -e 's|--prefix=[^ ]*||' -e 's|--with-cuda=[^ ]*|--with-cuda|'
}
#Configure (once) and build a job.
function build(){ #job options
	local b="$dir/$1"
	if [ -z "${2// }" ];then
		echo "No configure line found for $1 in the workflow files: update scripts/ci_local.sh"
		return 1
	fi
	mkdir -p "$b"
	if [ ! -f "$b/Makefile" ] || [ "$(cat "$b/.ci_conf" 2>/dev/null)" != "$2" ];then
		echo "configure $2"
		(cd "$b" && eval "\"$src/configure\" $2") || return 1
		echo "$2" > "$b/.ci_conf"
	fi
	make -C "$b" -j$ncpu
}
#Fail if maos_check.sh reported a failed case (F) or a large leak (L).
function check_maos(){ #log
	! grep -E ' [FLl?]*[FL][FLl?]*$' "$1"
}
function job_gen(){
	(cd "$src" && python3 scripts/parms2yaml.py && python3 scripts/enums2conf.py && sh scripts/conf2doc.sh) || return 1
	if ! git -C "$src" diff --quiet -- maos/parms_yaml_gen.h config/maos/enums.conf docs/34_conf.md;then
		echo "Generated files changed: commit maos/parms_yaml_gen.h, config/maos/enums.conf, and docs/34_conf.md"
		return 1
	fi
}
function job_single(){
	build single "$(yml_conf linux.yml single)" && make -C "$dir/single" check
}
function job_ubsan(){
	build ubsan "$(yml_conf linux.yml ubsan)" && make -C "$dir/ubsan" check && make -C "$dir/ubsan/test" check-scheduler
}
function job_mac(){
	build mac "$(yml_conf macos.yml cpp . disable-double) --without-cuda" && make -C "$dir/mac" check
}
function job_mac_single(){
	build mac_single "$(yml_conf macos.yml cpp disable-double) --without-cuda" && make -C "$dir/mac_single" check
}
function job_cuda(){
	build cuda "$(yml_conf linux.yml cuda)" || return 1
	(cd "$dir/cuda/bin" && "$src/scripts/maos_check.sh" 5 -g-1) > "$dir/cuda.maos_check.log" 2>&1
	cat "$dir/cuda.maos_check.log"
	check_maos "$dir/cuda.maos_check.log"
}
function job_d10(){
	build cuda "$(yml_conf linux.yml cuda)" || return 1
	local ans=0
	for dev in '' -g-1;do
		(cd "$dir/cuda/bin" && "$src/scripts/maos_check.sh" 10 $dev) > "$dir/d10$dev.maos_check.log" 2>&1
		cat "$dir/d10$dev.maos_check.log"
		check_maos "$dir/d10$dev.maos_check.log" || ans=1
	done
	return $ans
}

jobs=${*:-gen single ubsan mac mac_single cuda}
status=0
summary=
for job in $jobs;do
	if ! declare -F job_$job >/dev/null;then
		echo "Unknown job $job"; exit 1
	fi
	start=$(date +%s)
	echo "=== $job (log in $dir/$job.log)"
	if job_$job > "$dir/$job.log" 2>&1;then
		res=PASS
	else
		res=FAIL; status=1
		tail -n 20 "$dir/$job.log"
	fi
	line=$(printf "%-10s %s %4ds" $job $res $(( $(date +%s)-start )))
	echo "$line"
	summary+="$line"$'\n'
done
echo "=== summary"
printf "%s" "$summary"
exit $status
