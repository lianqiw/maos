#!/bin/bash
#Compare the parameters (maos_done.yaml) that two maos binaries derive for the
#configurations of maos_check.sh, e.g., before and after changing parms.c.
#maos runs with sim.end=-1, which writes the parameters without the setup, so
#each run takes a fraction of a second. Identical parameters mean identical simulations.
#
#Usage: parms_yaml_check.sh [-c] [-d D] maos_a maos_b outdir [key=value ...]
#  maos_a, maos_b: maos executables.
#  outdir:         folder for the YAML files (outdir/a, outdir/b) and logs.
#  -d D:           telescope diameter as in maos_check.sh (5, 10, or 30). May be
#                  repeated. Default: 5.
#  -c:             CPU only (-g-1). Otherwise both CPU and GPU.
#  key=value:      appended to every configuration.
#The differences are printed by parms_yaml_diff.sh. The exit code is 1 if
#there are differences or a run fails.
cpuonly=0
Ds=()
while [ $# -gt 0 ];do
	case "$1" in
		-c) cpuonly=1; shift;;
		-d) Ds+=("$2"); shift 2;;
		*) break;;
	esac
done
if [ $# -lt 3 ];then
	sed -n '2,15p' "$0" | sed 's/^#//'
	exit 2
fi
[ ${#Ds[@]} -eq 0 ] && Ds=(5)
maos_a=$(realpath "$1"); maos_b=$(realpath "$2"); out=$(realpath -m "$3"); shift 3
extra="$*"
mkdir -p "$out" || exit 2
dir=$(dirname "$(realpath "$0")")
gpus=("-g-1")
[ $cpuonly = 0 ] && gpus+=("")
ans=0
for D in "${Ds[@]}";do
	case $D in
		10) base="keck.conf";;
		30) base="tmt.conf sim.fcfocus=inf";;
		*) base="aper.d=$D";;
	esac
	#each run_maos line of maos_check.sh: name and arguments
	python3 - "$dir/maos_check.sh" <<'EOF' > "$out/cases.txt" || exit 2
import re, sys
for line in open(sys.argv[1]):
    m=re.match(r'\s*run_maos(?:_gpu)?\s+"([^"]+)"\s+(.*)$', line)
    if not m: continue
    name=re.sub(r'[^A-Za-z0-9]+', '_', m.group(1)).strip('_')
    if name:
        print(name+'\t'+m.group(2).split('#')[0].strip())
EOF
	while IFS=$'\t' read -r name args;do
		for g in "${gpus[@]}";do
			dev=gpu; [ -n "$g" ] && dev=cpu
			tag=${name}_D${D}_$dev
			for ab in a b;do
				maos=$([ $ab = a ] && echo "$maos_a" || echo "$maos_b")
				mkdir -p "$out/$ab/run"
				( cd "$out/$ab/run" && MAOS_LOG_LEVEL=-1 "$maos" $args $base $extra sim.end=-1 $g -o "$tag" > "$tag.log" 2>&1 )
				rc=$?
				if [ -f "$out/$ab/run/$tag/maos_done.yaml" ];then
					cp "$out/$ab/run/$tag/maos_done.yaml" "$out/$ab/$tag.yaml"
				else
					echo "$ab: $tag failed (rc=$rc), see $out/$ab/run/$tag.log"
					ans=1
				fi
			done
		done
	done < "$out/cases.txt"
	rm -f "$out/cases.txt"
done
"$dir/parms_yaml_diff.sh" "$out/a" "$out/b" || ans=1
[ $ans = 0 ] && echo "No differences."
exit $ans
