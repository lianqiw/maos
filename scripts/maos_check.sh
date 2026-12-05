#!/bin/bash
if [ ! -f "../bin/maos" ];then
	echo "Please run in maos build directory"
	exit
fi

unset MAOS_PYWFS_DEBUG
export MAOS_LOG_LEVEL=-1 #reduce log output
export MAOS_MEM_DEBUG=1 #report memory leaks (checked in run_maos)
D=10 #default: 10 m with the Keck aperture
#Sanity check maos. The first argument, if a number, is the telescope diameter:
#30 uses the TMT aperture, 10 the Keck aperture, others a circular aperture.
shopt -s extglob
case "$1" in
	(+([0-9.]))
	D=$1
	shift;;
esac
if [ "$D" = "30" ];then
	args="tmt.conf sim.fcfocus=inf "
elif [ "$D" = "10" ];then
	args="keck.conf"
else
    args="aper.d=$D "
fi
args+=" $@"

ARCH=CPU
case "$@" in
  *-g-1* | *-G0*)
	;;
  *)
	if nvidia-smi -i 0 >/dev/null 2>&1 ;then
		ARCH=GPU
	fi
		;;
esac

case $D in
    5)
	REF_GPU=(1203.2 107.8 108.1 125.4 122.5 120.5 117.5 126.8 136.6 634.3 560.0 115.2 147.6 143.9 140.9 144.1 124.0 129.1 161.1 168.5 160.1 160.3 159.4 151.7 159.4 162.3 0.3 13.6) #2026-12-03 hesperus D=5, with the GPU fitting, CBS, and tomography iteration fixes
	REF_GPU_TT=(1082.1 21.8 22.9 23.2 21.8 25.8 19.5 27.5 27.3 492.3 389.2 22.7 60.0 54.8 36.2 47.5 26.7 52.6 63.7 76.8 59.8 60.0 60.0 59.8 60.2 65.1 0.2 1.2) #2026-12-03 hesperus D=5, with the GPU fitting, CBS, and tomography iteration fixes
	REF_CPU=(1203.2 107.2 108.5 125.4 122.2 120.4 117.6 126.7 137.2 633.8 564.0 117.2 147.3 144.3 140.9 143.7 123.9 127.1 161.6 168.9 159.9 160.3 158.3 152.0 160.2 163.2 0.3 13.6) #2026-12-03 hesperus D=5
	REF_CPU_TT=(1082.1 20.9 24.6 23.3 19.7 26.4 19.8 26.5 26.4 491.6 389.7 20.5 60.5 56.7 36.0 45.8 26.8 48.3 64.6 77.0 59.7 60.2 59.8 60.5 60.2 67.1 0.2 1.2) #2026-12-03 hesperus D=5
	;;
    10)
	REF_GPU=(1494.0 110.8 110.5 126.6 117.8 128.1 115.1 190.3 201.6 924.8 759.6 121.9 146.9 136.2 141.1 142.2 128.5 117.1 156.7 170.0 159.5 159.9 158.0 146.8 158.8 162.3 1.8 21.2 47.3 22.0) #2026-12-03 hesperus D=10, with the GPU fitting, CBS, and tomography iteration fixes; petal and segment control (LTAO, Keck) added
	REF_GPU_TT=(1133.8 25.0 23.5 23.2 23.4 24.5 24.8 48.9 41.7 664.6 501.1 15.7 30.4 45.5 22.5 30.9 12.0 24.4 40.3 73.6 44.1 44.0 45.1 25.0 45.3 48.1 0.9 3.3 7.8 3.5) #2026-12-03 hesperus D=10, with the GPU fitting, CBS, and tomography iteration fixes; petal and segment control (LTAO, Keck) added
	REF_CPU=(1494.0 110.9 111.0 126.4 117.9 128.1 115.2 189.9 198.9 924.8 759.9 120.8 146.4 136.9 141.0 142.2 128.5 116.8 156.6 166.3 159.3 158.8 160.0 146.7 158.1 161.0 1.8 20.9 47.4 21.9) #2026-12-03 hesperus D=10; petal and segment control (LTAO, Keck) added
	REF_CPU_TT=(1133.8 25.2 24.6 22.9 24.6 24.6 24.9 48.0 36.5 664.6 501.1 14.2 30.3 47.3 22.3 30.8 12.0 22.2 40.7 66.3 43.8 44.3 44.3 24.4 44.0 46.5 0.9 3.2 7.8 3.4) #2026-12-03 hesperus D=10; petal and segment control (LTAO, Keck) added
	;;
    30)
	REF_GPU=(1835.9 118.3 118.0 124.7 122.2 149.5 134.9 384.8 402.1 795.6 769.1 128.4 135.3 136.4 145.1 146.7 131.6 124.9 160.4 178.2 168.0 160.9 159.4 163.6 0.9 48.9 208.5 168.7 29.3 16.7) #2026-12-03 hesperus D=30, with the GPU fitting, CBS, and tomography iteration fixes; petal (recon.petalasync=0, 400 steps) and segment control added 2026-12-04; petal and segment control with LTAO
	REF_GPU_TT=(826.4 33.7 32.3 31.6 29.6 55.1 57.5 48.6 64.5 195.3 159.0 8.0 28.5 26.4 23.7 31.3 3.2 15.6 30.0 48.4 27.4 26.1 27.0 28.9 0.4 28.8 54.1 52.8 8.1 1.8) #2026-12-03 hesperus D=30, with the GPU fitting, CBS, and tomography iteration fixes; petal (recon.petalasync=0, 400 steps) and segment control added 2026-12-04; petal and segment control with LTAO
	REF_CPU=(1835.9 118.0 118.8 124.3 122.8 000.0 135.3 385.3 400.9 794.3 769.1 127.8 134.5 136.6 145.0 146.2 131.6 124.3 160.3 178.3 168.0 000.0 159.2 162.7 1.0 49.4 209.3 000.0 29.4 16.7) #2026-12-03 hesperus D=30; petal (recon.petalasync=0, 400 steps) and segment control added 2026-12-04; petal and segment control with LTAO
	REF_CPU_TT=(826.4 32.0 33.5 30.0 32.0 000.0 58.2 49.3 64.0 194.1 159.1 9.2 27.9 27.1 23.7 30.7 3.2 16.2 30.5 49.2 26.3 000.0 27.3 27.4 0.4 29.5 57.5 000.0 8.1 2.1) #2026-12-03 hesperus D=30; petal (recon.petalasync=0, 400 steps) and segment control added 2026-12-04; petal and segment control with LTAO
	;;
    *)
	REF_GPU=()
	REF_CPU=()
	;;
esac
echo "Using $ARCH"
if [ "$ARCH" = GPU ];then
	REF=(${REF_GPU[@]})
	REF2=(${REF_CPU[@]})
else
	REF=(${REF_CPU[@]})
	REF2=(${REF_GPU[@]})
fi
#Tip/tilt (second number of Mean:) references, in the same order.
if [ "$ARCH" = GPU ];then
	REF_TT=(${REF_GPU_TT[@]})
	REF_TT2=(${REF_CPU_TT[@]})
else
	REF_TT=(${REF_CPU_TT[@]})
	REF_TT2=(${REF_GPU_TT[@]})
fi
fnpre=maos_check_${ARCH}_${D}
fnall=${fnpre}.all #log of all simulations
fnfail=${fnpre}.failed #log of all simulations
fnerr=${fnpre}.err #log of all failed simulations
fnlog=${fnpre}.log #log of current simulation
fnres=${fnpre}.res #result summary
fnref=maos_check.ref #all ference values
#Lock the result file so that another run with the same ARCH and D in this
#folder waits instead of mixing up the output files. A separate lock file is
#used as $fnres is renamed below. fd 9 is closed for maos (see run_maos) so
#that a daemon it launches does not inherit the lock.
exec 9>"${fnres}.lock"
if command -v flock >/dev/null 2>&1 && ! flock -n 9;then
	echo "Waiting for another maos_check.sh that is writing $fnres"
	flock 9
fi
if [ -f $fnres ];then
	mv ${fnres} ${fnres}_$(date +%Y%m%d-%H%M%S)
fi
echo $(date) > $fnall
echo $(date) > $fnerr
ans=0 #result code
ii=0
s_start0=`date +%s`
#Columns: total WFE (Res) and its references (Ref for this ARCH, Ref2 for the
#other), difference in %, tip/tilt WFE (TT) and its references (RefTT and
#RefTT2), difference in %, number of warnings, time, and flags: F: failed
#(difference >10% or maos failed), ?: difference >3% (check), L: memory leak
#>64 kB (fails),
#l: smaller memory leak (reported only; a few kB from worker threads is common).
#Only Ref and RefTT set the flags. The tip/tilt is not compared when there is
#no reference for it.
printf "%-20s    Res    Ref   Ref2     %%     %%     TT  RefTT RefTT2     %%     %%  Warn  time  total\n" "D=${D}m" | tee $fnres
#Relative difference in % (integer) between $1 and $2.
function reldiff(){
	echo "200*($1-$2)/($1+$2+10)" | bc
}
function run_maos(){
	aotype=$1
	shift
	s_start=`date +%s`
	a=
	t=
	flag=
    if ../bin/maos sim.end=200 $* $args >$fnlog 2>$fnerr 9>&-;then
		a=`printf %.1f $(grep 'Mean:' $fnlog |tail -n1 |cut -d ' ' -f 2)`
		t=`printf %.1f $(grep 'Mean:' $fnlog |tail -n1 |cut -d ' ' -f 3)`
	else
		echo Failed to run maos sim.end=200 $* $args
	fi
	if [ x$a = x ];then
		a=000.0
		t=000.0
		flag+=F
	fi
	#memory leak reported by MAOS_MEM_DEBUG=1, e.g., "6 (312 B) allocated memory not freed."
	leak=$(cat $fnlog $fnerr | sed -n 's/.*(\([0-9,]*\) B) allocated memory not freed.*/\1/p' | tr -d , | sort -n | tail -n1)
	if [ -n "$leak" ];then
		if [ $leak -gt 65536 ];then
			flag+=L
		else
			flag+=l
		fi
	fi
	nwarn=$(cat $fnlog $fnerr | grep -c 'Warning(')
	RMS[ii]=$a
	RMS_TT[ii]=$t
    s_end=`date +%s`
	s_diff=$((s_end-s_start)) #time per simulation
	s_diff2=$((s_end-s_start0)) #cumulative time
	echo $aotype $* >> $fnall
	cat $fnlog >> $fnall
	cat $fnerr >> $fnall
	echo "" >> $fnall
    b=${REF[$ii]:-0}
    b2=${REF2[$ii]:-0}
	bt=${REF_TT[$ii]:-0}
	bt2=${REF_TT2[$ii]:-0}
	diff=$(reldiff $a $b)
	diff2=$(reldiff $a $b2)
	difft=$(reldiff $t $bt)
	difft2=$(reldiff $t $bt2)
	diffs=$diff
	if [ "$bt" != 0 -a "$bt" != 000.0 ];then
		diffs+=" $difft"
	fi
	for d in $diffs;do
		if [ $d -gt 10 -o $d -lt -10 ];then
			flag+=F
		elif [ $d -gt 3 -o $d -lt -3 ];then
			flag+="?"
		fi
	done
	case "$flag" in
		*F*|*L*)
		ans=$((ans+1)) #mark failure
		echo $aotype $* >> $fnfail
		cat $fnlog >> $fnfail
		cat $fnerr >> $fnfail
		;;
	esac
	rm $fnlog
	rm $fnerr
	printf "%-20s %6.1f %6.1f %6.1f %5.1f %5.1f %6.1f %6.1f %6.1f %5.1f %5.1f %5d %5d %6d %s\n" "$aotype" "$a" "$b" "$b2" "$diff" "$diff2" "$t" "$bt" "$bt2" "$difft" "$difft2" "$nwarn" "$s_diff" "$s_diff2" "$flag"| tee -a $fnres
	ii=$((ii+1))
}
function run_maos_gpu(){
	if [ "$ARCH" = GPU ];then
		run_maos "$@"
	else
		printf "%-20s   skipped in CPU mode.\n" "$1" | tee -a $fnres
		RMS[ii]=000.0
		RMS_TT[ii]=000.0
		ii=$((ii+1))
	fi
}
{
run_maos "Openloop:        " -cmcao_lgs.conf sim.evlol=1 evl.opdmean=10 evl.psfisim=50 evl.rmax=2 evl.pttr=[1] #also OPD mean with evlol and Zernike modes with pttr

run_maos "NGS SCAO (inte): " -cscao_ngs.conf recon.split=0 powfs.pistatout=[1] powfs.pistatstart=[50] #also PSF statistics

run_maos "NGS SCAO (ahst): " -cscao_ngs.conf recon.split=1 powfs.phytype_sim=[4] #also correlation centroiding

run_maos "NGS SCAO (lsq):  " -cscao_ngs.conf recon.alg=1

run_maos "NGS SCAO (modal):" -cscao_ngs.conf recon.modal=1 recon.alg=1

if [ ${D%.*} -ge 30 ];then #too slow in CPU (12 minutes)
	run_maos_gpu "NGS PWFS (zonal):" -cscao_pywfs.conf recon.modal=0 powfs.dx=[1/16] sim.end=500
else
	run_maos "NGS PWFS (zonal):" -cscao_pywfs.conf recon.modal=0 powfs.dx=[1/16] sim.end=500
fi

run_maos "NGS PWFS (modal):" -cscao_pywfs.conf recon.modal=1 powfs.dx=[1/16] sim.end=500 powfs.nwvl=[2] powfs.wvl=[0.6e-6 0.8e-6] powfs.wvlwts=[0.5 0.5]

run_maos "LGS SCAO (inte): " -cscao_lgs.conf recon.split=0

run_maos "LGS SCAO (ahst): " -cscao_lgs.conf recon.split=1

#GLAO with averaged gradients (recon.glao=1) and on axis fitting; glao.conf uses minimum variance tomography and wide field fitting
run_maos "LGS GLAO (inte): " -ctmt_glao.conf fit_oa.conf recon.glao=1 recon.split=0 evl.psfmean=0

run_maos "LGS GLAO (ahst): " -ctmt_glao.conf fit_oa.conf recon.glao=1 recon.split=1 evl.psfmean=0 tomo.ahst_idealngs=2 sim.fuseint=0 #also ideal NGS mode correction

run_maos "LGS LTAO (inte): " -cmcao_lgs.conf dm_single.conf fov_oa.conf recon.split=0 powfs.astscale=[1 0.5 0.5]

run_maos "LGS LTAO (ahst) :" -cmcao_lgs.conf dm_single.conf fov_oa.conf recon.split=1 powfs.astscale=[1 0.5 0.5] #ahst with wide NGS asterism suffers (from aliasing error?)

run_maos "LGS MOAO (ahst): " -cmcao_lgs.conf recon.split=1 evl.moao=0 moao.dx=[1/2] evl.split=2 #also NGS mode splitting in evaluation

run_maos "NGS MCAO (inte): " -cmcao_ngs.conf recon.split=0 evl.split=0

run_maos "NGS MCAO (ahst): " -cmcao_ngs.conf recon.split=1

run_maos "LGS MCAO (fit):  " -cmcao_lgs.conf sim.idealtomo=1


run_maos "LGS MCAO (inte): " -cmcao_lgs.conf recon.split=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[2 2 2] evl.tomo=1 #also test assembled matrices, pseudo open loop with dtrat>1, and evaluation of the tomography output

run_maos "LGS MCAO (CG):   " -cmcao_lgs.conf tomo.precond=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[1 4 2] recon.psd=1 #also test assembled matrices and servo gain update

run_maos "LGS MCAO (FDPCG):" -cmcao_lgs.conf tomo.precond=1 sim.fuseint=0 powfs.dtrat=[1 4 2] powfs.phytype_sim=[2 2 2] powfs.phystep=[0 0 0] #also thresholded CoG (default cogthres) for all WFS with physical optics

run_maos "LGS MCAO (CBS):  " -cmcao_lgs.conf tomo.alg=0 fit.alg=0 atmr.os=[2 2 1 1 1 1 1] recon.split=1 powfs.dither=[-1 0 0] powfs.dither_pllskip=[0 0 0] powfs.dither_pllrat=[50 50 50] powfs.dither_ogskip=[0 0 0] powfs.dither_ograt=[1 1 1] powfs.dither_npoint=[1 1 1] save.extra=1 #split=0 CBS does not work well in GPU. Also sodium profile fitting.

if [ ${D%.*} -le 10 ];then
run_maos "LGS MCAO (SVD):  " -cmcao_lgs.conf tomo.alg=2 fit.alg=2 atmr.os=[2 2 1 1 1 1 1]
run_maos "LGS MCAO (MVM):  " -cmcao_lgs.conf fit.alg=0 recon.mvm=1
run_maos "LGS MCAO (MVST): " -cmcao_lgs.conf recon.split=2 sim.mffocus=0 powfs.dtrat=[1 2 2] #MVST does not support sim.mffocus. Also multi-rate.
else
run_maos_gpu "LGS MCAO (MVM):  " -cmcao_lgs.conf fit.alg=0 recon.mvm=1
fi
run_maos "LGS MCAO PCCD:  " -cmcao_lgs.conf powfs.radpix=[16,0,0] powfs.pixpsa=[6,6,6]


run_maos "SLGS MCAO (ahst):  " -cmcao_lgs.conf powfs.fnllt=['llt_SL.conf',,] powfs.pixpsa=[16,6,6] recon.split=1 tomo.splitlrt=2

run_maos "LGS NCPA noatm: " -cmcao_lgs.conf sim.noatm=1 ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] sim.wspsd= powfs.noisy=[0] atm.r0z=10 powfs0_llt.fnsurf="'rms=150;mode=5;D=0.5;dx=1/64'" #should be close to 0.

run_maos "LGS NCPA TWFS:  " -cmcao_lgs.conf powfs_shtwfs.conf ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;SURFWFS=[1,0,0,0]'"] powfs.dtrat=[1 1 1 10] sim.noatm=1 ncpa.calib=0 powfs.step=[0 2 2 10] powfs.noisy=[0] sim.eptwfs=0.5
if [ "$D" = 30 ];then
run_maos "NFIRAOS LGS:    " -cnfiraos_lgs.conf
run_maos_gpu "NFIRAOS PYWFS:" -cnfiraos_ngs.conf
fi
if [ "$D" = 30 -o "$D" = 10 ];then #segmented apertures (TMT or Keck)
run_maos "Petal control:  " -ctest_petal.conf sim.end=400 #random petal piston corrected with recon.petal (deterministic with recon.petalasync=0), LTAO without turbulence
run_maos "Segment control:" -ctest_segment.conf #random segment piston corrected with recon.segment, LTAO without turbulence
fi

echo "REF_${ARCH}=(${RMS[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
echo "REF_${ARCH}_TT=(${RMS_TT[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
if [ $ans -ne 0 ];then
	echo "$ans tests failed"
fi
};exit $ans
