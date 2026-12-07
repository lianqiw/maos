#!/bin/bash
if [ ! -f "../bin/maos" ];then
	echo "Please run in maos build directory"
	exit
fi

unset MAOS_PYWFS_DEBUG
export MAOS_LOG_LEVEL=-1 #reduce log output
#Report memory leaks (checked in run_maos) with the address only accounting
#(MAOS_MEM_DEBUG=2), which is faster and uses less memory. Run with
#MAOS_MEM_DEBUG=1 to also print where the leaked memory was allocated.
if [ "$MAOS_MEM_DEBUG" != 1 ];then
	export MAOS_MEM_DEBUG=2
fi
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
	REF_GPU=(1203.2 106.9 107.3 125.3 122.5 120.1 116.6 127.7 136.6 647.6 562.1 115.3 147.6 142.4 140.6 143.1 124.2 122.4 155.5 166.3 153.1 153.5 151.9 145.4 152.6 161.2 0.3 13.4 1.1 2.1) #2026-12-05 hesperus D=5, mean from the quarter of the simulation after convergence
	REF_GPU_TT=(1082.1 19.9 23.3 23.8 23.4 24.9 16.9 29.7 26.1 511.5 384.5 22.6 62.5 54.8 36.8 46.3 26.9 35.8 60.1 81.0 52.8 54.2 53.8 45.8 53.4 63.9 0.2 1.1 0.0 0.0) #2026-12-05 hesperus D=5, mean from the quarter of the simulation after convergence
	REF_CPU=(1203.2 106.6 107.8 125.4 121.6 120.0 116.6 127.3 136.9 646.5 567.1 116.6 147.6 142.9 140.4 142.8 124.1 120.4 156.0 165.9 153.6 154.0 152.5 146.1 153.1 162.9 0.3 13.3 1.3 2.7) #2026-12-05 hesperus D=5, mean from the quarter of the simulation after convergence
	REF_CPU_TT=(1082.1 19.9 23.8 23.9 19.0 24.5 16.8 28.1 27.2 509.9 385.1 20.0 63.6 56.2 36.3 45.2 27.0 31.0 61.4 80.0 54.1 55.2 54.4 46.2 54.4 67.4 0.2 1.2 0.0 0.0) #2026-12-05 hesperus D=5, mean from the quarter of the simulation after convergence
	;;
    10)
	REF_GPU=(1494.0 111.4 111.2 126.2 117.6 127.1 114.9 193.2 197.7 922.9 769.1 122.0 149.1 136.3 140.8 141.7 127.9 116.7 153.4 162.9 155.0 153.6 152.5 146.7 152.9 160.5 1.9 21.2 46.7 20.1 3.0 7.8) #2026-12-05 hesperus D=10, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
	REF_GPU_TT=(1133.8 26.6 27.5 22.2 22.9 24.0 23.6 52.9 38.2 662.4 514.7 16.0 30.4 43.9 23.8 30.2 12.5 18.9 35.2 60.2 33.2 32.5 32.7 22.4 32.4 45.2 1.0 3.3 7.6 3.1 0.1 0.2) #2026-12-05 hesperus D=10, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
	REF_CPU=(1494.0 111.2 111.1 126.4 117.5 127.2 114.9 191.6 198.4 922.5 769.8 120.9 150.3 135.7 140.6 141.6 127.9 116.4 153.6 162.2 154.7 153.3 163.1 146.6 152.6 160.1 1.8 20.9 46.8 20.0 4.6 10.9) #2026-12-05 hesperus D=10, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
	REF_CPU_TT=(1133.8 25.9 25.7 24.9 23.0 23.8 23.9 51.3 39.9 662.0 514.7 14.4 32.0 43.0 23.4 30.3 12.6 17.8 36.5 57.2 32.5 32.3 40.6 21.5 31.9 43.9 0.9 3.2 7.6 3.0 0.1 0.2) #2026-12-05 hesperus D=10, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
	;;
    30)
	REF_GPU=(1835.9 119.3 118.9 125.4 123.0 149.5 133.0 391.9 407.4 787.3 763.9 128.6 134.8 135.9 145.1 146.1 131.3 123.7 158.6 175.9 166.8 158.6 156.4 163.5 0.9 48.8 207.9 167.4 26.6 14.9 4.7 109.4) #2026-12-05 hesperus D=30, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
	REF_GPU_TT=(826.4 36.5 35.0 34.9 32.5 55.0 53.9 49.3 63.7 192.7 161.4 8.6 24.1 24.5 24.7 30.4 3.0 11.4 20.6 37.8 20.7 17.1 15.6 28.6 0.4 28.7 53.5 49.2 7.6 1.6 0.6 1.4) #2026-12-05 hesperus D=30, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
	REF_CPU=(1835.9 119.0 118.8 125.7 122.6 000.0 133.1 391.0 406.4 787.3 763.5 127.9 134.6 136.6 144.8 145.6 131.3 123.5 158.9 173.7 166.7 000.0 156.8 163.1 1.0 49.3 208.2 000.0 26.7 14.8 4.4 118.9) #2026-12-05 hesperus D=30, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
	REF_CPU_TT=(826.4 35.6 34.2 34.5 32.1 000.0 54.3 48.3 61.2 193.3 161.5 8.7 23.5 26.7 24.5 30.4 3.0 11.2 22.1 34.8 19.0 000.0 17.4 28.2 0.4 29.5 58.0 000.0 7.6 1.9 0.6 1.4) #2026-12-05 hesperus D=30, mean from the quarter of the simulation after convergence; petal and segment control with LTAO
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
	#memory leak reported by MAOS_MEM_DEBUG, e.g., "6 (312 B) allocated memory not freed."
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

run_maos "NGS SCAO (ahst): " -cscao_ngs.conf recon.split=1 powfs.phytype_sim=[3] #also correlation centroiding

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

run_maos "LGS MCAO (fit):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] sim.idealtomo=1


run_maos "LGS MCAO (inte): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[2 2 2] evl.tomo=1 #also test assembled matrices, pseudo open loop with dtrat>1, and evaluation of the tomography output

run_maos "LGS MCAO (CG):   " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.precond=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[1 4 2] recon.psd=1 #also test assembled matrices and servo gain update

run_maos "LGS MCAO (FDPCG):" -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.precond=1 sim.fuseint=0 powfs.dtrat=[1 4 2] powfs.phytype_sim=[2 2 2] powfs.phystep=[0 0 0] #also thresholded CoG (default cogthres) for all WFS with physical optics

run_maos "LGS MCAO (CBS):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.alg=0 fit.alg=0 atmr.os=[2 2 1 1 1 1 1] recon.split=1 powfs.dither=[-1 0 0] powfs.dither_pllskip=[0 0 0] powfs.dither_pllrat=[50 50 50] powfs.dither_ogskip=[0 0 0] powfs.dither_ograt=[1 1 1] powfs.dither_npoint=[1 1 1] save.extra=1 #split=0 CBS does not work well in GPU. Also sodium profile fitting.

if [ ${D%.*} -le 10 ];then
run_maos "LGS MCAO (SVD):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.alg=2 fit.alg=2 atmr.os=[2 2 1 1 1 1 1]
run_maos "LGS MCAO (MVM):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] fit.alg=0 recon.mvm=1
run_maos "LGS MCAO (MVST): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=2 sim.mffocus=0 powfs.dtrat=[1 2 2] #MVST does not support sim.mffocus. Also multi-rate.
else
run_maos_gpu "LGS MCAO (MVM):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] fit.alg=0 recon.mvm=1
fi
run_maos "LGS MCAO PCCD:  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] powfs.radpix=[16,0,0] powfs.pixpsa=[6,6,6]


run_maos "SLGS MCAO (ahst):  " -cmcao_lgs.conf powfs.fnllt=['llt_SL.conf',,] powfs.pixpsa=[16,6,6] recon.split=1 tomo.splitlrt=2

run_maos "LGS NCPA noatm: " -cmcao_lgs.conf sim.noatm=1 ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] sim.wspsd= powfs.noisy=[0] atm.r0z=10 powfs0.llt.fnsurf="'rms=150;mode=5;D=0.5;dx=1/64'" #should be close to 0.

run_maos "LGS NCPA TWFS:  " -cmcao_lgs.conf powfs_shtwfs.conf ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;SURFWFS=[1,0,0,0]'"] powfs.dtrat=[1 1 1 10] sim.noatm=1 ncpa.calib=0 powfs.step=[0 2 2 10] powfs.noisy=[0] sim.eptwfs=0.5
if [ "$D" = 30 ];then
run_maos "NFIRAOS LGS:    " -cnfiraos_lgs.conf
run_maos_gpu "NFIRAOS PYWFS:" -cnfiraos_ngs.conf
fi
if [ "$D" = 30 -o "$D" = 10 ];then #segmented apertures (TMT or Keck)
run_maos "Petal control:  " -ctest_petal.conf sim.end=400 #random petal piston corrected with recon.petal (deterministic with recon.petalasync=0), LTAO without turbulence
run_maos "Segment control:" -ctest_segment.conf #random segment piston corrected with recon.segment, LTAO without turbulence
fi

#Update of the LGS matched filter whose model has a Gaussian sodium profile while the simulation has NapMean, which biases the gradients, with NCPA in the WFS path (known, in the model images), without turbulence, sodium range variation, or noise, which would dominate with the fast updates here (without update: 1.2, 6.2, and 110 nm at D=5, 10, and 30; 0 with the actual profile)
run_maos "LGS Na fitting: " -cscao_lgs.conf sim.noatm=1 powfs.noisy=[0] atm.r0z=10 powfs0.llt.fnrange= ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] powfs0.llt.fnprep=NapGaussian.bin powfs0.dither=-1 powfs0.dither_pllskip=0 powfs0.dither_pllrat=50 powfs0.dither_npoint=1 powfs0.dither_ogskip=0 powfs0.dither_ograt=1 #sodium profile fitting every 50 steps, which removes the bias (most of it at D=10 and 30)
run_maos "LGS TT dithering:" -cscao_lgs.conf sim.noatm=1 powfs.noisy=[0] atm.r0z=10 powfs0.llt.fnrange= ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] powfs0.llt.fnprep=NapGaussian.bin sim.end=400 powfs0.dither=1 powfs0.dither_pllskip=0 powfs0.dither_pllrat=40 powfs0.dither_ogskip=4 powfs0.dither_ograt=1 #i0, gx, gy measured with tip/tilt dithering every 40 steps after the PLL locks (4 cycles; an update before it diverges); they are measured where the loop holds the spots, so the bias stays

echo "REF_${ARCH}=(${RMS[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
echo "REF_${ARCH}_TT=(${RMS_TT[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
if [ $ans -ne 0 ];then
	echo "$ans tests failed"
fi
};exit $ans
