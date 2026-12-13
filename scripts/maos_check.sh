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
	REF_GPU=(1203.15 106.78 107.74 125.29 122.04 119.09 116.15 127.19 137.16 562.18 147.66 141.91 143.07 120.26 124.13 142.97 146.77 156.04 165.48 154.02 153.56 151.88 145.25 152.99 158.26 0.29 13.22 1.02 1.00 152.17) #2026-12-10 hesperus D=5
	REF_GPU_TT=(1082.10 19.91 24.18 22.90 20.75 23.57 15.16 27.31 27.56 384.51 63.33 55.25 46.35 31.07 26.91 44.07 44.41 61.00 78.34 55.54 54.42 52.96 45.40 54.45 59.76 0.13 1.09 0.01 0.00 53.83) #2026-12-10 hesperus D=5
	REF_CPU=(1203.15 107.19 108.00 125.64 122.59 119.10 116.02 126.46 137.24 567.68 147.89 142.01 142.63 120.35 124.14 143.56 146.48 155.13 163.51 153.67 153.89 152.12 146.16 152.40 159.96 0.29 13.08 1.25 1.23 000.0) #2026-12-10 hesperus D=5
	REF_CPU_TT=(1082.10 21.72 24.39 24.81 22.80 23.26 15.07 26.71 29.17 385.03 62.60 56.15 43.89 31.47 26.96 44.71 43.87 59.57 74.68 54.88 55.69 53.81 45.91 53.06 61.66 0.12 1.13 0.01 0.00 000.0) #2026-12-10 hesperus D=5
	REF_CPU_SR=(0.119 0.749 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.807 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-10 hesperus D=5
	REF_GPU_SR=(0.119 0.750 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.808 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-10 hesperus D=5
	;;
    10)
	REF_GPU=(1494.00 111.20 111.05 126.50 117.72 121.94 110.67 191.43 199.97 769.09 149.15 135.48 141.75 117.32 127.94 138.88 146.39 153.75 161.96 153.67 153.99 152.92 146.62 153.00 157.73 1.62 21.30 5.76 10.93 20.98 2.91 4.12 152.75) #2026-12-10 hesperus D=10
	REF_GPU_TT=(1133.85 26.43 25.46 24.59 24.16 24.36 22.30 49.76 40.01 514.73 32.63 44.30 30.71 19.94 12.53 17.18 20.14 36.62 58.39 33.09 32.07 34.06 21.46 33.01 39.44 0.79 3.54 0.14 1.55 5.92 0.06 0.07 33.39) #2026-12-10 hesperus D=10
	REF_CPU=(1494.00 111.17 111.28 126.42 118.05 121.81 110.55 191.45 199.19 769.76 149.82 135.59 141.52 116.46 127.92 138.66 146.64 153.73 163.80 153.60 153.29 152.45 146.42 152.99 158.09 1.62 21.03 5.76 10.91 21.15 4.44 5.82 000.0) #2026-12-10 hesperus D=10
	REF_CPU_TT=(1133.85 26.47 26.86 24.67 25.15 23.05 22.30 49.77 40.47 514.70 31.63 44.18 29.41 18.15 12.54 17.37 20.85 34.83 62.73 32.98 31.85 33.17 21.11 32.72 39.11 0.78 3.49 0.14 1.54 6.01 0.09 0.10 000.0) #2026-12-10 hesperus D=10
	REF_CPU_SR=(0.011 0.732 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.789 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-10 hesperus D=10
	REF_GPU_SR=(0.011 0.732 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.792 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-10 hesperus D=10
	;;
    30)
	REF_GPU=(1835.90 119.02 119.27 125.10 122.76 125.64 113.99 391.93 407.31 764.12 135.20 136.64 146.40 123.96 131.28 141.86 153.21 158.61 174.99 159.20 158.29 156.90 160.62 208.05 167.30 0.90 47.66 15.29 10.60 4.71 113.22) #2026-12-10 hesperus D=30
	REF_GPU_TT=(826.39 34.55 36.78 33.22 31.64 31.99 32.48 50.09 65.48 161.44 23.66 26.15 31.08 11.86 3.02 7.78 11.49 20.15 36.05 17.35 16.64 17.29 21.07 54.18 49.13 0.41 27.13 4.26 3.58 0.59 0.94) #2026-12-10 hesperus D=30
	REF_CPU=(1835.90 118.91 119.51 125.46 122.74 000.0 113.98 392.08 406.80 763.81 134.47 136.15 145.64 123.76 131.26 141.78 153.61 158.71 174.73 159.38 000.0 156.67 160.69 208.57 000.0 0.95 48.02 15.29 10.59 4.31 123.22) #2026-12-10 hesperus D=30
	REF_CPU_TT=(826.39 34.51 36.32 33.94 31.91 000.0 32.48 49.70 61.92 161.46 24.29 25.47 29.78 11.20 3.03 7.86 10.92 21.23 36.95 17.49 000.0 17.42 21.79 58.14 000.0 0.44 27.77 4.26 3.80 0.59 0.93) #2026-12-10 hesperus D=30
	REF_CPU_SR=(0.003 0.701 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.766 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-10 hesperus D=30
	REF_GPU_SR=(0.003 0.700 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.767 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-10 hesperus D=30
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
#Strehl ratio of the time averaged PSF (cases with evl.psfmean; 0 for others) references, in the same order.
if [ "$ARCH" = GPU ];then
	REF_SR=(${REF_GPU_SR[@]})
	REF_SR2=(${REF_CPU_SR[@]})
else
	REF_SR=(${REF_CPU_SR[@]})
	REF_SR2=(${REF_GPU_SR[@]})
fi
fnpre=maos_check_${ARCH}_${D}
fnall=${fnpre}.all #log of all simulations
fnfail=${fnpre}.failed #log of all simulations
fnerr=${fnpre}.err #log of all failed simulations
fnlog=${fnpre}.log #log of current simulation
fnres=${fnpre}.res #result summary
fnref=maos_check.ref #all ference values
fnout=${fnpre}.out #output folder of the cases that need one (evl.psfmean), removed after each case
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
#Columns: total WFE (Res) and its difference in % from the reference of this
#ARCH and of the other (CPU or GPU, to see whether they diverge), tip/tilt WFE
#(TT) and its differences, Strehl ratio of the time averaged PSF at the first
#wavelength (SR, closed loop of the first direction with evl.psf, or open loop
#with sim.evlol; printed by maos as "PSF Strehl CL:" or "OL:"; - without a reference) and its
#differences, number of warnings, time, and flags: F: failed (difference >10%
#or maos failed), ?: difference >3% (check), L: memory leak >64 kB (fails),
#l: smaller memory leak (reported only; a few kB from worker threads is common).
#Only the reference of this ARCH sets the flags. The tip/tilt and Strehl ratio
#are not compared when there is no reference for them.
if [ "$ARCH" = GPU ];then ARCH2=CPU; else ARCH2=GPU; fi
printf "%-20s     Res     %%  %%$ARCH2      TT     %%  %%$ARCH2        SR     %%  %%$ARCH2  Warn  time  total\n" "D=${D}m" | tee $fnres
#Relative difference in % (integer) between $1 and $2.
function reldiff(){
	echo "200*($1-$2)/($1+$2+10)" | bc
}
#Whether a reference value is 0 (e.g., 000.0 for a case that is skipped).
function iszero(){
	awk -v a="$1" 'BEGIN{exit !(a==0)}'
}
#Relative difference in % (integer) between Strehl ratios $1 and $2 (printed
#with 3 decimals; 0.01 is added to the denominator for small ones). 0 if either is 0.
function srdiff(){
	awk -v a="$1" -v b="$2" 'BEGIN{if(a>0&&b>0) print sprintf("%.0f", 200*(a-b)/(a+b+0.01))+0; else print 0}'
}
function run_maos(){
	aotype=$1
	shift
	s_start=`date +%s`
	a=
	t=
	sr=
	flag=
	#The reported mean starts at step 50 (evl.isim), as the loops converge in
	#15-30 steps with split or integrated tomography; cases without turbulence,
	#whose slower updates take a fraction of the simulation to converge, set
	#evl.isim=0.9 (a later key on the command line wins).
    if ../bin/maos sim.end=200 evl.isim=50 $* $args >$fnlog 2>$fnerr 9>&-;then
		a=`printf %.2f $(grep 'Mean:' $fnlog |tail -n1 |cut -d ' ' -f 2)`
		t=`printf %.2f $(grep 'Mean:' $fnlog |tail -n1 |cut -d ' ' -f 3)`
		sr=$(sed -n 's/^PSF Strehl \([CO]L\): *\([0-9.e+-]*\).*/\1 \2/p' $fnlog | sort | head -n1 | cut -d ' ' -f 2) #closed loop (CL) if printed
	else
		echo Failed to run maos sim.end=200 $* $args
	fi
	if [ x$a = x ];then
		a=000.0
		t=000.0
		flag+=F
	fi
	sr=${sr:-0}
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
	RMS_SR[ii]=$sr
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
	bs=${REF_SR[$ii]:-0}
	bs2=${REF_SR2[$ii]:-0}
	diffs_sr=$(srdiff $sr $bs)
	diffs_sr2=$(srdiff $sr $bs2)
	diffs=$diff
	if [ "$bt" != 0 -a "$bt" != 000.0 ];then
		diffs+=" $difft"
	fi
	if [ "$bs" != 0 ];then
		diffs+=" $diffs_sr"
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
	rm -rf $fnout
	if [ "$bs" != 0 -o "$bs2" != 0 ];then
		srcol=$(printf "%9.4g %5.0f %5.0f" "$sr" "$diffs_sr" "$diffs_sr2")
	else
		srcol=$(printf "%9s %5s %5s" - - -)
	fi
	#- against the reference of the other device if it has none (a case skipped there)
	if iszero $b2;then diff2=-; fi
	if iszero $bt2;then difft2=-; fi
	printf "%-20s %7.2f %5.0f %5s %7.2f %5.0f %5s %s %5d %5d %6d %s\n" "$aotype" "$a" "$diff" "$diff2" "$t" "$difft" "$difft2" "$srcol" "$nwarn" "$s_diff" "$s_diff2" "$flag"| tee -a $fnres
	ii=$((ii+1))
}
function run_maos_gpu(){
	if [ "$ARCH" = GPU ];then
		run_maos "$@"
	else
		printf "%-20s   skipped in CPU mode.\n" "$1" | tee -a $fnres
		RMS[ii]=000.0
		RMS_TT[ii]=000.0
		RMS_SR[ii]=0
		ii=$((ii+1))
	fi
}
{
run_maos "Openloop:        " -cmcao_lgs.conf sim.evlol=1 evl.opdmean=10 evl.psfisim=50 evl.rmax=2 evl.pttr=[1] evl.psfmean=1 evl.psfol=2 evl.psf=[1 1 0 0 0 0 0 0 1] evl.wvl=[2.2e-6] -o $fnout #also OPD mean with evlol, Zernike modes with pttr, and the open loop PSF averaged over 3 directions

run_maos "NGS SCAO (inte): " -cscao_ngs.conf recon.split=0 powfs.pistatout=[1] powfs.pistatstart=[50] evl.psfmean=1 evl.psfisim=50 evl.wvl=[1.25e-6] -o $fnout #also WFS PSF statistics and the science PSF

run_maos "NGS SCAO (ahst): " -cscao_ngs.conf recon.split=1 powfs.phytype_sim=[3] #also correlation centroiding

run_maos "NGS SCAO (lsq):  " -cscao_ngs.conf recon.alg=1

run_maos "NGS SCAO (modal):" -cscao_ngs.conf recon.modal=1 recon.alg=1

#Pyramid WFS: the optical gain is updated from the tip/tilt dithering every 40
#frames (10 dither cycles) from step 20 instead of after 2048 frames (the
#default), so that it is tested. The gradient scaling rises from 1 to ~1.75
#(D=10) by step ~180 and lowers the error by 4%, so the mean starts at step 200.
if [ ${D%.*} -ge 30 ];then #too slow in CPU (12 minutes)
	run_maos_gpu "NGS PWFS (zonal):" -cscao_pywfs.conf recon.modal=0 powfs.dx=[1/16] sim.end=500 powfs.dither_pllskip=[20] powfs.dither_pllrat=[40] evl.isim=200
else
	run_maos "NGS PWFS (zonal):" -cscao_pywfs.conf recon.modal=0 powfs.dx=[1/16] sim.end=500 powfs.dither_pllskip=[20] powfs.dither_pllrat=[40] evl.isim=200
fi

run_maos "NGS PWFS (modal):" -cscao_pywfs.conf recon.modal=1 powfs.dx=[1/16] sim.end=500 powfs.dither_pllskip=[20] powfs.dither_pllrat=[40] evl.isim=200 powfs.nwvl=[2] powfs.wvl=[0.6e-6 0.8e-6] powfs.wvlwts=[0.5 0.5]

run_maos "LGS SCAO (inte): " -cscao_lgs.conf recon.split=0 evl.split=0 #also evl.split=0

run_maos "LGS SCAO (ahst): " -cscao_lgs.conf recon.split=1

#GLAO with averaged gradients (recon.glao=1) and on axis fitting; glao.conf uses minimum variance tomography and wide field fitting
run_maos "LGS GLAO (ahst): " -ctmt_glao.conf fit_oa.conf recon.glao=1 recon.split=1 evl.psfmean=0 tomo.ahst_idealngs=2 sim.fuseint=0 #also ideal NGS mode correction

run_maos "LGS LTAO (ahst) :" -cmcao_lgs.conf dm_single.conf fov_oa.conf recon.split=1 powfs.astscale=[1 0.5 0.5] #ahst with wide NGS asterism suffers (from aliasing error?)

run_maos "LGS MOAO (ahst): " -cmcao_lgs.conf recon.split=1 evl.moao=0 moao.dx=[1/2] evl.split=2 #also NGS mode splitting in evaluation

run_maos "NGS MCAO (ahst): " -cmcao_ngs.conf recon.split=1

run_maos "LGS MCAO (tomo): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[2 2 2] evl.tomo=1 #also test assembled matrices, pseudo open loop with dtrat>1, and the science evaluated with the tomography output instead of the DM (no fitting error)

run_maos "LGS MCAO (fit):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] sim.idealtomo=1

run_maos "LGS MCAO (OL):   " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] sim.closeloop=0 recon.split=0 powfs.noisy=[0] powfs.phystep=[-1] #open loop correction without servo lag (DM commands applied in the same step) with noise free geometric WFS: tomography and fitting error, as in ErrorBudget

run_maos "LGS MCAO (inte): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[2 2 2] #the same as tomo with the science evaluated with the DM

run_maos "LGS MCAO (CG):   " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.precond=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[1 4 2] recon.psd=1 evl.psfmean=1 evl.psfisim=50 evl.psf=[1 0 0 0 0 0 0 0 1] evl.wvl=[1.65e-6] evl.psfsize=[256] -o $fnout #also test assembled matrices, servo gain update, and the science PSF in 2 directions, cut to 256 pixels

run_maos "LGS MCAO (FDPCG):" -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.precond=1 sim.fuseint=0 powfs.dtrat=[1 4 2] powfs.phytype_sim=[2 2 2] powfs.phystep=[0 0 0] #also thresholded CoG (default cogthres) for all WFS with physical optics

run_maos "LGS MCAO (CBS):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.alg=0 fit.alg=0 atmr.os=[2 2 1 1 1 1 1] save.extra=1 #split=0 CBS does not work well in GPU.

if [ ${D%.*} -le 10 ];then
run_maos "LGS MCAO (SVD):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.alg=2 fit.alg=2 atmr.os=[2 2 1 1 1 1 1]
run_maos "LGS MCAO (MVM):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] fit.alg=0 recon.mvm=1
run_maos "LGS MCAO (MVST): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=2 sim.mffocus=0 powfs.dtrat=[1 2 2] #MVST does not support sim.mffocus. Also multi-rate.
else
run_maos_gpu "LGS MCAO (MVM):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] fit.alg=0 recon.mvm=1
fi
run_maos "LGS MCAO PCCD:  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] powfs.radpix=[16,0,0] powfs.pixpsa=[6,6,6]


run_maos "SLGS MCAO (ahst):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] powfs.fnllt=['llt_SL.conf',,] powfs.pixpsa=[16,6,6] recon.split=1 tomo.splitlrt=2
if [ "$D" = 30 ];then
run_maos "NFIRAOS LGS:    " -cnfiraos_lgs.conf
run_maos_gpu "NFIRAOS PYWFS:" -cnfiraos_ngs.conf
fi

run_maos "LGS NCPA noatm: " -cmcao_lgs.conf sim.noatm=1 evl.isim=0.9 ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] sim.wspsd= powfs.noisy=[0] atm.r0z=10 powfs0.llt.fnsurf="'rms=150;mode=5;D=0.5;dx=1/64'" #should be close to 0.

run_maos "LGS NCPA TWFS:  " -cmcao_lgs.conf powfs_shtwfs.conf ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;SURFWFS=[1,0,0,0]'"] powfs.dtrat=[1 1 1 10] sim.noatm=1 evl.isim=0.9 ncpa.calib=0 powfs.step=[0 2 2 10] powfs.noisy=[0] sim.eptwfs=0.5
if [ "$D" = 30 -o "$D" = 10 ];then #segmented apertures (TMT or Keck)
run_maos "Petal control:  " -ctest_petal.conf evl.isim=0.9 sim.end=400 #random petal piston corrected with recon.petal=2 (petal modes in the pupil; deterministic with recon.petal_async=0), LTAO without turbulence
run_maos "Segment control:" -ctest_segment.conf evl.isim=0.9 #random segment piston corrected with recon.segment, LTAO without turbulence
fi
if [ "$D" = 10 ];then
run_maos "Segment rotated:" -ctest_segment_keck.conf aper.rotdeg=10 evl.isim=0.9 #Keck segment errors on M1, rotated with the pupil, corrected with recon.segment
fi

#Update of the LGS matched filter whose model has a Gaussian sodium profile while the simulation has NapMean, which biases the gradients, with NCPA in the WFS path (known, in the model images), without turbulence, sodium range variation, or noise, which would dominate with the fast updates here (without update: 1.2, 6.2, and 110 nm at D=5, 10, and 30; 0 with the actual profile)
run_maos "LGS Na fitting: " -cscao_lgs.conf sim.noatm=1 evl.isim=0.9 powfs.noisy=[0] atm.r0z=10 powfs0.llt.fnrange= ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] powfs0.llt.fnprep=NapGaussian.bin powfs0.dither=-1 powfs0.dither_pllskip=0 powfs0.dither_pllrat=50 powfs0.dither_npoint=1 powfs0.dither_ogskip=0 powfs0.dither_ograt=1 #sodium profile fitting every 50 steps, which removes the bias (most of it at D=10 and 30)
run_maos "LGS TT dithering:" -cscao_lgs.conf sim.noatm=1 evl.isim=0.9 powfs.noisy=[0] atm.r0z=10 powfs0.llt.fnrange= ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] powfs0.llt.fnprep=NapGaussian.bin sim.end=400 powfs0.dither=1 powfs0.dither_pllskip=0 powfs0.dither_pllrat=40 powfs0.dither_ogskip=4 powfs0.dither_ograt=1 #i0, gx, gy measured with tip/tilt dithering every 40 steps after the PLL locks (4 cycles; an update before it diverges); they are measured where the loop holds the spots, so the bias stays

if [ ${D%.*} -le 10 ];then
run_maos_gpu "LGS MCAO (MVM2): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.mvm=2 #MVM assembled directly in GPU, a column for each gradient (CG fitting)
fi

echo "REF_${ARCH}=(${RMS[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
echo "REF_${ARCH}_TT=(${RMS_TT[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
echo "REF_${ARCH}_SR=(${RMS_SR[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
if [ $ans -ne 0 ];then
	echo "$ans tests failed"
fi
};exit $ans
