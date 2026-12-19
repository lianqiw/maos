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
	REF_GPU=(1203 107 107.5 125.5 121.9 118.3 116.2 129.5 140.8 561.2 148 142.4 143.3 120.1 124.1 142.9 161.5 163.2 164.1 153.8 155.5 151.2 145.9 153.2 160.5 0.288 13.16 1.02 0.9991 152.5) #2026-12-15 hesperus D=5
	REF_GPU_TT=(1082 21.24 23.65 24.37 20.65 21.99 15.64 28.38 27.99 384.5 63.79 55.48 46.4 31.17 26.91 43.97 64.47 68.64 75.06 54.38 54.52 52.16 45.17 54.4 63.15 0.1276 1.084 0.01491 0.0007105 53.7) #2026-12-15 hesperus D=5
	REF_CPU=(1203 107.1 108 125.2 122.1 119.1 116.3 130.1 140 567.4 147.5 142.1 142.9 119.5 124.1 143.6 162.1 163.1 163.5 153.3 153.4 151.9 145.9 152.6 160.3 0.2891 13.02 1.25 1.234 0) #2026-12-15 hesperus D=5
	REF_CPU_TT=(1082 21.59 24.39 23.59 20.82 23.26 15.49 30.69 29.49 385.1 62.35 56.19 45.1 30.55 26.96 44.71 65.31 69.46 74.68 54.44 54.96 53.8 45.52 53.4 62.35 0.1235 1.122 0.0102 0.0005441 0) #2026-12-15 hesperus D=5
	REF_CPU_SR=(0.119 0.749 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.799 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-15 hesperus D=5
	REF_GPU_SR=(0.119 0.750 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.799 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-15 hesperus D=5
	;;
    10)
	REF_GPU=(1494 110.7 110.7 125.8 117.7 121.9 110.8 193.2 202 768.9 149.4 136.3 141.7 116.7 127.9 138.9 149.8 158.4 161.5 153.4 153.5 152.1 146.5 153.5 159.3 1.622 21.27 1.546 12.04 12 2.916 4.128 152.7) #2026-12-16 hesperus D=10
	REF_GPU_TT=(1134 24.78 24.6 21.99 22.91 24.08 22.62 50.6 41.97 514.7 31.52 44.7 30.24 18.81 12.53 17.18 20.11 48.2 55.09 33.05 33.24 34.72 21.09 33.78 39.66 0.791 3.532 0.6798 2.438 2.626 0.06069 0.06714 33.89) #2026-12-16 hesperus D=10
	REF_CPU=(1494 111.3 111.3 126 117.9 121.8 110.5 195.3 202.5 769.6 149.1 135.5 141.5 116.7 127.9 138.7 150 158.4 163.8 153.5 153.6 151.8 146.3 152.9 158.7 1.624 21.01 1.545 12.02 11.96 4.449 5.823 0) #2026-12-16 hesperus D=10
	REF_CPU_TT=(1134 26.89 26.86 22.91 24.23 23.05 22.3 53.78 43.74 514.7 31.23 43.92 29.7 19.03 12.54 17.37 20.1 48.97 62.73 32.63 32.36 33.01 20.85 31.89 37.44 0.7764 3.484 0.6789 2.427 2.642 0.08494 0.09905 0) #2026-12-16 hesperus D=10
	REF_CPU_SR=(0.011 0.732 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.789 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-16 hesperus D=10
	REF_GPU_SR=(0.011 0.734 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.788 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-16 hesperus D=10
	;;
    30)
	REF_GPU=(1836 118.7 118.6 125.1 122.7 125.6 114 396.1 409.5 763.6 134.3 136.1 146.3 124 131.3 141.9 168.3 165.4 174.2 159.1 157.4 157.3 161.1 208.3 167.3 0.8963 47.65 9.16 12.15 11.88 4.725 27.94) #2026-12-16 hesperus D=30
	REF_GPU_TT=(826.4 33.99 33.96 32.64 31.63 31.75 32.52 54.44 67.71 161.4 22.41 25.89 30.52 11.71 3.022 7.786 11.52 25.3 33.85 17.66 17.79 17.6 21.99 56.93 49.08 0.4106 27.14 4.29 4.584 4.197 0.589 0.2999) #2026-12-16 hesperus D=30
	REF_CPU=(1836 119.1 119.5 125.3 123.4 0 114 395 409 763.4 134.7 136.6 145.8 123.5 131.3 141.8 168.4 165.1 174.7 158.7 0 156.9 161.1 208 0 0.9531 48.01 9.154 12.16 11.89 4.332 41.89) #2026-12-16 hesperus D=30
	REF_CPU_TT=(826.4 35.65 36.32 33.77 34.5 0 32.48 51.21 63.84 161.5 24.35 27.53 30.57 11.4 3.029 7.859 11.31 25.14 36.95 17.1 0 16.38 19.79 57.39 0 0.4362 27.78 4.282 4.581 4.194 0.5852 0.3312) #2026-12-16 hesperus D=30
	REF_CPU_SR=(0.003 0.700 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.761 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-16 hesperus D=30
	REF_GPU_SR=(0.003 0.701 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.760 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-16 hesperus D=30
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
#Columns: total WFE (Res, nm, 4 significant digits) and its difference in %
#from the reference of this ARCH and of the other (CPU or GPU, to see whether
#they diverge), tip/tilt WFE (TT) and its differences, number of warnings, time,
#and flags: F: failed (difference >10% or maos failed), ?: difference >3%
#(check), L: memory leak >64 kB (fails), l: smaller memory leak (reported only;
#a few kB from worker threads is common). The cases with evl.psfmean have a
#second line with the Strehl ratio of the time averaged PSF at the first
#wavelength (closed loop of the first direction with evl.psf, or open loop with
#sim.evlol; printed by maos as "PSF Strehl CL:" or "OL:") and its differences,
#which also set the flags of the case. Only the reference of this ARCH sets the
#flags. The tip/tilt and Strehl ratio are not compared when there is no
#reference for them.
if [ "$ARCH" = GPU ];then ARCH2=CPU; else ARCH2=GPU; fi
printf "%-17s %6s %4s %4s %6s %4s %4s %4s %4s %5s\n" "D=${D}m" Res % %$ARCH2 TT % %$ARCH2 Warn time total | tee $fnres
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
		a=`printf %.4g $(grep 'Mean:' $fnlog |tail -n1 |cut -d ' ' -f 2)` #4 significant digits
		t=`printf %.4g $(grep 'Mean:' $fnlog |tail -n1 |cut -d ' ' -f 3)`
		sr=$(sed -n 's/^PSF Strehl \([CO]L\): *\([0-9.e+-]*\).*/\1 \2/p' $fnlog | sort | head -n1 | cut -d ' ' -f 2) #closed loop (CL) if printed
	else
		echo Failed to run maos sim.end=200 $* $args
	fi
	if [ x$a = x ];then
		a=0
		t=0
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
	#- against the reference of the other device if it has none (a case skipped there)
	if iszero $b2;then diff2=-; fi
	if iszero $bt2;then difft2=-; fi
	printf "%-17s %6s %4s %4s %6s %4s %4s %4d %4d %5d %s\n" "$(echo $aotype)" "$a" "$diff" "$diff2" "$t" "$difft" "$difft2" "$nwarn" "$s_diff" "$s_diff2" "$flag"| tee -a $fnres
	if [ "$bs" != 0 -o "$bs2" != 0 -o "$sr" != 0 ];then #the Strehl ratio of the cases that have it, in its own line
		printf "%-17s %6s %4s %4s\n" "  PSF Strehl:" "$sr" "$diffs_sr" "$diffs_sr2" | tee -a $fnres
	fi
	ii=$((ii+1))
}
function run_maos_gpu(){
	if [ "$ARCH" = GPU ];then
		run_maos "$@"
	else
		printf "%-17s skipped in CPU mode.\n" "$(echo $1)" | tee -a $fnres
		RMS[ii]=0
		RMS_TT[ii]=0
		RMS_SR[ii]=0
		ii=$((ii+1))
	fi
}
{
run_maos "Openloop:        " -cmcao_lgs.conf sim.evlol=1 evl.opdmean=10 evl.psfisim=50 evl.rmax=2 evl.pttr=[1] evl.psfmean=1 evl.psfol=2 evl.psf=[1 1 0 0 0 0 0 0 1] evl.wvl=[2.2e-6] -o $fnout #also OPD mean with evlol, Zernike modes with pttr, and the open loop PSF averaged over 3 directions

run_maos "NGS SCAO (inte): " -cscao_ngs.conf recon.split=0 powfs.pistatout=[1] powfs.pistatstart=[50] evl.psfmean=1 evl.psfisim=50 evl.wvl=[1.25e-6] -o $fnout #also WFS PSF statistics and the science PSF

run_maos "NGS SCAO (ahst): " -cscao_ngs.conf recon.split=1 powfs.phytype_sim=[3] #also correlation centroiding

run_maos "NGS SCAO (lsq):  " -cscao_ngs.conf recon.alg=1

run_maos "NGS SCAO (modal):" -cscao_ngs.conf recon.modal=kl recon.alg=lsr

#Pyramid WFS: the optical gain is updated from the tip/tilt dithering every 40
#frames (10 dither cycles) from step 20 instead of after 2048 frames (the
#default), so that it is tested. The gradient scaling rises from 1 to ~1.75
#(D=10) by step ~180 and lowers the error by 4%, so the mean starts at step 200.
if [ ${D%.*} -ge 30 ];then #too slow in CPU (12 minutes)
	run_maos_gpu "NGS PWFS (zonal):" -cscao_pywfs.conf recon.modal=zonal powfs.dx=[1/16] sim.end=500 powfs.dither_pllskip=[20] powfs.dither_pllrat=[40] evl.isim=200
else
	run_maos "NGS PWFS (zonal):" -cscao_pywfs.conf recon.modal=zonal powfs.dx=[1/16] sim.end=500 powfs.dither_pllskip=[20] powfs.dither_pllrat=[40] evl.isim=200
fi

run_maos "NGS PWFS (modal):" -cscao_pywfs.conf recon.modal=kl powfs.dx=[1/16] sim.end=500 powfs.dither_pllskip=[20] powfs.dither_pllrat=[40] evl.isim=200 powfs.nwvl=[2] powfs.wvl=[0.6e-6 0.8e-6] powfs.wvlwts=[0.5 0.5]

run_maos "LGS SCAO (inte): " -cscao_lgs.conf recon.split=0 evl.split=0 powfs0.bkgrnd=20 powfs0.bkgrndc=0.5 powfs0.sigmatch=global #also evl.split=0, and the matched filter with the residual of an uncalibrated background removed and global normalization

run_maos "LGS SCAO (ahst): " -cscao_lgs.conf recon.split=1 powfs0.bkgrnd=20 powfs0.bkgrndc=0.5 #also the matched filter with the residual of an uncalibrated background removed (per subaperture normalization)

#GLAO with averaged gradients (recon.glao=1) and on axis fitting; glao.conf uses minimum variance tomography and wide field fitting
run_maos "LGS GLAO (ahst): " -ctmt_glao.conf fit_oa.conf recon.glao=1 recon.split=1 evl.psfmean=0 tomo.ahst_idealngs=2 sim.fuseint=0 #also ideal NGS mode correction

run_maos "LGS LTAO (ahst) :" -cltao.conf #ahst with wide NGS asterism suffers (from aliasing error?)

run_maos "LGS MOAO (ahst): " -cmcao_lgs.conf recon.split=1 evl.moao=0 moao.dx=[1/2] evl.split=2 #also NGS mode splitting in evaluation

run_maos "NGS MCAO (ahst): " -cmcao_ngs.conf recon.split=1

#recon.split=0 (here and LGS MCAO (MVM)): tip/tilt comes only from the noisy LGS and TT loops, so rounding differences of the compiled code change it by a few %
run_maos "LGS MCAO (tomo): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[2 2 2] evl.tomo=1 #also test assembled matrices, pseudo open loop with dtrat>1, and the science evaluated with the tomography output instead of the DM (no fitting error)

run_maos "LGS MCAO (fit):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] sim.idealtomo=1

run_maos "LGS MCAO (OL):   " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] sim.closeloop=0 recon.split=0 powfs.noisy=[0] powfs.phystep=[-1] #open loop correction without servo lag (DM commands applied in the same step) with noise free geometric WFS: tomography and fitting error, as in ErrorBudget

run_maos "LGS MCAO (inte): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[2 2 2] tomo.cxxalg=fractal cn2.pair=[0 1 2 3] cn2.step=50 cn2.tomo=1 #the same as tomo with the science evaluated with the DM; also fractal regularization updated by the Cn2 estimation (CPU tomography)

run_maos "LGS MCAO (CG):   " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.precond=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[1 4 2] recon.psd=1 evl.psfmean=1 evl.psfisim=50 evl.psf=[1 0 0 0 0 0 0 0 1] evl.wvl=[1.65e-6] evl.psfsize=[256] -o $fnout tomo.cxxalg=invpsd #also test assembled matrices, servo gain update, and the science PSF in 2 directions, cut to 256 pixels; also inverse PSD regularization (CPU tomography)

run_maos "LGS MCAO (FDPCG):" -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.precond=1 sim.fuseint=0 powfs.dtrat=[1 4 2] powfs.phytype_sim=[2 2 2] powfs.phystep=[0 0 0] #also thresholded CoG (default cogthres) for all WFS with physical optics

run_maos "LGS MCAO (CBS):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.alg=0 fit.alg=0 atmr.os=[2 2 1 1 1 1 1] save.extra=1 #split=0 CBS does not work well in GPU.

if [ ${D%.*} -le 10 ];then
run_maos "LGS MCAO (SVD):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] tomo.alg=2 fit.alg=2 atmr.os=[2 2 1 1 1 1 1] powfs0.neaextra=10 powfs0.neamin=20 #also NEA added and limited in the reconstruction
run_maos "LGS MCAO (MVM):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] fit.alg=0 recon.mvm=1 tomo.predict=1 #also predictive tomography, with the MVM rebuilt for the wind of the seed
run_maos "LGS MCAO (MVST): " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] recon.split=2 sim.mffocus=0 powfs.dtrat=[1 2 2] #MVST does not support sim.mffocus. Also multi-rate.
else
run_maos_gpu "LGS MCAO (MVM):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] fit.alg=0 recon.mvm=1 tomo.predict=1 #also predictive tomography, as above
fi
run_maos "LGS MCAO PCCD:  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] powfs.radpix=[16,0,0] powfs.pixpsa=[6,6,6] powfs0.saspherical=50 powfs0.safocuspv=50 #also lenslet spherical aberration and defocus


run_maos "SLGS MCAO (ahst):  " -cmcao_lgs.conf powfs.astscale=[1 0.5 0.5] powfs.fnllt=['llt_SL.conf',,] powfs.pixpsa=[16,6,6] recon.split=1 tomo.splitlrt=2 powfs0.sigrecon=500 #also the NEA at a lower signal level (powfs.sigrecon)
if [ "$D" = 30 ];then
run_maos "NFIRAOS LGS:    " -cnfiraos_lgs.conf
run_maos_gpu "NFIRAOS PYWFS:" -cnfiraos_ngs.conf
fi

run_maos "LGS NCPA noatm: " -cmcao_lgs.conf sim.noatm=1 evl.isim=0.9 ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] sim.wspsd= powfs.noisy=[0] atm.r0z=10 powfs0.llt.fnsurf="'rms=150;mode=5;D=0.5;dx=1/64'" #should be close to 0.

run_maos "LGS NCPA TWFS:  " -cmcao_lgs.conf powfs_shtwfs.conf ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;SURFWFS=[1,0,0,0]'"] powfs.dtrat=[1 1 1 10] sim.noatm=1 evl.isim=0.9 ncpa.calib=0 powfs.step=[0 2 2 10] powfs.noisy=[0] sim.eptwfs=0.5
if [ "$D" = 30 -o "$D" = 10 ];then #segmented apertures (TMT or Keck)
run_maos "Petal control:  " -ctest_petal_noatm.conf evl.isim=0.9 sim.end=400 #random petal piston corrected with recon.petal=2 (petal modes in the pupil; deterministic with recon.petal_async=0), LTAO without turbulence
run_maos "Segment control:" -ctest_segment_noatm.conf evl.isim=0.9 #random segment piston corrected with recon.segment, LTAO without turbulence
run_maos "Segment rotated:" -ctest_segment_noatm.conf evl.isim=0.9 aper.rotdeg=10 #random segment piston as above, with the pupil and segments rotated by aper.rotdeg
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
