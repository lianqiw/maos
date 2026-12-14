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
	REF_GPU=(1203.15 106.97 107.74 125.21 122.38 119.09 115.96 127.55 136.26 561.08 147.17 142.04 143.33 120.37 124.13 142.97 146.96 155.78 165.48 153.51 153.85 152.08 145.33 152.95 158.04 0.29 13.16 1.02 1.00 152.86) #2026-12-14 hesperus D=5
	REF_GPU_TT=(1082.10 19.62 24.18 23.85 22.96 23.57 15.73 28.42 26.30 384.62 63.40 55.24 46.81 30.75 26.91 44.07 43.94 60.88 78.34 54.72 54.94 53.78 45.45 54.52 59.46 0.13 1.08 0.01 0.00 54.56) #2026-12-14 hesperus D=5
	REF_CPU=(1203.15 107.12 108.00 125.19 122.15 119.10 116.26 126.64 136.36 567.38 147.47 142.05 142.91 119.53 124.14 143.56 146.02 156.32 163.51 153.33 154.15 152.08 145.89 152.70 158.03 0.29 13.02 1.25 1.23 000.0) #2026-12-14 hesperus D=5
	REF_CPU_TT=(1082.10 21.59 24.39 23.59 20.82 23.26 15.49 26.71 28.72 385.06 62.35 56.19 45.10 30.55 26.96 44.71 42.46 61.89 74.68 54.44 55.46 54.13 45.52 53.82 60.20 0.12 1.12 0.01 0.00 000.0) #2026-12-14 hesperus D=5
	REF_CPU_SR=(0.119 0.749 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.807 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-14 hesperus D=5
	REF_GPU_SR=(0.119 0.750 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.808 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-14 hesperus D=5
	;;
    10)
	REF_GPU=(1494.00 110.96 111.05 126.32 117.83 121.94 110.67 192.05 198.87 768.88 149.78 136.09 141.77 116.46 127.94 138.88 146.07 153.55 161.96 153.41 154.36 152.44 146.81 153.05 156.63 1.62 21.27 5.75 10.93 20.99 2.92 4.13 152.61) #2026-12-14 hesperus D=10
	REF_GPU_TT=(1133.85 25.73 25.46 23.81 24.72 24.36 22.30 50.51 40.29 514.75 31.76 44.59 30.92 18.40 12.53 17.18 19.62 36.98 58.39 32.25 33.03 33.11 22.23 33.19 37.96 0.79 3.53 0.14 1.55 5.94 0.06 0.07 33.51) #2026-12-14 hesperus D=10
	REF_CPU=(1494.00 111.25 111.28 125.98 117.86 121.81 110.55 191.34 198.56 769.60 149.13 135.49 141.49 116.29 127.92 138.66 146.55 153.20 163.80 153.52 153.17 152.64 146.33 152.43 157.08 1.62 21.01 5.75 10.91 21.16 4.45 5.82 000.0) #2026-12-14 hesperus D=10
	REF_CPU_TT=(1133.85 26.89 26.86 22.91 24.23 23.05 22.30 50.13 38.55 514.70 31.23 43.92 29.70 18.00 12.54 17.37 20.69 34.68 62.73 32.63 32.07 33.22 20.85 31.53 38.27 0.78 3.48 0.14 1.54 6.02 0.08 0.10 000.0) #2026-12-14 hesperus D=10
	REF_CPU_SR=(0.011 0.732 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.793 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-14 hesperus D=10
	REF_GPU_SR=(0.011 0.733 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.793 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-14 hesperus D=10
	;;
    30)
	REF_GPU=(1835.90 118.86 119.27 125.70 123.06 125.64 113.99 391.48 405.31 764.14 134.73 135.75 146.34 123.27 131.28 141.86 152.90 158.29 174.99 159.24 158.40 156.61 159.86 207.82 167.30 0.90 47.65 15.28 10.25 4.73 27.94) #2026-12-14 hesperus D=30
	REF_GPU_TT=(826.39 34.98 36.78 34.75 32.64 31.99 32.48 47.23 61.77 161.44 23.69 24.93 30.78 11.69 3.02 7.78 11.61 19.87 36.05 17.17 17.88 16.79 20.50 53.43 49.13 0.41 27.14 4.26 3.33 0.59 0.30) #2026-12-14 hesperus D=30
	REF_CPU=(1835.90 119.09 119.51 125.25 123.44 000.0 113.98 391.97 406.06 763.45 134.71 136.57 145.80 123.52 131.26 141.78 153.62 158.26 174.73 158.65 000.0 156.64 159.87 208.02 000.0 0.95 48.01 15.28 10.25 4.33 41.89) #2026-12-14 hesperus D=30
	REF_CPU_TT=(826.39 35.65 36.32 33.77 34.50 000.0 32.48 47.86 61.91 161.46 24.35 27.53 30.57 11.40 3.03 7.86 11.10 20.07 36.95 17.10 000.0 17.94 21.18 57.39 000.0 0.44 27.78 4.26 3.33 0.59 0.33) #2026-12-14 hesperus D=30
	REF_CPU_SR=(0.003 0.700 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.768 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-14 hesperus D=30
	REF_GPU_SR=(0.003 0.701 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.767 0 0 0 0 0 0 0 0 0 0 0 0 0) #2026-12-14 hesperus D=30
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
