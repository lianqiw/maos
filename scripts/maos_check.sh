#!/bin/bash
if [ ! -f "../bin/maos" ];then
	echo "Please run in maos build directory"
	exit
fi

unset MAOS_PYWFS_DEBUG 
export MAOS_LOG_LEVEL=-1 #reduce log output
D=30
#Sanity check maos
#NFIRAOS default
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
	REF_GPU=(1153.3 105.5 106.7 120.2 122.3 120.1 116.9 126.3 141.2 611.7 615.2 127.1 118.5 133.6 141.4 146.1 128.6 129.6 148.9 153.5 152.7 156.7 153.8 151.7 148.7 150.8 152.7 158.1 0.3 14.0) #2026-11-30 hesperus D=5
	REF_CPU=(1153.3 104.3 104.1 121.4 122.1 120.0 116.9 126.4 141.1 611.5 615.5 130.8 117.5 136.2 141.7 146.5 123.3 136.2 151.9 151.8 151.4 160.5 151.7 158.3 155.3 159.1 159.7 160.4 0.3 14.2) #2026-11-30 hesperus D=5
	;;
    10)
	REF_GPU=(1457.7 111.9 111.6 124.9 119.1 128.5 115.2 189.9 203.2 948.0 957.5 124.8 124.4 133.5 141.4 143.1 128.8 122.3 147.3 156.3 155.8 158.7 156.6 156.6 146.4 158.3 152.3 165.8 1.4 21.4) #2026-11-30 hesperus D=10
	REF_CPU=(1457.7 112.2 112.2 125.0 118.9 128.5 115.1 189.8 201.8 948.9 957.3 122.8 124.7 135.8 141.4 143.2 128.5 122.4 147.4 155.4 155.6 158.6 158.9 159.8 146.4 158.3 152.4 161.3 1.4 21.0) #2026-11-30 hesperus D=10
	;;
    30)	
	REF_GPU=(1819.6 119.0 118.4 124.8 123.5 143.9 126.6 369.7 391.4 812.5 823.8 133.5 129.9 137.8 145.7 152.5 132.2 136.5 158.5 162.4 164.5 163.0 163.6 159.7 160.5 163.9 0.9 50.3 211.2 167.4) #2026-11-30 hesperus D=30
	REF_CPU=(1819.6 119.0 118.1 125.6 123.3 144.1 126.4 370.1 391.1 812.8 823.9 133.4 130.4 138.8 145.6 148.0 132.1 136.5 159.2 163.4 164.1 163.7 000.0 160.7 162.1 164.9 1.0 51.1 212.4 000.0) #2026-11-30 hesperus D=30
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
printf "%-20s    Res    Ref   Ref2     %%     %%  time  total\n" "D=${D}m" | tee $fnres
function run_maos(){
	aotype=$1
	shift
	s_start=`date +%s`
	a=
    if ../bin/maos sim.end=100 $* $args >$fnlog 2>$fnerr 9>&-;then
		a=`printf %.1f $(grep 'Mean:' $fnlog |tail -n1 |cut -d ' ' -f 2)`
	else
		echo Failed to run maos sim.end=100 $* $args 
	fi
	if [ x$a = x ];then
		a=000.0
		ans=$((ans+1)) #failed to run
		echo $aotype $* >> $fnfail
		cat $fnlog >> $fnfail
		cat $fnerr >> $fnfail
	fi
	RMS[ii]=$a
    s_end=`date +%s`
	s_diff=$((s_end-s_start)) #time per simulation
	s_diff2=$((s_end-s_start0)) #cumulative time
	echo $aotype $* >> $fnall
	cat $fnlog >> $fnall
	cat $fnerr >> $fnall
	echo "" >> $fnall
	rm $fnlog
	rm $fnerr
    b=${REF[$ii]:-0}
    b2=${REF2[$ii]:-0}
	diff=$(echo "200*($a-$b)/($a+$b+10)" | bc)
	diff2=$(echo "200*($a-$b2)/($a+$b2+10)" | bc)
	if [ $diff -gt 10 -o $diff -lt -10 ];then
		ans=$((ans+1)) #mark failure
	fi
	printf "%-20s %6.1f %6.1f %6.1f %5.1f %5.1f %5d %6d\n" "$aotype" "$a" "$b" "$b2" "$diff" "$diff2" "$s_diff" "$s_diff2"| tee -a $fnres
	ii=$((ii+1)) 
}
function run_maos_gpu(){
	if [ "$ARCH" = GPU ];then
		run_maos "$@"
	else
		printf "%-20s   skipped in CPU mode.\n" "$1" | tee -a $fnres
		RMS[ii]=000.0
		ii=$((ii+1)) 
	fi
}
{
run_maos "Openloop:        " -cmcao_lgs.conf sim.evlol=1

run_maos "NGS SCAO (inte): " -cscao_ngs.conf recon.split=0

run_maos "NGS SCAO (ahst): " -cscao_ngs.conf recon.split=1

run_maos "NGS SCAO (lsq):  " -cscao_ngs.conf recon.alg=1

run_maos "NGS SCAO (modal):" -cscao_ngs.conf recon.modal=1 recon.alg=1

run_maos "NGS PWFS (zonal):" -cscao_pywfs.conf recon.modal=0 powfs.dx=[1/16] sim.end=500

run_maos "NGS PWFS (modal):" -cscao_pywfs.conf recon.modal=1 powfs.dx=[1/16] sim.end=500 powfs.nwvl=[2] powfs.wvl=[0.6e-6 0.8e-6] powfs.wvlwts=[0.5 0.5]

run_maos "LGS SCAO (inte): " -cscao_lgs.conf recon.split=0

run_maos "LGS SCAO (ahst): " -cscao_lgs.conf recon.split=1

run_maos "LGS GLAO (inte): " -cglao.conf recon.split=0 evl.psfmean=0

run_maos "LGS GLAO (ahst): " -cglao.conf recon.split=1 evl.psfmean=0

run_maos "LGS LTAO (inte): " -cmcao_lgs.conf dm_single.conf fov_oa.conf recon.split=0

run_maos "LGS LTAO (ahst) :" -cmcao_lgs.conf dm_single.conf fov_oa.conf recon.split=1 powfs.astscale=[1 0.1 0.1] #ahst with wide NGS asterism suffers (from aliasing error?)

run_maos "LGS MOAO (ahst): " -cmcao_lgs.conf recon.split=1 evl.moao=0 moao.dx=[1/2]

run_maos "NGS MCAO (inte): " -cmcao_ngs.conf recon.split=0

run_maos "NGS MCAO (ahst): " -cmcao_ngs.conf recon.split=1 

run_maos "LGS MCAO (fit):  " -cmcao_lgs.conf sim.idealtomo=1

run_maos "LGS MCAO (tomo): " -cmcao_lgs.conf evl.tomo=1 

run_maos "LGS MCAO (inte): " -cmcao_lgs.conf recon.split=0 tomo.assemble=1 fit.assemble=1 #also test assembled matrices

run_maos "LGS MCAO (CG):   " -cmcao_lgs.conf tomo.precond=0 tomo.assemble=1 fit.assemble=1 powfs.dtrat=[1 4 2] #also test assembled matrices

run_maos "LGS MCAO (FDPCG):" -cmcao_lgs.conf tomo.precond=1 sim.fuseint=0 powfs.dtrat=[1 4 2]

run_maos "LGS MCAO (CBS):  " -cmcao_lgs.conf tomo.alg=0 fit.alg=0 atmr.os=[2 2 1 1 1 1 1] recon.split=1 #split=0 CBS does not work well in GPU

if [ ${D%.*} -le 10 ];then
run_maos "LGS MCAO (SVD):  " -cmcao_lgs.conf tomo.alg=2 fit.alg=2 atmr.os=[2 2 1 1 1 1 1]
run_maos "LGS MCAO (MVM):  " -cmcao_lgs.conf fit.alg=0 recon.mvm=1
run_maos "LGS MCAO (MVST): " -cmcao_lgs.conf recon.split=2 sim.mffocus=0 #MVST does not support sim.mffocus
else
run_maos_gpu "LGS MCAO (MVM):  " -cmcao_lgs.conf fit.alg=0 recon.mvm=1
fi
run_maos "LGS MCAO PCCD:  " -cmcao_lgs.conf powfs.radpix=[16,0,0] powfs.pixpsa=[6,6,6]

run_maos "SLGS MCAO (inte): " -cmcao_lgs.conf powfs.fnllt=['llt_SL.conf',,] powfs.pixpsa=[16,6,6] recon.split=0

run_maos "SLGS MCAO (ahst):  " -cmcao_lgs.conf powfs.fnllt=['llt_SL.conf',,] powfs.pixpsa=[16,6,6] recon.split=1 tomo.splitlrt=2

run_maos "LGS NCPA noatm: " -cmcao_lgs.conf sim.noatm=1 ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;'"] sim.wspsd= powfs.noisy=[0] atm.r0z=10 powfs0_llt.fnsurf="'rms=150;mode=5;D=0.5;dx=1/64'" #should be close to 0.

run_maos "LGS NCPA TWFS:  " -cmcao_lgs.conf powfs_shtwfs.conf ncpa.surf=["'rms=150;L0=20;D=60;SURFEVL=0;SURFWFS=[1,0,0,0]'"] powfs.dtrat=[1 1 1 10] sim.noatm=1 ncpa.calib=0 powfs.step=[0 2 2 10] powfs.noisy=[0] sim.eptwfs=0.5
if [ "$D" = 30 ];then
run_maos "NFIRAOS LGS:    " -cnfiraos_lgs.conf
run_maos_gpu "NFIRAOS PYWFS:" -cnfiraos_ngs.conf
fi

echo "REF_${ARCH}=(${RMS[*]}) #$(date +%Y-%m-%d) $HOSTNAME D=$D" | tee -a $fnres >> $fnref
if [ $ans -ne 0 ];then
	echo "$ans tests failed"
fi
};exit $ans 
