/*
  Copyright 2009-2026 Lianqi Wang
  
  This file is part of Multithreaded Adaptive Optics Simulator (MAOS).

  MAOS is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software
  Foundation, either version 3 of the License, or (at your option) any later
  version.

  MAOS is distributed in the hope that it will be useful, but WITHOUT ANY
  WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
  A PARTICULAR PURPOSE.  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with
  MAOS.  If not, see <http://www.gnu.org/licenses/>.
*/
#include <search.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <time.h>
#include <fcntl.h>           /* For O_* constants */
#include <errno.h>
#include <getopt.h>
#include "common.h"
#include "mvm_client.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
#include "powfs.h"
#include "sim_utils.h"

/**
   Remove lock file and create Res_seed.done file when maos finishes a seed.

   @param[in,out] fdlock File descriptors of the lock files of each seed; closed and set to -1. Nothing is
   done if NULL.
   @param[in,out] fnlock File names of the lock files; the files are removed and the names freed.
   @param[in] seeds List of seeds.
   @param[in] nseed Number of seeds.
   @param[in] iseed Index of the seed to process. Negative to remove lock files of all seeds.
   @param[in] success Create Res_seed.done if set (only when iseed>=0).
*/
void remove_lock(int *fdlock, char **fnlock, long *seeds, long nseed, long iseed, int success){
	if(!fdlock) return;
	for(long jseed=0; jseed<nseed; jseed++){
		if(iseed<0||iseed==jseed){
			if(iseed>=0&&success){
				touch("Res_%ld.done", seeds[iseed]);
			}
			if(fdlock[jseed]>0){ close(fdlock[jseed]); fdlock[jseed]=-1; }
			if(fnlock&&fnlock[jseed]){ remove(fnlock[jseed]); free(fnlock[jseed]); fnlock[jseed]=NULL; }
		}
	}
}

/**
   Print out usage information.

   @param[in] junk Unused. Required by parse_argopt() for M_INT callbacks.
*/
static void print_usage(int junk){
	(void)junk;
	info2(
		"Usage: maos [OPTION...] [FILE.conf]... [key=value]...\n"
		"maos is a simulation tool developed to adaptive optics systems\n\n"
		"Examples:\n"
		"maos   # Run the default configuration from default.conf with all CPUs and GPUs\n\n"
		"maos -c scao_ngs.conf sim.seeds=[1 10] -d -o scao_ngs override.conf \n"
		"       # Run a single conjugate natural guide star case, with seed 1 and 10\n"
		"       # detach from the terminal and output results to folder scao_ngs\n"
		"       # and read in overriding parameters stored in override.conf\n"
		"\n"
		"Options: \n"
		"-h, --help        to print out this message\n"
		"-d, --detach      to detach from terminal and run in background. Requires -o.\n"
		"-f, --force       force starting simulation without waiting for the scheduler\n"
		"-O, --override    rerun seeds that are already finished (Res_seed.done exists)\n"
		"-n, --nthread=N   Use N threads, default is the number of physical cores\n"
		"-o, --output=DIR  output the results to DIR.\n"
		"-c, --conf=FILE.conf\n"
		"                  Use FILE.conf as the baseline config instead of default.conf\n"
		"-p, --path=dir    Add dir to the internal PATH\n"
		"-g, --gpu=i       Use the i'th gpu. 0 for the first. -1 to disable. Repeat for more GPUs. default: automatic\n"
		"-G, --ngpu=N      Use a total of N gpus.\n"
		"-r, --run=host    Run the job in another host.\n"
		"\n"
		"Command line key=value entries override .conf files given in the command line,\n"
		"which override the baseline config, regardless of the order.\n"
		"\n"
		"The following environment variables are supported\n"
		"MAOS_TOMOSCALE=1e-12 Rebalance tomography terms for single precision calculation\n"
		"MAOS_NO_WFS=0        Set to 1 to disable all WFS calls\n"
		"MAOS_NO_EVL=0        Set to 1 to disable evaluation calls\n"
		"MAOS_NO_RECON=0      Set to 1 to disable reconstruction calls\n"
		"MAOS_KEEP_MEM=0      Set to 1 to keep temporary memory between steps\n"
		"MAOS_MEM_DEBUG=0     Set to 1 to enable malloc/free accounting\n"
		"MAOS_MEM_VERBOSE=0   Set to 1 to print detailed malloc/free info\n"
		"MAOS_PERMISSIVE=0    Set to 1 to only warn about unknown or duplicate keys\n"
		"MAOS_LOG_LEVEL=0     Set logging level. -4: nothing, -3: errors and warnings, -2: essential info,\n"
		"                     -1: important info, 0: all info, 1-3: increasing debugging info.\n"
	);

	exit(0);
}
/**
   Free arg_t pointed to by parg and its strings.

   @param[in,out] parg Pointer to the arg_t to free; set to NULL.
*/
void free_arg(arg_t **parg){
	if(!parg) return;
	arg_t *arg=*parg;
	if(!arg) return;
	free(arg->dirout);
	free(arg->confmain);
	free(arg->confcmd);
	free(arg->gpus);
	free(arg->host);
	free(arg->execmd);
	free(arg);
	*parg=NULL;
}
/**
   Parse command line arguments argc, argv. Also changes to the output directory if -o is given.

   @param[in] argc Number of arguments.
   @param[in] argv Command line arguments.
   @return Newly allocated arguments; the caller frees it with free_arg().
*/
arg_t* parse_args(int argc, const char* argv[]){
	arg_t* arg=mycalloc(1, arg_t);
	int nthread=0;
	argopt_t options[]={
	{"help",   'h',M_INT, 0, 1, (void*)print_usage, NULL},
	{"detach", 'd',M_INT, 0, 0, &arg->detach, NULL},
	{"force",  'f',M_INT, 0, 0, &arg->force, NULL},
	{"override",'O',M_INT,0, 0, &arg->over, NULL},
	{"output", 'o',M_STR, 1, 0, &arg->dirout, NULL},
	{"nthread",'n',M_INT, 1, 0, &nthread,NULL},
	{"gpu",    'g',M_INT, 2, 0, &arg->gpus, &arg->ngpu},
	{"ngpu",   'G',M_INT, 1, 0, &arg->ngpu2, NULL},
	{"conf",   'c',M_STR, 1, 0, &arg->confmain, NULL},
	{"path",   'p',M_STR, 1, 1, (void*)addpath, NULL},
	{"run",    'r',M_STR, 1, 0, &arg->host, NULL},
	{NULL,     0,  0,     0, 0, NULL, NULL}
	};
	arg->confcmd=strnadd(argc-1, argv+1, " ");
	parse_argopt(arg->confcmd, options);
	if(arg->confmain&&arg->confmain[0]!='/'&&exist(arg->confmain)){
		//make it absolute path to avoid recursive loading when maos_recent.conf is used
		char *argconf=arg->confmain;
		arg->confmain=myabspath(argconf);
		free(argconf);
	}
	if((!arg->host||!strcmp(arg->host, "localhost"))&&!arg->detach){//forground running.
		arg->force=1;
	} else{
		if(!arg->dirout){
			error("detach mode requires specifying -o\n");
		}
		if(getenv("MAOS_DIRECT_LAUNCH")){
			/*being lanuched by scheduler. We are already detached, so don't daemonize again.*/
			dbg3("Launched locally by scheduler.\n");
			arg->detach=0;
			arg->force=1;//no need to check resource
			detached=1;
			//no need to report PATH since we are started by scheduler
		} else{
#ifndef MAOS_DISABLE_SCHEDULER
		/*Detached version. Always launch through scheduler if available.*/
		if(scheduler_launch_exe(arg->host, argc, argv)<0){
			warning("Launch with scheduler failed. Restart without scheduler.\n");
		}else{
			dbg3("Launched using scheduler.\n");
			free_arg(&arg);
			exit(EXIT_SUCCESS);
		}
#else
			arg->force=1;//launch directly when scheduler is disabled.
#endif
		}
	}
	arg->execmd=argv2str(argc, argv, " ");
	if(nthread>0){
		if(nthread>MAXTHREAD){
			warning("-n %d is more than the %d logical CPUs. Use %d.\n", nthread, MAXTHREAD, MAXTHREAD);
			nthread=MAXTHREAD;
		}
		NTHREAD=nthread;
	}
	if(arg->ngpu2){
		if(!arg->gpus||arg->ngpu==0){
			arg->ngpu=arg->ngpu2;
		} else{
			warning("When both -g and -G are supplied, -g takes priority.\n");
		}
	}
	addpath2(2, ".");

	if(arg->dirout){
		mymkdir("%s", arg->dirout);
		if(chdir(arg->dirout)){
			error("Unable to chdir to %s\n", arg->dirout);
		}
	} else{
		//warning("Disable saving when no -o is supplied.\n");
		disable_save=1;
	}
	set_dirout(NULL);
	return arg;
}
/**
   Creates header for saving PSFs.

   @param[in] parms Simulation parameters.
   @param[in] aper Aperture data.
   @param[in] ievl Index of evaluation direction. Negative for on axis.
   @param[in] iwvl Index of wavelength.
   @param[in] isim Current time step, used to compute total exposure time.
   @return Newly allocated keyword string; the caller frees it.
*/
char* evl_keywords(const parms_t* parms, const aper_t* aper, int ievl, int iwvl, int isim){
	char keywords[400];
	long nembed=P(aper->locfft->nembed,iwvl);
	real wvl=P(parms->evl.wvl,iwvl);
	snprintf(keywords, sizeof(keywords),
		"theta=(%.15g, %.15g) / Field location (arcsec)\n"
		"ZA=%g / Zenith Angle (degrees)\n"
		"r0=%g / Fried parameter (meter)\n"
		"L0=%g / Outer scale (meter)\n"
		"wvl=%g / Wavelength (m)\n"
		"dx=%g / OPD sampling (m)\n"
		"nfft=(%ld,%ld) / FFT grid size\n"
		"dp=%g / PSF sampling (arcsec)\n"
		"sum=%g / PSF total intensity\n"
		"dt=%g / Total exposure (seconds)\n",
		ievl<0?0:P(parms->evl.thetax,ievl)*RAD2AS, ievl<0?0:P(parms->evl.thetay,ievl)*RAD2AS,
		parms->sim.za/M_PI*180, parms->atm.r0, P(parms->atm.L0,0),
		wvl, aper->locs->dx, nembed, nembed, wvl/(nembed*aper->locs->dx)*RAD2AS,//locs->dx may differ from evl.dx with load.locs
		P(aper->psftot, iwvl), parms->sim.dt* (isim-parms->evl.psfisim+1));
	return strdup(keywords);
}
/**
   Save a time averaged PSF. If psfcrop is between 0 and 1, the PSF is cropped
   to the smallest square, centered at (nx/2, nx/2), that contains this fraction
   of the theoretical total intensity psftot, which includes the energy outside
   of the PSF array. The size is determined at the first save and reused
   afterwards so that the saved PSFs of the same file and wavelength have the
   same size.

   @param[in,out] ca File array to save to.
   @param[in] i Index of the entry.
   @param[in] psf The PSF with the center at (nx/2, nx/2).
   @param[in] psfcrop Fraction of the total intensity to keep. Disabled if 0 or 1.
   @param[in] psftot Theoretical total intensity of the PSF.
   @param[in,out] pcrop Size of the cropped PSF. Determined if 0.
*/
void evl_psf_push(zfarr *ca, long i, const dmat *psf, real psfcrop, real psftot, long *pcrop){
	const long nx=NX(psf);
	if(!(psfcrop>0&&psfcrop<1)||!pcrop||nx<=1||NY(psf)!=nx){
		zfarr_push(ca, i, psf);
		return;
	}
	if(!*pcrop){
		//The square of size 2*ir+2-odd covers ring ir and those inside.
		const long cx=nx/2;
		const long odd=nx&1;
		dmat *ring=dnew((nx+1)/2, 1);
		for(long iy=0; iy<nx; iy++){
			const long ry=odd?labs(iy-cx):(iy>=cx?iy-cx:cx-iy-1);
			for(long ix=0; ix<nx; ix++){
				const long rx=odd?labs(ix-cx):(ix>=cx?ix-cx:cx-ix-1);
				P(ring, MAX(rx, ry))+=P(psf, ix, iy);
			}
		}
		const real thres=psfcrop*psftot;
		real sum=0;
		long ir=0;
		for(; ir<NX(ring)-1; ir++){
			sum+=P(ring, ir);
			if(sum>=thres) break;
		}
		*pcrop=2*ir+2-odd;
		dfree(ring);
		dbg("PSF of size %ld is cropped to %ld for %g ensquared energy.\n", nx, *pcrop, psfcrop);
	}
	if(*pcrop<nx){
		const long skip=(nx-*pcrop)/2;
		dmat *tmp=dsub(psf, skip, *pcrop, skip, *pcrop);
		if(psf->keywords) tmp->keywords=strdup(psf->keywords);
		zfarr_push(ca, i, tmp);
		dfree(tmp);
	}else{
		zfarr_push(ca, i, psf);
	}
}


/**
   Obtain the focus adjustment caused by sodium profile range variation.

   @param[in] simu Simulation data.
   @param[in] iwfs Index of the WFS.
   @return Focus error from powfs.focus for the current time step. 0 if not available.
*/
real wfsfocusadj(sim_t* simu, int iwfs){
	const parms_t* parms=simu->parms;
	const powfs_t* powfs=simu->powfs;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	const int isim=simu->wfsisim;
	real focus=0;
	if(parms->powfs[ipowfs].llt){
		if(powfs[ipowfs].focus){//input focus error due to range variation
			long ix=isim%NX(powfs[ipowfs].focus);
			long iy=wfsind%NY(powfs[ipowfs].focus);
			focus=P(powfs[ipowfs].focus, ix, iy);
		}
	}
	return focus;
}
/**
   Find peak, then using parabolic fit on 3x3 window around it.
*/
/*
  void parabolic_peak_fit(real *grad, dmat *corr){
  real valmax=0;
  int jy=0, jx=0;
  //Find Peak location (jx, jy)
  for(int iy=1; iy<corr->ny-1; iy++){
  for(int ix=1; ix<corr->nx-1; ix++){
  if(P(corr,ix,iy)>valmax){
  jy=iy; jx=ix;
  valmax=P(corr,ix,iy);
  }
  }
  }
  //Calculate 1d sum of 3 row/columns.
  real vx[3], vy[3];
  for(long iy=0; iy<3; iy++){
  vy[iy]=0; vx[iy]=0;
  for(long ix=0; ix<3; ix++){
  vy[iy]+=P(corr, ix+jx-1, iy+jy-1);
  vx[iy]+=P(corr, iy+jx-1, ix+jy-1);
  }
  }
  //Parabolic fit.
  real px[2], py[2];
  px[0]=(vx[0]+vx[2])*0.5-vx[1];
  py[0]=(vy[0]+vy[2])*0.5-vy[1];
  px[1]=(vx[2]-vx[0])*0.5;
  py[1]=(vy[2]-vy[0])*0.5;
  //Center
  grad[0]=px[0]==0?0:(-px[1]/(2*px[0])+jx-(corr->nx-1)*0.5);
  grad[1]=py[0]==0?0:(-py[1]/(2*py[0])+jy-(corr->ny-1)*0.5);
  }
*/
/**
   Average vector for wfs belonging to a powfs. Replace the content when replace is set.

   @param[in,out] vec The vector containing the values for all wfs.
   @param[in] wfs The index of wfs belonging to a powfs.
   @param[in] replace Replace the content of these wfs by the average when set.
   @return The average for this powfs.
*/
real average_powfs(dmat *vec, lmat *wfs, int replace){
	real avg=0;
	int nwfs=(int)NX(wfs);
	for(int jwfs=0; jwfs<nwfs; jwfs++){
		int iwfs=(int)P(wfs,jwfs);
		avg+=P(vec, iwfs);
	}
	avg/=nwfs;
	if(replace){
		for(int jwfs=0; jwfs<nwfs; jwfs++){
			int iwfs=(int)P(wfs,jwfs);
			P(vec, iwfs)=avg;
		}
	}
	return avg;
}
/**
   Add low order NGS modes to DM actuator commands for AHST and MVST

   @param[in,out] dmval DM actuator commands; allocated if NULL and accumulated into.
   @param[in] parms Simulation parameters.
   @param[in] recon Reconstructor.
   @param[in] low_val Low order mode values.
   @param[in] gain Scaling factor.
*/
void addlow2dm(dcell** dmval, const parms_t *parms, const recon_t *recon, const dcell* low_val, real gain){
	if(parms->recon.split==2){
		dcellmm(dmval, recon->MVModes, low_val, "nn", gain);
	}else{//ahst
		dcellmm(dmval, recon->ngsmod->Modes, low_val, "nn", gain);
	}
}
/**
   Generate first order autoregressive time series for a block of modes.

   @param[in,out] ts The time series (nmod*nsim). Rows i0 to i0+n-1 are set.
   @param[in] i0 The first mode.
   @param[in] n Number of modes in the block.
   @param[in] rms RMS of each mode. The average over the block is removed if rmmean is set, after which the RMS is still rms.
   @param[in] rmmean Whether to remove the average over the block at every step.
   @param[in] rho Correlation coefficient between consecutive steps.
   @param[in] rstat The random stream.
*/
void mode_ar1(dmat *ts, long i0, long n, real rms, int rmmean, real rho, rand_t *rstat){
	if(rms<=0||n<=0) return;
	const real sigma=rmmean?rms*sqrt((real)n/(n-1)):rms;
	const real sigma2=sigma*sqrt(1-rho*rho);
	dmat *raw=dnew(n, 1);
	drandn(raw, sigma, rstat);
	for(long isim=0; isim<NY(ts); isim++){
		if(isim>0&&sigma2>0){
			for(long ip=0; ip<n; ip++){
				P(raw, ip)=rho*P(raw, ip)+sigma2*randn(rstat);
			}
		}
		const real mean=rmmean?dsum(raw)/n:0;
		for(long ip=0; ip<n; ip++){
			P(ts, i0+ip, isim)=P(raw, ip)-mean;
		}
	}
	dfree(raw);
}
/**
   Add the OPD of the modes of time step isim, scaled by alpha.

   @param[in,out] opd The OPD to add to.
   @param[in] hmode Mapping from the modes to OPD on the grid of opd. Nothing is done if NULL.
   @param[in] ts The time series (nmod*nsim) or the control command (nmod*1) of the modes. Only one column is used if nsim is 1. Can be NULL.
   @param[in] isim The time step.
   @param[in] alpha The scaling: 1 to add the simulated modes, -1 to subtract the control command.
*/
void mode_screen_add(dmat *opd, const dsp *hmode, const dmat *ts, int isim, real alpha){
	if(!hmode||!ts) return;
	dmat *mode=drefcols(ts, NY(ts)==1?0:isim, 1);
	dspmm(&opd, hmode, mode, "nn", alpha);
	dfree(mode);
}
