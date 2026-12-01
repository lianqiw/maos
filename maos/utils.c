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
		"MAOS_PARALLEL=1      Set to 0 to disable parallel launch\n"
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
	if(nthread<MAXTHREAD&&nthread>0){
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
   Test the linearity of WFS iwfs by scanning tilt over -2 to 2 pixels along
   x, y, radial and azimuthal directions and computing gradients with the physical
   optics gradient operator. Results are saved to wfslinearity_* files.

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS configuration.
   @param[in] iwfs Index of the WFS.
*/
void wfslinearity(const parms_t* parms, powfs_t* powfs, const int iwfs){
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	const int nwvl=parms->powfs[ipowfs].nwvl;
	const long nsa=powfs[ipowfs].saloc->nloc;
	const dmat* wvlwts=parms->wfs[iwfs].wvlwts;
	intstat_t* intstat=powfs[ipowfs].intstat;
	ccell* fotf=PR(intstat->fotf,wfsind,0);
	cmat* fotf2=0;
	ccell* otf=ccellnew(nwvl, 1);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		P(otf,iwvl)=cnew(P(fotf,0)->nx, P(fotf,0)->ny);
	}
	real pixthetax=parms->powfs[ipowfs].radpixtheta;
	real pixthetay=parms->powfs[ipowfs].pixtheta;
	dmat** mtche=NULL;
	if(parms->powfs[ipowfs].phytype_sim==PTYPE_MF){
		mtche=PCOLR(powfs[ipowfs].intstat->mtche, wfsind);
	}
	int nllt=parms->powfs[ipowfs].llt?parms->powfs[ipowfs].llt->nllt:0;
	real* srot=NULL;
		if(nllt){
		srot=P(PR(powfs[ipowfs].srot,wfsind,0));
	}

	const int nsep=41;
	const real dg=0.1;
	real gx=0, gy=0, dgx=0, dgy=0;
	dmat* ints=dnew(powfs[ipowfs].pixpsax, powfs[ipowfs].pixpsay);
	real theta=0, cx=1, sx=0;
	real isep0=-(nsep-1)*0.5;
	dmat* xg=dlinspace(isep0*dg, dg, nsep);
	writebin(xg, "wfslinearity_wfs%d_sep", iwfs);
	dfree(xg);
	dmat* gnfra=0;
	if(srot){
		gnfra=dnew(nsep, nsa*2);
	}
	dmat* gnfxy=dnew(nsep, nsa*2);
	dmat* pgnfxy=gnfxy/*PDMAT*/;
	dmat* pgnfra=gnfra/*PDMAT*/;
	const int ndir=4;
	const char* dirs[]={"x", "y", "r", "a"};
	const char* types[]={"","MF", "CoG", "MAP"};
	if(parms->powfs[ipowfs].mtchcr){
		types[1]="MFC";
	}
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	int type=parms->powfs[ipowfs].phytype_sim;
	/*Only tCoG with radial pixels (radpix) gives gradients along r/a. MF and
	  MAP (maxapriori converts back) give gradients along x/y. */
	const int g_ra=(type==2&&parms->powfs[ipowfs].radpix&&srot);
	for(int dir=0; dir<ndir; dir++){
		dzero(gnfra);
		dzero(gnfxy);
		for(long isa=0; isa<nsa; isa++){
			info_progress(isa, nsa);
			if(srot){
				theta=srot[isa];
				cx=cos(theta);
				sx=sin(theta);
			}
			switch(dir){
			case 0://x
				dgx=dg*pixthetax;
				dgy=0;
				break;
			case 1://y
				dgx=0;
				dgy=dg*pixthetay;
				break;
			case 2://r
				dgx=cx*dg*pixthetax;
				dgy=sx*dg*pixthetax;
				break;
			case 3://a
				dgx=-sx*dg*pixthetay;
				dgy=cx*dg*pixthetay;
				break;
			default:
				error("Invalid dir\n");
			}
			for(int isep=0; isep<nsep; isep++){
				gx=dgx*(isep+isep0);
				gy=dgy*(isep+isep0);
				dzero(ints);


				for(int iwvl=0; iwvl<nwvl; iwvl++){
					real wvlsig=P(wvlwts,iwvl)*parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat;
					dspcell* psi=powfs[ipowfs].dtf[iwvl].si/*PDSPCELL*/;
					dsp* sis=PR(psi, isa, wfsind);
					real wvl=P(parms->powfs[ipowfs].wvl,iwvl);
					real dtheta1=powfs[ipowfs].pts->nxsa*powfs[ipowfs].pts->dx*parms->powfs[ipowfs].embfac/wvl;
					fotf2=P(fotf,isa,iwvl);
					ctilt2(P(otf,iwvl), fotf2, gx*dtheta1, gy*dtheta1, 0);
					cfft2(P(otf,iwvl), 1);
					dspmulcreal(P(ints), sis, P(P(otf,iwvl)), wvlsig);
				}
				//draw("ints", (plot_data){.image=ints}, (plot_opts){.title="ints", .xlabel="x", .ylabel="y"}, "ints"); PAUSE;
				real g[3]={0,0,0};
				//notice that all the following gives gradients in x/y coord only.
				switch(type){
				case 0://no-op
					break;
				case 1:{/*(constraint) Matched filter give gradients along x/y*/
					dmulvec(g, mtche[isa], P(ints), 1.);
				}
					  break;
				case 2:{/*tCoG gives gradients along r/a with radpix, otherwise along x/y*/
					dcog(g, ints, 0., 0.,cogthres, cogoff, 0, NULL);
					g[0]*=pixthetax;
					g[1]*=pixthetay;
				}
					  break;
				case 3:{/*MAP gives gradient along x/y*/
					g[0]=gx+pixthetax*0.1;
					g[1]=gy+pixthetay*0.1;
					g[2]=1;
					maxapriori(g, ints, parms, powfs, iwfs, isa, 1, 0, 1);
				}
					  break;
				default:
					error("Invalid");
				}
				if(!g_ra){
					P(pgnfxy, isep, isa)=g[0]/pixthetax;
					P(pgnfxy, isep, isa+nsa)=g[1]/pixthetay;

					if(srot){/*obtain gradients in r/a coord*/
						P(pgnfra, isep, isa)=(g[0]*cx+g[1]*sx)/pixthetax;
						P(pgnfra, isep, isa+nsa)=(-g[0]*sx+g[1]*cx)/pixthetay;
					}
				} else{
					P(pgnfra, isep, isa)=g[0]/pixthetax;
					P(pgnfra, isep, isa+nsa)=g[1]/pixthetay;
					P(pgnfxy, isep, isa)=(g[0]*cx-g[1]*sx)/pixthetax;
					P(pgnfxy, isep, isa+nsa)=(g[0]*sx+g[1]*cx)/pixthetay;
				}
			}
		}/*for isa*/
		writebin(gnfxy, "wfslinearity_xy_wfs%d_%s_%s", iwfs, types[type], dirs[dir]);
		if(srot){
			writebin(gnfra, "wfslinearity_ra_wfs%d_%s_%s", iwfs, types[type], dirs[dir]);
		}
	}
	dfree(gnfxy);
	dfree(gnfra);
	dfree(ints);
	ccellfree(otf);
}
/**
   Compute spherical aberration in LGS WFS gradients for all sodium profile columns. Results are saved to
   rmod_mf and rmod_cg.

   Notice that powfs[ipowfs].intstat->mtche, i0 and i0sum are freed and set to NULL, and the elongation
   transfer function is overwritten.

   @param[in] parms Simulation parameters.
   @param[in,out] powfs WFS configuration.
   @param[in] recon Reconstructor.
   @param[in] iwfs Index of the WFS.
*/
void lgs_wfs_sph_psd(const parms_t* parms, powfs_t* powfs, recon_t* recon, const int iwfs){
	int ipowfs=parms->wfs[iwfs].powfs;
	/*First save matched filter and i0*/
	dcell* mtche=powfs[ipowfs].intstat->mtche;
	dcell* i0=powfs[ipowfs].intstat->i0;
	dmat* i0sum=powfs[ipowfs].intstat->i0sum;
	powfs[ipowfs].intstat->mtche=0;
	powfs[ipowfs].intstat->i0=0;
	powfs[ipowfs].intstat->i0sum=0;
	//writebin(i0, "i0_initial");
	//writebin(mtche, "mtche_initial");
	dmat* opd=zernike(recon->ploc, parms->aper.d, 2, 15, 1);
	//writebin(opd, "ropd");
	dmat* GR=0;
	const int iwfsr=parms->recon.glao?ipowfs:iwfs;//GP and saneai are indexed by reconstruction WFS
	dspmm(&GR, P(recon->GP,iwfsr), opd, "nn", 1);
	dfree(opd);
	dmat* RR=dpinv(GR, P(recon->saneai,iwfsr,iwfsr));
	//writebin(GR, "GR");
	//writebin(RR, "RR");
	long nsa=powfs[ipowfs].saloc->nloc;
	dmat* gradmf=dnew(nsa, 2);
	dmat* gradcg=dnew(nsa, 2);
	int ncol=1000;
	int dtrat=parms->powfs[ipowfs].llt->coldtrat;
	dmat* rmodmf=dnew(NX(RR), (ncol+dtrat-1)/dtrat);
	dmat* rmodcg=dnew(NX(RR), (ncol+dtrat-1)/dtrat);
	real scale=1;
	real pixthetax=parms->powfs[ipowfs].radpixtheta;
	real pixthetay=parms->powfs[ipowfs].pixtheta;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	real* srot=(parms->powfs[ipowfs].radpix)?
		P(PR(powfs[ipowfs].srot,wfsind,0)):NULL;
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	for(int icol=0; icol<ncol; icol+=dtrat){
		setup_shwfs_etf(powfs, parms, ipowfs, 0, icol, 0, 0);
		dcell *i0_new=0;

		gensei(&i0_new, NULL, NULL, NULL,
			powfs[ipowfs].intstat->sepsf, powfs[ipowfs].dtf, powfs[ipowfs].etfprep,
			powfs[ipowfs].saa, parms->powfs[ipowfs].radgx?powfs[ipowfs].srot:NULL,
			parms->powfs[ipowfs].siglevs, parms->wfs[iwfs].wvlwts, NULL,
			parms->powfs[ipowfs].i0scale, parms->powfs[ipowfs].mtchstc);

		//writebin(i0_new, "i0_%d", icol);
		for(long isa=0; isa<nsa; isa++){
			real geach[3]={0,0,1};
			dmulvec(geach, P(mtche,isa), P(P(i0_new,isa)), 1);
			if(parms->powfs[ipowfs].sigmatch){
				scale=P(i0sum,isa)/dsum(P(i0_new,isa));
			}
			P(gradmf,isa)=geach[0]*scale;
			P(gradmf,isa+nsa)=geach[1]*scale;
			{
				dcog(geach, P(i0_new, isa), 0, 0, cogthres, cogoff, 0, NULL);
				geach[0]*=pixthetax;
				geach[1]*=pixthetay;
				if(srot){
					real theta=srot[isa];
					real cx=cos(theta);
					real sx=sin(theta);
					real tmp=geach[0]*cx-geach[1]*sx;
					geach[1]=geach[0]*sx+geach[1]*cx;
					geach[0]=tmp;
				}
				P(gradcg,isa)=geach[0];
				P(gradcg,isa+nsa)=geach[1];
			}

		}
		dcellfree(i0_new);
		dmulvec(PCOL(rmodmf, icol/dtrat), RR, P(gradmf), 1);
		dmulvec(PCOL(rmodcg, icol/dtrat), RR, P(gradcg), 1);
	}
	dfree(GR);
	dfree(RR);
	writebin(rmodmf, "rmod_mf");
	writebin(rmodcg, "rmod_cg");
	dfree(rmodmf);
	dfree(rmodcg);
	dfree(gradmf);
	dfree(gradcg);
	dcellfree(mtche);
	dcellfree(i0);
	dfree(i0sum);
}
typedef struct{
	const parms_t* parms;
	const powfs_t* powfs;
	const dmat* ints;
	ccell* fotf;
	ccell* otf;//temporary.
	real bkgrnd;
	real rne;
	int noisy;
	int iwfs;
	long isa;
}mapdata_t;
/**
   The function to evaluate the result at x.

   @param[in] x Parameters: gradient along x and y (rad) and intensity scaling.
   @param[in,out] pinfo Data (mapdata_t*); info->otf is allocated if NULL.
   @return Sum of squared difference between measured and modeled images, weighted by the noise
   variance if info->noisy is set.
*/
static real mapfun(const real* x, void* pinfo){
	mapdata_t* info=(mapdata_t*)pinfo;
	const dmat* ints=info->ints;
	ccell* fotf=info->fotf;
	ccell* otf=info->otf;
	const parms_t* parms=info->parms;
	const powfs_t* powfs=info->powfs;
	int iwfs=info->iwfs;
	int ipowfs=parms->wfs[iwfs].powfs;
	int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	long isa=info->isa;
	int nwvl=(int)NY(fotf);
	if(!otf){
		info->otf=ccellnew(nwvl, 1);
		for(int iwvl=0; iwvl<nwvl; iwvl++){
			P(info->otf,iwvl)=cnew(P(info->fotf,0)->nx, P(info->fotf,0)->ny);
			//cfft2plan(P(info->otf,iwvl), 1);
			//cfft2plan(P(info->otf,iwvl), -1);
		}
		otf=info->otf;
	}
	dmat* ints2=dnew(NX(ints), NY(ints));
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		real wvlsig=P(parms->wfs[iwfs].wvlwts,iwvl)
			*parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat;
		dspcell* psi=powfs[ipowfs].dtf[iwvl].si/*PDSPCELL*/;
		int idtf=NY(powfs[ipowfs].dtf[iwvl].si)>1?wfsind:0;
		long idtfsa=NX(powfs[ipowfs].dtf[iwvl].si)>1?isa:0;
		dsp* sis=P(psi, idtfsa, idtf);
		real wvl=P(parms->powfs[ipowfs].wvl,iwvl);
		real dtheta1=powfs[ipowfs].pts->nxsa*powfs[ipowfs].pts->dx*parms->powfs[ipowfs].embfac/wvl;
		ctilt2(P(info->otf,iwvl), P(info->fotf,isa,iwvl), x[0]*dtheta1, x[1]*dtheta1, 0);
		cfft2(P(info->otf,iwvl), 1);
		dspmulcreal(P(ints2), sis, P(P(info->otf,iwvl)), wvlsig*x[2]);
	}

	real sigma=0;
	if(info->noisy){
		real noise=info->rne*info->rne+info->bkgrnd;
		for(int i=0; i<NX(ints)*NY(ints); i++){
			sigma+=pow(P(ints,i)-P(ints2,i), 2)/(P(ints2,i)+noise);
		}
	} else{
		for(int i=0; i<NX(ints)*NY(ints); i++){
			sigma+=pow(P(ints,i)-P(ints2,i), 2);
		}
	}
	/*dbg("Map fun called with [%g %g] %g, sigma=%g. noisy=%d\n", x[0], x[1], x[2], sigma, info->noisy);*/
	dfree(ints2);
	return sigma;
}
/**
   Implements MAP tracking algorithm. The polar coordinate is implicitly taken care of in mapfun

   @param[in,out] g Gradient along x and y (rad) and intensity scaling. The input is the initial guess.
   @param[in] ints Subaperture image.
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS configuration.
   @param[in] iwfs Index of the WFS.
   @param[in] isa Index of the subaperture.
   @param[in] noisy Weight the error by noise variance if set.
   @param[in] bkgrnd Background level.
   @param[in] rne Read out noise.
*/
void maxapriori(real* g, const dmat* ints, const parms_t* parms,
	const powfs_t* powfs, int iwfs, long isa, int noisy,
	real bkgrnd, real rne){
	int ipowfs=parms->wfs[iwfs].powfs;
	int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	real pixthetax=parms->powfs[ipowfs].radpixtheta;
	real pixthetay=parms->powfs[ipowfs].pixtheta;
	intstat_t* intstat=powfs[ipowfs].intstat;
	ccell* fotf=PR(intstat->fotf,wfsind,0);
	mapdata_t data={parms, powfs, ints, fotf, NULL, bkgrnd, rne, noisy, iwfs, isa};
	//info2("isa %d: %.4e %.4e %.2f", isa, g[0], g[1], g[2]);
	int ncall=dminsearch(g, 3, MIN(pixthetax, pixthetay)*1e-2, 5000, mapfun, &data);
	ccellfree(data.otf);
	/* convert to native format along x/y or r/a to check for overflow*/
	if(parms->powfs[ipowfs].radpix){
		real theta=P(PR(powfs[ipowfs].srot,wfsind,0),isa);
		real cx=cos(theta);
		real sx=sin(theta);
		real tmp=g[0]*cx+g[1]*sx;
		g[1]=-g[0]*sx+g[1]*cx;
		g[0]=tmp;
	}
	real gx=g[0]/pixthetax*2./NX(ints);
	real gy=g[1]/pixthetay*2./NY(ints);
	if(fabs(gx)>0.55||fabs(gy)>0.55){
		warning("sa %4ld iter %3d: wrapped: gx=%6.3f, gy=%6.3f ==> ", isa, ncall, gx, gy);
		gx=gx-floor(gx+0.5);
		gy=gy-floor(gy+0.5);
		warning("gx=%6.3f, gy=%6.3f\n", gx, gy);
		g[0]=pixthetax*NX(ints)/2*gx;
		g[1]=pixthetay*NY(ints)/2*gy;
	}
	//info2("==> %.4e %.4e %.2f after %d iter\n", g[0], g[1], g[2], ncall);
	if(parms->powfs[ipowfs].radpix){
		real theta=P(PR(powfs[ipowfs].srot, wfsind,0),isa);
		real cx=cos(theta);
		real sx=sin(theta);
		real tmp=g[0]*cx-g[1]*sx;
		g[1]=g[0]*sx+g[1]*cx;
		g[0]=tmp;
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
   Calculate gradients using current specified algorithm

   @param[in,out] pgrad Gradients (rad); allocated if NULL. Values of vignetted subapertures are not updated.
   The input is used as initial guess for MAP.
   @param[in] ints Subaperture images.
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS configuration.
   @param[in] iwfs Index of the WFS.
   @param[in] phytype The gradient algorithm (PTYPE_*).
*/
void shwfs_grad(dmat** pgrad, dmat* ints[], const parms_t* parms, const powfs_t* powfs, const int iwfs, const int phytype){
	const int ipowfs=parms->wfs[iwfs].powfs;
	const long nsa=powfs[ipowfs].saloc->nloc;
	const real rne=parms->powfs[ipowfs].rne;
	const real bkgrnd=parms->powfs[ipowfs].bkgrnd*parms->powfs[ipowfs].dtrat;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	const dmat *saa=PR(powfs[ipowfs].saa, wfsind);
	const real saat=parms->powfs[ipowfs].saat;
	dmat** mtche=NULL;
	real* i0sum=NULL;
	real i0sumg=0;
	dmat** cogmask=NULL;
	if(phytype==PTYPE_MF){
		mtche=&PR(powfs[ipowfs].intstat->mtche, 0, wfsind);
	}
	if(powfs[ipowfs].intstat&&powfs[ipowfs].intstat->i0sum){
		i0sum=&PR(powfs[ipowfs].intstat->i0sum, 0, wfsind);
		i0sumg=PR(powfs[ipowfs].intstat->i0sumsum, wfsind, 0);
	}
	if(phytype==PTYPE_COG && powfs[ipowfs].intstat && powfs[ipowfs].intstat->cogmask){
		cogmask=&PR(powfs[ipowfs].intstat->cogmask, 0, wfsind);
	}
	const real* srot=(parms->powfs[ipowfs].radpix)?PR(powfs[ipowfs].srot, wfsind, 0)->p:NULL;
	const real pixthetax=parms->powfs[ipowfs].radpixtheta;
	const real pixthetay=parms->powfs[ipowfs].pixtheta;
	/*output directly to simu->gradcl. replace */
	if(!*pgrad){
		*pgrad=dnew(nsa*2, 1);
	}
	real* pgradx=P(*pgrad);
	real* pgrady=pgradx+nsa;
	real i1sum=0;
	dmat* corr=0;
	/**
	   note on powfs.sigmatch:
	   0: Does not normalize measurement by intensity (linear)
	   1: normalize measurement per subaperture by intensity
	   2: normalize measurement globally for all subapertures
	 */
	if(parms->powfs[ipowfs].sigmatch==2){
		for(long isa=0; isa<nsa; isa++){
			i1sum+=dsum(ints[isa]);
		}
	}
	//sigtot: expected total signal level for full subapertures
	real sigtot=NAN;
	switch(parms->powfs[ipowfs].sigmatch){
	case 0:
		sigtot=parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat;
		break;
	case 2:
		sigtot=i1sum/PR(powfs[ipowfs].saasum, wfsind);
		break;
	}
	const real cogthres=cogmask?0:parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	for(long isa=0; isa<nsa; isa++){
		real geach[3]={0,0,1};
		if(P(saa,isa)<saat) continue; //do not compute gradients for vignetted subapertures
		switch(phytype){
		case PTYPE_MF:{//matched filter
			real scale=1.;
			switch(parms->powfs[ipowfs].sigmatch){
			case 0://no normalization
				break;
			case 1://match per subaperture
				scale=i0sum[isa]/dsum(ints[isa]);
				//This happens for za=60, 75p profile randomly
				//limit maximum scaling (randomly extremely low signal level)
				if(scale <= 0 || scale>10 || !isfinite(scale)) scale=1;
				break;
			case 2://match globally.
				scale=i0sumg/i1sum;
				break;
			}
			dmulvec(geach, mtche[isa], P(ints[isa]), scale);
		}
			  break;
		case PTYPE_COG:{//CoG
			real sumi=0;
			switch(parms->powfs[ipowfs].sigmatch){
			case 0://normalization use model intensity (linear model)
				if(i0sum){
					sumi=i0sum[isa];
				} else{
					sumi=sigtot*P(saa,isa);
				}
				break;
			case 1://normalization use current intensity (usual method, non-linear)
				break;
			case 2://normalized use scaled current intensity (non-linear)
				sumi=sigtot*P(saa,isa);
				break;
			}
			dcog(geach, ints[isa], 0., 0., cogthres, cogoff, sumi, cogmask?cogmask[isa]:NULL);
			geach[0]*=pixthetax;
			geach[1]*=pixthetay;
		}
			  break;
		case PTYPE_MAP:{//MAP: (to be removed. This algorithm is not very useful.)
			geach[0]=pgradx[isa];//warm restart
			geach[1]=pgrady[isa];
			maxapriori(geach, ints[isa], parms, powfs, iwfs, isa, 1, bkgrnd, rne);
		}
			  break;
		case PTYPE_CORR:{//Correlation. Peak first.
			dcorr(&corr, ints[isa], PR(powfs[ipowfs].intstat->i0, isa, wfsind));
			dpara3(geach, corr);
			if((fabs(geach[0])+fabs(geach[1]))>powfs[ipowfs].pixpsax){
				warning_once("wfs %d, subaperture %ld has incorrect gradient measurement\n", iwfs, isa);
				geach[0]=0;
				geach[1]=0;
			}
			geach[0]*=pixthetax;
			geach[1]*=pixthetay;
		}
			  break;
		case PTYPE_CORRS:{//Correlation. Sum first (to be removed. Not working well)
			dcorr(&corr, ints[isa], PR(powfs[ipowfs].intstat->i0, isa, wfsind));
			parabolic_peak_sum(geach, corr, 5);
			geach[0]*=pixthetax;
			geach[1]*=pixthetay;
		}
			  break;
		default:
			error("Invalid");
		}
		if(phytype!=PTYPE_MF&&srot){//Matched filter already contains the rotation.
			real theta=srot[isa];
			real cx=cos(theta);
			real sx=sin(theta);
			real tmp=geach[0]*cx-geach[1]*sx;
			geach[1]=geach[0]*sx+geach[1]*cx;
			geach[0]=tmp;
		}
		pgradx[isa]=geach[0];
		pgrady[isa]=geach[1];
	}//for isa
	dfree(corr);
}
/**
   Read cell array from file specified by whole name or prefix.

   @param[in] file File name or prefix. Files file_powfs%d.bin, file_wfs%d.bin, and file are tried in order.
   @param[in] parms Simulation parameters.
   @param[in] ipowfs Index of the powfs.
   @return Newly allocated cell array; the caller frees it. NULL if file is NULL.
*/
dcell* readwfs(const char* file, const parms_t* parms, int ipowfs){
	dcell* res=0;
	int iwfs0=(int)P(parms->powfs[ipowfs].wfs,0);
	if(!file){
		return res;
	} else if(zfexist("%s_powfs%d.bin", file, ipowfs)){
	//info2("using %s_powfs%d.bin\n", file, ipowfs);
		res=dcellread("%s_powfs%d.bin", file, ipowfs);
	} else if(zfexist("%s_wfs%d.bin", file, iwfs0)){
		res=dcellnew(parms->powfs[ipowfs].nwfs, 1);
		for(int jwfs=0; jwfs<NX(res); jwfs++){
			int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
			//info2("using %s_wfs%d.bin\n", file, iwfs);
			P(res,jwfs)=dread("%s_wfs%d.bin", file, iwfs);
		}
	} else if(zfexist("%s",file)){
	//info2("using %s\n", file);
		res=dcellread("%s", file);
	} else{
		error("%s_powfs%d.bin or %s_wfs%d.bin not found\n", file, ipowfs, file, iwfs0);
	}
	return res;
}
/**
   Wait for dmreal to be available in event driven simulation.

   @param[in,out] simu Simulation data.
   @param[in] isim Time step for which dmreal is needed.
*/
void wait_dmreal(sim_t* simu, int isim){
	if(PARALLEL==2){
	//if(simu->dmreal_isim!=-1){
		pthread_mutex_lock(&simu->dmreal_mutex);
		while(simu->dmreal_isim<isim){
			struct timespec ts;
			clock_gettime(CLOCK_REALTIME, &ts);
			ts.tv_nsec+=1000000;
			if(ts.tv_nsec>=1000000000){
				ts.tv_sec++;
				ts.tv_nsec-=1000000000;
			}
			//dbg("wait_dmreal waiting: dmreal_isim is %d need %d...\n", simu->dmreal_isim, isim);
			pthread_cond_timedwait(&simu->dmreal_condr, &simu->dmreal_mutex, &ts);
		}
		pthread_mutex_unlock(&simu->dmreal_mutex);
		if(simu->dmreal_isim>isim){
			error("wait_dmreal: dmreal_isim is %d need %d...\n", simu->dmreal_isim, isim);
		}
	}
}
/**
   Notify that we are done with dmreal in event driven simulation.

   @param[in,out] simu Simulation data.
*/
void post_dmreal(sim_t *simu){
	if(PARALLEL==2){
		atomic_add_fetch(&simu->dmreal_count,1);
		pthread_cond_signal(&simu->dmreal_condw);
	}
}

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
   Add the OPD of the simulated modes of time step isim, minus the control command.

   @param[in,out] opd The OPD to add to.
   @param[in] hmode Mapping from the modes to OPD on the grid of opd. Nothing is done if NULL.
   @param[in] ts The time series of the modes (nmod*nsim). Only one column is used if nsim is 1. Can be NULL.
   @param[in] cmd The control command of the modes (nmod*1). Can be NULL.
   @param[in] isim The time step.
*/
void mode_screen_add(dmat *opd, const dsp *hmode, const dmat *ts, const dmat *cmd, int isim){
	if(!hmode) return;
	if(ts){
		dmat *mode=drefcols(ts, NY(ts)==1?0:isim, 1);
		dspmm(&opd, hmode, mode, "nn", 1);
		dfree(mode);
	}
	if(cmd){
		dspmm(&opd, hmode, cmd, "nn", -1);
	}
}
