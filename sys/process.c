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
/**
   Obtain information about system
*/

#include <limits.h>
#include <sys/types.h>
#include <dirent.h>
#include <unistd.h>
#if defined(__APPLE__)
#include <sys/sysctl.h>
#endif
#if defined __CYGWIN__
#include <sys/cygwin.h>
#endif
#include "common.h"
#include "misc.h"
#include "process.h"
#include "daemonize.h"
#if _OPENMP
#include <omp.h>
#endif
/**
   \file process.c
   A few routines handles process resource.
*/
/**
   Return the number of physical cores, which is smaller than the number of
   online processors (get_ncpu()) when simultaneous multithreading
   (hyperthreading) is enabled. Falls back to get_ncpu() if unknown.

   @return Number of physical cores.
*/
static int get_ncore(void){
	int ncore=0;
#if defined(__linux__)
	//count the processors that are the first of their core
	const int nproc=get_ncpu();
	for(int iproc=0; iproc<nproc; iproc++){
		char fn[PATH_MAX];
		snprintf(fn, sizeof(fn), "/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list", iproc);
		FILE *fp=fopen(fn, "r");
		if(!fp) continue;
		int first=-1;
		if(fscanf(fp, "%d", &first)==1&&first==iproc){
			ncore++;
		}
		fclose(fp);
	}
#elif defined(__APPLE__)
	size_t len=sizeof(ncore);
	if(sysctlbyname("hw.physicalcpu", &ncore, &len, NULL, 0)){
		ncore=0;
	}
#endif
	if(ncore<=0) ncore=get_ncpu();
	return ncore;
}
/**True number of cores*/
int NCPU=0;
/**Number of hyper threads. may be larger than NCPU. MAXTHREAD=2*NCPU when hyperthreading is enabled.*/
int MAXTHREAD=0;
/**Number of threads for simulation. Default to MAXTHREAD*/
int NTHREAD=0;
int TCK=0;
int PID=0;
/**Total memory in byte.*/
long NMEM=0;
/**the user home*/
const char* HOME=NULL;
/**the user name*/
const char* USER=NULL;
/**the host name*/
char* HOST=NULL;
/**the temporary folder. Do not put temp in /tmp as it is automatically cleaned by system.*/
char* TEMP=NULL;
/**Directory of build. Maybe different from BUILDDIR if symbolic links are used.*/
char* DIRBUILD=NULL;
/**Directory for caching files that are expensive to compute.*/
char* DIRCACHE=NULL;
/**the lock file folder*/
char* DIRLOCK=NULL;
/**absolute path of the exe.*/
char* DIREXE=NULL;
/**name of the exe.*/
char* EXENAME=NULL;
/**Start up directory. HOME is replaced by ~*/
char* DIRSTART=NULL;
/**The result directory (set by maos)*/
char *DIROUT=NULL;
/**
   Replace the directory prefix dir of path by sub in place, only when dir is a
   whole path component of path (followed by / or the end).

   @param[in,out] path Path to modify.
   @param[in] dir Directory prefix to replace.
   @param[in] sub Replacement, not longer than dir.
*/
static void dirrep(char *path, const char *dir, const char *sub){
	if(!path || !dir || !dir[0]) return;
	size_t ndir=strlen(dir);
	if(!strncmp(path, dir, ndir) && (path[ndir]=='/' || path[ndir]=='\0' || dir[ndir-1]=='/')){
		mystrrep(path, dir, sub);
	}
}
/**
   Set the HOME, TEMP, USER names.
*/
void init_process(void){
#if defined(__CYGWIN__)
	cygwin_internal(CW_SYNC_WINENV);
#endif
	//Local host name
	char htemp[255];
	if(gethostname(htemp, sizeof htemp)){
		warning("Unable to get hostname, set to localhost\n");
		HOST=mystrdup("localhost");
	}else{
		char *tmp;
		if((tmp=strchr(htemp, '.'))){
			tmp[0]='\0';
		}
		HOST=mystrdup(htemp);
	}

	//Get User
	USER=getenv("USER");
	if(!USER){
		USER=getenv("USERNAME");
	}
	if(!USER){
		USER="nobody";
	}
	//Get Home
#if defined(__CYGWIN__)
	HOME=getenv("USERPROFILE");
	HOME=cygwin_create_path(CCP_WIN_A_TO_POSIX, HOME);
#else
	HOME=getenv("HOME");
#endif
	if(!HOME || !exist("/tmp")){
		HOME=".";
	}
	//Get Temp directory. It must not be shared by different servers that runs MAOS.
	if(HOME){//new method
		TEMP=stradd(HOME, "/.aos/tmp/", HOST, NULL);
	}else{//deprecated
		const char *TMP=getenv("XDG_RUNTIME_DIR");
		if(TMP && exist(TMP)){
			TEMP=stradd(TMP, "/maos", NULL);
		}else if (exist("/var/tmp")){// /var/tmp is more persistent than /tmp
			TEMP=stradd("/var/tmp/maos-",USER,NULL);
		}else if (exist("/tmp")){
			TEMP=stradd("/tmp/maos-", USER, NULL);
		}
		HOME=TEMP;
	}
	//Create temporary folders
	mymkdir("%s", TEMP);
	
	if(!setenv("TEMP", TEMP, 1)){
		free(TEMP);
		TEMP=getenv("TEMP");
	}

	/*{//preserve compatibility with old maos versions. Deprecated because the folder content may be removed by automatic tmp cleanup.
		char TEMP2[100];
		snprintf(TEMP2, sizeof(TEMP2), "/tmp/maos-%s", USER);
		if(exist("/tmp") && !exist(TEMP2)){
			mysymlink(TEMP, TEMP2);
		}
	}*/
	
	DIRCACHE=stradd(HOME, "/.aos/cache",NULL);
	mymkdir("%s", DIRCACHE);
	
	DIRLOCK=stradd(HOME, "/.aos/lock", NULL);//should be shared if job are distributed between different servers.
	mymkdir("%s", DIRLOCK);

	if(!(DIRSTART=getcwd(NULL, 0))){
		warning("Unable to get current path, use HOME instead\n");
		DIRSTART=strdup(HOME);
	}
	DIRBUILD=myabspath(BUILDDIR);

	dirrep(DIRSTART, DIRBUILD, BUILDDIR);
	
	{/*PATH to executable*/
		char exepath[PATH_MAX];
		if(!get_job_progname(exepath, PATH_MAX, 0)){
			char* tmp=strrchr(exepath, '/');
			if(tmp){
				EXENAME=mystrdup(tmp+1);
			}
			if(exepath[0]=='/'&&tmp){
				*tmp=0;
				DIREXE=mystrdup(exepath);
			} else{
				DIREXE=mystrdup(DIRSTART);
			}
			dirrep(DIREXE, DIRBUILD, BUILDDIR);
		}
	}

	dirrep(DIRSTART, HOME, "~");
	//dbg("DIRSTART=%s\n", DIRSTART);
	
	NCPU=get_ncpu();
	MAXTHREAD=(int)sysconf(_SC_NPROCESSORS_ONLN);
	int nthread_env=0;
#if _OPENMP
	//The openmp library may have not yet initialized, so we parse OMP_NUM_THREADS instead.
	if(getenv("OMP_NUM_THREADS")){
		int nthread=(int)strtol(getenv("OMP_NUM_THREADS"), 0, 10);
		if(nthread<=MAXTHREAD&&nthread>0){
			MAXTHREAD=nthread;
			nthread_env=nthread;
		}
	}
#endif
	/*By default use one thread per physical core. Hyperthreads do not help the
	  memory bound computations and the synchronization overhead grows with
	  the number of threads.*/
	if(!NTHREAD) NTHREAD=nthread_env?nthread_env:MIN(get_ncore(), MAXTHREAD);
	TCK=(int)sysconf(_SC_CLK_TCK);
#if defined(__linux__)
	FILE* fp=fopen("/proc/meminfo", "r");
	if(fp&&fscanf(fp, "%*s %ld %*s", &NMEM)==1){
		NMEM=NMEM*1024;
	} else{
		NMEM=0;
	}
	if(fp) fclose(fp);
#elif defined(__APPLE__)
	{
		int64_t memsize=0;
		size_t len=sizeof(memsize);
		NMEM=sysctlbyname("hw.memsize", &memsize, &len, NULL, 0)?0:(long)memsize;
	}
#else
	NMEM=0;/*do not know. */
#endif
	PID=(int)getpid();
}
/**
   Set DIROUT, the result directory, to the absolute path of dir with the build
   directory and HOME abbreviated.

   @param[in] dir Output directory. Uses the current directory if NULL.
*/
void set_dirout(const char *dir){
	if(DIROUT) free(DIROUT);
	DIROUT=myabspath(dir);
	dirrep(DIROUT, DIRBUILD, BUILDDIR);
	dirrep(DIROUT, HOME, "~");
	//dbg("DIROUT=%s\n", DIROUT);
}
/**
   Free the path strings (DIRBUILD, DIRCACHE, DIROUT, EXENAME, HOST, etc.) allocated by
   init_process(). TEMP and HOME are kept.
*/
void free_process(){
	//Do not free TEMP or HOME.
	free(DIRBUILD); DIRBUILD=NULL;
	free(DIRCACHE); DIRCACHE=NULL;
	free(DIRLOCK); DIRLOCK=NULL;
	free(DIREXE); DIREXE=NULL;
	free(EXENAME); EXENAME=NULL;
	free(DIRSTART); DIRSTART=NULL;
	free(DIROUT); DIROUT=NULL;
	free(HOST); HOST=NULL;
}
/**
   Obtain the current usage level of CPU, between 0 and 1.

   @return Fraction of CPU time spent in user/system since the previous call (cached if called within 0.1 s).
*/
double get_usage_cpu(void){
	static double lasttime=0;
	double thistime=myclockd();
	static long user1, tot1;
	static double cent=1;
	long user2=0, tot2=0;
	if(thistime>=lasttime+2){/*information was too old. */
		read_cpu_counter(&user1, &tot1);
		mysleep(0.05);
	}
	if(thistime<=lasttime+0.1){
		return cent;
	}
	read_cpu_counter(&user2, &tot2);
	long user=user2-user1;
	long tot=tot2-tot1;
	if(tot==0)
		cent=0;
	else
		cent=(double)user/(double)tot;
	lasttime=thistime;
	user1=user2;
	tot1=tot2;
	//cent=cent*MAXTHREAD/NCPU;/*discount hyperthreading. */
	return cent;
}
/**
   Return number of idle CPUs that are available to run jobs. Do not count hyperthread cores.

   @return Number of available CPUs, 0 if the load is too high.
*/

int get_cpu_avail(void){
	int avail=0;
	double load=get_usage_load();
	double cent=get_usage_cpu();
	int nrunning=get_usage_running();
	//info("load=%g, %d%%, nrun=%d, ncpu=%d\n", load, (int)(cent*100), nrunning, NCPU);
	if(load>NCPU+1){/*don't want to put too much load on the machine. */
		return 0;
	}
	avail=(int)round((1.-cent)*NCPU);
	if(avail>NCPU-nrunning){
		avail=NCPU-nrunning;
	}
	if(avail<0) avail=0;
	/*dbg("CPU is %.1f%% Busy. %d running jobs. %d available.\n",cent*100, nrunning, avail); */
	return avail;
}

#if defined(__APPLE__)
#include "process_apple.c"
#elif defined(__linux__)
#include "process_linux.c"
#elif defined(__CYGWIN__)
#include "process_cygwin.c"
#elif defined(__FreeBSD__)||defined(__NetBSD__)
#include "process_bsd.c"
#else
#error("Unknown plateform")
#endif

