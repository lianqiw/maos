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
#include <unistd.h>
#include <poll.h>
#include <errno.h>
#include "common.h"
#include "sim_utils.h"
#include "maos.h"
#include "plot_utils.h"
#include "mvm_client.h"
extern int use_cuda;/*number of GPUs used, set by setup_parms_gpu() (setup.c)*/

//PRINT_MACRO(USE_CUDA)
/**
 * \file maos.c
 *
 * Defines main() and a few utilities. *
*/
/**
   Return maos data pointer by name. Currently the numbers are filled manually. The
   next step is to automatically generate them from maos/types.h

   @param[in] name Variable name such as "simu.gradcl", or "list" to list all available variables.
   @return Reference to the internal variable; do not free. If not found, a static dummy cell whose header lists the
   available variables. NULL if data is not available.
*/
static void* find_var(const char* name){
	struct VAR_MAP{
		const char* name;
		void* var;
	};
	if(!global || !global->simu){
		dbg("Variables are not available\n");
		return NULL;
	}
//recon and powfs are NULL in evlol mode.
#define VAR_GET(STRUCT,FIELD) {#STRUCT "." #FIELD, global->STRUCT?(void*)global->STRUCT->FIELD:NULL}
#define VAR_GET_2(STRUCT,FIELD,NUM) {#STRUCT "[" #NUM "]." #FIELD, global->STRUCT?(void*)global->STRUCT[NUM].FIELD:NULL}
//FIELD of the GROUP struct pointer of STRUCT[NUM], named as STRUCT[NUM].FIELD
#define VAR_GET_3(STRUCT,GROUP,FIELD,NUM) {#STRUCT "[" #NUM "]." #FIELD, (global->STRUCT&&global->STRUCT[NUM].GROUP)?(void*)global->STRUCT[NUM].GROUP->FIELD:NULL}
	struct VAR_MAP simu_map[]={
	//VAR_GET(simu,atm),//skip this, too big
	VAR_GET(simu,wfsopd),
	VAR_GET(simu,ints),
	VAR_GET(simu,gradcl),
	VAR_GET(simu,gradacc),
	VAR_GET(simu,gradlastcl),
	VAR_GET(simu,gradlastol),
	VAR_GET(simu,cn2res),
	VAR_GET(simu,gradoff),
	VAR_GET(simu,gradscale),
	VAR_GET(simu,opdr),
	VAR_GET(simu,cgres),
	VAR_GET(simu,clem),
	VAR_GET(simu,clemp),
	VAR_GET(simu,corrNGSm),
	VAR_GET(simu,cleNGSm),
	VAR_GET(simu,dmpsol),
	VAR_GET(simu,dmcmd),
	VAR_GET(simu,dmreal),
	VAR_GET(simu,dmadd),
	VAR_GET(simu,dmrecon),
	VAR_GET(simu,dmerr),
	VAR_GET(simu,dmerr_store),
	VAR_GET(simu,Merr_lo),
	VAR_GET(simu,Merr_bias),
	VAR_GET(simu,Mngs_hi),
	VAR_GET(simu,fsmerr),
	VAR_GET(simu,fsmreal),
	VAR_GET(simu->save,fsmerrs),
	VAR_GET(simu->save,fsmcmds),
	VAR_GET(simu,LGSfocus),
	VAR_GET(simu,LGSfocusts),
	VAR_GET(simu,zoomint),
	VAR_GET(simu,zoompos),
	VAR_GET(simu,evlopd),
	VAR_GET(simu,resdither),

	{NULL, NULL}//mark the end
	};

	struct VAR_MAP aper_map[]={
	VAR_GET(aper,locs),
	VAR_GET(aper,locs_dm),
	VAR_GET(aper,amp),
	VAR_GET(aper,amp1),
	VAR_GET(aper,mod),
	VAR_GET(aper,mcc),
	VAR_GET(aper,imcc),
	VAR_GET(aper,opdadd),
	VAR_GET(aper,opdbias),
	{NULL, NULL}
	};

	struct VAR_MAP recon_map[]={
	VAR_GET(recon,ht),
	VAR_GET(recon,wt),
	VAR_GET(recon,os),
	VAR_GET(recon,dx),
	VAR_GET(recon,saloc),
	VAR_GET(recon,ploc),
	VAR_GET(recon,pmap),
	VAR_GET(recon,xloc),
	VAR_GET(recon,xmap),
	VAR_GET(recon,xcmap),
	VAR_GET(recon,xmcc),
	VAR_GET(recon,fmap),
	VAR_GET(recon,floc),
	VAR_GET(recon,aloc),
	VAR_GET(recon,amap),
	VAR_GET(recon,acmap),
	VAR_GET(recon,actfloat),
	VAR_GET(recon,actstuck),
	VAR_GET(recon,amod),
	VAR_GET(recon,W0),
	VAR_GET(recon,W1),
	VAR_GET(recon,L2),
	VAR_GET(recon,GP),
	VAR_GET(recon,HXW),
	VAR_GET(recon,HXWtomo),
	VAR_GET(recon,GX),
	VAR_GET(recon,GXtomo),
	VAR_GET(recon,GXlo),
	VAR_GET(recon,GXL),
	VAR_GET(recon,GA),
	VAR_GET(recon,GAlo),
	VAR_GET(recon,GAhi),
	VAR_GET(recon,HA_ncpa),
	{NULL, NULL}
	};
	struct VAR_MAP powfs_map[]={
	VAR_GET_2(powfs,saloc,0),
	VAR_GET_3(powfs,lenslet,pts,0),
	VAR_GET_2(powfs,saa,0),
	VAR_GET_2(powfs,loc,0),
	VAR_GET_2(powfs,amp,0),
	VAR_GET_3(powfs,lgs,srot,0),
	VAR_GET_3(powfs,lgs,srsa,0),

	VAR_GET_2(powfs,neasim,0),
	VAR_GET_2(powfs,opdadd,0),
	{NULL,NULL}
	};
	struct MAP_MAP{
		const char* name;
		struct VAR_MAP* map;
	};
#define MAP_ALL(NAME) {#NAME "_", NAME ## _map}
	struct MAP_MAP map_map[]={
	MAP_ALL(simu),
	MAP_ALL(aper),
	MAP_ALL(recon),
	MAP_ALL(powfs),
	{NULL, NULL}
	};
	if(!global){
		warning("global is NULL\n");
		return NULL;
	}
	int j0=global->simu?0:1;
	if(name && strcmp(name, "list")){
		for(int j=j0; map_map[j].name; j++){
			const char* div=strchr(name, '.');
			if(!div) continue;
			const char* div2=strchr(name, '[');
			if(div2&&div2<div){
				div=div2;
			}
			if(!strncmp(map_map[j].name, name, div-name)){//first find the correct map
				struct VAR_MAP* var_map=map_map[j].map;
				for(int i=0; var_map[i].name; i++){
					if(!strcmp(var_map[i].name, name)){//then find the correct variable
						dbg("%s is found at %p\n", name, var_map[i].var);
						return var_map[i].var;
					}
				}
			}
		}
	}
	warning("%s not found.\n", name);
	static cell* dummy=NULL;
	if(!dummy){
		dummy=cellnew(0,0);
		const char* msg0="Available variables are:\n";
		long count=strlen(msg0);
		for(int j=j0; map_map[j].name; j++){
			struct VAR_MAP* var_map=map_map[j].map;
			for(int i=0; var_map[i].name; i++){
				count+=strlen(var_map[i].name)+1;
			}
		}
		dummy->keywords=mycalloc(count+1, char);
		strcat(dummy->keywords, msg0);
		for(int j=0; map_map[j].name; j++){
			struct VAR_MAP* var_map=map_map[j].map;
			for(int i=0; var_map[i].name; i++){
				strcat(dummy->keywords, var_map[i].name);
				strcat(dummy->keywords, "\n");
			}
		}
	}
	dbg("return dummy cell with header %s for %s\n", dummy->keywords, name);
	return dummy;

}
/**
   Listen to requests coming from other client.

   @param[in] psock Socket (cast to pointer) connected to the client. It is closed when the client disconnects.
   @return NULL.
*/
static void* maos_var(void* psock){
	thread_block_signal();
	int cmd[2];
	int sock=(int)(long)psock;
	socket_recv_timeout(sock, 0);//make sure it blocks when no data is readable
	dbg("started\n");
	while(!streadintarr(sock, cmd, 2)){
		dbg("cmd=%d, %d\n", cmd[0], cmd[1]);
		switch(cmd[0]){
		case MAOS_VAR:
		{
			if(cmd[1]==1||cmd[1]==2){//get or put
				char* name=NULL;
				streadstr(sock, &name);
				cell* var=(cell*)find_var(name);
				dbg("request[%d] %s %p\n", cmd[1], name, var);
				{
					if(cmd[1]==1){//client to get
						writesock(var, sock);
						stwriteint(sock, M_EOD);
					} else if(cmd[1]==2){//client to put
						cell* newdata=readsock(sock);
						if(var){
							dcelladd(&var, 0, newdata, 1);
						}else{
							warning("%s not found, ignore put.\n", name);
						}
						cellfree(newdata);
					} else{
						warning("unknown operation %d\n", cmd[1]);
					}
				}
				free(name);
			}
		}
		break;
		case MAOS_PAUSE:
		{
			if(global&&global->simu){
				if(global->simu->pause){//already paused
					extern int sim_pipe[2];
					if(sim_pipe[1]>0){
						char key=cmd[1]?'a':'c';
						if(write(sim_pipe[1], &key, 1)!=1){
							warning("write to sim_pipe[1]=%d failed\n", sim_pipe[1]);
						}
					}
				}
				global->simu->pause=cmd[1];
				dbg("set simu->pause=%d\n", cmd[1]);
			}
		}
		break;
		}//switch
	}//while
	dbg("client closed\n");
	close(sock);
	return NULL;
}

/**
   Data shared with maos_listener().
*/
typedef struct{
	int sock;  /**<Socket to the scheduler, given to maos_listener() (which sets it to -1 when it takes it).*/
	int defer; /**<1 during the simulation, whose loops check signal_caught: a termination signal stops it after the step.*/
}maos_listen_t;
/**
   Handle a command from the scheduler.

   @param[in] sock Socket connected to the scheduler.
   @return 0 to keep listening, -1 if the connection is closed.
*/
static int maos_command(int sock){
	int cmd[2];
	if(streadintarr(sock, cmd, 2)){
		return -1;
	}
	switch(cmd[0]){
	case -1://requested to close connection.
	{
		dbg_time("Received scheduler close request\n");
		close(sock);
		return -1;
	}
	break;
	case MAOS_DRAW://Starting draw to received fd.
	{
		int fd;
		if(streadfd(sock, &fd)){
			warning("unable to read fd from %d\n", sock);
			break;
		} else{
			info("got fd=%d for plotting.\n", fd);
		}
		draw_add(fd);
		if(global){
			parms_t* parms=(parms_t*)global->parms;//cast away constness
			if(!parms->plot.setup) parms->plot.setup=1;
			if(!parms->plot.run) parms->plot.run=1;
			if(global->setupdone){//setup is already finished. request plot setup.
				plot_setup(global->parms, global->powfs, global->aper, global->recon);
			}
		}
	}break;
	case MAOS_VAR:
	{
		int fd;
		if(streadfd(sock, &fd)){
			warning_time("unable to read fd from %d\n", sock);
			break;
		} else{
			dbg("got fd=%d\n", fd);
		}
		thread_new(maos_var, (void*)(long)fd);

	}break;

	default:
		warning_time("Unknown cmd %d. \n", cmd[0]);
		break;
	}
	return 0;
}
/**
   Handle the termination signals (SIGINT, SIGTERM, SIGQUIT), which the other
   threads block, and the commands from the scheduler once connected. During
   the simulation, the first signal stops it after the current step (the loops
   check signal_caught) and the second quits at once; otherwise it quits at
   once. In this thread, the cleanup does not run inside a signal handler.

   @param[in] data maos_listen_t.
   @return NULL.
*/
static void* maos_listener(void* data){
	maos_listen_t* ls=(maos_listen_t*)data;
	thread_block_signal();
	const int sigfd=signal_quit_fd();//unblocks the termination signals in this thread
	int sock=-1;
	while(1){
		if(sock==-1&&(sock=__atomic_exchange_n(&ls->sock, -1, __ATOMIC_ACQ_REL))!=-1){
			socket_recv_timeout(sock, 0);//make sure it blocks when no data is readable
		}
		struct pollfd fds[2]={{sigfd, POLLIN, 0}, {sock, POLLIN, 0}};
		if(poll(fds, sock!=-1?2:1, -1)<0){
			if(errno==EINTR) continue;
			warning("poll failed: %s\n", strerror(errno));
			break;
		}
		if(fds[0].revents&POLLIN){
			int pid=0;
			const int sig=signal_quit_read(&pid);
			if(sig>0){//0: woken up by signal_quit_wake() for the socket
				if(__atomic_load_n(&ls->defer, __ATOMIC_ACQUIRE)&&!signal_caught){
					info2("\n%s (%d) received: the simulation stops after this step. Again to quit at once.\n", strsignal(sig), sig);
					__atomic_store_n(&signal_caught, sig, __ATOMIC_RELEASE);
				}else{
					signal_quit(sig, pid);//cleans up and quits
				}
			}
		}
		if(sock!=-1&&fds[1].revents){
			if(maos_command(sock)){
				sock=-1;//stop listening to the scheduler
			}
		}
	}
	return NULL;
}

/**
   Rename the log files when simulation exits or when signal is caught.

   @param[in] sig Signal number caught, or 0 for normal exit.
*/
void maos_final(int sig){
	draw_final(1);
	scheduler_finish(signal_caught);
	if(disable_save) return;
	rename_log(sig, "maos");
	if(global&&global->parms&&global->parms->fdlock){
		const parms_t* parms=global->parms;
		remove_lock(parms->fdlock, parms->fnlock, P(parms->sim.seeds), PN(parms->sim.seeds), -1, sig==0);
	}
}
/**
   Handles signals.

   @param[in] sig Signal number caught.
   @return 0.
*/
int maos_signal_handler(int sig){
	info2("maos_signal_handler: %s (%d)\n", strsignal(sig), sig);
	maos_final(sig);/*handles signal */
	if(global&&global->parms&&global->parms->sim.mvmport){
		mvm_client_close();
	}
	scheduler_finish(sig);
	return 0;
}

/**
   This is the standard entrance routine to the program.  It first calls
   setup_parms() to setup the simulation parameters and check for possible
   errors. It then waits for starting signal from the scheduler if in batch
   mode. Finally it hands the control to maos() to start the actual simulation.

   Call maos with overriding *.conf files or embed the overriding parameters in
   the command line to override the default parameters, e.g.

   <p><code>maos base.conf save.setup=1 'powfs.phystep=[0 100 100]'</code><p>

   Parameters given as key=value in the command line override those in .conf
   files given in the command line, which override the master .conf, regardless
   of the order. Within each of them, a later value overrides an earlier one. The
   configure file default.conf will be loaded as the master .conf unless a -c
   switch is used with another .conf file. For scao simulations, call maos with
   -c switch and the right base .conf file.

   <p><code>maos -c scao_ngs.conf override.conf</code><p>

   for scao NGS simulations

   <p><code>maos -c scao_lgs.conf override.conf</code><p>

   for scao LGS simulations.  With -c switch, default.conf will not be read,
   instead scao_ngs.conf or scao_lgs.conf are read as the master config file.
   A complete .conf file given first on the command line, without -c, is also
   read as the master config file (see readcfg_cmd_main()).
   Do not specify any parameter that are not understood by the code, otherwise
   maos will complain and exit to prevent accidental mistakes.

   Generally you link the maos executable into a folder that is in your PATH
   evironment or into the folder where you run simulations.

   Other optional parameters:
   \verbatim
   -d          do detach from console and not exit when logged out
   -n 4        launch 4 threads.
   -f          To disable job scheduler and force proceed
   sim.seeds=[2 4]  set seeds to [2 4]
   \endverbatim
   In detached mode, drawing is automatically disabled.
   \callgraph

   @param[in] argc Number of command line arguments.
   @param[in] argv Command line arguments.
   @return signal_caught: 0 for normal exit, otherwise the signal number caught.
*/
int main(int argc, const char* argv[]){
	signal_quit_block();//before any thread is created: the termination signals are handled by maos_listener()
	arg_t* arg=parse_args(argc, argv);/*does chdir */
	if(arg->detach){
		daemonize();
	} else{
		redirect();
	}
	register_signal_handler(maos_signal_handler);
	maos_listen_t listener={-1, 0};
	pthread_t plistener=thread_new(maos_listener, &listener);
	/*Launch the scheduler if it is not running and report about our process */
	int ngpu;
#if USE_CUDA
	if(arg->gpus){//-g: the distinct GPUs after the last negative entry, which disables the earlier ones
		int i0=0;
		for(int ig=0; ig<arg->ngpu; ig++){
			if(arg->gpus[ig]<0) i0=ig+1;
		}
		ngpu=0;
		for(int ig=i0; ig<arg->ngpu; ig++){
			int dup=0;
			for(int jg=i0; jg<ig; jg++){
				if(arg->gpus[jg]==arg->gpus[ig]) dup=1;
			}
			if(!dup) ngpu++;
		}
	}else{
		ngpu=arg->ngpu;
		if(!ngpu) ngpu=0xFFFFFF;//default is use as many GPU as possible.
		else if(ngpu<0) ngpu=0;//no gpu is used.
	}
#else
	ngpu=0;
#endif
	if(!getenv("MAOS_DIRECT_LAUNCH")){
		scheduler_report_path(arg->execmd);
	}
	info2("%s\n", arg->execmd);
	if(arg->dirout) info2("Output folder is '%s'.\n", arg->dirout);
	print_version();
	/*setting up parameters before asking scheduler to check for any errors. */
	parms_t* parms=setup_parms(arg->confmain, arg->confcmd, arg->over);

	if(parms->sim.nseed>0){
		
		scheduler_start(NTHREAD, ngpu, !arg->force);
		//maos_listener() also waits for the scheduler commands.
		__atomic_store_n(&listener.sock, scheduler_listen(), __ATOMIC_RELEASE);
		signal_quit_wake();
		setup_parms_gpu(parms, arg->gpus, arg->ngpu);//only do this after start running
		if(use_cuda!=ngpu){//the GPUs actually used: frees the rest in the scheduler
			scheduler_update_resource(NTHREAD, use_cuda);
		}
		/*Output the parameters after the checks and adjustments in
		  setup_parms() and setup_parms_gpu(), which can differ from the input
		  in the .conf files.*/
		if(!disable_save){
			char fn[PATH_MAX];
			snprintf(fn, PATH_MAX, "maos_%s_%ld.yaml", HOST, (long)getpid());
			parms_yaml(parms, "%s", fn);
			mysymlink(fn, "maos_recent.yaml");
		}
		extern real tk_setup; tk_setup=myclockd();
		/* do not use prallel single in maos(). It causes blas to run single threaded
		 * during preparation. Selective enable parallel for certain setup functions
		 * that doesn't use blas*/
		if(parms->sim.end>=0){//sim.end<0: only process the parameters (maos_done.yaml)
			info2("\n*** Preparation started at %s in %s. ***\n\n", myasctime(0), HOST);
			THREAD_POOL_INIT(NTHREAD);
			maos_setup(parms);
			parms->save.setup=0; //setup is finished. do not save if calling again.
		}
		if(parms->sim.end>parms->sim.start){
			/*if(!disable_save){
				remove("maos");
				mylink(BUILDDIR "/bin/maos", "maos");//save maos for futher reproduciability.
			}*/
			info2("\n*** Simulation started at %s in %s. ***\n\n", myasctime(0), HOST);
			__atomic_store_n(&listener.defer, 1, __ATOMIC_RELEASE);
OMPTASK_SINGLE
			maos_sim();
			__atomic_store_n(&listener.defer, 0, __ATOMIC_RELEASE);
		}
	}
	maos_reset();
	free_parms(parms);
	info2("\n*** Simulation %s at %s in %s. ***\n\n", signal_caught?"Terminated":"Finished",myasctime(0), HOST);
	free_arg(&arg);
	if(plistener) pthread_cancel(plistener);
	maos_final(signal_caught);
	return signal_caught;
}
