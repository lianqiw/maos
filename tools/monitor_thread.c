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
/*
  All routines in this thread runs in a separate threads from the main thread.
  In order to call any gdk/gtk routines, it calls to go through
  g_idle_add. The thread is waits for select() results.

  All functions here except listen_host() are declared static to avoid calling
  from other threads to avoid corruptiong the data structures. Interaction to
  this thread is via sock_main.

*/

#include <errno.h>
#include <sys/socket.h>
#include <unistd.h>
#include "../sys/sys.h"
#include "monitor.h"
//the following are only by the thread running listen_host() to avoid race condition
static proc_t** pproc;
static int* nproc;
static int* npending;
/**socket of each host*/
static int* hsock;
/**newly established sock.*/
static int* hsock_new;
/**last time having signal from each host.*/
static time_t* htime;
/**scheduler_version of each host (MON_VERSION). 0 if unknown (older than 55).*/
static int* hversion;
/**last time notification for this server.*/
static time_t* hnotify;
extern int sock_main[2];
static fd_set active_fd_set;
//int pipe_addhost[2]={0,0};
extern double* usage_cpu;
//extern double *usage_mem, *usage_mem2;
/*
static proc_t *proc_add(int id,int pid){
	proc_t *iproc;
	if((iproc=proc_get(id,pid))) return iproc;
	iproc=mycalloc(1,proc_t);
	iproc->iseed_old=-1;
	iproc->pid=pid;
	iproc->hid=id;
	iproc->next=pproc[id];
	pproc[id]=iproc;
	nproc[id]++;
	g_idle_add((GSourceFunc)update_title, GINT_TO_POINTER(id|nproc[id]<<8));
	return iproc;
}
*/
/**
   Send an email with the formatted message to mailto using sendmail. Does
   nothing if mailto is not set. The message should start with the Subject:
   header.

   @param[in] format printf style format of the message.
*/
CHECK_ARG(1)
static void sendmail(const char*format,...){
	format2fn;
	if(mailto && fn){
		info_time("Sending mail to %s\n", mailto);
		char cmd[1024];
		snprintf(cmd, sizeof(cmd), "sendmail -t %s", mailto);
		FILE* p=popen(cmd, "w");
		if(p){
			fprintf(p, "To:%s\n%s\n", mailto, fn);
			pclose(p);
		}else{
			warning_time("sendmail failed for message (%s)\n", fn);
		}
	}

}
/**
   Schedule update_title() in the GUI thread with the number of jobs and pending
   jobs of host id. Does nothing in headless mode.

   @param[in] id Host index.
*/
static void delayed_update_title(int id){
	if(!headless) g_idle_add((GSourceFunc)update_title, GSIZE_TO_POINTER(((size_t)id|nproc[id]<<8|npending[id]<<20)));
}
/**
   Find the job pid of host id, creating a new entry if not found.

   @param[in] id Host index. Exits if invalid.
   @param[in] pid Process ID of the job.
   @return The job entry. Owned by the host list; do not free.
*/
static proc_t* proc_get(int id, int pid){
	proc_t* iproc;
	if(id<0||id>=nhost){
		error("id=%d is invalid\n", id);
	}
	for(iproc=pproc[id]; iproc; iproc=iproc->next){
		if(iproc->pid==pid){
			break;
		}
	}
	if(!iproc){
		//info("%s: %d is not found\n", hosts[id], pid);
		iproc=mycalloc(1, proc_t);
		//iproc->iseed_old=-1;
		iproc->pid=pid;
		iproc->hid=id;
		iproc->next=pproc[id];
		pproc[id]=iproc;
		nproc[id]++;
		delayed_update_title(id);
	}
	return iproc;
}


/**
   Remove the GUI row of a job and free it. Called through g_idle_add() so that it
   runs in the GUI thread after the refresh() calls queued earlier for this job,
   which use the job entry.

   @param[in] p The job entry. Freed.
   @return 0 so that it runs only once.
*/
static gboolean proc_free_idle(proc_t* p){
	remove_entry(p->row);
	free(p->path);
	free(p);
	return 0;
}
/**
   Free a string in the GUI thread. Called through g_idle_add().

   @param[in] p The string. Freed.
   @return 0 so that it runs only once.
*/
static gboolean free_idle(char* p){
	free(p);
	return 0;
}
/**
   Free a job entry that is already removed from the list. In GUI mode, the GUI
   thread may still use it, so it is freed in the GUI thread.

   @param[in] p The job entry. Freed.
*/
static void proc_free(proc_t* p){
	if(headless){
		free(p->path);
		free(p);
	}else{
		g_idle_add((GSourceFunc)proc_free_idle, p);
	}
}
/**
   Remove all job entries of host id and schedule the removal of their GUI rows.

   @param[in] id Host index.
*/
static void proc_remove_all(int id){
	proc_t* iproc, * jproc=NULL;
	for(iproc=pproc[id]; iproc; iproc=jproc){
		jproc=iproc->next;
		proc_free(iproc);
	}
	nproc[id]=0;
	pproc[id]=NULL;
	delayed_update_title(id);
}

/**
   Remove the job entry pid of host id and schedule the removal of its GUI row.

   @param[in] id Host index.
   @param[in] pid Process ID of the job.
*/
static void proc_remove(int id, int pid){
	proc_t* iproc, * jproc=NULL;
	for(iproc=pproc[id]; iproc; jproc=iproc, iproc=iproc->next){
		if(iproc->pid==pid){
			if(jproc){
				jproc->next=iproc->next;
			} else{
				pproc[id]=iproc->next;
			}
			nproc[id]--;
			
			if(!headless) {
				delayed_update_title(id);
			}
			proc_free(iproc);
			break;
		}
	}
}

/**
   Find the host that is connected with socket sock.

   @param[in] sock The socket.
   @return The host index, or -1 if not found.
*/
static int host_from_sock(int sock){
	if(sock<0) return -1;
	for(int ihost=0; ihost<nhost; ihost++){
		if(hsock[ihost]==sock){
			return ihost;
		}
	}
	return -1;
}

/**
   Record the host after connection is established

   @param[in] ihost Host index.
   @param[in] sock The connected socket. Only the job list is cleared if negative.
*/
static void host_added(int ihost, int sock){
	htime[ihost]=myclocki();
	hversion[ihost]=0;//until MON_VERSION is received
	proc_remove_all(ihost);/*remove all entries. */
	if(sock>-1){
		hsock[ihost]=sock;
		socket_recv_timeout(sock, 60); //when use select, enable read timeout to avoid hang
		FD_SET(sock, &active_fd_set);
		if(!headless) g_idle_add(host_up, GINT_TO_POINTER(ihost));
		info_time("connected to %s at port %d\n", hosts[ihost], sock);
	}
}

/**
   remove the host upon disconnection

   @param[in] sock The socket to close.
   @param[in] notify Send an email notification (at most once per day per host) if nonzero.
*/
static void host_removed(int sock, int notify){
	if(sock>-1){
		shutdown(sock, SHUT_WR);
		close(sock);
		FD_CLR(sock, &active_fd_set);
	}
	int ihost=host_from_sock(sock);
	if(ihost!=-1 && hsock[ihost]!=-1){
		hsock[ihost]=-1;
		if(!headless) g_idle_add(host_down, GINT_TO_POINTER(ihost));
		warning_time("Disconnected from %s\n", hosts[ihost]);
		if(notify){
			time_t now=myclocki();
			if(hnotify[ihost]+86400<now){
				hnotify[ihost]=now;
				sendmail("Subject:monitor on disconnected from %s\n\nAt %s on %s\n",
					 hosts[ihost], myasctime(0), HOST);
			}
		}
	}
}
/** 
	connect to scheduler(host). It runs in a new thread launched by the thread running listen_host().

   @param[in] phost Host index, as GINT_TO_POINTER().
   @return The newly connected socket (hsock_new[ihost]) as GINT_TO_POINTER(), or -1 if not connected.
*/
void* add_host_thread(void* phost){
	int ihost=GPOINTER_TO_INT(phost);
	if(ihost<0 || ihost>=nhost){
		warning_time("Invalid ihost=%d\n", ihost);
		return GINT_TO_POINTER(-1);
	}else if(hsock[ihost]>-1 || hsock_new[ihost]>-1){
		warning_time("host %d is already connected\n", ihost);
	}else if(hsock[ihost]==-1){
		dbg_time("trying %s\n", hosts[ihost]);
		hsock[ihost]--;//make it -2 so no concurrent access.
		int sock=scheduler_connect(hosts[ihost]);
		dbg_time("connected %s at port %d\n", hosts[ihost], sock);
		if(sock>-1){
			int cmd[2];
			cmd[0]=CMD_MONITOR;
			cmd[1]=1 | plot_enabled<<1 | INT_MIN;
			if(stwriteintarr(sock, cmd, 2)){//write failed.
				warning_time("Failed to write to scheduler at %s\n", hosts[ihost]);
				close(sock);
				sock=-1;
			} else{
				//we set hsock_new instead of hsock so that the main thread can take action
				hsock_new[ihost]=sock;
				g_idle_add(host_added_wrap, NULL);//trigger respond
			}
		}
		if(sock<0){
			info_time("Cannot reach %s\n", hosts[ihost]);
			hsock[ihost]=-1;
		}
	}else{
		dbg_time("hsock[%d]=%d, no action.\n", ihost, hsock[ihost]);
	}
	return GINT_TO_POINTER(hsock_new[ihost]);
}

/**
   Test whether job p matches the category flag.

   @param[in] p The job.
   @param[in] flag -1: finished, -2: skipped (finished with frac==0), -3: crashed or killed, -4: not running or pending.
   @return 1 if the job matches, 0 otherwise.
*/
static int test_jobs(proc_t *p, int flag){
	int status=p->status.info;
	switch(flag){
	case -1://finished
		return status==S_FINISH;
		break;
	case -2://skipped
		return status==S_FINISH&&p->frac==0;
		break;
	case -3://crashed
		return status==S_CRASH||status==S_KILLED||status==S_TOKILL;
		break;
	case -4://all that is not running or pending
		return status==S_FINISH||status==S_CRASH||status==S_KILLED||status==S_TOKILL;
		break;
	default:
		return 0;
	}
}
/**
   Save the command lines of all jobs of each host to
   HOME/maos_HOST_TIME.done (finished jobs) and HOME/maos_HOST_TIME.wait (other
   jobs), with a cd command whenever the folder changes.
*/
static void save_all_jobs(){
	char* tm=strtime_pid();
	for(int ihost=0; ihost<nhost; ihost++){
		if(!pproc[ihost]) continue;
		char fn[PATH_MAX];
		const char* host=hosts[ihost];
		FILE* fp[2];
		snprintf(fn, PATH_MAX, "%s/maos_%s_%s.done", HOME, host, tm);
		fp[0]=fopen(fn, "w");
		snprintf(fn, PATH_MAX, "%s/maos_%s_%s.wait", HOME, host, tm);
		fp[1]=fopen(fn, "w");
		if(!fp[0]||!fp[1]){
			warning_time("Unable to open %s for saving jobs\n", fn);
			if(fp[0]) fclose(fp[0]);
			if(fp[1]) fclose(fp[1]);
			continue;
		}

		char* lastpath[2]={NULL,NULL};
		for(proc_t* iproc=pproc[ihost]; iproc; iproc=iproc->next){
			char* spath=iproc->path;
			if(!spath) continue;//path not yet received
			char* pos=NULL;
			int id;
			pos=strstr(spath, "/maos ");
			if(!pos){
				pos=strstr(spath, "/skyc ");
			}
			if(iproc->status.info>10){
				id=0;
			} else{
				id=1;
			}
			if(pos){//do not modify spath, which the GUI thread may be reading
				char *dir=strndup(spath, pos-spath);
				if(!lastpath[id]||strcmp(lastpath[id], dir)){//a different folder.
					free(lastpath[id]); lastpath[id]=dir;
					fprintf(fp[id], "cd %s\n", dir);
				}else{
					free(dir);
				}
				fprintf(fp[id], "%s\n", pos+1);
			} else{
				fprintf(fp[id], "%s\n", spath);
			}
		}
		fclose(fp[0]);
		fclose(fp[1]);
		free(lastpath[0]);
		free(lastpath[1]);
	}
	free(tm);
}
static int scheduler_cmd(int ihost, int pid, int command);
//called by listen_host to respond to scheduler
const char *status_msg[]={
	"",
	"running",
	"waiting",
	"started",
	"queued",
	"","","","","","",
	"finished",//11
	"crashed",//12
	"to be killed",//13
	"removed",	"killed",//15
	};
/**
   Handle a message received on sock, which is either from a scheduler or from
   the monitor main thread (via sock_main).

   @param[in] sock The socket with data available.
   @return 0 on success, -1 on error (connection closed with notification), -2 to quit, -3 on shutdown request from the server (connection closed without notification).
*/
static int respond(int sock){
	int ihost=host_from_sock(sock);
	int cmd[3];
	//read fixed length header info.
	if(streadintarr(sock, cmd, 3)){
		info_time("failed to read from %d %s: %s (%d) \n", sock, ihost>0?hosts[ihost]:"Unknown", strerror(errno), errno);
		return -1;//failed
	}else{
		dbg2_time("got %d from %d %s\n", cmd[0], sock, ihost>0?hosts[ihost]:"Unknown");
	}
	if(ihost>=0){
		htime[ihost]=myclocki();
	}
	int pid=cmd[2];
	switch(cmd[0]){
	case -1:{//server request shutdown
		info_time("Received shutdown request\n");
		return -3;
	}
		break;
	case MON_CMD://called by monitor main thread. pid is process id. >0
	{
		int command;
		streadint(sock, &command);
		//info_time("received command %d for relaying to scheduler\n", command);
		int ans=scheduler_cmd(cmd[1], cmd[2], command);
		//stwriteint(sock, ans);
		(void)ans;
	}
	break;
	case MON_DRAWDAEMON://called by scheduler to open drawdaemon. pid is 0 or negative
	{
		info_time("Received drawdaemon request\n");
		scheduler_cmd(ihost, pid, CMD_DRAWSER);
	}
	break;
	case MON_STATUS://called by scheduler to pass maos status
	{
		if(ihost<0){
			info_time("Host not found\n");
			return -1;
		}
		proc_t* iproc=proc_get(ihost, pid);
		iproc->tlast=myclocki();
		/*if(!iproc){
		iproc=proc_add(ihost,pid);
		}*/
		int old_info=iproc->oldinfo=iproc->status.info;
		if(stread(sock, &iproc->status, sizeof(status_t))){
			info_time("respond: read status failed\n");
			return -1;
		}
		/*if(!iproc->timstart){//only set once
			iproc->timstart=iproc->status.timstart?iproc->status.timstart:myclocki();
		}
		if(iproc->status.timlast){
			iproc->timlast=iproc->status.timlast;
		}*/
		if(old_info==S_TOKILL && iproc->status.info==S_RUNNING){
			iproc->status.info=S_TOKILL;//pending kill.
		}
		//old_info==0: not update received yet.
		if(iproc->status.info==S_REMOVE){
			proc_remove(ihost, pid);
		} else{
			if(cmd[1]!=ihost&&cmd[1]!=cmd[2]){
				/*pidnew is different from pid to indicate transition from
				queued to run or vice versa. There may be a race condition if
				new status from pid is sent before the transition.*/
				proc_t *p2=proc_get(ihost, cmd[1]);
				if(p2){//race condition happens, remove the newly created entry.
					if(p2->path&&!iproc->path){
						__atomic_store_n(&iproc->path, p2->path, __ATOMIC_RELEASE);
						p2->path=NULL;
					}
					proc_remove(ihost, cmd[1]);
				}
				iproc->pid=cmd[1];
			}
			//Alert when job crashed during running.
			if(old_info && old_info!=iproc->status.info
				&& iproc->status.info==S_CRASH
				&& (iproc->status.isim>0 || iproc->status.iseed>0)){
				sendmail("Subject: Job %d crashed on %s\n\nOn %s\n\nPath is %s\n",
					iproc->pid, hosts[iproc->hid], myasctime(0), iproc->path);
			}
			if(!headless) g_idle_add((GSourceFunc)refresh, iproc);
		}
		if(old_info&&old_info!=iproc->status.info &&
			iproc->status.info>0 && iproc->status.info<(int)(sizeof(status_msg)/sizeof(status_msg[0]))){
			info_time("Job %d on host %s is %s.\n", iproc->pid, hosts[ihost], status_msg[iproc->status.info]);
		}
	}
	break;
	case MON_PATH://called by scheduler to pass maos path
	{
		if(ihost<0){
			warning_time("Host not found\n");
			return -1;
		}
		proc_t* iproc=proc_get(ihost, pid);
		/*if(!iproc){
		iproc=proc_add(ihost,pid);
		}*/
		char* path=NULL;
		if(streadstr(sock, &path)){
			warning_time("respond: read path failed\n");
			return -1;
		}
		char* tmp=NULL;
		while(path&&(tmp=strchr(path, '\n'))){
			tmp[0]=' ';
		}
		char* old=__atomic_exchange_n(&iproc->path, path, __ATOMIC_ACQ_REL);
		if(old){//the GUI thread may be using the old path. free it there.
			if(headless){
				free(old);
			}else{
				g_idle_add((GSourceFunc)free_idle, old);
			}
		}
	}
	break;
	case MON_CLEARJOB://called by monitor to clear all jobs unless pid is specified
	{
		ihost=cmd[1];
		int flag=cmd[2];
		for(proc_t* iproc=pproc[ihost]; iproc; iproc=iproc->next){
			if((flag < 0 && test_jobs(iproc, flag)) || iproc->pid==flag){
				if(scheduler_cmd(ihost, iproc->pid, CMD_REMOVE)){
					warning_time("Clear job %d on host %d failed.\n", iproc->pid, ihost);
				}/*else{
					info_time("Clear job %d on host %d ok.\n", iproc->pid, ihost);
				}*/
			}
		}
	}
	break;
	case MON_KILLJOB://called by monitor to kill all jobs unless pid is specified
	{
		ihost=cmd[1];
		for(proc_t* iproc=pproc[ihost]; iproc; iproc=iproc->next){
			if(iproc->status.info<11&&(!pid||pid==iproc->pid)){
				if(scheduler_cmd(ihost, iproc->pid, CMD_KILL)){
					warning_time("Kill job %d on host %d failed.\n", iproc->pid, ihost);
				}/*else{
					info_time("Kill job %d on host %d ok.\n", iproc->pid, ihost);
				}*/
			}
		}
	}
	break;
	case MON_SAVEJOB: //called by monitor to save all jobs
	{
		save_all_jobs();
	}
	break;
	case MON_VERSION://send by scheduler when the monitor connects (scheduler_version 55 or later), or as a dummy message
		if(ihost>=0){
			hversion[ihost]=cmd[1];
		}
		break;
	case MON_LOAD:
	{
		if(ihost<0){
			info_time("Host not found\n");
			return -1;
		}
		usage_cpu[ihost]=(double)(pid>>16)/100.;
		//usage_mem[ihost]=(double)(pid & 0xFFFF)/100.;
		usage_cpu[ihost]=MAX(MIN(1, usage_cpu[ihost]), 0);
		//usage_mem[ihost]=MAX(MIN(1,usage_mem[ihost]),0);
		if(!headless) g_idle_add((GSourceFunc)update_progress, GINT_TO_POINTER(ihost));
	}
	break;
	case MON_ADDHOST:
		if(cmd[1]>-1&&cmd[1]<nhost){
			thread_new(add_host_thread, GINT_TO_POINTER(cmd[1]));
		} else if(cmd[1]==-2){//quit
			info_time("respond: quit\n");
			return -2;
		}
		break;
	default:
		warning_time("Invalid cmd %d\n", cmd[0]);
		return -1;
	}
	return 0;
}
/**
   listen_host() live in a dedicated thread, it has the following resposibilities:
   1) listening commands from the main thread to initiate connection to servers
   2) listening to connected servers for maos status event and update the display
   3) monitor connected servers for activity. Disable pages when server is disconnected.

   write to sock_main[1] will be caught by select in listen_host(). This wakes it up.

   @param[in] pmsock Socket to the monitor main thread, as GINT_TO_POINTER().
   @return NULL.
*/
void* listen_host(void* pmsock){
	int msock=GPOINTER_TO_INT(pmsock);
	pproc=mycalloc(nhost+1, proc_t*);
	nproc=mycalloc(nhost+1, int);//total number of procs per host
	npending=mycalloc(nhost+1, int);//pending procs per host
	hsock=mycalloc(nhost+1, int);
	hsock_new=mycalloc(nhost+1, int);
	for(int i=0; i<=nhost; i++){
		hsock[i]=-1;
		hsock_new[i]=-1;
	}
	htime=mycalloc(nhost, time_t);
	hversion=mycalloc(nhost, int);
	hnotify=mycalloc(nhost, time_t);
	FD_ZERO(&active_fd_set);
	FD_SET(msock, &active_fd_set);//listen to monitor itself
	socket_recv_timeout(msock, 60); //when use select, enable read timeout to avoid hang
	int keep_listen=1;
	while(keep_listen){
		fd_set read_fd_set=active_fd_set;
		struct timeval timeout={20,0};
		if(select(FD_SETSIZE, &read_fd_set, NULL, NULL, &timeout)<0){
			perror("select");
			continue;
		}
		for(int i=0; i<FD_SETSIZE; i++){
			if(FD_ISSET(i, &read_fd_set)){
				int res;
				if((res=respond(i))<0){
					warning_time("respond returned -1\n");
					host_removed(i, res==-1?1:0);
				}
				if(res==-2){//quit
					keep_listen=0;
					break;
				}
			}
		}
		time_t ntime=myclocki();
		for(int ihost=0; ihost<nhost; ihost++){
			if(hsock_new[ihost]>-1){//newly established connection
				host_added(ihost, hsock_new[ihost]);
				hsock_new[ihost]=-1;
			}
			if(htime[ihost]){//only handle hosts that are ever connected
				if(hsock[ihost]<0){//disconnected, trying to reconnect
					if(hsock[ihost]==-1 && ntime>htime[ihost]+60){//try every 600 seconds
						htime[ihost]=ntime;
						thread_new(add_host_thread, GINT_TO_POINTER(ihost));//do not use _add_host_wrap. It will deadlock.
					}
				} else if(htime[ihost]>0&&ntime>htime[ihost]+60){//no activity for 60 seconds. check host connection
					info_time("no respond. probing server %s.\n", hosts[ihost]);
					scheduler_cmd(ihost, 0, CMD_PROBE);
					htime[ihost]=-ntime;
				} else if(htime[ihost]<0&&ntime>-htime[ihost]+60){//probed, but not response within another 60 seconds
					info_time("no respond. disconnect server %s.\n", hosts[ihost]);
					host_removed(hsock[ihost], 1);
				}
			}
			//check for jobs that may have hung
			int npending_new=0;
			for(proc_t* iproc=pproc[ihost]; iproc; iproc=iproc->next){
				if(iproc->status.info<10){
					npending_new++;
				}
				if(iproc->status.info==S_RUNNING&&iproc->tlast+600<ntime){
					iproc->status.info=S_WAIT;
					iproc->status.tot=(ntime-iproc->tlast)/iproc->status.scale;
					info_time("proc %d in %s is not updating in %lu seconds.\n", iproc->pid, hosts[ihost], ntime-iproc->tlast);
					if(!headless) g_idle_add((GSourceFunc)refresh, iproc);
				}
			}
			if(npending_new!=npending[ihost]){
				npending[ihost]=npending_new;
				delayed_update_title(ihost);
			}
		}
	}
	for(int i=0; i<FD_SETSIZE; i++){
		if(FD_ISSET(i, &active_fd_set)){
			close(i);
			FD_CLR(i, &active_fd_set);
		}
	}
	return NULL;
}
/**
   called by monitor to let a MAOS job remotely draw on this computer

   @param[in] ihost Host index.
   @param[in] pid Job process ID. Positive if called by monitor, negative or 0 if called by scheduler.
   @return 0 if drawdaemon is launched, 1 otherwise.
*/
static int scheduler_display(int ihost, int pid){
	int ans=1;
	if(ihost<0||ihost>=nhost) return ans;
	info_time("scheduler_display: %s, pid=%d\n", hosts[ihost], pid);
	/*connect to scheduler with a new port. The schedule pass the other
	  end of the port to drawdaemon so we can communicate with it.*/
	int sock=scheduler_connect(hosts[ihost]);
	if(sock==-1) return ans;
	int cmd[2]={CMD_DRAWSER, pid};//pid is positive if called by monitor, negative or 0 if called by scheduler

	if(stwriteintarr(sock, cmd, 2)||streadintarr(sock, cmd, 1)||cmd[0]){
		warning("Failed to pass sock to draw via scheduler.\n");
	} else {
		char arg1[20];
		snprintf(arg1, 20, "%d", sock);
		char arg2[20];
		snprintf(arg2, sizeof(arg2), "%d", pid>0?1:-pid);
		const char *args[4]={"drawdaemon", arg1, arg2, NULL};
		if(spawn_process("drawdaemon", args, NULL)<0){
			warning("spawn drawdaemon failed\n");
		} else{
			ans=0;
		}
	}
	close(sock);
	return ans;
}
/**
   called by monitor to talk to scheduler.

   @param[in] ihost Host index. Nothing is done if negative.
   @param[in] pid Job process ID.
   @param[in] command The command (CMD_*). CMD_DRAWSER is handled by scheduler_display().
   @return 0 on success (or if ihost is negative), nonzero on failure.
*/
static int scheduler_cmd(int ihost, int pid, int command){
	if(ihost<0) return 0;
	if(command==CMD_ACTIVE && hversion[ihost]<55){//an older scheduler closes the connection for an unknown command
		return 0;
	}
	dbg2_time("Send %d to %s\n", command, hosts[ihost]);
	if(command==CMD_DRAWSER){
		return scheduler_display(ihost, pid);
	} else{
		int ans=-1;
		int sock=hsock[ihost];
		if(sock>-1){
			int cmd[2];
			cmd[0]=command;
			cmd[1]=pid;/*pid */
			ans=stwriteintarr(sock, cmd, 2);
			if(ans){/*communicated failed.*/
				warning_time("Failed to write to %s, remove host.\n", hosts[ihost]);
				host_removed(sock, 0);
			}
		}
		return ans;
	}
}
