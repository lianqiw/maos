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
/* make a client address */

#include <sys/types.h>
#include <fcntl.h>
#include <errno.h>
#include <ctype.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <sys/socket.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <arpa/inet.h>
#include <netinet/in.h>
#include <netinet/tcp.h> /*SOL_TCP */
#include <limits.h>
#include <strings.h> //strncasecmp
#include <unistd.h> //sync

#include "sock.h"
#include "sockio.h"
#include "process.h"
#include "misc.h"
#include "hashlittle.h"
#include "scheduler_client.h"
#include "daemonize.h"
#include "sha1.h"

/**
   \file scheduler_client.c
   Contains routines that will be used to talk to the scheduler. The following usage are supported:

   1) by maos or skyc to ask permission to go or report status.
   2) by monitor to show process information or request plotting.
   3) by maos or skyc to print backtrace.

*/

int is_scheduler=0;
#ifndef MAOS_DISABLE_SCHEDULER
#define MAOS_DISABLE_SCHEDULER 0
#endif

/**
   Wait until enough CPUs are idle to run nthread threads (capped at NCPU),
   polling every 5 seconds. Used when the scheduler is not available. A lock
   file in HOME serializes waiting processes.

   @param[in] nthread Number of threads needed.
*/
void wait_cpu(int nthread){
	char fnlock[64];
	snprintf(fnlock, 64, "%s/aos.lock", getenv("HOME"));
	int fd;
	fd=lock_file(fnlock, 1);
	int nvail=0;
	if(nthread>NCPU) nthread=NCPU;
	while((nvail=get_cpu_avail())+1<nthread){
		dbg("needs %d threads but only %d is available\n", nthread-1, nvail);
		sleep(5);
	}
	close(fd);
}

uint16_t PORT=0;
char** hosts=0;
char** hostshort=0;
static char** hostsaddr=0;
int nhost=0;
static int memhost=0;//capacity of hosts, hostshort, hostsaddr
PNEW(mutex_hosts);
/**
   Parse and add host info to hosts[] and hostaddr[].
   hosts contains the shortcut name, without dot
   and hostaddr contains the FQDN and optionally the port

   @param[in] line Contains hostname[=hostaddr:port]. Empty lines and lines starting with # are ignored.
*/
void parse_host(const char* line){
	if(strlen(line)>0 && line[0]!='\n' && line[0]!='#'){
		LOCK(mutex_hosts);
		if(memhost<nhost+1){
			memhost+=10;
			hosts=(char**)realloc(hosts, memhost*sizeof(char*));
			hostshort=(char**)realloc(hostshort, memhost*sizeof(char *));
			hostsaddr=(char**)realloc(hostsaddr, memhost*sizeof(char*));
		}

		const char* eq=strchr(line, '=');
		hostsaddr[nhost]=eq?strdup(eq+1):strdup(line);
		if(!eq) eq=line+strlen(line);
		const char *dot=strchr(line, '.');
		if(dot>eq||!dot){
			dot=eq;
		}
		hosts[nhost]=strndup(line, eq-line); 
		hostshort[nhost]=isdigit((int)line[0])?strndup(line, eq-line):strndup(line, dot-line);
		//dbg("host=%s, hostshort=%s, hostaddr=%s\n", hosts[nhost], hostshort[nhost], hostsaddr[nhost]);
		nhost++;
		UNLOCK(mutex_hosts);
	}
}
/**
   free hosts[] and hostsaddr[]
 */
void free_hosts(){
	LOCK(mutex_hosts);
	for(int ihost=0; ihost<nhost; ihost++){
		free(hosts[ihost]);
		free(hostsaddr[ihost]);
		free(hostshort[ihost]);
	}
	free(hosts); hosts=NULL;
	free(hostsaddr); hostsaddr=NULL;
	free(hostshort); hostshort=NULL;
	nhost=0;
	memhost=0;
	UNLOCK(mutex_hosts);
}
/**
 * Initialize hosts and associate an id number */
void init_hosts(){
	char fn[PATH_MAX];
	snprintf(fn, PATH_MAX, "%s/.aos/port", HOME);
	PORT=0;

	FILE* fp=fopen(fn, "r");
	if(fp){
		if(fscanf(fp, "%hu", &PORT)!=1){
		}
		fclose(fp);
	}
	if(PORT<1000){ //user dependent PORT to avoid conflict
		PORT=(uint16_t)((uint16_t)(hashlittle(USER, strlen(USER), 0)&0x2FFF)|10000);
	}
	const char *envport=getenv("MAOS_SCHEDULER_PORT");
	if(envport&&envport[0]){//overrides the port, e.g., for a separate scheduler instance (MAOS_SCHEDULER_SOCKET)
		PORT=(uint16_t)strtol(envport, NULL, 10);
	}

	snprintf(fn, PATH_MAX, "%s/.aos/hosts", HOME);
	fp=fopen(fn, "r");
	if(fp){
		char line[64];
		while(fscanf(fp, "%63s ", line)==1){
			parse_host(line);
		}
		fclose(fp);
	}else{
		parse_host("localhost");//ensures that monitor can connect to localhost
	}
}
/**
   Translate hostname to address based on ~/.aos/hosts

   @param[in] hostname The host name.
   @return The host address (internal data; do not free), or hostname itself if not found.
*/
const char* lookup_hostaddr(const char* hostname){
	if(hostname){
		for(int ihost=0; ihost<nhost; ihost++){
			if(!strcmp(hosts[ihost], hostname)){
				return hostsaddr[ihost];
			}
		}
	}
	return hostname;
}
/**
   Translate address to hostname based on ~/.aos/hosts

   @param[in] hostaddr The host address.
   @return The host name (internal data; do not free), or hostaddr itself if not found.
*/
const char *lookup_hostname(const char *hostaddr){
	if(hostaddr){
		for(int ihost=0; ihost<nhost; ihost++){
			if(hostsaddr[ihost] && !strcmp(hostsaddr[ihost], hostaddr)){
				return hosts[ihost];
			}
		}
	}
	return hostaddr;
}
#if! MAOS_DISABLE_SCHEDULER
/**
   Launch the scheduler. We already obtained singleton lock and is in a forked process.

   @param[in] junk Unused.
*/
/**
   The unix socket of the scheduler on this host: MAOS_SCHEDULER_SOCKET (an
   absolute path) if set, for a separate scheduler instance (e.g., of a test
   build), otherwise TEMP/scheduler. The scheduler launched by maos inherits the
   environment, so it serves the same socket. Its lock file is the same path
   with .pid appended.

   @param[out] fn The path.
   @param[in] n Size of fn.
   @return 1 if MAOS_SCHEDULER_SOCKET sets the path, 0 otherwise.
*/
int scheduler_socket_path(char *fn, size_t n){
	const char *env=getenv("MAOS_SCHEDULER_SOCKET");
	if(env&&env[0]){
		if(env[0]!='/'){
			error("MAOS_SCHEDULER_SOCKET=%s must be an absolute path.\n", env);
		}
		snprintf(fn, n, "%s", env);
		return 1;
	}else{
		snprintf(fn, n, "%s/scheduler", TEMP);
		return 0;
	}
}
static void launch_scheduler_do(void* junk){
	(void)junk;
#if defined(__CYGWIN__)
	char* fn_scheduler=stradd(BUILDDIR, "/bin/scheduler.exe", NULL);
#else
	char* fn_scheduler=stradd(BUILDDIR, "/bin/scheduler", NULL);
#endif
	if(exist(fn_scheduler)){
		dbg_time("Run %s as %d\n", fn_scheduler, getpid());
		execl(fn_scheduler, "scheduler", "--direct", NULL);
	} else{/*fall back. this won't have the right argv set. */
		info("Launch scheduler using shell\n");
		if(execlp("scheduler", "scheduler", "--direct", NULL)){
			warning("scheduler not found\n");
		}
	}
}

/**
   Launch the scheduler as a daemon if it is not already running.

   @param[in] retry Number of additional attempts, one second apart, if launching fails.
*/
static void launch_scheduler(int retry){
	dbg_time("launch_scheduler\n");
	/*launch scheduler if it is not already running. The lock is the socket path with .pid.*/
	char dir[PATH_MAX];
	scheduler_socket_path(dir, sizeof(dir));
	char *base=strrchr(dir, '/');
	*base='\0';
	while(single_instance_daemonize(dir[0]?dir:"/", base+1, scheduler_version,
		launch_scheduler_do, NULL)&&retry>-1){
		retry--;
		sleep(1);
	}
}
#endif
/**
   Read the password that authenticates TCP connections to the scheduler,
   including the browser monitor, from the first line of ~/.aos/htpasswd.

   @param[in] create If the file does not exist, create it with a random password.
   @return Newly allocated password; the caller frees it. NULL if not available.
*/
char *scheduler_password(int create){
	char fn[PATH_MAX];
	snprintf(fn, PATH_MAX, "%s/.aos/htpasswd", HOME);
	char *line=NULL;
	FILE *fp=fopen(fn, "r");
	if(fp){
		char buf[256];
		if(fgets(buf, sizeof(buf), fp)){
			size_t n=strlen(buf);
			while(n>0 && isspace((int)buf[n-1])){
				buf[--n]=0;
			}
			if(n>0) line=mystrdup(buf);
		}
		fclose(fp);
	}else if(create){
		int fd=open(fn, O_WRONLY|O_CREAT|O_EXCL, 0600);//only the owner can read it
		if(fd>=0){
			if((line=generate_session_cookie())){
				line[16]=0;
				if(write(fd, line, strlen(line))<0||write(fd, "\n", 1)<0){
					warning("Failed to write %s\n", fn);
				}else{
					info_time("Created password in %s for user %s.\n", fn, USER);
				}
			}
			close(fd);
		}
	}
	return line;
}
/**
   Authenticate a TCP connection to the scheduler. The scheduler sends a random
   nonce and the client replies with base64(sha1(nonce+password)), so that the
   password is not sent over the network.

   @param[in] sock Socket connected to the scheduler.
   @return 0 on success, -1 on failure.
*/
int scheduler_auth(int sock){
	int ans=-1;
	char *pass=scheduler_password(0);
	if(!pass){
		warning("%s/.aos/htpasswd is not found. Copy it from the host that runs the scheduler.\n", HOME);
		return ans;
	}
	int cmd[2]={CMD_AUTH, 0};
	char *nonce=NULL;
	if(!stwriteintarr(sock, cmd, 2)&&!streadstr(sock, &nonce)&&nonce){
		char *src=stradd(nonce, pass, NULL);
		char key[64];
		base64_sha1(src, key);
		free(src);
		if(stwritestr(sock, key)||streadint(sock, &ans)){
			ans=-1;
		}
	}
	if(ans){
		warning("Authentication failed. %s/.aos/htpasswd must be the same as on the host that runs the scheduler.\n", HOME);
	}
	free(nonce);
	free(pass);
	return ans;
}
/**
   Connect to the scheduler at hostname using PORT and authenticate. Returns
   the socket or -1 if failed or the scheduler is disabled.

   @param[in] hostname Host name or address of the scheduler.
   @return The socket, or -1 on failure.
*/
int scheduler_connect(const char *hostname){
#if MAOS_DISABLE_SCHEDULER
	(void)hostname; return -1;
#else		
	int sock=connect_port(hostname, PORT, 0, 0);
	if(sock>-1 && hostname[0]!='/' && scheduler_auth(sock)){//TCP connection needs authentication
		close(sock);
		sock=-1;
	}
	return sock;
#endif
}
/**
   To open a port and connect to scheduler in the local host. Launches the
   scheduler if it is not running.

   @param[in] block Nonzero to retry up to 100 times; otherwise retry twice.
   @return The socket, or -1 on failure.
*/
int scheduler_connect_self(int block){
	int sock=-1;
#if MAOS_DISABLE_SCHEDULER
	(void) block;
#else
	char fn[PATH_MAX];
	int retry=block?100:2;
	do{
		if(!scheduler_socket_path(fn, PATH_MAX)&&TEMP[0]!='/'){//no local socket: use the TCP connection
			snprintf(fn, PATH_MAX, "localhost");
		}
		sock=connect_port(fn, PORT, 0, 0);
		if(sock>-1 && fn[0]!='/' && scheduler_auth(sock)){//TCP connection needs authentication
			close(sock);
			return -1;
		}
		if(sock<0){
			launch_scheduler(block?10:0);
			mysleep(1);
			retry--;
		}
	}while(sock<0 && retry>0);
#endif	
	return sock;
}
#if! MAOS_DISABLE_SCHEDULER
/**persistent socket for maos to scheduler connection*/
static int psock=-1;
/**serializes the use of psock between the background connection thread and the callers*/
PNEW(mutex_psock);
#endif
#define CATCH_ERR(A) do{if(psock>=0 && (A)){close(psock); psock=-1;}}while(0)
/**
   Report the job path (command line) to the scheduler via a persistent
   connection. The path is saved so that it can be resent with path=NULL after
   reconnection.

   @param[in] path The job path. NULL to resend the saved path.
*/
void scheduler_report_path(const char* path){
#if MAOS_DISABLE_SCHEDULER
	(void)path;
#else
	static char path_save[PATH_MAX];
	if(path){
		strscpy(path_save, path, PATH_MAX);
	} else if(!path_save[0]){
		return;//do nothing
	}
	LOCK(mutex_psock);
	if(psock<0){
		psock=scheduler_connect_self(0);//non-blocking connection
	}
	if(psock>=0){
		int cmd[2];
		cmd[0]=CMD_PATH;
		cmd[1]=getpid();
		CATCH_ERR(stwriteintarr(psock, cmd, 2));
		CATCH_ERR(stwritestr(psock, path_save));
	}
	UNLOCK(mutex_psock);
#endif	
}


/**
   Called by maos to report a job start to scheduler and wait for signal before proceeding if waiting is set.

   @param[in] nthread Number of threads the job uses.
   @param[in] ngpu Number of GPUs the job uses.
   @param[in] waiting Nonzero to wait for the scheduler (or for idle CPUs if the scheduler is unavailable) before returning.
*/
void scheduler_start(int nthread, int ngpu, int waiting){
#if MAOS_DISABLE_SCHEDULER
	(void)ngpu;
	if(waiting) wait_cpu(nthread);
#else
	LOCK(mutex_psock);
	if(psock<0){
		psock=scheduler_connect_self(waiting?1:0);
	}
	if(psock>=0){
		int cmd[4];
		cmd[0]=CMD_START;
		cmd[1]=getpid();
		cmd[2]=nthread;
		cmd[3]=(waiting?1:0)|(ngpu<<1);;
		CATCH_ERR(stwriteintarr(psock, cmd, 4));
		if(waiting){
			int cmd2;
			if(streadint(psock, &cmd2)){
				warning_time("Failed to get answer from scheduler.\n");
			}else{
				waiting=0;
			}
		}
	}else{
		warning_time("Failed to connect to scheduler\n");
	}
	UNLOCK(mutex_psock);
	if(waiting){
		wait_cpu(nthread);
	}
#endif
}

/**
   Called by maos after scheduler_start() when it knows the resources it
   uses, e.g., the GPUs after their initialization, to correct the count of
   the scheduler, which frees the rest for other jobs. Sent only if connected
   (the scheduler counts a repeated CMD_START of a job once).

   @param[in] nthread Number of threads the job uses.
   @param[in] ngpu Number of GPUs the job uses.
*/
void scheduler_update_resource(int nthread, int ngpu){
#if MAOS_DISABLE_SCHEDULER
	(void)nthread; (void)ngpu;
#else
	LOCK(mutex_psock);
	if(psock>=0){
		int cmd[4]={CMD_START, getpid(), nthread, ngpu<<1};
		CATCH_ERR(stwriteintarr(psock, cmd, 4));
	}
	UNLOCK(mutex_psock);
#endif
}
/**
   Called by maos to notify scheduler the completion of a job

   @param[in] status 0 for success; a crash signal reports a crash; otherwise the job is reported as killed.
*/
void scheduler_finish(int status){
#if MAOS_DISABLE_SCHEDULER
	(void)status;
#else
	//may be called from the signal handler: do not wait for the lock.
	const int locked=!TRYLOCK(mutex_psock);
	if(psock<0){
		psock=scheduler_connect_self(0);//non-blocking connection
	}
	if(psock<0){
		if(locked) UNLOCK(mutex_psock);
		return;
	}
	socket_send_timeout(psock, 2);
	int cmd[2];
	if(status==0){
		cmd[0]=CMD_FINISH;
	}else if(iscrash(status)){
		cmd[0]=CMD_CRASH;
	}else{
		cmd[0]=CMD_KILLED;
	}
	cmd[1]=getpid();
	CATCH_ERR(stwriteintarr(psock, cmd, 2));
	if(psock>=0) close(psock);
	psock=-1;
	if(locked) UNLOCK(mutex_psock);
#endif	
}
#if !MAOS_DISABLE_SCHEDULER
pthread_t cthread=0;
/**
   Thread routine that connects to the scheduler (blocking) and reports the job path.

   @param[in] data Unused.
   @return NULL.
*/
static void* scheduler_connect_thread(void *data){
	(void) data;
	dbg_time("started.\n");
	//connect without holding the lock as it blocks.
	int sock=scheduler_connect_self(1);
	LOCK(mutex_psock);
	if(psock<0){
		psock=sock;
	}else if(sock>=0){//connected by another caller in the mean time
		close(sock);
	}
	UNLOCK(mutex_psock);
	if(sock>=0){
		scheduler_report_path(NULL);
	}
	dbg_time("finished with sock=%d.\n", sock);
	cthread=0;//allow retry by scheduler_report()
	return NULL;
}
#endif
/**
   called by sim.c to report job status. Do not try to reconnect. If not
   connected, a thread is launched to connect in the background.

   @param[in] status The job status.
*/
void scheduler_report(status_t* status){
#if MAOS_DISABLE_SCHEDULER
	(void)status;
#else
	LOCK(mutex_psock);
	const int connected=psock!=-1;
	if(connected){
		int cmd[2];
		cmd[0]=CMD_STATUS;
		cmd[1]=getpid();
		CATCH_ERR(stwriteintarr(psock, cmd, 2));
		CATCH_ERR(stwrite(psock, status, sizeof(status_t)));
	}
	UNLOCK(mutex_psock);
	if(!connected && !cthread){//launch a thread to connect
		if(!pthread_create(&cthread, NULL, scheduler_connect_thread, NULL)){
			pthread_detach(cthread);
		}
	}
#endif
}

/**
   Used by maos to listen to the scheduler for commands (in the thread that also
   handles the termination signals). It reuses the existing connection, which
   then carries the commands from the scheduler.

   @return The socket to read the commands from, or -1 on failure.
*/
int scheduler_listen(void){
	int ans=-1;
#if !MAOS_DISABLE_SCHEDULER
	LOCK(mutex_psock);
	if(psock<0){
		psock=scheduler_connect_self(0);
	}
	if(psock!=-1){
		int cmd[2];
		cmd[0]=CMD_MAOSSER;
		cmd[1]=getpid();
		if(!stwriteintarr(psock, cmd, 2)){
			ans=psock;
		}
	} else{
		warning_time("Failed to connect to scheduler\n");
	}
	UNLOCK(mutex_psock);
#endif
	return ans;
}
/**
   Ask scheduler (maybe in another machine) to launch executable.
   Host may be null or contain coma separated hosts

   @param[in,out] hostarr Coma separated host names; NULL means localhost. Temporarily modified but restored.
   @param[in] argc Number of arguments.
   @param[in] argv Arguments. argv[0] is the executable.
   @return 0 if launched on at least one host, -1 otherwise.
*/
int scheduler_launch_exe(char* hostarr, int argc, const char* argv[]){
	char *scmd=argv2str(argc, argv, " ");
	int ret=0;
#if MAOS_DISABLE_SCHEDULER
	ret=launch_exe(argv[0], scmd)<0?-1:0;
	(void)hostarr;(void)argc;(void)argv;
#else
	if(!hostarr) hostarr=(char*)"localhost";
	char* hostend=hostarr+strlen(hostarr);
	char* host3=NULL;//host name after coma if found
	int nlaunched=0;
	for(char* host=hostarr; host&&host<hostend; host=host3){
		ret=0;
		char* coma=strchr(host, ',');
		if(coma){
			*coma='\0';
			host3=coma+1;
		} else{
			host3=NULL;
		}
		int sock=scheduler_connect(host);
		if(sock<=-1){
			warning("Failed to connect to %s:%d.\n", host, PORT);
			ret=-1;
		}else{
			socket_recv_timeout(sock, 10);
			socket_send_timeout(sock, 2);
			int cmd[2]={CMD_LAUNCH, 2};
			if(stwriteintarr(sock, cmd, 2)
				||stwritestr(sock, argv[0])
				||stwritestr(sock, scmd)
				||streadint(sock, &ret)){
				warning("Failed to write to scheduler at %s\n", host);
				ret=-1;
			}
			close(sock);
		}
		if(coma){
			*coma=',';//restore
		}
		if(ret!=-1){
			nlaunched++;
		}
	}
	ret=(nlaunched>0)?0:-1;
#endif
	free(scmd);
	return ret;
}
/**
   send a drawing sock to the scheduler for caching (dir=1) or request an existing sock (dir=-1) or new sock (dir=0) for drawing.
   abs(id) should be between 1 and 9999. the id send to the scheduler has the following meaning:
   -10000<id<0: request existing socket (drawdaemon). preferably for the same
   id<-10000: request new socket (drawdaemon).
   id>0: save socket (drawdaemon) for reuse.

   @param[in] dir 1: send sfd for caching; -1: request an existing socket; 0: request a new socket.
   @param[in,out] sfd The socket to send (dir=1) or the received socket (dir=0 or -1).
   @param[in] id Drawing id (sign is ignored).
   @return 0 on success, nonzero on failure.
*/
int scheduler_socket(int dir, int *sfd, int id){
	int ans=-1;
#if MAOS_DISABLE_SCHEDULER
	(void)dir;(void)sfd;(void)id;
#else
	int sock=scheduler_connect_self(1);
	if(sock==-1 || !sfd){
		return -1;
	}
	socket_send_timeout(sock, 2);
	socket_recv_timeout(sock, 10);
	id=abs(id);
	if(id>10000 || id==0) id=1;
	if(dir==1&&*sfd!=-1){//send
		int cmd[2]={CMD_DRAWCLI, id};
		ans=(stwriteintarr(sock, cmd, 2)||stwritefd(sock, *sfd));
	}else if(dir==-1 || dir==0){//recv
		int ans2;
		int cmd[2]={CMD_DRAWCLI, dir==-1?(-id):(-10000-id)};
		ans=(stwriteintarr(sock, cmd, 2)||streadint(sock, &ans2))||ans2;
		if(!ans){
			ans=streadfd(sock, sfd);
		}
	}else{
		dbg_time("invalid dir=%d\n", dir);
	}
	close(sock);
	if(ans){
		dbg2_time("scheduler_socket operation for %s failed.\n", dir==1?"send":"receive");
	}
#endif
	return ans;
}

/**
   Execute addr2line as specified in cmdstr and combine the answer into a
   string. If it fails, the program name and addresses are copied instead.

   @param[out] ans Output string.
   @param[in] nans Size of ans.
   @param[in] cmdstr The addr2line command.
   @return 0.
*/
int call_addr2line(char* ans, int nans, const char* cmdstr){
	ans[0]=0;
	int res=1;
	nans--;//maximum number of characters, excluding the terminating NUL.
	FILE *fpcmd=popen(cmdstr, "r");
	if(!fpcmd){
		warning("popen failed: %s", cmdstr);
	} else{
		char line[4096];
		int ct=0;
		while(fgets(line, sizeof(line), fpcmd)){
			if(line[0]=='?') continue;
			char *tmp=strrchr(line, '/');
			if(tmp){
				tmp++;
				char* tmp2=strchr(tmp, '\n'); if(tmp2) tmp2[0]='\0';
				tmp2=strchr(tmp,'('); if(tmp2) tmp2[-1]='\0';
				if(ct>7 && (!mystrcmp(tmp, "sp")||!mystrcmp(tmp, "mat")||!mystrcmp(tmp, "cell.c")||!mystrcmp(tmp, "loc.c")||!mystrcmp(tmp, "mem.c"))){
					break;
				}
				strncat(ans, "->", nans-strlen(ans));
				strncat(ans, tmp, nans-strlen(ans));
				res=0;
				ct++;
			}
		}
		pclose(fpcmd);
	}
	if(res){//failed. copy the progname and addresses
		const char *prog=strrchr(cmdstr, '/');
		strncat(ans, prog?(prog+1):cmdstr, nans-strlen(ans));
		res=0;
	}
	return res;
}

/**
   Convert backtrace address to source line.
   Do not call routines that may call malloc as the mutex in malloc may already be locked.

   @param[in] buffer Addresses returned by backtrace().
   @param[in] size Number of addresses.
   @return 0 if success otherwise -1
*/

int print_backtrace_symbol(void* const* buffer, int size){
	int ans=-1;
	//disable memory debugging as this code may be called from within malloc_dbg
//#if (_POSIX_C_SOURCE >= 2||_XOPEN_SOURCE||_POSIX_SOURCE|| _BSD_SOURCE || _SVID_SOURCE) && !defined(__CYGWIN__)
#if __linux__ //mac does not have addr2line. //TODO: use atos
	char cmdstr[PATH_MAX]={0};
	char add[24]={0};
	char progname[PATH_MAX]={0};
	if(get_job_progname(progname, sizeof progname, 0)){
		dbg("Unable to get progname\n");
		return ans;
	}
	snprintf(cmdstr, sizeof cmdstr, "addr2line -f -e %s", progname);
	for(int it=size-1; it>0; it--){
		snprintf(add, 24, " %p", buffer[it]);
		strncat(cmdstr, add, PATH_MAX-strlen(cmdstr)-1);
	}

	static int connect_failed=0;
	PNEW(mutex);//Only one thread can do this.
	LOCK(mutex);
	if(MAOS_DISABLE_SCHEDULER||is_scheduler||connect_failed){
		char line[200];
		if(!call_addr2line(line, sizeof line, cmdstr)){
			logdbg(-3, YELLOW, "%s\n", line);//same level as info3 used by print_mem_debug and error()
			if(strlen(line)){
				ans=0;
			}
		} else{
			char *prog=strrchr(cmdstr, '/');
			logdbg(-3, YELLOW, "%s\n", prog?(prog+1):cmdstr);
		}
	} else{
#if MAOS_DISABLE_SCHEDULER == 0
		//Create a new connection.
		int sock=scheduler_connect_self(0);
		if(sock!=-1){
			socket_recv_timeout(sock, 10);
			socket_send_timeout(sock, 2);
			int cmd[2];
			int len;
			cmd[0]=CMD_TRACE;
			cmd[1]=getpid();
			char line[PATH_MAX];//avoid malloc
			if(stwrite(sock, cmd, sizeof(int)*2)){
				dbg("write cmd %d failed\n", cmd[0]);
			} else if(stwritestr(sock, cmdstr)){
				dbg("write cmd %s failed\n", cmdstr);
			} else if(streadint(sock, &len) || len<=0 || len>=PATH_MAX || stread(sock, line, len)){
				dbg("read cmd failed\n");
			} else{
				line[len]='\0';
				logdbg(-3, YELLOW, " %s\n", line);
				if(strlen(line)){
					ans=0;
				}
			}
			close(sock);
		} else{
			dbg("Failed to connect to scheduler\n");
			connect_failed=1;
		}
#endif
	}
	UNLOCK(mutex);
	//sync();
#else
	(void)buffer; (void)size;
#endif
	return ans;
}
#if !defined(__CYGWIN__) && !defined(__FreeBSD__) && !defined(__NetBSD__)
#include <execinfo.h>
/**
   Print the backtrace of the current call stack with symbol names.
*/
void print_backtrace(){
	int size0, size1;
	size0=1024;
	void* buffer[size0];
	size1=backtrace(buffer, size0);
	if(print_backtrace_symbol(buffer, size1)){//not available (e.g., macOS without addr2line): the symbols of the dynamic symbol table
		backtrace_symbols_fd(buffer, size1, STDERR_FILENO);
	}
	//sync();
}
#else
/**
   Print the backtrace. Not supported on this platform.
*/
void print_backtrace(){}
#endif


