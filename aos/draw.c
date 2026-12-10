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
#include <signal.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <sys/socket.h>
#include <fcntl.h>
#include <errno.h>
#include <search.h>

#include "draw.h"
#include "cure.h"
PNEW(lock);//protects sock_draws and the fields marked (L) in sockinfo_t. See sockinfo_t.
#define MAXDRAW 1024


//Every command is prefixed with DRAW_ENTRY with payload length (not including the command). 
//This helps client to handle unknown command as well as websocket proxy to forward the data.
#define WRITECMD(sock, cmd, npayload) (stwriteint(sock, DRAW_ENTRY)||stwriteint(sock, npayload)||stwriteint(sock, cmd)) 
#define WRITECMDSTR(sock, cmd, str) (WRITECMD(sock, cmd, sizeof(int)+strlen(str)+1)||stwritestr(sock, str))
#define WRITECMDARR(sock, cmd, p, len) (WRITECMD(sock, cmd, len)||stwrite(sock, p, len))
#define WRITECMDINT(sock, cmd, val) (WRITECMD(sock, cmd, sizeof(int))||stwriteint(sock, val))
/**Client identification, usually PID. Same draw_id reuses drawdaemon.*/
int draw_id=DRAW_ID_MAOS;
/**Directly launch drawdaemon without forking a draw_helper*/
int draw_direct=0;
/**if set, draw will be disabled*/
int draw_disabled=0;//accessed with DRAW_DISABLED and SET_DRAW_DISABLED as threads read it without lock
#define DRAW_DISABLED __atomic_load_n(&draw_disabled, __ATOMIC_ACQUIRE)
#define SET_DRAW_DISABLED(v) __atomic_store_n(&draw_disabled, v, __ATOMIC_RELEASE)
/**if ==1, only draw active frame and skip if line is busy. if ==-1, disable draw_single altogether. otherwise draw all frames.*/
int draw_single=0;
/**socket of draw_helper*/
static int sock_helper=-1;

/*If not null, only draw those that match draw_fig and draw_fn*/
/**
   Contains functions for data visualization.

   2013-02-20

   There are three ways to enable drawing with drawdaemon.

   1) monitor (remote machine) opens a socket to connect to scheduler to request
   showing progress of a maos run. The scheduler passes the socket to maos. The
   monitor passes the other end of the socket to drawdaemon by fork()+exec(). In
   the end maos has direct connect to drawdaemon using sockets. draw() will
   write to the sockets the information to display.

   2) If draw_direct=0, get_drawdaemon() will talk to draw_helper() (a
   fork()'ed process) with pid through a socket pair (AF_UNIX type). The
   draw_helper() will then create another socketpair, pass one end of it to
   draw(), and the other end to drawdaemon() by fork()+exec().

   3 If draw_direct=1, get_drawdaemon() will launch drawdaemon directly.

*/

/**
   List of list
*/
typedef struct list_t{
	char* key;
	struct list_t* next;
	struct list_t* child;//child list
}list_t;

/**
   A connection to a drawdaemon.

   Locking design:
   - The global mutex lock protects the list sock_draws and the fields marked
     (L). It is held only briefly, never across a socket write or a thread
     join, so the listener thread, which takes it to update figfn, pause, and
     draw_single, never waits for a blocked write.
   - The per connection mutex wlock serializes writes to fd so that messages
     from different threads are not interleaved. Failing to TRYLOCK it means
     the line is busy (frames are then skipped when draw_single==1). It also
     protects the field marked (W): after a write fails, the threads that
     still hold the connection skip it without reporting again.
   - A thread that uses the connections takes a snapshot of the list with a
     reference on each node under lock (sock_get()), uses them without lock,
     and drops the references (sock_put()). The list holds one reference.
   - A connection is removed (on write failure or by draw_final()) by
     unlinking it and dropping the list reference (sock_remove_locked()).
     Whoever drops the last reference stops the listener thread, closes the
     socket (or sends it to the scheduler for reuse), and frees the node
     (sockinfo_free()), so a node is never freed while another thread uses it.
   - fd and thread are set before the node is added to the list and do not
     change until it is freed.
*/
typedef struct sockinfo_t{
	int fd;//socket.
	int listening;//thread is valid
	pthread_t thread;//thread that is listening
	pthread_mutex_t wlock;//serializes writes to fd
	int failed;//(W) a write failed; later writes are skipped
	int nref;//(L) number of references. The list holds one.
	int removed;//(L) removed from the list
	int reuse;//(L) send the socket to the scheduler for reuse when freed
	int pause;//(L) do not draw anything
	int draw_single;//(L) only draw active figure
	list_t* list; //(L) list of existing figures
	char* figfn[2];//(L) active figure group and name
	int nskip;//(L) number of consecutive frames skipped because the line is busy
	int nplot;//(L) number of consecutive frames drawn
	struct sockinfo_t* next;//(L) next drawdaemon
}sockinfo_t;
static sockinfo_t *sock_draws=NULL;
static const int use_udp=0;
/**
   Write an int to a buffer stream.

   @param[in] fbuf Buffer stream.
   @param[in] A Value to write.
   @return 0 on success, -1 on failure.
*/
static inline int fwriteint(FILE* fbuf, int A){
	if(fwrite(&A, sizeof(int), 1, fbuf)<1) return -1;
	return 0;
}
/**
   write str length and str itself (with tailing NULL)

   @param[in] fbuf Buffer stream.
   @param[in] str String to write. NULL is written as an empty string.
   @return 0 on success, -1 on failure.
*/
static inline int fwritestr(FILE* fbuf, const char* str){
	if(!str) str="";
	uint32_t nlen=(uint32_t)(strlen(str)+1);
	if(fwriteint(fbuf, nlen) || fwrite(str, 1, nlen, fbuf)<nlen) return -1;
	return 0;
}

#define CATCH(A) if(A) {ans=1; warning("fwrite failed\n"); goto end2;}
#define FWRITEARR(p,len) CATCH(fwrite(p,1,len,fbuf)<len)
#define FWRITESTR(str) CATCH(fwritestr(fbuf, str)) //will write 1 byte if str is NULL
#define FWRITEINT(A) CATCH(fwriteint(fbuf,A))
#define FWRITECMDSTR(cmd,str) if(str){FWRITEINT(cmd); FWRITESTR(str);}
#define FWRITECMDARR(cmd,p,len) {FWRITEINT(cmd); if(len>0) FWRITEARR(p,len);}
#define FWRITECMDINT(cmd,val) {FWRITEINT(cmd); FWRITEINT(val);}
//Plot an empty page
#define BUF_POSTPROC\
	fclose(fbuf);\
	if(ans){\
		warning("write failed:%d\n", ans);\
		free_default(buf); bufsize=0; buf=0;\
	} else{\
		int* bufp=(int*)(buf);\
		/*bufp[0] is DRAW_ENTRY*/\
		bufp[1]=(int)bufsize-3*sizeof(int);\
	}

static int plot_empty(sockinfo_t *ps, const char *fig, const char *fn);
/**
   Listen to drawdaemon for update of fig, fn. The hold values are stored in figfn.
   Also handles pause, resume, and draw_single toggling. Runs in a separate thread
   until the socket is closed or the thread is cancelled by sockinfo_free(). It
   can only be cancelled while waiting for data, never while holding lock.

   @param[in,out] psock_data Drawdaemon connection; figfn, pause, and draw_single are updated.
   @return NULL.
*/
/**
   Cancellation cleanup handler of listen_drawdaemon(): frees a string being read.

   @param[in,out] pstr Pointer to the string pointer. The string is freed and set to NULL.
*/
static void free_pstr(void *pstr){
	char **pp=(char **)pstr;
	free(*pp);
	*pp=NULL;
}
static void* listen_drawdaemon(void *psock_data){
	sockinfo_t *sock_data=(sockinfo_t *)psock_data;
	const int fd=sock_data->fd;
	//Signal handlers may call draw_final(), which joins this thread. Do not run them here.
	thread_block_signal();
	pthread_setcancelstate(PTHREAD_CANCEL_DISABLE, NULL);
	if(!socket_recv_timeout(fd, 0)){
        //make sure it blocks when no data is readable
        dbg("started listening at %d\n", fd);
    }else{
        dbg("set timeout=0 failed for %d\n", fd);
    }
	//The thread may be cancelled while reading fig or fn: the cleanup handlers free them.
	char *fig=0, *fn=0;
	pthread_cleanup_push(free_pstr, &fig);
	pthread_cleanup_push(free_pstr, &fn);
	while(1){
		int cmd=0;
		int nlen=0;
		fig=0; fn=0;//handed over or freed below
		pthread_setcancelstate(PTHREAD_CANCEL_ENABLE, NULL);
		int ans=streadint(fd, &cmd);
		if(!ans && cmd==DRAW_ENTRY){//every message in new format start with DRAW_ENTRY.
			streadint(fd, &nlen);
			streadint(fd, &cmd);
		}
		if(!ans && cmd==DRAW_FIGFN){
			streadstr(fd, &fig);
			streadstr(fd, &fn);
		}
		pthread_setcancelstate(PTHREAD_CANCEL_DISABLE, NULL);
		if(ans<0){
			warning("streadint %d failed with %d. Stop listening.\n", fd, ans);
			break;
		}
		switch(cmd){
		case DRAW_FIGFN:
			if(fig&&fn){
				LOCK(lock);
				char **figfn=sock_data->figfn;
				int changed=sock_data->draw_single==1&&figfn[0]&&figfn[1]&&(strcmp(figfn[0], fig)||strcmp(figfn[1], fn));
				free(figfn[0]);
				free(figfn[1]);
				figfn[0]=fig;
				figfn[1]=fn;
				if(changed){
					dbg2("draw %d switch to fig=%s, fn=%s\n", fd, fig, fn);
				}
				UNLOCK(lock);
				fig=0; fn=0;//owned by sock_data now
			}else{
				free(fig); fig=0;
				free(fn); fn=0;
			}
			break;
		case DRAW_PAUSE:
			LOCK(lock);
			sock_data->pause=1;
			UNLOCK(lock);
			dbg2("draw %d paused\n", fd);
			break;
		case DRAW_RESUME:
			LOCK(lock);
			sock_data->pause=0;
			UNLOCK(lock);
			dbg2("draw %d resumed\n", fd);
			break;
		case DRAW_SINGLE:
		{
			LOCK(lock);
			int single=sock_data->draw_single=!sock_data->draw_single;
			UNLOCK(lock);
			info("draw %d draw_single change to %d\n", fd, single);
		}
			break;
		default:
			dbg("Unknown cmd: %d with size %d from socket %d. Close connection.\n", cmd, nlen, fd);
			//do not close(fd) here: sockinfo_free() closes it later and the number may have been reused.
			//The next read fails and stops this thread; the next write fails and removes the connection.
			shutdown(fd, SHUT_RDWR);
			break;
		}
	}
	pthread_cleanup_pop(1);
	pthread_cleanup_pop(1);
	//dbg_time("Stopped listening to drawdaemon at %d, errno=%d, %s\n", fd, errno, strerror(errno));
	return NULL;
}

/**
   Search for key in a linked list, optionally adding it to the head if not found.

   @param[in,out] head Head of the list. Updated if a node is added.
   @param[out] node If not NULL, set to the found or added node (NULL if not found and not added).
   @param[in] key Key to search for.
   @param[in] add Whether to add the key if not found.
   @return 1 if key is found, 0 otherwise (even if it is added).
*/
static int list_search(list_t** head, list_t** node, const char* key, int add){
	list_t* p=0;
    int ans=0;
	for(p=*head; p; p=p->next){
		if(!strcmp(p->key, key)){
            ans=1;
			break;
		}
	}
	if(add&&!ans){
		p=mycalloc(1, list_t);
		p->key=strdup(key);
		p->next=*head;
		*head=p;
	}
	if(node) *node=p;
	return ans;
}
/**
   Free a linked list and its children recursively.

   @param[in,out] head Head of the list. Set to NULL.
*/
static void list_destroy(list_t** head){
	list_t* p;
	for(p=*head; p; p=*head){
		*head=p->next;
		if(p->child){
			list_destroy(&p->child);
		}
		free(p->key);
		free(p);
	}
}
/**
   Send client information to a new drawdaemon connection.

   @param[in] sock Socket connected to drawdaemon. Closed if writing to it fails.
   @return 0 on success, -1 on failure.
*/
static int draw_hello(int sock){
	char *buf=0;
	size_t bufsize=0;
	FILE *fbuf=open_memstream(&buf,&bufsize);
	int ans=0;
	FWRITECMDINT(DRAW_ENTRY, 0);
	FWRITECMDINT(DRAW_PID, getpid());
	if(EXENAME){
		FWRITECMDSTR(DRAW_EXENAME, EXENAME);
	}
	if((DIRSTART||DIROUT)){
		FWRITECMDSTR(DRAW_PATH, DIROUT?DIROUT:DIRSTART);
	}
end2:
	BUF_POSTPROC;
	if(bufsize && !ans && stwrite(sock,buf,bufsize)){
		info("write to %d failed: %s\n",sock,strerror(errno));
		close(sock);
		ans=-1;
	}
	free_default(buf);
	return ans==-1?-1:0;
}
/**
   Add a connection to the list of drawing socks and start a thread listening to it. lock must be held.

   @param[in] sock Socket connected to drawdaemon.
*/
static void draw_insert_locked(int sock){
	sockinfo_t *p=mycalloc(1, sockinfo_t);
	p->fd=sock;
	PINIT(p->wlock);
	p->nref=1;
	if(draw_single!=-1){
		p->draw_single=1;
	}
	if(!pthread_create(&p->thread, NULL, listen_drawdaemon, p)){
		p->listening=1;
	}else{
		warning("Unable to create thread to listen to drawdaemon at %d\n", sock);
	}
	p->next=sock_draws;
	sock_draws=p;
}
/**
   Add fd to list of drawing socks. Sends client information to drawdaemon and
   starts a thread listening to it.

   @param[in] sock Socket connected to drawdaemon. Closed if writing to it fails.
   @return 0 on success, -1 on failure.
*/
int draw_add(int sock){
	if(sock==-1) return -1;
	SET_DRAW_DISABLED(0);
	if(draw_hello(sock)) return -1;
	LOCK(lock);
	draw_insert_locked(sock);
	UNLOCK(lock);
	return 0;
}
/**
   Stop the listening thread, close the drawdaemon connection (or send it to
   the scheduler for reuse if reuse is set), and free the struct. Called
   without lock by whoever drops the last reference.

   @param[in] p Drawdaemon connection. Freed.
*/
static void sockinfo_free(sockinfo_t *p){
	if(p->listening){
		void *ans;
		pthread_cancel(p->thread);//fails harmlessly if the thread has exited.
		if(pthread_join(p->thread, &ans)){
			dbg("Unable to join thread\n");
		}
	}
	if(p->reuse && !WRITECMD(p->fd, DRAW_FINAL, 0)){
		dbg("send %d back to scheduler for reuse\n", p->fd);
		scheduler_socket(1, &p->fd, draw_id);
	}
	close(p->fd);
	list_destroy(&p->list);
	free(p->figfn[0]);
	free(p->figfn[1]);
	PDEINIT(p->wlock);
	free(p);
}
/**
   Take a snapshot of the drawdaemon connections with a reference on each.

   @param[out] pn Number of connections.
   @return Array of connections (NULL if none). Release with sock_put().
*/
static sockinfo_t **sock_get(int *pn){
	sockinfo_t **ps=NULL;
	int n=0;
	LOCK(lock);
	for(sockinfo_t *p=sock_draws; p; p=p->next) n++;
	if(n){
		ps=mycalloc(n, sockinfo_t*);
		n=0;
		for(sockinfo_t *p=sock_draws; p; p=p->next){
			p->nref++;
			ps[n++]=p;
		}
	}
	UNLOCK(lock);
	*pn=n;
	return ps;
}
/**
   Drop the references taken by sock_get() and free the array. Frees connections that are no longer referenced.

   @param[in] ps Array of connections from sock_get(). Freed.
   @param[in] n Number of connections.
*/
static void sock_put(sockinfo_t **ps, int n){
	for(int i=0; i<n; i++){
		LOCK(lock);
		int nref=--ps[i]->nref;
		UNLOCK(lock);
		if(!nref) sockinfo_free(ps[i]);
	}
	free(ps);
}
/**
   Remove a connection from the list and drop the reference of the list. lock must be held.
   Drawing is disabled when the last connection is removed so that drawdaemon is not relaunched;
   draw_add() enables it again.

   @param[in,out] p Drawdaemon connection.
   @param[in] reuse Whether to send the socket to the scheduler for reuse when it is freed.
   @return The remaining number of references. The caller frees the connection if 0.
*/
static int sock_remove_locked(sockinfo_t *p, int reuse){
	if(!p->removed){
		for(sockinfo_t **curr=&sock_draws; *curr; curr=&(*curr)->next){
			if(*curr==p){
				*curr=p->next;
				break;
			}
		}
		p->next=NULL;
		p->removed=1;
		p->reuse=reuse;
		p->nref--;
		if(!sock_draws){
			dbg("no drawdaemon is connected. set draw_disabled=1\n");
			SET_DRAW_DISABLED(1);//do not try to restart drawdaemon
		}
	}
	return p->nref;
}
/**
   Remove a connection after a write failure. The caller holds a reference to it.

   @param[in,out] p Drawdaemon connection.
*/
static void sock_remove(sockinfo_t *p){
	LOCK(lock);
	sock_remove_locked(p, 0);
	UNLOCK(lock);
}

/**
   Launch drawdaemon with one end of a socket pair. Sets draw_disabled if the socket pair cannot be created.

   @return The other end of the socket pair, or -1 on failure.
*/
static int launch_drawdaemon(){
	int sv2[2];//socket pair for communication.
	/*one end of sv2 will be passed back to call, the other end of sv2 will be passed to drawdaemon.*/
	if(!socketpair(AF_UNIX, SOCK_STREAM, 0, sv2)){
		char arg1[20];
		snprintf(arg1, 20, "%d", sv2[1]);
		const char *args[3]={"drawdaemon", arg1, NULL};
		
		if(spawn_process("drawdaemon", args, NULL)<0){
			warning("spawn drawdaemon failed\n");
			close(sv2[0]);
			sv2[0]=-1;
		}
		close(sv2[1]);
	} else{
		perror("socketpair");
		warning("socket pair failed, cannot launch drawdaemon, set draw_disabled=1\n");
		SET_DRAW_DISABLED(1);
		sv2[0]=-1;
	}
	return sv2[0];
}

/**
   A helper routine can be called in the early stage to launch drawdaemon. Deprecated.
*/
void draw_helper(void){
	if(draw_direct){
		info("draw_direct=1, skip draw_helper\n");
		return;
	}
	if(sock_helper>-1){
		info("draw_helper is already running.\n");
		return;
	}
	int sv[2];
	if(socketpair(AF_UNIX, SOCK_STREAM, 0, sv)){
		perror("socketpair");
		warning("socketpair failed, disable draw_helper.\n");
		draw_direct=1;
		return;
	} else{
		info("draw_helper started\n");
	}
	pid_t pid=fork();
	if(pid<0){
		close(sv[0]);
		close(sv[1]);
		warning("Fork failed. Return.\n");
		return;
	}
	if(pid){//Parent 
		sock_helper=sv[0];
		close(sv[1]);
	} else{//Child 
		close(sv[0]);
		int cmd;
		while(!streadint(sv[1], &cmd)){
			int sd=launch_drawdaemon();
			if(stwritefd(sv[1], sd)){
				warning("write %d to sv[1] failed\n", sd);
			}
		}
		close(sv[1]);
		_exit(0);//shall never return.
	}
}
/**
   Open a connection to drawdaemon if none is connected. Connections may also be added externally with draw_add().
   Tries to reuse an idle drawdaemon via the scheduler, then to launch one. Sets draw_disabled on failure.

   @return 0 if a drawdaemon is connected, nonzero otherwise.
*/
static int get_drawdaemon(){
	signal(SIGPIPE, SIG_IGN);
	//lock is held throughout so that only one drawdaemon is launched. No listener waits for it as the list is empty.
	LOCK(lock);
	if(sock_draws){//drawdaemon already connected
		UNLOCK(lock);
		return 0;
	}
	if(DRAW_DISABLED){
		UNLOCK(lock);
		return -1;
	}
	int DRAW_NOREUSE=0;
	READ_ENV_INT(DRAW_NOREUSE, 0, 1);//if ==1, do not reuse previous drawdaemon
	if(DRAW_NOREUSE){
		draw_id=getppid()%10000;
	}
#if __APPLE__
	const char* display=":0";//always available
#else
	const char* display=getenv("DISPLAY"); 
	if(display&&!strlen(display)) display=NULL;
	if(!display){
		display=getenv("WAYLAND_DISPLAY"); 
		if(display&&!strlen(display)) display=NULL;
	}
#endif
	int sock=-1;
	//First try reusing existing idle drawdaemon with the same id.
	while(sock==-1 && !scheduler_socket(-1, &sock, draw_id)){
		//test whether received drawdaemon is still running
		if(WRITECMD(sock, DRAW_INIT, 0)){
			dbg("received socket=%d is already closed.\n", sock);
			close(sock);
			sock=-1;
		}else{
			dbg("received socket=%d is ok.\n", sock);
		}
	}
	if(sock==-1	&& !scheduler_socket(0, &sock, draw_id)){
		dbg("launch using scheduler: sock=%d\n", sock);
	}
	if(sock==-1 && display){//try launch locally
		if(draw_direct||sock_helper<=-1){//directly fork and launch
			TIC;tic;
			sock=launch_drawdaemon();
			toc2("Directly launch drawdaemon");
		} else{//use helper to launch
			if(stwriteint(sock_helper, draw_id)||streadfd(sock_helper, &sock)){
				sock=-1;
				SET_DRAW_DISABLED(1);
				close(sock_helper);
				sock_helper=-1;
				warning("Unable to talk to the helper to launch drawdaemon. set draw_disabled=1.\n");
			}else{
				dbg("launch using sock helper: sock=%d\n", sock);
			}
		}
	}
	//prevent hang. too small timeout will prevent large data from passing through.
	if(sock!=-1 && socket_send_timeout(sock, 60)){
		close(sock);
		sock=-1;
	}
	if(sock!=-1 && draw_hello(sock)){
		sock=-1;//draw_hello() closes sock on failure.
	}
	if(sock==-1){
		SET_DRAW_DISABLED(1);
		warning("Unable to open drawdaemon. Disable drawing. set draw_disabled=1\n");
	}else{
		draw_insert_locked(sock);
	}
	UNLOCK(lock);
	return sock==-1;
}
/**
   Tell drawdaemon that this client will no long use the socket. Send the socket to scheduler for future reuse.
   A connection that another thread is using is closed when that thread is done with it.

   @param[in] reuse Whether to send the sockets to the scheduler for reuse.
*/
void draw_final(int reuse){
	//Called from other threads or a signal handler. lock is only held briefly, but give up if it stays
	//held (e.g., by the thread the signal handler interrupted) instead of deadlocking.
	int locked=0;
	for(int itry=0; itry<100 && !(locked=!TRYLOCK(lock)); itry++){
		usleep(1000);
	}
	if(!locked) return;
	sockinfo_t *pfree=NULL;//connections no longer referenced
	if(sock_draws){
		while(sock_draws){
			sockinfo_t *p=sock_draws;
			if(!sock_remove_locked(p, reuse)){
				p->next=pfree;
				pfree=p;
			}
		}
		dbg("draw_final. set draw_disabled=1\n");
		SET_DRAW_DISABLED(1);//do not try to restart drawdaemon
	}
	UNLOCK(lock);
	while(pfree){
		sockinfo_t *p=pfree;
		pfree=p->next;
		sockinfo_free(p);
	}
}

/**
   Check whether we need to draw current page. True if
   1) is current page.
   2) when draw_single is not set.
   3) pause must not be set set.
   If the page does not yet exist in the list, it is inserted and an empty page is sent instead.

   @param[in,out] ps Drawdaemon connection. Its list of pages is updated. The caller holds a reference.
   @param[in] fig Category of the figure.
   @param[in] fn Name of the figure. NULL to check fig only.
   @return 0: do not draw. 1: always draw. 2: draw if lock success.
*/
static int check_figfn(sockinfo_t *ps, const char* fig, const char* fn){
	if(DRAW_DISABLED) return 0;
	int ans=0;//default is false
	int empty=0;
	LOCK(lock);
	if(ps->removed||ps->pause){
		ans=0;
	}else if(!(draw_single==1 && ps->draw_single==1)){
		ans=1;
	}else{
		list_t* child=0;
		list_search(&ps->list, &child, fig, 1);
		int found=0;
		if(child){
			if(fn){
				found=list_search(&child->child, NULL, fn, 1);
			} else{//don't check fn if not set
				found=1;
			}
		}
		if(!found){//page is not found
			empty=1;
		} else{//page is found
			char** figfn=ps->figfn;
			if(!mystrcmp(figfn[0], fig)){
				if(!fn){
					ans=1;//draw without test lock
				} else if(!mystrcmp(figfn[1], fn)){
					ans=2;//draw if lock success
				}
			}
		}
	}
	UNLOCK(lock);
	if(empty){
		plot_empty(ps, fig, fn);
	}
	return ans;
}

/**
   Check whether what we are drawing is current page of any drawdaemon.

   @param[in] fig Category of the figure.
   @param[in] fn Name of the figure. NULL to check fig only.
   @return 0: do not draw. 1: draw. 2: current page and draw is not busy.
*/
int draw_current(const char* fig, const char* fn){
    int current=0;
	if(DRAW_DISABLED){
        current=0;
    }else if(draw_single!=1){
        current=1;
    }else{
		int n=0;
		sockinfo_t **ps=sock_get(&n);
		sockinfo_t *pc=NULL;
		for(int i=0; i<n; i++){
            if((current=check_figfn(ps[i], fig, fn))){
				pc=ps[i];
                break;
            }
        }
        if(current==2){//check whether draw is busy
			int busy=TRYLOCK(pc->wlock);
			if(!busy) UNLOCK(pc->wlock);
			int nskip=0, nplot=0;
			LOCK(lock);
			if(busy){
				pc->nskip++;
				nplot=pc->nplot;
				pc->nplot=0;
			}else{
				pc->nplot++;
				nskip=pc->nskip;
				pc->nskip=0;
			}
			UNLOCK(lock);
			if(busy){
                current=0;
                if(nplot) dbg2("Skip after plot %d times\n", nplot);
            } else{
				if(nskip) dbg2("Resume after skip %d times\n", nskip);
            }
        }
		sock_put(ps, n);
    }
	return current;
}
/**
   Same as draw_current() with fn specified by printf-style format.

   @param[in] fig Category of the figure.
   @param[in] format printf style format of the figure name, followed by its arguments.
   @return See draw_current().
*/
int draw_current_format(const char *fig, const char *format,...){
	format2fn;
	return draw_current(fig, fn);
}
/**
   Send an empty page with category fig and name fn to the drawdaemon
   connected via ps so that the page appears in the GUI.

   @param[in,out] ps Drawdaemon connection. Removed on write failure. The caller holds a reference.
   @param[in] fig Category of the figure.
   @param[in] fn Name of the figure.
   @return 0 on success, -1 on write failure (the connection is removed), 1 if serialization fails.
*/
static int plot_empty(sockinfo_t *ps, const char *fig, const char *fn){
	char *buf=0;
	int ans=0;
	size_t bufsize=0;
	FILE *fbuf=open_memstream(&buf,&bufsize);
	FWRITECMDINT(DRAW_ENTRY, 0);
	FWRITEINT(DRAW_START);
	FWRITECMDINT(DRAW_FLOAT,sizeof(real));
	FWRITECMDSTR(DRAW_FIG,fig);
	FWRITECMDSTR(DRAW_NAME,fn);
	FWRITEINT(DRAW_END);
end2:
	BUF_POSTPROC;
	//do not use send_buf here 
	if(bufsize && !ans){
		block_signal(1);//do not interrupt a message
		LOCK(ps->wlock);
		if(ps->failed){//already reported and removed
			ans=-1;
		}else if(stwrite(ps->fd,buf,bufsize)){
			info("write to %d failed: %s\n",ps->fd,strerror(errno));
			ps->failed=1;
			ans=-1;
		}
		UNLOCK(ps->wlock);
		block_signal(0);
		if(ans==-1) sock_remove(ps);
	}
	free_default(buf);
	return ans;
}
/**
   Send the serialized plot data in buf (of bufsize bytes) to all connected
   drawdaemons that need page fig/fn (always send if always is set).

   @param[in] fig Category of the figure.
   @param[in] fn Name of the figure.
   @param[in] buf Serialized plot data.
   @param[in] bufsize Size of buf in bytes.
   @param[in] always Whether to send regardless of whether the page is current.
   @return 0 on success, -1 if writing to any drawdaemon failed.
*/
static int send_buf(const char *fig, const char *fn, char *buf, size_t bufsize, int always){
	int ans=0;
	int n=0;
	sockinfo_t **ps=sock_get(&n);
	for(int i=0; i<n; i++){
		sockinfo_t *p=ps[i];
		/*Draw only if 1) first time (check with check_figfn), 2) is current active*/
		int needed_i=always?1:check_figfn(p, fig, fn);
		if(needed_i==2){
			if(TRYLOCK(p->wlock)){//line busy
				needed_i=0;
			}
		}else if(needed_i){
			LOCK(p->wlock);
		}
		if(needed_i){
			int failed=0;
			block_signal(1);//do not interrupt a message
			if(use_udp){
				error("To be implemented\n");//use sendmmsg with GSO is fastest.
			} else if(p->failed){//another thread failed to write to it: it is already reported and removed
				ans=-1;
			} else if(stwrite(p->fd, buf, bufsize)){
				info("write to %d failed: %s\n", p->fd, strerror(errno));
				p->failed=1;
				failed=1;
			}
			block_signal(0);
			UNLOCK(p->wlock);
			if(failed){
				ans=-1;
				sock_remove(p);
			}
		}
	}
	sock_put(ps, n);
	return ans;
}
typedef float dtype;
/**
   Plot an image, points, or curves as specified in data, and optionally circles.
   Connects to drawdaemon if not yet.

   @param[in] fig Category of the figure
   @param[in] data The data to plot: image, points (loc), curves (dc or dd), circles.
   @param[in] opts The options: value limits, axis limits, style, legend, title, labels, always, etc.
   @param[in] format printf style format of the subcategory (name) of the plot, followed by its arguments.
   @return 0 if succeeded or nothing to draw, -1 if sending failed, 1 if serialization failed.
*/
int draw(const char* fig, const plot_data data, const plot_opts_t opts, const char* format, ...){
	if(DRAW_DISABLED) return 0;
	format2fn;

	int ans=0;
	if(!get_drawdaemon()){
		int needed=opts.always?1:0;
		if(needed!=1){
			int n=0;
			sockinfo_t **ps=sock_get(&n);
			for(int i=0; needed!=1 && i<n; i++){
				/*Draw only if 1) first time (check with check_figfn), 2) is current active*/
				int needed_i=check_figfn(ps[i], fig, fn);
				if(needed_i){
					//dbg("%s %s: %d\n", fig, fn, needed_i);
					if(!needed||needed==3){
						needed=needed_i;
					}
				}
			}
			sock_put(ps, n);
		}
		char* buf=0;
		size_t bufsize=0;
		if(needed){
			//When using UDP, we need to serialize the data instead of writing like a FILE
			//Use open_memstream to serialize and f_openmem for de-serialize
			//To be able to handle the data in forward/backward compatible way,
			//each segment is composed of 1) the length of bytes (int), 2) command name (int), 3) payload
			FILE* fbuf=open_memstream(&buf, &bufsize);
			FWRITECMDINT(DRAW_ENTRY, 0);
			FWRITEINT(DRAW_START);
			FWRITECMDSTR(DRAW_FIG, fig);
			FWRITECMDSTR(DRAW_NAME, fn);
			FWRITECMDINT(DRAW_FLOAT, sizeof(real));
			if(data.image){
				if(sizeof(real)!=sizeof(dtype)) FWRITECMDINT(DRAW_FLOAT, sizeof(dtype));
				//FWRITEARR(data.image->p, nlen2);
#define MAXNX 1024 //downsample if bigger.
				const dmat *p=data.image;
				long xstep=(NX(p)+MAXNX-1)/MAXNX;
				long ystep=(NY(p)+MAXNX-1)/MAXNX;
				int nx2=(int)(NX(p)/xstep);
				int ny2=(int)(NY(p)/ystep);
				dtype *tmp=mycalloc(nx2*ny2, dtype);
				const uint32_t imgid=data.image->id&0xFFFF;
				for(int iy=0; iy<ny2; iy++){
					dtype *pout=tmp+iy*nx2;
					if(imgid==M_REAL){
						const dmat *pd=dmat_cast(data.image);
						const real *pin=P(pd)+iy*ystep*NX(pd);
						for(int ix=0; ix<nx2; ix++){
							pout[ix]=(dtype)pin[ix*xstep];
						}
					}else if(imgid==M_FLT){
						const smat *pd=smat_cast(data.image);
						const float *pin=P(pd)+iy*ystep*NX(pd);
						for(int ix=0; ix<nx2; ix++){
							pout[ix]=(dtype)pin[ix*xstep];
						}
					}else if(imgid==M_COMP){//convert complex numbers to real.
#define COMP_TO_REAL(ctype)\
switch(ctype){\
	case 0:\
		for(int ix=0; ix<nx2; ix++){\
			pout[ix]=(dtype)cabs(pin[ix*xstep]);\
		}\
		break;\
	case 1:\
		for(int ix=0; ix<nx2; ix++){\
			pout[ix]=(dtype)atan2(cimag(pin[ix*xstep]), creal(pin[ix*xstep]));\
		}\
		break;\
	case 2:\
		for(int ix=0; ix<nx2; ix++){\
			pout[ix]=(dtype)creal(pin[ix*xstep]);\
		}\
		break;\
	case 3:\
		for(int ix=0; ix<nx2; ix++){\
			pout[ix]=(dtype)cimag(pin[ix*xstep]);\
		}\
		break;\
	}	
						const cmat *pc=cmat_cast(data.image);
						const comp *pin=P(pc)+iy*ystep*NX(pc);
						COMP_TO_REAL(opts.ctype);
					}else if(imgid==M_ZMP){
						const zmat *pc=zmat_cast(data.image);
						const fcomplex *pin=P(pc)+iy*ystep*NX(pc);
						COMP_TO_REAL(opts.ctype);
					}
				}
				int32_t header[2];
				header[0]=nx2;
				header[1]=ny2;
				size_t nlen1=sizeof(header);
				size_t nlen2=sizeof(dtype)*nx2*ny2;
				FWRITEINT(DRAW_DATA);
				FWRITEARR(header, nlen1);
				FWRITEARR(tmp, nlen2);
				free(tmp);
				if(sizeof(real)!=sizeof(dtype)) FWRITECMDINT(DRAW_FLOAT, sizeof(real));
				//zlimpair takes priority. Otherwise zlim is used as [-zlim, zlim].
				const real zlim[2]={opts.zlimpair[0]!=opts.zlimpair[1]?opts.zlimpair[0]:-opts.zlim,
					opts.zlimpair[0]!=opts.zlimpair[1]?opts.zlimpair[1]:opts.zlim};
				if(zlim[0]!=zlim[1]){
					FWRITECMDARR(DRAW_ZLIM, zlim, sizeof(real)*2);
				}
				if(opts.zlog){
					FWRITECMDINT(DRAW_ZLOG, opts.zlog);
				}
			}else{//points or lines
				const int ngroup=(data.dc && (data.ngroup>PN(data.dc)||data.ngroup==0))?(int)PN(data.dc):(data.ngroup?data.ngroup:1);
				if(data.loc){/*there are points to plot. */
					for(int ig=0; ig<ngroup; ig++){
						long nlen=data.loc[ig]->nloc;
						if(data.maxlen && data.maxlen<nlen) nlen=data.maxlen;
						FWRITEINT(DRAW_POINTS);
						FWRITEINT((int)nlen);
						FWRITEINT(2);
						FWRITEINT(1);
						FWRITEARR(data.loc[ig]->locx, sizeof(real)*nlen);
						FWRITEARR(data.loc[ig]->locy, sizeof(real)*nlen);
					}
					if(data.dc){
						warning("both loc and dc are specified, ignore dc.\n");
					}
				} else if(data.dc || data.dd){
					for(int ig=0; ig<ngroup; ig++){
						dmat* p=data.dc?P(data.dc, ig):data.dd[ig];
						long nx=NX(p);
						long ny=NY(p);
						if(nx==1 && ny>1){
							nx=ny;
							ny=1;
						}
						if(data.maxlen&&data.maxlen<nx) nx=data.maxlen;
						FWRITEINT(DRAW_POINTS);
						FWRITEINT((int)nx);//number of points
						FWRITEINT((int)ny);//number of numbers per point. 1 or 2.
						FWRITEINT(0);//square plot or not
						if(nx && ny){
							FWRITEARR(P(p), nx*ny*sizeof(real));
						}
					}
				} else {
					warning("Empty plot.\n");
				}
				if(data.dx){
					FWRITEINT(DRAW_DX);
					FWRITEINT(1);
					FWRITEARR(&data.dx, sizeof(real));
				}else if(data.dxs){
					FWRITEINT(DRAW_DX);
					FWRITEINT((int)PN(data.dxs));
					FWRITEARR(P(data.dxs), sizeof(real)*PN(data.dxs))
				}
				if(opts.xylog){
					FWRITECMDARR(DRAW_XYLOG, opts.xylog, sizeof(char)*2);
				}
				if(opts.style){
					FWRITEINT(DRAW_STYLE);
					FWRITEINT(ngroup);
					FWRITEARR(opts.style, sizeof(uint32_t)*ngroup);
				}
				if(opts.legend){
					FWRITEINT(DRAW_LEGEND);
					for(int ig=0; ig<ngroup; ig++){
						FWRITESTR(opts.legend[ig]);
					}
				}
			}
			//common
			if(data.cir){
				if(NX(data.cir)!=4){
					error("Cir should have 4 rows\n");
				}
				FWRITEINT(DRAW_CIRCLE);
				FWRITEINT((int)NY(data.cir));
				FWRITEARR(P(data.cir), sizeof(real)*PN(data.cir));
			}

			if(opts.limit){/*xmin,xmax,ymin,ymax */
				FWRITECMDARR(DRAW_LIMIT, opts.limit, sizeof(real)*4);
			}

			FWRITECMDSTR(DRAW_TITLE, opts.title);
			FWRITECMDSTR(DRAW_XLABEL, opts.xlabel);
			FWRITECMDSTR(DRAW_YLABEL, opts.ylabel);

			FWRITEINT(DRAW_END);
end2:
			BUF_POSTPROC;
		}
		if(bufsize&&!ans){
			ans=send_buf(fig, fn, buf, bufsize, opts.always);
			free_default(buf);
		}
	}
	return ans;
}

#include "loc.h"
#include "loc.h"
/*
  The following routines applies the imagesc_* functions onto
  dmat,cmat,loc,map,etc, data types.

  The first argument is the type of the plot. Plots with the
  same types are grouped into a single tab.

  The last argument is the title of the plot. Plots with the
  same type and title as existing plots will replace the already
  existing plots.
*/
/*
	Compute the graph limit. ox and oy are low left corner of the grid. When plotting, shown on the center of the the lower left "pixel"
	Seperate out to be easily modifiable.
*/
#define LIMIT_SET_X(limit, ox, offset, dx, nx) limit[0]=(ox)+(offset)*fabs(dx); limit[1]=limit[0]+fabs(dx)*(nx);
#define LIMIT_SET_Y(limit, ox, offset, dx, nx) limit[2]=(ox)+(offset)*fabs(dx); limit[3]=limit[2]+fabs(dx)*(nx);

/**
   Mapping the floating point numbers onto screen with scaling similar to matlab
   imagesc.  . see ddraw()
*/

/**
   like ddraw, acting on map object. see ddraw()

   @param[in] fig Category of the figure.
   @param[in] map OPD map to plot.
   @param[in] opts Plot options: zlim, title, labels, always, etc. limit is set from the grid if not set.
   @param[in] format printf style format of the plot name, followed by its arguments.
   @return 1 if the plot is sent to draw(), 0 if skipped (not current page or invalid input).
*/
int draw_map(const char* fig, const map_t* map, plot_opts_t opts, const char* format, ...){
	format2fn;
	if(!map || (!opts.always && !draw_current(fig, fn))) return 0;
	real limit[4];
	if(!opts.limit){
		LIMIT_SET_X(limit, map->ox, 0.5, map->dx, map->nx);
		LIMIT_SET_Y(limit, map->oy, 0.5, map->dy, map->ny);
		opts.limit=limit;
	}
	draw(fig, (plot_data){.image=(const dmat*)map}, opts, "%s", fn);
	return 1;
}
/**
   Plot the loc on the screen. see ddraw()

   @param[in] fig Category of the figure.
   @param[in] loc Coordinate to plot. Its map is created if not yet.
   @param[in] opts Plot options: zlim, title, labels, always, etc. limit is set from the grid if not set.
   @param[in] format printf style format of the plot name, followed by its arguments.
   @return 1 if the plot is sent to draw(), 0 if skipped (not current page or invalid input).
*/
int draw_loc(const char* fig, loc_t* loc, plot_opts_t opts, const char* format, ...){
	format2fn;
	if(!loc || (!opts.always && !draw_current(fig, fn))) return 0;
	loc_create_map(loc);
	int npad=loc->npad;
	long nx=loc->map->nx-npad*2;
	long ny=loc->map->ny-npad*2;
    dmat *opd0=dnew(nx,ny);
	for(long iy=0; iy<ny; iy++){
		for(long ix=0; ix<nx; ix++){
			P(opd0, ix, iy)=(P(loc->map, (ix+npad), (iy+npad))>0);
		}
	}
	real offset=npad+(isfinite(loc->ht)?-0.5:0);//-0.5 means coordinate is at center of pixel. 0 means at corner. saloc is at corner. 
	real limit[4];
	if(!opts.limit){
		LIMIT_SET_X(limit, loc->map->ox, offset, loc->dx, nx);
		LIMIT_SET_Y(limit, loc->map->oy, offset, loc->dy, ny);
		opts.limit=limit;
	}
	draw(fig, (plot_data){.image=opd0}, opts, "%s", fn);
	dfree(opd0);
	return 1;
}

/**
   Plot the opd using coordinate loc. see ddraw()

   @param[in] fig Category of the figure.
   @param[in] loc Coordinate of opd. Its map is created if not yet.
   @param[in] opd OPD defined on loc.
   @param[in] opts Plot options: zlim, title, labels, always, etc. limit is set from the grid if not set.
   @param[in] format printf style format of the plot name, followed by its arguments.
   @return 1 if the plot is sent to draw(), 0 if skipped (not current page or invalid input).
*/
int draw_opd(const char* fig, loc_t* loc, const dmat* opd, plot_opts_t opts, const char* format, ...){
	format2fn;
	if(!loc || !opd || (!opts.always && !draw_current(fig, fn))) return 0;
	if(loc->nloc!=PN(opd)){
		warning("Invalid dimensions. loc has %ld, opd has %ldx%ld\n", loc->nloc, NX(opd), NY(opd));
		return 0;
	}
	dmat* opd0=dnew(0,0);
	loc_embed(opd0, loc, opd, 0, 0);
	real offset=loc->npad+(isfinite(loc->ht)?-0.5:0);//-0.5 means coordinate is at center of pixel. 0 means at corner. saloc is at corner. 
	real limit[4];
	if(!opts.limit && loc->map){
		LIMIT_SET_X(limit, loc->map->ox, offset, loc->dx, opd0->nx);
		LIMIT_SET_Y(limit, loc->map->oy, offset, loc->dy, opd0->ny);
		opts.limit=limit;
	}
	draw(fig, (plot_data){.image=opd0}, opts, "%s", fn);
	dfree(opd0);
	return 1;
}
/**
   Sanitize gradients for plotting

   Set to NaN those where saa<0.01
   Remove tip/tilt if trs is set

   @param[in] gradin Gradients with all x gradients first.
   @param[in] saa Subaperture area. NULL to skip masking.
   @param[in] nsa Number of subapertures.
   @param[in] trs Whether to remove tip/tilt (only for 2 gradients per subaperture).
   @return Gradients with the same shape as gradin. A copy if modified, otherwise a reference. The caller frees it.
*/
static dmat* grad_prep(const dmat *gradin, const dmat *saa, long nsa, int trs){
	long ng=PN(gradin)/nsa;
	dmat *grad=0;
	if((trs && ng==2) || saa){
		grad=ddup(gradin);
	}else{
		grad=dref(gradin); 
	}
	reshape(grad, nsa, ng);
	if(saa){
		for(long isa=0; isa<nsa; isa++){
			if(P(saa, isa)<0.01){
				for(long ig=0; ig<ng; ig++){
					P(grad, isa, ig)=NAN;
				}
			}
		}
	}
	if(trs&&ng==2){//remove tip/tilt
		real gxm=0;
		real gym=0;
		long count=0;
		for(long isa=0; isa<nsa; isa++){
			if(!saa || P(saa, isa)>0.1){
				gxm+=P(grad, isa, 0);
				gym+=P(grad, isa, 1);
				count++;
			}
		}
		if(count){
			gxm/=-count;
			gym/=-count;
		}
		for(long isa=0; isa<nsa; isa++){
			if(!saa||P(saa, isa)>0.1){
				P(grad, isa, 0)+=gxm;
				P(grad, isa, 1)+=gym;
			}
		}
	}
	reshape(grad, NX(gradin), NY(gradin));
	return grad;
}
/**
   Plot gradients, either reconstructed into OPD using CuReD or as x and y gradient maps side by side.

   @param[in] fig Category of the figure.
   @param[in] saloc Subaperture locations.
   @param[in] saa Subaperture area used to mask gradients when grad2opd is set. May be NULL.
   @param[in] gradin Gradients with all x gradients first.
   @param[in] grad2opd Whether to reconstruct OPD with CuReD (requires more than 4 subapertures and 2 gradients each).
   @param[in] trs Whether to remove tip/tilt.
   @param[in] opts Plot options: zlim, title, labels, always, etc. limit is set from the grid if not set.
   @param[in] format printf style format of the plot name, followed by its arguments.
   @return 1 if the plot is sent to draw(), 0 if skipped (not current page or invalid input).
*/
int draw_grad(const char* fig, loc_t* saloc, const dmat *saa, const dmat* gradin, int grad2opd, int trs, plot_opts_t opts,
	const char* format, ...){
	format2fn;
	if(!saloc || !gradin || (!opts.always && !draw_current(fig, fn))) return 0;
	long nsa=saloc->nloc;
	long ng=PN(gradin)/nsa;
	if(nsa<=4||ng!=2) grad2opd=0;

	dmat *grad=grad_prep(gradin, grad2opd?saa:NULL, nsa, trs);
	dmat *phi=0;
	
	dmat *phix=dnew(0, 0);
	dmat *phiy=dnew(0, 0);
	dmat *gx=dnew_do(nsa, 1, P(grad), 0);
	dmat *gy=dnew_do(nsa, 1, P(grad)+nsa, 0);
	loc_embed(phix, saloc, gx, 0, 0);
	loc_embed(phiy, saloc, gy, 0, 0);
	dfree(gx);
	dfree(gy);
	if(grad2opd){
		cure(&phi, phix, phiy, saloc->dx);
	}else{
		phi=dcat(phix, phiy, 1);
	}
	dfree(phix);
	dfree(phiy);

	//This is different from loc_embed. It removes the padding.
	real offset=saloc->npad+(isfinite(saloc->ht)?-0.5:0);//-0.5 means coordinate is at center of pixel. 0 means at corner. saloc is at corner. 
	real limit[4];
	if(!opts.limit){
		LIMIT_SET_X(limit, saloc->map->ox, offset, saloc->dx, phi->nx);
		LIMIT_SET_Y(limit, saloc->map->oy, offset, saloc->dy, phi->ny);
		opts.limit=limit;
	}
	draw(fig, (plot_data){.image=phi}, opts, "%s", fn);
	
	dfree(grad);
	dfree(phi);
	return 1;
}
/**
   Plot opd with coordinate loc where amp is above half of its maximum. see ddraw()

   @param[in] fig Category of the figure.
   @param[in] loc Coordinate of opd. Its map is created if not yet.
   @param[in] opd OPD defined on loc.
   @param[in] amp Amplitude defined on loc.
   @param[in] opts Plot options: zlim, title, labels, always, etc. limit is set from the grid if not set.
   @param[in] format printf style format of the plot name, followed by its arguments.
   @return 1 if the plot is sent to draw(), 0 if skipped (not current page or invalid input).
*/
int draw_opdamp(const char* fig, loc_t* loc, const dmat* opd, const dmat* amp, plot_opts_t opts, const char* format, ...){
	format2fn;
	if(!loc || !opd || !amp || (!opts.always && !draw_current(fig, fn))) return 0;
	if(loc->nloc!=NX(amp)||loc->nloc!=PN(opd)){
		warning("Invalid dimensions. loc has %ld, opd has %ldx%ld, amp has %ldx%ld.\n",
			loc->nloc, NX(opd), NY(opd), NX(amp), NY(amp));
		return 0;
	}
	loc_create_map(loc);

	int npad=loc->npad;
	long nx=loc->map->nx-npad*2;
	long ny=loc->map->ny-npad*2;
	real ampthres;
	dvecmaxmin(P(amp), loc->nloc, &ampthres, 0);
	ampthres*=0.5;
    dmat* opd0=dnew(nx,ny);
	for(long iy=0; iy<ny; iy++){
		for(long ix=0; ix<nx; ix++){
			long ii=P(loc->map, (ix+npad), (iy+npad))-1;
            P(opd0, ix, iy)=(ii>-1&&P(amp, ii)>ampthres)?P(opd, ii):NAN;
		}
	}
	real offset=npad+(isfinite(loc->ht)?-0.5:0);//-0.5 means coordinate is at center of pixel. 0 means at corner. saloc is at corner. 
	real limit[4];
	if(!opts.limit){
		LIMIT_SET_X(limit, loc->map->ox, offset, loc->dx, nx);
		LIMIT_SET_Y(limit, loc->map->oy, offset, loc->dy, ny);
		opts.limit=limit;
	}
	draw(fig, (plot_data){.image=opd0}, opts, "%s", fn);
	dfree(opd0);
	return 1;
}
/**
   Concatenate and plot subaperture images.

   @param[in] fig Category of the figure.
   @param[in] saloc Subaperture locations.
   @param[in] ints Subaperture images: one per subaperture, or a single (TT or PWFS) or 4 (TTF) images.
   @param[in] opts Plot options: zlim, title, labels, always, etc.
   @param[in] format printf style format of the plot name, followed by its arguments.
   @return 1 if the plot is sent to draw(), 0 if skipped (not current page or invalid input).
*/
int draw_ints(const char* fig, const loc_t* saloc, const dcell* ints, plot_opts_t opts, const char* format, ...){
	format2fn;
	if(!saloc || !ints || (!opts.always && !draw_current(fig, fn))) return 0;
	dmat* ints2=0;
	if(NX(ints)==1){//TT or PWFS
		if(P(ints, 0)->nx==P(ints, 0)->ny){//TT
			ints2=dref(P(ints, 0));
		} else{//PWFS
			dcell* ints3=loc_embed_cols(saloc, P(ints, 0));
			if(NX(ints3)*NY(ints3)==4){
				reshape(ints3, 2, 2);
			}
			ints2=dcell2m(ints3);
			dcellfree(ints3);
		}
	} else if(NX(ints)==4){//TTF
		dcell* ints3=dcellref(ints);
		reshape(ints3, 2, 2);
		ints2=dcell2m(ints3);
		dcellfree(ints3);
	} else{
		dcell* ints3=0;
		loc_embed_cell(&ints3, saloc, ints);
		ints2=dcell2m(ints3);
		dcellfree(ints3);
	}
	draw(fig, (plot_data){.image=ints2}, opts, "%s", fn);
	dfree(ints2);
	return 1;
}
