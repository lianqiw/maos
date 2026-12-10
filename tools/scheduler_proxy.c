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
	\file scheduler_proxy.c This file contains proxy code that linkes TCP server
	with websocket client.

	ws_proxy_command: handles command comming from websocket clients. If the
	command is for receiving job list or drawing data, a proxy is setup by
	ws_proxy_add with a helper routine. The data is received by ws_proxy_read
	which calls the helper routine to send the data.

	The built-in websocket server can avoid a proxy and let scheduler directly
	write to the websocket. This is also mediated in this file.

	When a websocket client drops without closing (e.g., the browser loses the
	network), its drawing links are kept for WS_ORPHAN_SEC, queuing what maos
	sends, so that maos keeps drawing. A client reconnecting with DRAW for the
	same pid takes the link over and receives the queue (ws_proxy_adopt).
*/
#ifdef HAVE_CONFIG_H
#include "config.h" 
#endif
#include <unistd.h>
#include <signal.h>
#include <errno.h>
#include <sys/socket.h>
#include <poll.h>
#include "../sys/sys.h"
#include "scheduler.h"

static ws_proxy_t *ws_proxy=NULL;
static int nws_proxy=0;
static void ws_proxy_reset_read(ws_proxy_t *ws);
#define WS_ORPHAN_SEC 60 /**<seconds a drawing link is kept for a reconnecting client after its client dropped*/
#define WS_ORPHAN_MAX (32<<20) /**<drop the oldest droppable messages queued for a dropped client beyond this many bytes*/
/**A message queued for the client of an orphaned link.*/
typedef struct ws_msg_t{
	char *buf;//the message
	int nlen;//length of buf
	int mode;//0: text, 1: binary
	int drop;//may be dropped (large drawing data)
	struct ws_msg_t *next;
}ws_msg_t;
/**
   Free the messages queued for the client of a proxy link.

   @param[in,out] ws The proxy link.
*/
static void ws_proxy_free_queue(ws_proxy_t *ws){
	while(ws->qhead){
		ws_msg_t *m=ws->qhead;
		ws->qhead=m->next;
		free(m->buf);
		free(m);
	}
	ws->qtail=NULL;
	ws->nq=0;
}
/**
   Queue a message for the client of an orphaned link. Beyond WS_ORPHAN_MAX, the
   oldest droppable messages are dropped, as for a slow client (the newer ones
   are kept).

   @param[in,out] ws The proxy link.
   @param[in] buf The message. The queue takes it over.
   @param[in] nlen Length of the message.
   @param[in] mode 0: text, 1: binary.
*/
static void ws_proxy_queue(ws_proxy_t *ws, char *buf, int nlen, int mode){
	ws_msg_t *m=mycalloc(1, ws_msg_t);
	m->buf=buf;
	m->nlen=nlen;
	m->mode=mode;
	m->drop=(mode==1 && nlen>1024);
	if(ws->qtail){
		ws->qtail->next=m;
	}else{
		ws->qhead=m;
	}
	ws->qtail=m;
	if(m->drop) ws->nq+=(size_t)nlen;
	for(ws_msg_t **pp=&ws->qhead; *pp && ws->nq>WS_ORPHAN_MAX;){
		ws_msg_t *p=*pp;
		if(p->drop && p!=m){
			*pp=p->next;
			if(ws->qtail==p){//not reached as m is last
				ws->qtail=NULL;
			}
			ws->nq-=(size_t)p->nlen;
			free(p->buf);
			free(p);
		}else{
			pp=&p->next;
		}
	}
}
/**
   Clear a proxy link: close the socket passed to maos and free the messages
   being received or queued. The socket read from (fd) is not touched.

   @param[in,out] ws The proxy link.
*/
static void ws_proxy_clear(ws_proxy_t *ws){
	if(ws->fd_remote>0) close(ws->fd_remote);//notify maos that the proxy is closed
	ws->fd_remote=-1;
	ws->fd=-1;
	ws_proxy_reset_read(ws);
	ws_proxy_free_queue(ws);
	ws->ismonitor=0;
	ws->extfd=0;
	ws->userdata=NULL;
	ws->pid=0;
	ws->orphan=0;
	ws->ended=0;
}
/**
   Find the proxy link that reads from fd.

   @param[in] fd The socket to read from.
   @return Index into ws_proxy, or -1 if not found.
*/
static int ws_proxy_find(int fd){
	for(int iws=0; iws<nws_proxy; iws++){
		if(fd>=0 && ws_proxy[iws].fd==fd){
			return iws;
		}
	}
	return -1;
}
/**
   Discard a partially received message of a proxy link.

   @param[in,out] ws The proxy link.
*/
static void ws_proxy_reset_read(ws_proxy_t *ws){
	free(ws->rbuf);
	ws->rbuf=NULL;
	ws->nrbuf=0;
	ws->rlen=0;
	ws->nrhead=0;
}
/**
   Add a new proxy link, or replace the existing one with the same fd.

   @param[in] ws Information for the helper routine. ws.fd is the socket to read from.
*/
static void ws_proxy_add(ws_proxy_t ws){
	int jws=-1;
	for(int iws=0; iws<nws_proxy; iws++){
		if(ws_proxy[iws].fd==ws.fd){
			jws=iws;//replace existing entry
			break;
		}
		if(jws==-1 && ws_proxy[iws].fd==-1 && !ws_proxy[iws].orphan){
			jws=iws;//save insert location
		}
	}
	if(jws!=-1){
		ws_proxy_reset_read(&ws_proxy[jws]);//a stale entry with the same fd
		ws_proxy_free_queue(&ws_proxy[jws]);
	}else{
		jws=nws_proxy;
		nws_proxy++;
		ws_proxy_t *tmp=myrealloc(ws_proxy, nws_proxy, ws_proxy_t);
		if(tmp){
			ws_proxy=tmp;
		} else{
			nws_proxy--;
			warning("Unable to allocate memory for ws_proxy\n");
			return;
		}
	}
	ws_proxy[jws]=ws;
	//info_time("ws_proxy_add: fd=%d for %p\n", sock_tcp, userdata);
}
/**
   Remove the proxy links of a client, removing their sockets from listen_port
   and closing the sockets passed to maos.

   @param[in] userdata Parameter to identify the client.
   @param[in] toclose Close the socket if set.
   @param[in] keep_monitor Keep the link of a direct monitor (whose socket is the client itself).
   @param[in] keep_draw Keep the open drawing links for a reconnecting client (see ws_proxy_adopt).
*/
static void ws_proxy_remove_do(void *userdata, int toclose, int keep_monitor, int keep_draw){
	int found=0;
	for(int iws=0; iws<nws_proxy; iws++){
		ws_proxy_t *ws=&ws_proxy[iws];
		if(ws->userdata==userdata && !ws->orphan && !(keep_monitor && ws->ismonitor)){
			found=1;
			if(keep_draw && !ws->ismonitor && !ws->extfd && ws->fd>=0){
				dbg_time("keep drawing link %d of pid %d for %d seconds for the client to reconnect.\n",
					ws->fd, ws->pid, WS_ORPHAN_SEC);
				ws->orphan=myclockd();
				ws->userdata=NULL;
				continue;
			}
			if(ws->ismonitor){
				monitor_remove(ws->fd);
			}
			if(ws->fd>=0 && !ws->extfd){//-1 if the link is already closed by ws_proxy_read
				listen_port_del(ws->fd, toclose, "ws_proxy_remove");
			}
			//info_time("ws_proxy_remove: fd=%d for %p\n", ws->fd, userdata);
			ws_proxy_clear(ws);
		}
	}
	if(!found){
		dbg_time("%p not found.\n", userdata);//ok, may not be registered yet.
	}
}
/**
   Remove all proxy links of a client, removing their sockets from listen_port
   and closing the sockets passed to maos.

   @param[in] userdata Parameter to identify the client.
   @param[in] toclose Close the socket if set.
   @param[in] keep_draw Keep the drawing links for WS_ORPHAN_SEC for a reconnecting client.
   Set when the client dropped without a websocket close.
*/
void ws_proxy_remove(void *userdata, int toclose, int keep_draw){
	ws_proxy_remove_do(userdata, toclose, 0, keep_draw);
}
/**
   Close the orphaned drawing links that no client has taken over within
   WS_ORPHAN_SEC. Called periodically.
*/
void ws_proxy_expire(void){
	const double now=myclockd();
	for(int iws=0; iws<nws_proxy; iws++){
		ws_proxy_t *ws=&ws_proxy[iws];
		if(ws->orphan && now>ws->orphan+WS_ORPHAN_SEC){
			dbg_time("close drawing link %d of pid %d: no client reconnected.\n", ws->fd, ws->pid);
			if(ws->fd>=0){
				listen_port_del(ws->fd, 1, "ws_proxy_expire");
			}
			ws_proxy_clear(ws);
		}
	}
}
/**
   Hand an orphaned drawing link of pid to a client and send it the queued
   messages.

   @param[in] pid The pid that the client asks DRAW for.
   @param[in] ws The client: userdata, forward, and close_client are used.
   @return 1 if a link was taken over, 0 otherwise.
*/
static int ws_proxy_adopt(int pid, const ws_proxy_t *ws){
	if(pid<=0) return 0;
	for(int iws=0; iws<nws_proxy; iws++){
		ws_proxy_t *wo=&ws_proxy[iws];
		if(wo->orphan && wo->pid==pid){
			dbg_time("client %p takes over the drawing link %d of pid %d with %s queued.\n",
				ws->userdata, wo->fd, pid, wo->qhead?"messages":"nothing");
			wo->userdata=ws->userdata;
			wo->forward=ws->forward;
			wo->close_client=ws->close_client;
			wo->orphan=0;
			while(wo->qhead){//if the client fails, its handler keeps the link again (ws_proxy_remove)
				ws_msg_t *m=wo->qhead;
				wo->qhead=m->next;
				wo->forward(m->buf, m->nlen, m->mode, wo->userdata);
				free(m->buf);
				free(m);
			}
			wo->qtail=NULL;
			wo->nq=0;
			if(wo->ended){//the sender is gone: the client does not wait for more data
				void *userdata=wo->userdata;
				void (*close_client)(void *)=wo->close_client;
				if(wo->fd>=0) listen_port_del(wo->fd, 1, "ws_proxy_adopt");
				ws_proxy_clear(wo);
				if(close_client) close_client(userdata);
			}
			return 1;
		}
	}
	return 0;
}
/**
   Obtain the server socket number for the proxy link of a client. The link of
   a direct monitor is skipped as its socket is the client itself.

   @param[in] userdata Parameter to identify the client.
   @return fd for the socket, or -1 if not found.
*/
static int ws_proxy_get_fd(void *userdata){
	for(int iws=0; iws<nws_proxy; iws++){
		if(ws_proxy[iws].userdata==userdata && !ws_proxy[iws].ismonitor && ws_proxy[iws].fd>=0){
			return ws_proxy[iws].fd;
		}
	}
	return -1;
}
/**
   Read from TCP server (scheduler or draw) and forward to the websocket client.

   @param[in] pfd Poll entry of the TCP socket.
   @param[in] flag May be set to -1 to ask the client to close the connection.
   @return -1 to indicate error (the link is closed), 0 otherwise.
*/
static int ws_proxy_read(struct pollfd *pfd, int flag){
	if(!pfd||pfd->fd==-1) return 0;
	const int sock=pfd->fd;
	int iws=ws_proxy_find(sock);
	if(iws<0){
		warning("unable to find ws_proxy entry.\n");
		return -1;
	}
	int ans=0;
	if(flag==-1){//ask client to shutdown
		stwriteint(sock, -1);
		return 0;
	}else if(!(pfd->revents&POLLIN)){//POLLERR, POLLNVAL, or POLLHUP without data. poll() would return immediately again.
		warning_time("revents=%d is received. fd=%d\n", pfd->revents, sock);
		ans=-1;
	}
	//Read only what is available (MSG_DONTWAIT) and forward each message once it is complete, so that a
	//sender that stops in the middle of a message (e.g., maos in a debugger) does not block the scheduler.
	//A message is DRAW_HEARTBEAT (1 int), or DRAW_ENTRY, payload length, and -1 (text) or the draw
	//command (binary), followed by the payload. The client wants the header as well for binary data.
	size_t ntot=0;//limit the amount read in one call so that other sockets are served.
	while(!ans && ntot<(4<<20)){
		ws_proxy_t *ws=&ws_proxy[iws];
		const int nhead=ws->nrhead<(int)sizeof(int)?(int)sizeof(int):(ws->rhead[0]==DRAW_ENTRY?(int)sizeof(ws->rhead):(int)sizeof(int));
		if(!ws->rbuf && ws->nrhead==nhead){//header is complete
			if(ws->rhead[0]==DRAW_HEARTBEAT){//ignored
				ws->nrhead=0;
				continue;
			}else if(ws->rhead[0]!=DRAW_ENTRY){
				warning("cmd=%d is not prefixed by DRAW_ENTRY. close connection.\n", ws->rhead[0]);
				ans=-1;
				break;
			}
			const int nlen=ws->rhead[1];
			const int mode=ws->rhead[2]==-1?0:1;
			if(nlen<0 || nlen>INT_MAX-(int)sizeof(ws->rhead)-1){
				warning_time("invalid length %d, close connection.\n", nlen);
				ans=-1;
				break;
			}
			ws->rlen=mode?nlen+(int)sizeof(ws->rhead):nlen;
			ws->rbuf=mymalloc(ws->rlen+1, char);
			ws->nrbuf=0;
			if(mode){//binary data. the client wants the header as well.
				memcpy(ws->rbuf, ws->rhead, sizeof(ws->rhead));
				ws->nrbuf=(int)sizeof(ws->rhead);
			}
		}
		if(ws->rbuf && ws->nrbuf==ws->rlen){//message is complete
			char *buf=ws->rbuf;
			const int nlen=ws->rlen;
			const int mode=ws->rhead[2]==-1?0:1;
			ws->rbuf=NULL; ws->nrbuf=0; ws->rlen=0; ws->nrhead=0;
			if(mode && ws->rhead[2]==DRAW_PID && nlen>=(int)(sizeof(ws->rhead)+sizeof(int))){
				memcpy(&ws->pid, buf+sizeof(ws->rhead), sizeof(int));//identifies the link for a reconnecting client
			}
			if(ws->orphan){//no client: keep it for a reconnecting one
				ws_proxy_queue(ws, buf, nlen, mode);
				continue;
			}
			const int fail=ws->forward(buf, nlen, mode, ws->userdata);
			if((iws=ws_proxy_find(sock))<0){//the link is removed, e.g., the client is closed.
				free(buf);
				return 0;
			}
			if(fail){//the client dropped: keep the link and the message for a reconnecting client
				ws=&ws_proxy[iws];
				dbg_time("client %p failed. keep drawing link %d of pid %d for %d seconds for it to reconnect.\n",
					ws->userdata, sock, ws->pid, WS_ORPHAN_SEC);
				ws->orphan=myclockd();
				ws->userdata=NULL;
				ws_proxy_queue(ws, buf, nlen, mode);
			}else{
				free(buf);
			}
			continue;
		}
		char *dest;
		size_t nwant;
		if(!ws->rbuf){
			dest=(char*)ws->rhead+ws->nrhead;
			nwant=(size_t)(nhead-ws->nrhead);
		}else{
			dest=ws->rbuf+ws->nrbuf;
			nwant=(size_t)(ws->rlen-ws->nrbuf);
		}
		ssize_t nread=recv(sock, dest, nwant, MSG_DONTWAIT);
		if(nread>0){
			if(!ws->rbuf){
				ws->nrhead+=(int)nread;
			}else{
				ws->nrbuf+=(int)nread;
			}
			ntot+=(size_t)nread;
		}else if(nread<0 && errno==EINTR){
			continue;
		}else if(nread<0 && (errno==EAGAIN || errno==EWOULDBLOCK)){
			break;//wait for more data
		}else{//closed by the sender or error
			ans=-1;
		}
	}
	if(ans){//listen_port closes the socket.
		if(ws_proxy[iws].orphan){//keep the queued messages for a reconnecting client
			ws_proxy[iws].ended=1;
			ws_proxy[iws].fd=-1;
			ws_proxy_reset_read(&ws_proxy[iws]);
			return ans;
		}
		if(ws_proxy[iws].fd_remote>0) close(ws_proxy[iws].fd_remote);
		ws_proxy[iws].fd_remote=-1;
		ws_proxy[iws].fd=-1;
		ws_proxy_reset_read(&ws_proxy[iws]);
		//The link (e.g., drawing from maos) ended. Close the websocket client too, so that
		//it does not keep a connection without data and opens a new one for the next request.
		if(ws_proxy[iws].close_client){
			ws_proxy[iws].close_client(ws_proxy[iws].userdata);
		}
	}
	return ans;
}

/**
   Handle requests (in text format) from websockets client. The format is
   `PID&COMMAND_NAME;` with field separated by & and terminated by ; or \n.
   Several commands may be in one buffer. Supported commands are REMOVE, KILL,
   RESTART, MONITOR, ACTIVE, DRAW, DRAW_FIGFN (`PID&DRAW_FIGFN&fig&fn;`),
   DRAW_PAUSE, DRAW_RESUME, and DRAW_SINGLE. The meaning of PID depends on the
   command: the job pid, the ACTIVE_* value for ACTIVE, or for DRAW the maos
   pid (>0) or the drawing id of a waiting draw() request (<=0, as sent in
   `id&DRAW$`).

   MONITOR registers the client as a monitor that the scheduler writes to with
   ws.send. DRAW creates a socket pair, passes one end to maos or the waiting
   draw() (send_draw_sock) and adds a proxy link that forwards what is
   received on the other end to the client (ws_proxy_read with ws.forward).
   The DRAW_* commands are written to the socket of that link.

   @param[in,out] in The command buffer, with in[len] accessible (normally the
   terminating NUL). Modified in place to separate fields.
   @param[in] len The length of the command buffer, not including the terminating NUL.
   @param[in] ws Information for the helper function to write to websocket client.
*/
void ws_proxy_command(char *in, size_t len, ws_proxy_t ws){
	if(in[len]){
		warning_time("buf string is not terminated\n");
		in[len]=0;//make sure string is null terminated
	}
	char *end=NULL;//find and mark end of current command
	while(len>1){//len excludes the final 0. A remainder of 1 character cannot be a command.
		if(end){//handle command separation
			if(end<in+len){//locate next command
				len-=(end-in);
				in=end;
			} else{
				len=0;
				break;
			}
		}
		char *tmp1=strchr(in, '\n');
		char *tmp2=strchr(in, ';');
		if(tmp1&&(!tmp2||tmp1<=tmp2)){
			*tmp1=0;
			end=tmp1+1;
		} else if(tmp2&&(!tmp1||tmp2<=tmp1)){
			*tmp2=0;
			end=tmp2+1;
		} else{
			end=in+len+1;
		}
		char *sep=strchr(in, '&');
		if(!sep){
			warning_time("Unable to handle cmd: {%.20s}, len={%zu}\n", in, len);
			continue;
		}
		*sep=0;
		int pid=(int)strtol(in, 0, 10);
		*sep='&';
		sep++;

		char *sep2=strchr(sep, '&');
		if(sep2){
			*sep2=0; sep2++;//next entry
		}

		//LOCK(mutex_sch);
		if(!strcmp(sep, "REMOVE")){
			runned_remove(pid);
		} else if(!strcmp(sep, "KILL")){
			info_time("HTTP client send term signal to %5d term signal.\n", pid);
			running_kill(pid);
		} else if(!strcmp(sep, "RESTART")){
			dbg_time("HTTP client request restart job %d\n", pid);
			runned_restart(pid);
		} else if(pid>0 && !strcmp(sep, "MONITOR")){
			if(ws.send){//the scheduler writes to the client directly with ws.send.
				if(!ws.extfd){
					ws.fd=(int)(long)(ws.userdata);
				}
				monitor_add(ws.fd, INT_MIN|1<<2|1<<1, ws.send, ws.userdata);
				ws.ismonitor=1;
				ws_proxy_add(ws);//keep reference so that we can disconnect it when browser disconnects
			}else{//A proxy through a socket to the scheduler itself would block it when the job list does not fit in the socket buffer.
				warning_time("MONITOR requires a direct send function. Ignored.\n");
			}
		} else if(!strcmp(sep, "ACTIVE")){//activity of the user in the browser monitor (ACTIVE_* in pid)
			int iws;//the monitor link of this client. Its fd identifies the monitor (negative with libwebsockets).
			for(iws=0; iws<nws_proxy; iws++){
				if(ws_proxy[iws].userdata==ws.userdata && ws_proxy[iws].ismonitor){
					break;
				}
			}
			if(iws<nws_proxy){
				monitor_activity(ws_proxy[iws].fd, pid);
			}else{
				dbg_time("ACTIVE from a client that is not a monitor is ignored.\n");
			}
		} else if(!strcmp(sep, "DRAW")){
			int sock=ws_proxy_get_fd(ws.userdata);
			if(sock>-1){
				dbg_time("Reopen drawing for %p.\n", ws.userdata);
				ws_proxy_remove_do(ws.userdata, 1, 1, 0);
			}
			if(ws_proxy_adopt(pid, &ws)){//a client reconnecting after it dropped
				continue;
			}

			int sv2[2];//socket pair for communication.
			/*one end of sv2 will be passed back to call, the other end of sv2 will be passed to drawdaemon.*/
			if(!socketpair(AF_UNIX, SOCK_STREAM, 0, sv2)){
				int status=send_draw_sock(sv2[1], pid);
				if(!status){
					streadint(sv2[0], &status);
				}
				if(!status){
					ws.fd=sv2[0];
					ws.fd_remote=-1;//sv2[1] is closed below once passed. Do not close it again in ws_proxy_remove.
					ws.ismonitor=0;
					ws.extfd=0;
					ws_proxy_add(ws);//add proxy first to have higher priority in poll()
					listen_port_add(sv2[0], POLLIN, ws_proxy_read, "ws_proxy_read");
				} else{
					close(sv2[0]);
					warning_time("Failed to request DRAW to maos pid=%d\n", pid);
					if(ws.close_client){//the client does not wait for data that will not come
						ws.close_client(ws.userdata);
					}
				}
				close(sv2[1]);
			} else{
				perror("socketpair");
			}
		
		} else if(!strcmp(sep, "DRAW_FIGFN")){
			char *fig=0, *fn=0;
			if(sep2){
				char *sep3=strchr(sep2, '&');
				fig=sep2;
				if(sep3){
					*sep3=0; sep3++;
					fn=sep3;
					sep2=strchr(sep3, '&');
					if(sep2) *sep2=0;//terminate string
				}
			}
			if(fig&&fn){
				int sock=ws_proxy_get_fd(ws.userdata);
				if(sock>-1){
					if(stwriteint(sock, DRAW_FIGFN)||(fig&&stwritestr(sock, fig))||(fn&&stwritestr(sock, fn))){
						info_time("Send %s {%s} {%s} to draw failed.\n", sep, fig?fig:"", fn?fn:"");
					}
				}
			}
		} else if(!strcmp(sep, "DRAW_PAUSE")){
			int sock=ws_proxy_get_fd(ws.userdata);
			if(sock>-1){
				if(stwriteint(sock, DRAW_PAUSE)){
					info_time("Send %s to draw failed.\n", sep);
				}
			}
		} else if(!strcmp(sep, "DRAW_RESUME")){
			int sock=ws_proxy_get_fd(ws.userdata);
			if(sock>-1){
				if(stwriteint(sock, DRAW_RESUME)){
					info_time("Send %s to draw failed.\n", sep);
				}
			}
		} else if(!strcmp(sep, "DRAW_SINGLE")){
			int sock=ws_proxy_get_fd(ws.userdata);
			if(sock>-1){
				if(stwriteint(sock, DRAW_SINGLE)){
					info_time("Send %s to draw failed.\n", sep);
				}
			}
		} else{
			warning_time("Unable to handle cmd: {%s}, {%.20s}, len={%zu}\n", sep, in, len);
		}
	}
	//UNLOCK(mutex_sch);
}
