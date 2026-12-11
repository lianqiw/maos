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
	\file scheduler_lws.c This file contains routines to use libwebsockets
	handle http connection, serving files, upgrade the connection to websocket,
	and read and write websocket messages.
*/
#ifdef HAVE_CONFIG_H
#include "config.h" 
#endif
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <getopt.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <assert.h>
#include <syslog.h>
#include <sys/time.h>
#include <libwebsockets.h>
#include <poll.h>
//#include "../sys/sys.h"

#include "../sys/mem.h" //make sure memory debugging is used 
#include "../sys/misc.h"
#include "../sys/sockio.h"
#include "../sys/sock.h"
#include "../sys/dlist.h"
#include "../sys/process.h"
#include "scheduler.h"
static struct lws_context *context=0;
/**Number of monitor connections, to give each a unique id as its socket (-2, -3, ...). The socket of
   the connection cannot be used: it is -1 for a websocket over HTTP/2, which also shares the socket.*/
static int lws_nmonitor=0;
/**Maximum size of a websocket frame that is sent. It must be less than 65536 so that the frame header has 4 bytes:
   over HTTP/2, lws_write() puts it with the 9 byte HTTP/2 frame header in the LWS_PRE (16) bytes before the payload.
   With a 10 byte header (65536 or more), it wrote 3 bytes before the buffer and corrupted the heap.*/
const int tx_buffer_size=65535;
static int lws_forward(char *buf, int nlen, int mode, void *userdata);
static int lws_send_text(char *buf, int nlen, int mode, void *userdata);
static void lws_close_client(void *userdata);
/**
   Responder registered with listen_port() to service libwebsockets file
   descriptors.

   @param[in] pollfd Poll entry of the lws socket.
   @param[in] flag -1 destroys the lws context.
   @return Result of lws_service_fd(), or 0 if there is no context or it is destroyed.
*/
static int
lws_respond(struct pollfd *pollfd, int flag){
	if(!context) return 0;
	//info("lws_respond with %d (revents=%d, read=%d, write=%d)\n", pollfd->fd, pollfd->revents, pollfd->revents&POLLIN, pollfd->revents&POLLOUT);
	if(flag==-1){
		dbg_time("flag==-1, call lws_context_destroy on %d\n", pollfd->fd);
		lws_context_destroy(context);//close context.
		context=0;
		return 0;
	} else{
		struct pollfd pollfd2=*pollfd;//lws may call listen_port_add(), which may reallocate the array of pollfd.
		return lws_service_fd(context, &pollfd2);
	}
}
/**
   Check the credentials of an http or websocket request as the built-in server
   does (see http_auth_expected()): the session cookie or basic authentication.

   @param[in] wsi The lws connection.
   @return 1 if authorized, 0 otherwise.
*/
static int lws_authorized(struct lws *wsi){
	char *cookie=NULL;
	char *basic=http_auth_expected(&cookie);
	int ans=0;
	if(!basic){
		warning_time("%s/.aos/htpasswd is missing or shorter than 3 characters. Refuse http access.\n", HOME);
	}else{
		char hdr[4096];
		if(cookie && lws_hdr_copy(wsi, hdr, sizeof(hdr), WSI_TOKEN_HTTP_COOKIE)>0 && strstr(hdr, cookie)){
			ans=1;
		}else if(lws_hdr_copy(wsi, hdr, sizeof(hdr), WSI_TOKEN_HTTP_AUTHORIZATION)>0 && !strcmp(hdr, basic)){
			ans=1;
		}
	}
	free(basic);
	free(cookie);
	return ans;
}
/**
   Reply 401 Unauthorized, which makes the browser ask for the user name and password.

   @param[in] wsi The lws connection.
   @return -1 to close the connection.
*/
static int lws_unauthorized(struct lws *wsi){
	unsigned char buf[LWS_PRE+256];
	unsigned char *start=buf+LWS_PRE, *p=start, *end=buf+sizeof(buf)-1;
	const char *realm="Basic realm=\"Private Area\"";
	if(!lws_add_http_header_status(wsi, HTTP_STATUS_UNAUTHORIZED, &p, end)
		&& !lws_add_http_header_by_token(wsi, WSI_TOKEN_HTTP_WWW_AUTHENTICATE, (const unsigned char *)realm, (int)strlen(realm), &p, end)
		&& !lws_add_http_header_content_length(wsi, 0, &p, end)
		&& !lws_finalize_http_header(wsi, &p, end)){
		lws_write(wsi, start, p-start, (enum lws_write_protocol)(LWS_WRITE_HTTP_HEADERS|LWS_WRITE_H2_STREAM_END));//end the stream for http/2 (with https)
	}
	return -1;
}
/**
   libwebsockets callback for the http protocol. Adds, changes, or removes lws
   file descriptors in listen_port() (external poll) and passes other reasons to
   lws_callback_http_dummy().

   @param[in] wsi The lws connection.
   @param[in] reason Callback reason.
   @param[in,out] user Per session user data.
   @param[in] in Reason dependent data (struct lws_pollargs for poll reasons).
   @param[in] nin Length of in.
   @return 0 on success, or the result of lws_callback_http_dummy().
*/
static int
callback_http(struct lws *wsi, enum lws_callback_reasons reason, void *user, void *in, size_t nin){
	switch(reason){
	case LWS_CALLBACK_ADD_POLL_FD:
	{//this no longer works with latest libwebsockets
		struct lws_pollargs *p=(struct lws_pollargs *)in;
		listen_port_add(p->fd, p->events, lws_respond, "ws");
	}break;
	case LWS_CALLBACK_CHANGE_MODE_POLL_FD:
	{//change_mode maybe folloed by del_poll. 
		struct lws_pollargs *p=(struct lws_pollargs *)in;
		listen_port_add(p->fd, p->events, lws_respond, "ws");
	}break;
	case LWS_CALLBACK_DEL_POLL_FD:{
		struct lws_pollargs *p=(struct lws_pollargs *)in;
		listen_port_del(p->fd, 0, "callback_http");//do not close fd. lws owns it.
	}break;
	case LWS_CALLBACK_FILTER_HTTP_CONNECTION://http request (not websocket): require authentication
		if(!lws_authorized(wsi)){
			return lws_unauthorized(wsi);
		}
		break;
	case LWS_CALLBACK_ADD_HEADERS:{//set the session cookie (as the built-in server) so that websockets are authorized
		char *cookie=NULL;
		char *basic=http_auth_expected(&cookie);
		if(cookie){
			struct lws_process_html_args *args=(struct lws_process_html_args *)in;
			char value[256];
			int n=snprintf(value, sizeof(value), "session=%s; Path=/; Max-Age=315360000; HttpOnly; SameSite=None; Secure", cookie);
			if(n<(int)sizeof(value) && lws_add_http_header_by_name(wsi, (const unsigned char *)"set-cookie:", (const unsigned char *)value, n,
				(unsigned char **)&args->p, (unsigned char *)args->p+args->max_len)){
				warning_time("Unable to add the session cookie\n");
			}
		}
		free(basic);
		free(cookie);
	}break;
	default://let the default handler handle the rest
		return lws_callback_http_dummy(wsi, reason, user, in, nin);
	}
	return 0;
}

typedef struct msg_t{
	dlist list[1];
	char *p;
	double ck;//timing
	int len;//valid payload (exclude LWS_PRE)
	int size;//total memory allocated
	int offset;//offset from the beginning for continuation
	int mode;//0: text, 1: binary
	int drop;//it may be dropped when the client is slow (a large drawing message)
}msg_t;
#define LWS_DROP_MAX (32<<20) /**<drop the oldest droppable (drawing) messages beyond this many bytes pending*/
#define LWS_OUT_MAX (64<<20) /**<close a client with more than this many bytes of other messages pending*/
#define LWS_COUNT_MAX 10000 /**<close a client with more than this many other messages pending*/

struct protocol_t{//per client
	struct lws *wsi;
	dlist *phead;//active proxy data list head
	dlist *ptail;//active proxy data list tail
	int p_count;//messages pending that are not droppable
	size_t nbytes;//bytes pending
	size_t ndrop;//bytes of droppable messages pending
	int fifo;//the monitor protocol (instead of drawing)
	int closing;//close the connection when it is writeable (lws_close_client())
	char *rbuf;//received message, which may arrive in several parts
	size_t nrbuf;//length of rbuf
	int rdrop;//the message being received is too large and is dropped until its final part
};
/**
   Ask libwebsockets to close the connection of a client (ws_proxy_t.close_client).
   It is closed in LWS_CALLBACK_SERVER_WRITEABLE.

   @param[in,out] userdata Per session data (struct protocol_t) of the client.
*/
static void lws_close_client(void *userdata){
	struct protocol_t *pss=(struct protocol_t *)userdata;
	pss->closing=1;
	lws_callback_on_writable(pss->wsi);
	lws_set_timeout(pss->wsi, PENDING_TIMEOUT_CLOSE_SEND, 5);//in case it does not become writeable
}
/**
   Remove a message from the queue of a client and free it.

   @param[in,out] pss Per session data of the client.
   @param[in] msg The message.
*/
static void lws_msg_free(struct protocol_t *pss, msg_t *msg){
	dlist *node=msg->list;
	if(node->prev) node->prev->next=node->next; else pss->phead=node->next;
	if(node->next) node->next->prev=node->prev; else pss->ptail=node->prev;
	if(!msg->drop) pss->p_count--;
	pss->nbytes-=(size_t)msg->len;
	if(msg->drop) pss->ndrop-=(size_t)msg->len;
	free(msg->p);
	free(msg);
}

/**
   libwebsockets callback for the monitor and drawdaemon protocols. Contains code
   for handling websocket connection using libwebsockets. Part of the code is
   copied from test-server.c in libwebsockets.

   Upon connection of a monitor client, the existing job list is requested. Client
   messages are handled by ws_proxy_command(). Queued payloads are written when
   the connection is writable, fragmented into 64 kB frames.

   @param[in] wsi The lws connection.
   @param[in] reason Callback reason.
   @param[in,out] user Per session data (struct protocol_t).
   @param[in,out] in Received message for LWS_CALLBACK_RECEIVE.
   @param[in] nin Length of in.
   @return 0 on success, -1 if writing to the client fails.
*/
static int
callback_maos(struct lws *wsi, enum lws_callback_reasons reason, void *user, void *in, size_t nin){
	struct protocol_t *pss=(struct protocol_t *)user;
	const char *pname=lws_get_protocol(wsi)->name;
	int pending=0;
	switch(reason){
	case LWS_CALLBACK_FILTER_PROTOCOL_CONNECTION://websocket handshake: require authentication
		if(!lws_authorized(wsi)){
			dbg_time("websocket for %s is not authorized\n", pname);
			return -1;
		}
		break;
	case LWS_CALLBACK_ESTABLISHED:
		lwsl_notice("LWS_CALLBACK_ESTABLISHED for %s\n", pname);
		pss->wsi=wsi;
		pss->fifo=!strcmp(pname, "maos-monitor-protocol");
		if(pss->fifo){
			char cmd[11]="1&MONITOR;";
			//the scheduler sends the job list directly to this client with lws_send_text
			ws_proxy_command(cmd, strlen(cmd), (ws_proxy_t){ .fd=-2-(lws_nmonitor++%1000000), .extfd=1, .send=lws_send_text, .userdata=pss });
		}
		break;
	case LWS_CALLBACK_CLOSED://client closed
		lwsl_notice("LWS_CALLBACK_CLOSED for %s\n", pname);
		while(pss->phead){//remove buffer list
			msg_t *pdata=(msg_t*)remove_head(&pss->phead, &pss->ptail);
			free(pdata->p);
			free(pdata);
		}
		free(pss->rbuf); pss->rbuf=NULL; pss->nrbuf=0;
		ws_proxy_remove(pss, 1, 0);
		break;

	case LWS_CALLBACK_PROTOCOL_DESTROY://upon server exits
		lwsl_notice("LWS_CALLBACK_PROTOCOL_DESTROY for %s\n", pname);
		break;

	case LWS_CALLBACK_SERVER_WRITEABLE:
		if(pss->closing){//requested by lws_close_client()
			lws_close_reason(wsi, LWS_CLOSE_STATUS_NORMAL, NULL, 0);
			return -1;
		}
		//Notice that lws_write automatically retries when partial data is sent. No need to handle in user code.
#define CHECK_WRITE_SUCCESS(payload, len, FLAG) \
				if(lws_write(wsi, (unsigned char*)payload+LWS_PRE, len, (enum lws_write_protocol)FLAG)<0){\
					lwsl_err("ERROR: Failed to writing to client %p\n", wsi);\
					return -1;\
				}else

		do{
			pending=0;//continue writing if set
			msg_t* msg=(msg_t*)pss->phead;
			if(msg){//data is pending
				int len=MIN(msg->len-msg->offset, tx_buffer_size);//how much to send. 64kB
				int protocol;
				if(msg->offset+len<msg->len){//partial send
					if(msg->offset){//continuation
						protocol=LWS_WRITE_CONTINUATION|LWS_WRITE_NO_FIN;
					} else{//first frame with continuation
						protocol=msg->mode|LWS_WRITE_NO_FIN;
						msg->ck=myclockd();
					}
				} else{//final segment or no fragmentation.
					if(msg->offset){//continuation
						protocol=LWS_WRITE_CONTINUATION; //final fragment
					} else{
						protocol=msg->mode; //no fragmentation
					}
				}
				CHECK_WRITE_SUCCESS(msg->p+msg->offset, len, protocol){
					if(msg->offset+len==msg->len){//finished
						lws_msg_free(pss, msg);
					} else{
						msg->offset+=len;//wait for next run
					}
				}
				if(pss->phead) pending=1;
			}
		} while(!lws_send_pipe_choked(wsi)&&pending);//lws_send_pipe_choked() check whether you can continue write data
		if(pending){//request further writing
			lws_callback_on_writable(wsi);
		}

		break;

	case LWS_CALLBACK_RECEIVE://receive client message. A long message comes in parts of up to rx_buffer_size.
		if(pss->rdrop || pss->nrbuf+nin>(1<<20)){//drop the whole message, not only the parts received so far
			if(!pss->rdrop) warning_time("message is too large: %zu. drop it.\n", pss->nrbuf+nin);
			free(pss->rbuf); pss->rbuf=NULL; pss->nrbuf=0;
			pss->rdrop=!(lws_is_final_fragment(wsi) && !lws_remaining_packet_payload(wsi));
			break;
		}
		pss->rbuf=myrealloc(pss->rbuf, pss->nrbuf+nin+1, char);
		memcpy(pss->rbuf+pss->nrbuf, in, nin);
		pss->nrbuf+=nin;
		pss->rbuf[pss->nrbuf]=0;
		if(lws_is_final_fragment(wsi) && !lws_remaining_packet_payload(wsi)){//the complete message
			char *buf=pss->rbuf;
			size_t nbuf=pss->nrbuf;
			pss->rbuf=NULL; pss->nrbuf=0;//ready for the next message
			ws_proxy_command(buf, nbuf, (ws_proxy_t){ .forward=lws_forward, .close_client=lws_close_client, .userdata=pss });
			free(buf);
		}
		break;

	default:
		break;
	}

	return 0;

}
static struct lws_protocols protocols[]={ /* first protocol must always be HTTP handler */
	{ "http", callback_http, 0, 0, 0, NULL},
	{"maos-monitor-protocol",callback_maos,sizeof(struct protocol_t),1024,0, 0},
	{"maos-drawdaemon-protocol",callback_maos,sizeof(struct protocol_t), 1024, 0, 0},
	{ NULL, NULL, 0, 0, 0, 0 } /* terminator */
};
static const struct lws_http_mount mount={
	.mountpoint="/",				/* mountpoint URL */
	.origin=SRCDIR "/tools",	/* serve from dir */
	.def="monitor.html",	/* default filename */
	.protocol="http",				/* callback_http adds the session cookie (LWS_CALLBACK_ADD_HEADERS) */
	.origin_protocol=LWSMPRO_FILE,		/* serve with files in a dir */
	.mountpoint_len=1,				/* char count */
};

/**
   Called by scheduler to start the lws web server, which serves files from the
   source tools directory and the websocket protocols.

   @param[in] port Port to listen on.
   @return 0 on success or if already started, -1 on failure.
*/
int start_lws(short port){
	if(context) return 0;
#ifndef LWS_WITH_EXTERNAL_POLL //defined in lws_config.h, which scheduler.c does not include.
	warning_time("libwebsockets is not compiled with external_poll. disabled\n");
	return -1;
#endif
	struct lws_context_creation_info info;
	memset(&info, 0, sizeof info);
	info.port=port;
	//info.iface is not set: listen on all interfaces. Requests are authenticated with the
	//password of the built-in server (lws_authorized()).
	info.protocols=protocols;
	/*this is critical. otherwise UTF-8 error in client.*/
	info.gid=-1;
	info.uid=-1;
	info.mounts=&mount;
	char fn_crt[PATH_MAX];
	char fn_key[PATH_MAX];
	if(!http_ssl_files(fn_crt, fn_key, sizeof(fn_crt))){//use the certificate of the built-in server
#if defined(LWS_WITH_TLS) || defined(LWS_OPENSSL_SUPPORT) //LWS_OPENSSL_SUPPORT for lws before 3
		info.ssl_cert_filepath=fn_crt;
		info.ssl_private_key_filepath=fn_key;
		//accept both http and https on the same port as the built-in server
		info.options|=LWS_SERVER_OPTION_DO_SSL_GLOBAL_INIT|LWS_SERVER_OPTION_ALLOW_NON_SSL_ON_SSL_PORT;
#ifdef LWS_SERVER_OPTION_ALLOW_HTTP_ON_HTTPS_LISTENER //lws 3.2 or later. Otherwise only https is accepted.
		info.options|=LWS_SERVER_OPTION_ALLOW_HTTP_ON_HTTPS_LISTENER;
#endif
		info_time("libwebsockets uses %s for https.\n", fn_crt);
#else
		warning_time("libwebsockets is compiled without TLS. https is not available on port %d.\n", port);
#endif
	}
	context=lws_create_context(&info);
	lws_set_log_level(LLL_ERR|LLL_WARN, NULL);//default is err, warn, notice.
	if(!context){
		lwsl_err("libwebsocket init failed\n");
		return -1;
	}
	return 0;
}
/**
   Queue a message for sending to the websocket client in order. When the client
   is slow, the oldest droppable (drawing) messages are dropped beyond
   LWS_DROP_MAX bytes, and the client is closed if other messages exceed
   LWS_OUT_MAX bytes or LWS_COUNT_MAX messages (a monitor reconnects and
   receives the full status).

   @param[in,out] pss Per session data of the client.
   @param[in] buf The message.
   @param[in] nlen Length of the message.
   @param[in] mode 0: text, 1: binary (LWS_WRITE_TEXT or LWS_WRITE_BINARY).
   @param[in] drop Whether the message may be dropped.
   @return 0 on success, -1 if the client is closed.
*/
static int lws_queue(struct protocol_t *pss, const char *buf, int nlen, int mode, int drop){
	if(pss->closing || nlen<0){
		return -1;
	}
	if(!drop && (pss->p_count>=LWS_COUNT_MAX || pss->nbytes-pss->ndrop+(size_t)nlen>LWS_OUT_MAX)){
		warning_time("too many messages are pending for the client. close it.\n");
		pss->closing=1;
#if LWS_LIBRARY_VERSION_MAJOR >= 3
		lws_set_timeout(pss->wsi, PENDING_TIMEOUT_CLOSE_SEND, LWS_TO_KILL_ASYNC);
#else
		lws_set_timeout(pss->wsi, PENDING_TIMEOUT_CLOSE_ACK, 1);
#endif
		return -1;
	}
	msg_t *pdata=mycalloc(1, msg_t);
	pdata->size=nlen+LWS_PRE;
	pdata->p=(char*)malloc(pdata->size);
	if(nlen) memcpy(pdata->p+LWS_PRE, buf, nlen);
	pdata->len=nlen;
	pdata->mode=mode;
	pdata->drop=drop;
	if(!drop) pss->p_count++;
	pss->nbytes+=(size_t)nlen;
	if(drop) pss->ndrop+=(size_t)nlen;
	add_tail(&pss->phead, &pss->ptail, pdata->list);
	while(pss->ndrop>LWS_DROP_MAX){//drop the oldest droppable message that is not being sent
		msg_t *msg=(msg_t*)pss->phead;
		while(msg && (!msg->drop || msg->offset>0)){
			msg=(msg_t*)msg->list->next;
		}
		if(!msg) break;
		lws_msg_free(pss, msg);
	}
	lws_callback_on_writable(pss->wsi);
	return 0;
}
/**
   Queue a message from the scheduler (monitor_send()) for sending to the
   websocket client. Used for the monitor, so that the scheduler does not write
   to a socket that it reads itself.

   @param[in] buf The message.
   @param[in] nlen Length of the message.
   @param[in] mode 0: text, 1: binary.
   @param[in,out] userdata Per session data (struct protocol_t) of the client.
   @return 0 on success, -1 if the client is closed.
*/
static int
lws_send_text(char *buf, int nlen, int mode, void *userdata){
	return lws_queue((struct protocol_t *)userdata, buf, nlen, mode, 0);
}
/**
   Queue a message from maos (ws_proxy_read) for sending to the websocket
   client. Large binary (drawing) messages are zstd compressed as ws_forward()
   of the built-in server does, and may be dropped when the client is slow.

   @param[in] buf The message.
   @param[in] nlen Length of the message.
   @param[in] mode 0: text, 1: binary (LWS_WRITE_TEXT or LWS_WRITE_BINARY).
   @param[in,out] userdata Per session data (struct protocol_t) of the client.
   @return 0 on success, -1 if the client is closed.
*/
static int
lws_forward(char *buf, int nlen, int mode, void *userdata){
	struct protocol_t *pss=(struct protocol_t *)userdata;
	const int drop=(mode==1 && nlen>1024);
#if HAVE_LIBZSTD
	if(mode==1 && nlen>1024){//The browser detects compressed data.
		size_t nlen3=0;
		char *buf3=(char*)compress_buffer(buf, (size_t)nlen, 0, &nlen3, 1);//do not free. persistent buffer.
		if(buf3 && nlen3<(size_t)nlen){
			return lws_queue(pss, buf3, (int)nlen3, mode, drop);
		}
	}
#endif
	return lws_queue(pss, buf, nlen, mode, drop);
}
