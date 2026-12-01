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
	\file scheduler_http.c This file contains custom web server routines to
	handle http connection, serving files, upgrade the connection to websocket,
	and read and write websocket messages.
*/
#ifdef HAVE_CONFIG_H
#include "config.h" 
#endif
#ifdef HAVE_OPENSSL 
#include <openssl/ssl.h>
#include <openssl/err.h>
#endif
#if HAVE_LIBZSTD
#include <zstd.h>
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <poll.h>
#include <arpa/inet.h>
#include <stdint.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <ctype.h>
#include "../sys/sys.h"
#include "scheduler.h"
#define BUF_SIZE 4096
/**
 * @brief Context for an HTTP connection.
 *
 * Encapsulates transport-specific state and I/O operations for a single
 * HTTP connection so callers can treat plain and TLS-backed sockets
 * uniformly.
 *
 * Responsibilities and semantics:
 *  - Holds the underlying OS file descriptor for the connection.
 *  - Optionally holds a TLS/SSL handle when built with OpenSSL.
 *  - Provides function pointers for receiving and sending data. These
 *    functions should follow conventional POSIX-style semantics:
 *      - Return the number of bytes read/written on success.
 *      - Return 0 to indicate EOF (for recv) where applicable.
 *      - Return -1 on error and set errno (or use a transport-specific
 *        error reporting mechanism).
 *  - The caller is responsible for managing the lifecycle of the fd and
 *    the ssl pointer (closing/freeing them as appropriate).
 *
 * Thread-safety:
 *  - Access to a single http_context_t instance is not guaranteed to be
 *    thread-safe. Synchronize externally if the same context will be used
 *    concurrently from multiple threads.
 *
 * Members:
 *  - fd: File descriptor for the underlying socket/connection.
 *  - ssl: (present only when HAVE_OPENSSL is enabled) Pointer to an
 *         OpenSSL SSL object or equivalent TLS state.
 *  - recv: Pointer to a receive function with signature:
 *          int (*recv)(struct http_context_t *ctx, char *buf, size_t nbuf);
 *          Must read up to nbuf bytes into buf.
 *  - send: Pointer to a send function with signature:
 *          int (*send)(struct http_context_t *ctx, const char *buf, size_t nbuf);
 *          Must write up to nbuf bytes from buf.
 */
/**One message in the output queue of a connection.*/
typedef struct http_out_t{
	struct http_out_t *next;
	char *buf;//the data
	size_t len;//length of buf
	size_t off;//bytes of buf already sent
	int drop;//it may be dropped when the client is slow (a large drawing message)
}http_out_t;
typedef struct http_context_t{
	int fd;
#if HAVE_OPENSSL
	SSL *ssl;
#endif	
	char *auth;//basic auth
	char *cookie;//session cookie
	char *prev;//payload of a fragmented websocket message received so far
	size_t nprev;//length of prev
	int oprev;//opcode of the fragmented message
	char *ibuf;//received data not yet handled: the http request, or websocket frames
	size_t nibuf;//bytes in ibuf
	size_t cibuf;//capacity of ibuf
	http_out_t *ohead;//output queue. It is sent as the socket accepts data (http_flush).
	http_out_t *otail;//last message in the output queue
	size_t nout;//bytes in the output queue
	size_t ndrop;//bytes of droppable messages in the output queue
	int pollout;//POLLOUT is requested from listen_port
	int handshake;//TLS handshake in progress. 1: waiting to read, 2: waiting to write
	int closing;//close the connection once the output queue is sent
	int aborted;//close the connection at the next event (the socket is shut down)
	int (*handler)(struct pollfd*, int);//listen_port handler of the connection
	const char *hname;//name of the handler
}http_context_t;
/*The sockets of the clients are non-blocking, so that a slow or stalled client does not block the scheduler.*/
#define HTTP_DROP_MAX (32<<20) /**<drop the oldest droppable (drawing) messages beyond this many bytes pending*/
#define HTTP_OUT_MAX (64<<20) /**<close a client with more than this many bytes of other messages pending*/
#define HTTP_REQ_MAX 16384 /**<maximum size of an http request header*/
#ifndef MSG_NOSIGNAL
#define MSG_NOSIGNAL 0 /*SIGPIPE is ignored by the scheduler*/
#endif
http_context_t *http_context=NULL;
int nhttp_context=0;
/**
   Find the TLS certificate and key for HTTPS: ~/.aos/HOST.crt and HOST.key,
   where HOST is the host name without the domain. Shared by the built-in
   server and libwebsockets.

   @param[out] fn_crt File name of the certificate.
   @param[out] fn_key File name of the key.
   @param[in] n Size of fn_crt and fn_key.
   @return 0 if both are found, -1 otherwise.
*/
int http_ssl_files(char *fn_crt, char *fn_key, size_t n){
	mysnprintf(fn_crt, n, "%s/.aos/%s.crt", HOME, HOST);
	if(!exist(fn_crt)){
		dbg_time("TLS certificate not found at %s\n", fn_crt);
		return -1;
	}
	mysnprintf(fn_key, n, "%s/.aos/%s.key", HOME, HOST);
	if(!exist(fn_key)){
		warning_time("TLS key not found at %s\n", fn_key);
		return -1;
	}
	return 0;
}
#ifdef HAVE_OPENSSL
/**guard initialization and tell the status. 1: yes. 0 or -1: no. 0: not initialized*/
static int has_ssl=0;
SSL_CTX *ssl_ctx=NULL;
/**
   Initialize the OpenSSL server context once, using the certificate and key in
   ~/.aos/HOST.crt and HOST.key (see http_ssl_files()). Sets has_ssl to
   1 on success and -1 on failure.
*/
void init_ssl(){
	if(has_ssl) return;
	SSL_load_error_strings();
	OpenSSL_add_ssl_algorithms();

	const SSL_METHOD *method = TLS_server_method();  // TLS 1.2/1.3 compatible
	ssl_ctx = SSL_CTX_new(method);
	if (!ssl_ctx) {
		perror("Unable to create SSL context");
		ERR_print_errors_fp(stderr);
		has_ssl=-1;
	}else{
		has_ssl=1;
		do{
			char fn_crt[PATH_MAX];
			char fn_key[PATH_MAX];
			if(http_ssl_files(fn_crt, fn_key, sizeof(fn_crt))){
				warning_time("TLS certificate or key is not found\n");
				has_ssl=-1; break;
			}

			if (SSL_CTX_use_certificate_file(ssl_ctx, fn_crt, SSL_FILETYPE_PEM) <= 0 ||
				SSL_CTX_use_PrivateKey_file(ssl_ctx, fn_key, SSL_FILETYPE_PEM) <= 0) {
				ERR_print_errors_fp(stderr);
				has_ssl=-1; break;
			}
			//the sockets are non-blocking: a write may be partial and is retried from the output queue
			SSL_CTX_set_mode(ssl_ctx, SSL_MODE_ENABLE_PARTIAL_WRITE|SSL_MODE_ACCEPT_MOVING_WRITE_BUFFER);
		}while(0);
		if(has_ssl==-1){
			SSL_CTX_free(ssl_ctx);
			ssl_ctx=NULL;
		}
	}
}
#endif
/**
   Mark an http context as unused: set fd to -1 and free the SSL handle, auth,
   and cookie. The socket itself is not closed.

   @param[in,out] ctx The context.
*/
static void http_context_remove(http_context_t *ctx){
	dbg_time("http_context removed for %d\n", ctx->fd);
#if HAVE_OPENSSL
	if(ctx->ssl){
		SSL_free(ctx->ssl);
	}
#endif
	free(ctx->auth);
	free(ctx->cookie);
	free(ctx->prev);
	free(ctx->ibuf);
	while(ctx->ohead){
		http_out_t *o=ctx->ohead;
		ctx->ohead=o->next;
		free(o->buf);
		free(o);
	}
	memset(ctx, 0, sizeof(*ctx));
	ctx->fd=-1;
}
/**
   Read data that is available without blocking.

   @param[in] ctx The context.
   @param[out] buf Buffer to receive data.
   @param[in] nbuf Size of buf.
   @return Number of bytes read, 0 if no data is available now, or -1 if the connection is closed or failed.
*/
static ssize_t http_read_some(http_context_t *ctx, char *buf, size_t nbuf){
#if HAVE_OPENSSL
	if(ctx->ssl){
		int ans=SSL_read(ctx->ssl, (void*)buf, (int)(nbuf>INT_MAX?INT_MAX:nbuf));
		if(ans>0) return ans;
		int err=SSL_get_error(ctx->ssl, ans);
		return (err==SSL_ERROR_WANT_READ||err==SSL_ERROR_WANT_WRITE)?0:-1;
	}
#endif
	ssize_t ans;
	do{
		ans=recv(ctx->fd, (void*)buf, nbuf, MSG_DONTWAIT);
	}while(ans<0 && errno==EINTR);
	if(ans>0) return ans;
	if(ans<0 && (errno==EAGAIN||errno==EWOULDBLOCK)) return 0;
	return -1;
}
/**
   Write as much data as the socket accepts without blocking.

   @param[in] ctx The context.
   @param[in] buf Data to send. After a partial TLS write, the rest must be sent next.
   @param[in] nbuf Number of bytes to send.
   @return Number of bytes sent (0 if the socket is full), or -1 if the connection failed.
*/
static ssize_t http_write_some(http_context_t *ctx, const char *buf, size_t nbuf){
#if HAVE_OPENSSL
	if(ctx->ssl){
		int ans=SSL_write(ctx->ssl, buf, (int)(nbuf>INT_MAX?INT_MAX:nbuf));//SSL_MODE_ENABLE_PARTIAL_WRITE
		if(ans>0) return ans;
		int err=SSL_get_error(ctx->ssl, ans);
		return (err==SSL_ERROR_WANT_READ||err==SSL_ERROR_WANT_WRITE)?0:-1;
	}
#endif
	ssize_t ans;
	do{
		ans=send(ctx->fd, buf, nbuf, MSG_DONTWAIT|MSG_NOSIGNAL);
	}while(ans<0 && errno==EINTR);
	if(ans>=0) return ans;
	if(errno==EAGAIN||errno==EWOULDBLOCK) return 0;
	return -1;
}
/**
   Request POLLOUT from listen_port while data is pending (or the TLS handshake
   wants to write), and only POLLIN otherwise.

   @param[in,out] ctx The context.
*/
static void http_update_events(http_context_t *ctx){
	const int want=(ctx->ohead||ctx->handshake==2)?1:0;
	if(ctx->handler && want!=ctx->pollout){
		ctx->pollout=want;
		listen_port_add(ctx->fd, POLLIN|(want?POLLOUT:0), ctx->handler, ctx->hname);
	}
}
/**
   Set the listen_port handler of a connection.

   @param[in,out] ctx The context.
   @param[in] handler The handler.
   @param[in] name Name of the handler. Must remain valid (string literal).
*/
static void http_set_handler(http_context_t *ctx, int (*handler)(struct pollfd*, int), const char *name){
	ctx->handler=handler;
	ctx->hname=name;
	ctx->pollout=-1;//force update
	http_update_events(ctx);
}
/**
   Mark the connection for closing. It can be called anywhere, as the connection
   is closed by its own handler: shutting down the socket makes poll() report it.

   @param[in,out] ctx The context.
   @param[in] reason Reason for logging.
*/
static void http_abort(http_context_t *ctx, const char *reason){
	if(!ctx->aborted){
		dbg_time("close %d: %s\n", ctx->fd, reason);
		ctx->aborted=1;
		shutdown(ctx->fd, SHUT_RDWR);
	}
}
/**
   Close a connection: remove its proxy links, the context, and the socket from
   listen_port. Only call it from the handler of the connection.

   @param[in,out] ctx The context.
   @return -1, to be returned by the handler.
*/
static int http_conn_close(http_context_t *ctx){
	const int fd=ctx->fd;
	ws_proxy_remove((void*)(long)fd, 1);
	http_context_remove(ctx);
	listen_port_del(fd, 1, "http_conn_close");
	return -1;
}
/**
   Send queued data as the socket accepts it.

   @param[in,out] ctx The context.
   @return 0 on success (data may remain queued), -1 if the connection failed (it is aborted).
*/
static int http_flush(http_context_t *ctx){
	while(ctx->ohead){
		http_out_t *o=ctx->ohead;
		ssize_t n=http_write_some(ctx, o->buf+o->off, o->len-o->off);
		if(n<0){
			http_abort(ctx, "write failed");
			return -1;
		}else if(n==0){
			break;
		}
		o->off+=(size_t)n;
		if(o->off==o->len){
			ctx->ohead=o->next;
			if(!ctx->ohead) ctx->otail=NULL;
			ctx->nout-=o->len;
			if(o->drop) ctx->ndrop-=o->len;
			free(o->buf);
			free(o);
		}
	}
	http_update_events(ctx);
	return 0;
}
/**
   Queue data for sending and send what the socket accepts now. When the client
   is slow, the oldest droppable (drawing) messages are dropped beyond
   HTTP_DROP_MAX, and the client is closed if other messages exceed
   HTTP_OUT_MAX (a monitor reconnects and receives the full status).

   @param[in,out] ctx The context.
   @param[in] head First part of the message (e.g., a frame header), or NULL.
   @param[in] nhead Length of head.
   @param[in] buf Second part of the message, or NULL.
   @param[in] nbuf Length of buf.
   @param[in] drop Whether the message may be dropped.
   @return 0 on success, -1 if the connection is closed or being closed.
*/
static int http_queue(http_context_t *ctx, const char *head, size_t nhead, const char *buf, size_t nbuf, int drop){
	if(!ctx || ctx->fd<0 || ctx->aborted) return -1;
	http_out_t *o=mycalloc(1, http_out_t);
	o->len=nhead+nbuf;
	o->buf=mymalloc(o->len?o->len:1, char);
	if(nhead) memcpy(o->buf, head, nhead);
	if(nbuf) memcpy(o->buf+nhead, buf, nbuf);
	o->drop=drop;
	if(ctx->otail){
		ctx->otail->next=o;
	}else{
		ctx->ohead=o;
	}
	ctx->otail=o;
	ctx->nout+=o->len;
	if(drop) ctx->ndrop+=o->len;
	if(http_flush(ctx)){
		return -1;
	}
	//Drop the oldest droppable message that is not being sent. The first message is never dropped:
	//after a partial TLS write (SSL_ERROR_WANT_WRITE), OpenSSL holds part of it even if off is 0, and
	//the write must be repeated with the same data, otherwise the stream is corrupted.
	while(ctx->ndrop>HTTP_DROP_MAX && ctx->ohead){
		http_out_t *prev=ctx->ohead, *p=ctx->ohead->next;
		while(p && !p->drop){
			prev=p;
			p=p->next;
		}
		if(!p) break;
		prev->next=p->next;
		if(ctx->otail==p) ctx->otail=prev;
		ctx->nout-=p->len;
		ctx->ndrop-=p->len;
		free(p->buf);
		free(p);
	}
	if(ctx->nout-ctx->ndrop>HTTP_OUT_MAX){
		http_abort(ctx, "too much data is pending for a slow client");
		return -1;
	}
	return 0;
}
/**
   Read the data that is available into ctx->ibuf, which is kept NUL terminated.

   @param[in,out] ctx The context.
   @param[in] nmax Stop reading when ibuf holds this many bytes.
   @return 0 on success, -1 if the connection is closed or failed.
*/
static int http_read_avail(http_context_t *ctx, size_t nmax){
	while(ctx->nibuf<nmax){
		if(ctx->cibuf<ctx->nibuf+4096+1){
			ctx->cibuf=ctx->nibuf+16384+1;
			ctx->ibuf=myrealloc(ctx->ibuf, ctx->cibuf, char);
		}
		size_t nwant=ctx->cibuf-1-ctx->nibuf;
		if(nwant>nmax-ctx->nibuf) nwant=nmax-ctx->nibuf;
		ssize_t n=http_read_some(ctx, ctx->ibuf+ctx->nibuf, nwant);
		if(n<0){
			return -1;
		}else if(n==0){
			break;
		}
		ctx->nibuf+=(size_t)n;
		ctx->ibuf[ctx->nibuf]=0;
	}
	return 0;
}
/**
   Remove the first n bytes of ctx->ibuf.

   @param[in,out] ctx The context.
   @param[in] n Number of bytes.
*/
static void http_consume(http_context_t *ctx, size_t n){
	if(n>=ctx->nibuf){
		ctx->nibuf=0;
	}else{
		memmove(ctx->ibuf, ctx->ibuf+n, ctx->nibuf-n);
		ctx->nibuf-=n;
	}
	if(ctx->ibuf) ctx->ibuf[ctx->nibuf]=0;
}

/**
   Find the http context for a socket.

   @param[in] fd Socket descriptor.
   @return Reference to the context (do not free), or NULL if not found.
*/
static http_context_t *http_context_get(int fd){
	for (int ic=0; ic<nhttp_context; ic++){
		if(http_context[ic].fd==fd){
			return &http_context[ic];
		}
	}
	warning_time("http_context not found for fd=%d\n", fd);
	return NULL;
}
/**
   Create a new file that only the owner can read or write. Used for the
   password and cookie files.

   @param[in] fn The filename.
   @return The opened file, or NULL if it exists already or cannot be created.
*/
static FILE *fopen_private(const char *fn){
	int fd=open(fn, O_WRONLY|O_CREAT|O_EXCL, 0600);
	if(fd<0) return NULL;
	FILE *fp=fdopen(fd, "w");
	if(!fp) close(fd);
	return fp;
}
/**
   Read a line from fp and strip trailing white spaces.

   @param[out] pn Length of the trimmed line.
   @param[in] fp File to read from.
   @return Newly allocated string; the caller frees it. NULL if the line is empty or at EOF/error.
*/
char *read_line_trim(int *pn, FILE *fp){
	char *line=NULL;
	size_t lsize=0;
	ssize_t n=getline(&line, &lsize, fp);
	while(n>=1 && (line[n-1]==0 || isspace((int)line[n-1]))){
		line[n-1]=0; n--;
	}
	if(n<=0){//EOF, error, or empty line
		free(line); line=NULL; n=0;
	}
	*pn=(int)n;
	return line;
}
/**
   The credentials that the browser interface accepts, which are shared by the
   built-in server and libwebsockets: basic authentication of USER with the
   password in ~/.aos/htpasswd, and the session cookie in ~/.aos/htcookie
   (created if missing).

   @param[out] cookie The session cookie, or NULL. The caller frees it.
   @return The expected value of the Authorization header ("Basic " and the
   base64 encoded USER:password), or NULL if there is no valid password. The
   caller frees it.
*/
char *http_auth_expected(char **cookie){
	char *basic=NULL;
	if(cookie) *cookie=NULL;
	char *line=scheduler_password(1);
	int nline=line?(int)strlen(line):0;
	if(nline>2){
		char *user_pass=stradd(USER, ":", line, NULL);
		nline=(int)strlen(user_pass);
		size_t nout=4*((nline+2)/3);
		char *out=mycalloc(nout+1, char);//+1 for the terminating NUL
		base64_encode((const unsigned char*)user_pass, nline, out);
		basic=stradd("Basic ", out, NULL);
		free(user_pass);
		free(out);
	}
	free(line);
	//Create a cookie for easy reauthentication
	if(basic && cookie){
		char fn[PATH_MAX];
		FILE *fp=NULL;
		snprintf(fn, PATH_MAX, "%s/.aos/htcookie", HOME);
		if((fp=fopen(fn, "r"))){
			int n;
			*cookie=read_line_trim(&n, fp);
			fclose(fp);
		}else if((fp=fopen_private(fn))){
			*cookie=generate_session_cookie();
			if(*cookie){
				fprintf(fp, "%s\n", *cookie);
			}
			fclose(fp);
		}
	}
	return basic;
}
/**
   Create an http or https context for fd, overriding the existing one if it
   exists. Also loads basic authentication from ~/.aos/htpasswd and the session
   cookie from ~/.aos/htcookie (created if missing).

   @param[in] fd Socket descriptor of the new connection.
   @return Reference to the context (do not free), or NULL if the protocol is not http or https or https is not supported.
*/
static http_context_t *http_context_create(int fd){
	char buf[5]={0};
	ssize_t len=recv(fd, buf, 4, MSG_PEEK);
	int ishttp=(len==4 && !strcmp(buf, "GET "));
	int ishttps=(len>=3 && buf[0] == 0x16 && buf[1] == 0x03 &&
    		(buf[2] == 0x00 || buf[2] == 0x01 || buf[2] == 0x02 || buf[2] == 0x03));
	if(!ishttp && !ishttps){
		warning_time("Connection is not http or https\n");
		return NULL;
	}
	int jc=-1;
	for (int ic=0; ic<nhttp_context; ic++){
		if(http_context[ic].fd==fd){
			jc=ic;
			http_context_remove(&http_context[jc]);//free ssl, auth, and cookie of the stale context
			break;//found matching
		}else if(http_context[ic].fd==-1 && jc==-1){
			jc=ic;//mark for insertion
		}
	}
	if(jc==-1){
		jc=nhttp_context;
		nhttp_context++;
		http_context=myrealloc(http_context, nhttp_context, http_context_t);
	}
	memset(&http_context[jc], 0, sizeof(http_context_t));
	http_context[jc].fd=fd;
	int flags=fcntl(fd, F_GETFL, 0);//a slow client must not block the scheduler
	if(flags==-1 || fcntl(fd, F_SETFL, flags|O_NONBLOCK)==-1){
		warning_time("Unable to set fd=%d non-blocking\n", fd);
		http_context_remove(&http_context[jc]);
		return NULL;
	}
	if(ishttps){
		int ok=0;
#if HAVE_OPENSSL
		if(has_ssl==0) init_ssl();
		if(ssl_ctx){//the handshake is done by http_tls_accept() as data arrives
			http_context[jc].ssl=SSL_new(ssl_ctx);
			if(http_context[jc].ssl && SSL_set_fd(http_context[jc].ssl, fd)==1){
				http_context[jc].handshake=1;
				ok=1;
			}
		}
#endif
		if(!ok){
			warning_time("HTTPS is not supported\n");
			http_context_remove(&http_context[jc]);//mark the slot as unused
			return NULL;
		}
	}
	dbg_time("http_context created for %d\n", http_context[jc].fd);
	char *basic=http_auth_expected(&http_context[jc].cookie);
	if(basic){
		http_context[jc].auth=stradd("Authorization: ", basic, NULL);
		free(basic);
	}
	//dbg("auth=%s\n", http_context[jc].auth?http_context[jc].auth:"(none)");
	//dbg("cookie=%s\n",http_context[jc].cookie?http_context[jc].cookie:"(none)");
	return &http_context[jc];
}

const int http_padding=16;
/**
   Queue a websocket frame (server frames are not masked).

   @param[in,out] ctx The context.
   @param[in] buf Payload.
   @param[in] nlen Payload length.
   @param[in] opcode 1: text, 2: binary, 8: close, 0xA: pong.
   @param[in] drop Whether the frame may be dropped when the client is slow.
   @return 0 on success, -1 on failure.
*/
static int ws_queue(http_context_t *ctx, const char *buf, size_t nlen, int opcode, int drop){
	unsigned char head[10];
	size_t nhead=2;
	head[0]=(unsigned char)(0x80|opcode);//FIN=1
	if(nlen<126){
		head[1]=(unsigned char)nlen;
	}else if(nlen<=UINT16_MAX){//2 byte length in network byte order
		head[1]=126;
		head[2]=(unsigned char)(nlen>>8);
		head[3]=(unsigned char)(nlen&0xFF);
		nhead=4;
	}else{//8 byte length
		head[1]=127;
		for(int i=0; i<8; i++){
			head[2+i]=(unsigned char)(((uint64_t)nlen>>(56-8*i))&0xFF);
		}
		nhead=10;
	}
	return http_queue(ctx, (const char*)head, nhead, buf, nlen, drop);
}
/**
   Write to websockets (monitor_send and the monitor protocol). The message is
   queued and sent as the client accepts it.

   @param[in] buf Payload.
   @param[in] nlen Payload length.
   @param[in] mode 0: text, 1: binary.
   @param[in] userdata Socket descriptor of the websocket client cast to a pointer.
   @return 0 on success, -1 on failure.
*/
static int ws_send(char *buf, int nlen, int mode, void *userdata){
	http_context_t* ctx=http_context_get((int)(long)userdata);
	if(!ctx || nlen<0){
		return -1;
	}
	return ws_queue(ctx, buf, (size_t)nlen, mode?2:1, 0);
}
#if HAVE_LIBZSTD
/**
   Decompress the zstd frame src into a persistent internal buffer starting at
   dstOffset, growing the buffer as needed.

   @param[in] src Compressed data.
   @param[in] srcSize Number of bytes in src.
   @param[in] dstOffset Offset in the internal buffer to write the output at.
   @param[out] dstSizeOut Decompressed size.
   @return Start of the internal buffer (not including the offset), which must not be freed and is overwritten by the next call, or NULL on error.
*/
void* decompress_buffer(
    const void* src,
    size_t srcSize,
    size_t dstOffset,
    size_t* dstSizeOut
) {
    static void* buf = NULL;
    static size_t bufCap = 0;
    if (!src || !dstSizeOut) return NULL;
    // Determine decompressed size
    unsigned long long decompressedSize = ZSTD_getFrameContentSize(src, srcSize);
    if (decompressedSize == ZSTD_CONTENTSIZE_ERROR) {
        fprintf(stderr, "Not a valid zstd compressed buffer\n");
        return NULL;
    } else if (decompressedSize == ZSTD_CONTENTSIZE_UNKNOWN) {
        fprintf(stderr, "Original size unknown, cannot safely allocate buffer\n");
        return NULL;
    }

    size_t needed = dstOffset + decompressedSize;
    if (bufCap < needed) {
        void* newBuf = realloc(buf, needed);
        if (!newBuf) return NULL;
        buf = newBuf;
        bufCap = needed;
    }

    // Decompress into the buffer at dstOffset
    size_t ret = ZSTD_decompress((char*)buf + dstOffset, bufCap - dstOffset, src, srcSize);
    if (ZSTD_isError(ret)) {
        fprintf(stderr, "ZSTD_decompress error: %s\n", ZSTD_getErrorName(ret));
        return NULL;
    }

    *dstSizeOut = ret;
    return buf;
}
/**
   Compress a buffer using Zstd into a persistent internal buffer starting at
   dstOffset. Automatically reallocates if the buffer is too small.

   @param[in] srcPtr Pointer to source buffer.
   @param[in] srcSize Number of bytes to compress.
   @param[in] dstOffset Offset into the internal destination buffer.
   @param[out] dstSizeOut Compressed size.
   @param[in] level Compression level (1-22).
   @return Start of the internal buffer (not including the offset), which must not be freed and is overwritten by the next call, or NULL on error.
*/
void* compress_buffer(
    const void* srcPtr,
    size_t srcSize,
    size_t dstOffset,
    size_t* dstSizeOut,
    int level
) {
    static void* buf = NULL;       // persistent buffer
    static size_t bufCap = 0;      // current capacity
    if (!srcPtr || !dstSizeOut) return NULL;
    // Ensure persistent buffer is large enough
    size_t needed = dstOffset + ZSTD_compressBound(srcSize);
    if (bufCap < needed) {
        void* newBuf = realloc(buf, needed);
        if (!newBuf) return NULL; // allocation failed
        buf = newBuf;
        bufCap = needed;
    }

    // Compress into the persistent buffer at offset
    char* dstPtr = (char*)buf + dstOffset;
    size_t compressedSize = ZSTD_compress(dstPtr, bufCap - dstOffset, srcPtr, srcSize, level);
    if (ZSTD_isError(compressedSize)) {
        fprintf(stderr, "ZSTD_compress error: %s\n", ZSTD_getErrorName(compressedSize));
        return NULL;
    }
    *dstSizeOut = compressedSize;
    return buf;
}
#endif
/**
   Queue a message from maos (ws_proxy_read) for the websocket client.
   Payloads larger than 1024 bytes are zstd compressed if available.

   @param[in] buf The message.
   @param[in] nlen Length of the message.
   @param[in] mode 0: text, 1: binary.
   @param[in] userdata Socket descriptor of the websocket client cast to a pointer.
   @return 0 on success, -1 on failure.
*/
static int ws_forward(char *buf, int nlen, int mode, void *userdata){
	http_context_t* ctx=http_context_get((int)(long)userdata);
	if(!ctx || nlen<0){
		return -1;
	}
	//large binary (drawing) messages may be dropped for a slow client: the newer ones are kept.
	const int drop=(mode==1 && nlen>1024);
#if HAVE_LIBZSTD
	size_t nlen2=0;
	char* buf2=NULL;//do not free. persistent buffer.
	if(nlen>1024 && (buf2=(char*)compress_buffer(buf, (size_t)nlen, 0, &nlen2, 1))){
		return ws_queue(ctx, buf2, nlen2, mode?2:1, drop);
	}
#endif
	return ws_queue(ctx, buf, (size_t)nlen, mode?2:1, drop);
}
/**
   Queue a websocket close frame with status 1000.

   @param[in] ctx The context. Nothing is done if NULL.
*/
static void ws_write_close(http_context_t* ctx){
	if(!ctx) return;
	const char status[2]={0x3, (char)0xE8};//1000
	if(ws_queue(ctx, status, sizeof(status), 0x8, 0)){
		dbg_time("Send close failed.\n");
	}
}
/**
   Ask the websocket client to close: send a close frame and close the
   connection once it is sent.

   @param[in] userdata Socket descriptor of the websocket client cast to a pointer.
*/
static void ws_close_client(void *userdata){
	http_context_t *ctx=http_context_get((int)(long)userdata);
	if(ctx){
		dbg_time("ask websocket client %d to close\n", ctx->fd);
		ws_write_close(ctx);
		ctx->closing=1;
		if(!ctx->ohead){
			http_abort(ctx, "closed by the server");//the close frame is sent. the handler closes the connection.
		}
	}
}
static int ws_fail(http_context_t *ctx, const char *format, ...) CHECK_ARG(2);
/**
   Log a websocket failure and close the connection. Only call it from the
   handler of the connection.

   @param[in,out] ctx The context.
   @param[in] format printf style format of the message.
   @return -1.
*/
static int ws_fail(http_context_t *ctx, const char *format, ...) {
	format2fn;
	dbg_time("sock %d: %s\n", ctx->fd, fn);
	return http_conn_close(ctx);
}
/**maximum size of a websocket message from a client*/
#define WS_MAX_MSG (1<<20)
/**
   Handle the complete websocket frames in ctx->ibuf: fragmented messages,
   ping, close, and text messages, which are passed to ws_proxy_command().
   Incomplete frames are kept until more data arrives.

   @param[in,out] ctx The context.
   @return 0 on success, -1 if the connection is to be closed (logged by ws_fail).
*/
static int ws_process(http_context_t *ctx){
	const int fd=ctx->fd;
	size_t pos=0;
	int ans=0;
	while(!ans && !ctx->closing && !ctx->aborted){
		const unsigned char *p=(const unsigned char*)ctx->ibuf+pos;
		const size_t avail=ctx->nibuf-pos;
		if(avail<2) break;
		const int FIN=p[0]>>7;
		int opcode=p[0]&0x0F;
		if(!(p[1]&0x80)){//A client must mask all frames sent to the server.
			ans=ws_fail(ctx, "frame is not masked");
			break;
		}
		size_t msg_len=p[1]&0x7F;
		size_t nhead=2;
		if(msg_len>=126){//2 or 8 byte length in network byte order
			const size_t nlen=msg_len==126?2:8;
			if(avail<nhead+nlen) break;
			msg_len=0;
			for(size_t i=0; i<nlen; i++){
				msg_len=(msg_len<<8)|p[nhead+i];
			}
			nhead+=nlen;
		}
		if(opcode>=0x8 && (msg_len>125 || !FIN)){
			ans=ws_fail(ctx, "invalid control frame");
			break;
		}
		if(msg_len>WS_MAX_MSG || ctx->nprev+msg_len>WS_MAX_MSG){
			ans=ws_fail(ctx, "message is too large: %zu", ctx->nprev+msg_len);
			break;
		}
		if(avail<nhead+4+msg_len) break;//wait for the rest of the frame
		const unsigned char *mask=p+nhead;
		char *buf=mymalloc(msg_len+1, char);
		for(size_t i=0; i<msg_len; i++){
			buf[i]=(char)(p[nhead+4+i]^mask[i%4]);
		}
		buf[msg_len]=0;//always terminate string
		pos+=nhead+4+msg_len;
		//dbg_time("FIN=%d, opcode=%d, nprev=%zu, msg_len=%zu\n", FIN, opcode, ctx->nprev, msg_len);
		if(opcode==0x8){//client requests close. reply and close once it is sent.
			free(buf);
			ws_write_close(ctx);
			ctx->closing=1;
			break;
		}else if(opcode==0x9){//client sent a ping. we reply with pong
			ws_queue(ctx, buf, msg_len, 0xA, 0);
			free(buf);
			continue;
		}else if(opcode==0xA){//pong
			free(buf);
			continue;
		}else if(opcode>0x2){
			free(buf);
			ans=ws_fail(ctx, "unknown opcode %d", opcode);
			break;
		}
		//segmentation
		//first segment: FIN=0, opcode=1 or 2
		//middle segment: FIN=0, opcode=0
		//final segment: FIN=1, opcode=0
		if(opcode!=0){//a new message
			if(ctx->prev){
				warning_time("fragmented message is not finished. drop it.\n");
				free(ctx->prev); ctx->prev=NULL; ctx->nprev=0;
			}
			if(!FIN){//first segment
				ctx->prev=buf; ctx->nprev=msg_len; ctx->oprev=opcode;
				buf=NULL;
			}
		}else{//continuation
			if(!ctx->prev){
				free(buf);
				ans=ws_fail(ctx, "unexpected continuation frame");
				break;
			}
			ctx->prev=myrealloc(ctx->prev, ctx->nprev+msg_len+1, char);
			memcpy(ctx->prev+ctx->nprev, buf, msg_len+1); ctx->nprev+=msg_len;
			free(buf); buf=NULL;
			if(FIN){//assemble the final message
				opcode=ctx->oprev;
				buf=ctx->prev;
				msg_len=ctx->nprev;
				ctx->prev=NULL;
				ctx->nprev=0;
			}
		}
		if(buf){//a complete message
			if(opcode==0x1){
				ws_proxy_command(buf, msg_len, (ws_proxy_t){.forward=ws_forward, .close_client=ws_close_client, .userdata=(void*)(long)fd});
			}else{
				warning_time("opcode=%d is not handled\n", opcode);
			}
			free(buf);
		}
	}
	if(!ans){
		http_consume(ctx, pos);
	}
	return ans;
}
/**
   listen_port handler of a websocket client. Reads the available data and
   handles complete frames (ws_process), and sends queued data when the socket
   accepts it.

   @param[in] pfd Poll entry of the websocket client.
   @param[in] flag -1 asks the client to close.
   @return 0 to keep the connection, -1 to close it.
*/
static int ws_receive(struct pollfd *pfd, int flag){
	http_context_t* ctx=http_context_get(pfd->fd);
	if(!ctx){
		return -1;
	}
	if(flag==-1){//server asks the client to close
		ws_write_close(ctx);//best effort
		return ws_fail(ctx, "listen_sock requests shutdown");
	}
	if(ctx->aborted){
		return http_conn_close(ctx);
	}
	if((pfd->revents&POLLOUT) && http_flush(ctx)){
		return http_conn_close(ctx);
	}
	if(pfd->revents&(POLLIN|POLLHUP|POLLERR)){
		const int eof=http_read_avail(ctx, WS_MAX_MSG+14);//14: maximum frame header
		if(ws_process(ctx)){
			return -1;//closed by ws_fail
		}
		if(eof){
			return ws_fail(ctx, "connection is closed");
		}
	}
	if(ctx->aborted || (ctx->closing && !ctx->ohead)){
		return http_conn_close(ctx);
	}
	return 0;
}
/**
   Parse the value of a key from the http header.

   @param[in] buf The http header.
   @param[in] name Name of the key including the colon.
   @return Newly allocated value; the caller frees it. NULL if not found.
*/
char* http_parse_key(const char *buf, const char *name){
	const char *key_start = strstr(buf, name);
	if (!key_start) return 0;
	key_start += strlen(name);
	while (*key_start == ' ') key_start++;
	const char *key_end = strchr(key_start, '\r');
	if (!key_end) return 0;
	return strndup(key_start, key_end-key_start);
}
/**
   Upgrade http connection to websocket. It replaces the handler in listen_port
   by ws_receive(). For the monitor protocol, the client is added as a monitor.

   @param[in] ctx The context.
   @param[in] buf The http request header.
*/
void http_upgrade_websocket(http_context_t *ctx, char *buf) {
	//Sec-WebSocket-Protocol: maos-monitor-protocol
	//dbg2_time("Upgrading %d to websockets\n", fd);
	char *key=http_parse_key(buf, "Sec-WebSocket-Key:");
	char *protocol=http_parse_key(buf, "Sec-WebSocket-Protocol:");
    char accept_src[128];
	char accept_key[64];
    snprintf(accept_src, sizeof(accept_src), "%s258EAFA5-E914-47DA-95CA-C5AB0DC85B11", key?key:"");
	base64_sha1(accept_src, accept_key);
    char resp[256];
    snprintf(resp, sizeof(resp),
             "HTTP/1.1 101 Switching Protocols\r\n"
             "Upgrade: websocket\r\n"
             "Connection: Upgrade\r\n"
             "Sec-WebSocket-Accept: %s\r\n"
			 "Sec-WebSocket-Protocol: %s\r\n\r\n",
             accept_key, protocol?protocol:"chat");
	http_queue(ctx, resp, strlen(resp), NULL, 0, 0);
	http_set_handler(ctx, ws_receive, "ws_receive");//switch to websocket handler
	if(protocol && !strcmp(protocol, "maos-monitor-protocol")){
		char cmd[11]="1&MONITOR;";
		//the client socket belongs to the http server (extfd): the proxy link does not close it.
		ws_proxy_command(cmd, strlen(cmd), (ws_proxy_t){.fd=ctx->fd, .extfd=1, .send=ws_send, .userdata=(void*)(long)(ctx->fd)});
	}
	
	free(protocol);
	free(key);
}
/**
   Send a response with "Connection: close" and close the connection once it
   is sent.

   @param[in] ctx The context. Nothing is done if NULL.
*/
void http_close(http_context_t *ctx){
	if(!ctx) return;
	const char *resp =
		"HTTP/1.1 200 OK\r\n"
		"Content-Type: text/plain\r\n"
		"Content-Length: 12\r\n"
		"Connection: close\r\n"
		"\r\n"
		"Hello world\n";

	http_queue(ctx, resp, strlen(resp), NULL, 0, 0);
	ctx->closing=1;
}

/**
   Handle one http request: check the authentication, upgrade to websocket, or
   send a file from the source tools directory (folders are not allowed for
   security reasons). Responses are queued.

   @param[in,out] ctx The context.
   @param[in,out] buf The request header, NUL terminated. It is modified.
   @return 0 on success, -1 to close the connection.
*/
static int http_request(http_context_t *ctx, char *buf){
	char header[512];
	//info_time("received '%s'\n", buf);
	if (strncmp(buf, "GET ", 4) != 0){
		warning_time("buf shall start with 'GET': '%.20s'. close connection. fd=%d\n", buf, ctx->fd);
		return -1;//error
	}
	int set_cookie=0;
	if(ctx->auth){
		if(ctx->cookie && strstr(buf, ctx->cookie)){//Get cookie, no need to authenticate
			//info("Got correct cookie.\n");
		}else if(strstr(buf, ctx->auth)){//Get basic authentication, set cookie
			//info("Got correct Authorization. Set Set-Cookie: session=%s.\n", ctx->cookie);
			set_cookie=ctx->cookie?1:0;
		}else{
			dbg("Authentication failed. Sending 401 Unauthorized.\n");
			mysnprintf(header, sizeof(header), 
			"HTTP/1.1 401 Unauthorized\r\n"
			"WWW-Authenticate: Basic realm=\"Private Area\"\r\n"
			"Content-Type: text/html; charset=UTF-8\r\n"
			"Content-Length: 85\r\n"
			"Connection: close\r\n"
			"\r\n"
			"<html>\n"
			"<head><title>401 Unauthorized</title></head>\n"
			"<body>Unauthorized</body>\n"
			"</html>");
			http_queue(ctx, header, strlen(header), NULL, 0, 0);
			ctx->closing=1;
			return 0;
		}
	}else{//no valid password. refuse access as the web interface can control jobs.
		warning_time("%s/.aos/htpasswd is missing or shorter than 3 characters. Refuse http access.\n", HOME);
		mysnprintf(header, sizeof(header),
		"HTTP/1.1 403 Forbidden\r\n"
		"Content-Type: text/html; charset=UTF-8\r\n"
		"Content-Length: 79\r\n"
		"Connection: close\r\n"
		"\r\n"
		"<html>\n"
		"<head><title>403 Forbidden</title></head>\n"
		"<body>Forbidden</body>\n"
		"</html>");
		http_queue(ctx, header, strlen(header), NULL, 0, 0);
		ctx->closing=1;
		return 0;
	}
	if (strstr(buf, "Upgrade: websocket")) {//handle upgrade
		http_upgrade_websocket(ctx, buf);
		return 0;
	}
	//send a file
	const char *path = buf + 4;
	const char* close=strstr(buf, "Connection: close")?"Connection: close\r\n":"";
	char *sp = strchr(buf+4, ' ');
	if (!sp){
		return -1;
	}
	*sp = 0;
	if (strcmp(path, "/") == 0){
		path = "/monitor.html";
	}
	if(path[0]=='/'){
		path++;//ignore leading /
	}
	const char *texttype=NULL;
	char fullpath[256];
	FILE *fp=NULL;
	if(strchr(path, '/')){//do not allow directory. return 404.
		//warning("directory is not supported in path: '%s'", path);
		path=NULL;
	}else{//explicit list of all allowed file types
		if(check_suffix(path, ".html") || check_suffix(path, ".htm")){
			texttype="text/html";
		}else if(check_suffix(path, ".css")){
			texttype="text/css";
		}else if(check_suffix(path, ".js")||check_suffix(path, ".jsx")){
			texttype="text/javascript";
		}else if(check_suffix(path, ".jpg")||check_suffix(path, ".jpeg")){
			texttype="image/jpeg";
		}else if(check_suffix(path, ".png")){
			texttype="image/png";
		}else if(check_suffix(path, ".ico")){
			texttype="image/ico";
		}
		if(texttype){
			mysnprintf(fullpath, sizeof(fullpath), "%s/%s", SRCDIR "/tools", path);
			fp = fopen(fullpath, "rb");
		}
	}

	char *content=NULL;
	long size=-1;
	if(fp){
		if(!fseek(fp, 0, SEEK_END) && (size=ftell(fp))>=0 && size<(64L<<20) && !fseek(fp, 0, SEEK_SET)){
			content=mymalloc(size+1, char);
			if((long)fread(content, 1, (size_t)size, fp)!=size){
				free(content); content=NULL;
			}
		}
		fclose(fp);
	}
	if(!content){//send 404
		mysnprintf(header, sizeof(header), "HTTP/1.1 404 Not Found\r\n%sContent-Length: 9\r\n\r\nNot Found", close);
		http_queue(ctx, header, strlen(header), NULL, 0, 0);
	}else{//send file
		if(set_cookie){
			mysnprintf(header, sizeof(header), "HTTP/1.1 200 OK\r\n%sSet-Cookie: session=%s; Path=/; Max-Age=315360000; HttpOnly; SameSite=None; Secure\r\nContent-Type: %s\r\nContent-Length: %ld\r\n\r\n", close, ctx->cookie, texttype, size);
		}else{
			mysnprintf(header, sizeof(header), "HTTP/1.1 200 OK\r\n%sContent-Type: %s\r\nContent-Length: %ld\r\n\r\n", close, texttype, size);
		}
		http_queue(ctx, header, strlen(header), content, (size_t)size, 0);
		free(content);
	}
	if(close[0]!=0){//close connection
		ctx->closing=1;
	}
	return 0;
}
#if HAVE_OPENSSL
/**
   Continue the TLS handshake without blocking, as data arrives.

   @param[in,out] ctx The context.
   @return 0 if the handshake is done or in progress (ctx->handshake), -1 if it failed.
*/
static int http_tls_accept(http_context_t *ctx){
	int ans=SSL_accept(ctx->ssl);
	if(ans==1){
		ctx->handshake=0;
	}else{
		int err=SSL_get_error(ctx->ssl, ans);
		if(err==SSL_ERROR_WANT_READ){
			ctx->handshake=1;
		}else if(err==SSL_ERROR_WANT_WRITE){
			ctx->handshake=2;
		}else{
			unsigned long err2=ERR_get_error();
			dbg_time("SSL_accept failed for %d: %s\n", ctx->fd, err2?ERR_reason_error_string(err2):"connection closed");
			ERR_clear_error();
			return -1;
		}
	}
	http_update_events(ctx);
	return 0;
}
#endif
/**
   HTTP handler callable by listen_port. It continues the TLS handshake, reads
   the request as data arrives, handles complete requests (http_request), and
   sends queued data when the socket accepts it. None of these block, so a slow
   or stalled client does not block the scheduler.

   @param[in] pfd Poll entry of the client socket.
   @param[in] flag -1 asks the client to close.
   @return 0 to keep the connection, -1 (or nonzero) to close it.
*/
int http_handler(struct pollfd *pfd, int flag){
	http_context_t* ctx=http_context_get(pfd->fd);
	if (!ctx) {
		warning_time("http_context_get returned NULL for fd=%d\n", pfd->fd);
		return -1;
	}
	if(flag==-1){
		http_close(ctx);
		return 0;
	}
	if(ctx->aborted){
		return http_conn_close(ctx);
	}
	int doread=pfd->revents&(POLLIN|POLLHUP|POLLERR);
#if HAVE_OPENSSL
	if(ctx->handshake){
		if(http_tls_accept(ctx)){
			return http_conn_close(ctx);
		}
		if(ctx->handshake){
			return 0;//wait for more data
		}
		doread=1;//the request may have arrived with the handshake
	}
#endif
	if((pfd->revents&POLLOUT) && http_flush(ctx)){
		return http_conn_close(ctx);
	}
	if(doread){
		const int eof=http_read_avail(ctx, HTTP_REQ_MAX);
		while(ctx->handler==http_handler && !ctx->closing && !ctx->aborted){
			char *end=ctx->ibuf?strstr(ctx->ibuf, "\r\n\r\n"):NULL;
			if(!end){
				if(ctx->nibuf>=HTTP_REQ_MAX){
					warning_time("http request is too large. close connection. fd=%d\n", ctx->fd);
					return http_conn_close(ctx);
				}
				break;//wait for the rest of the request
			}
			const size_t nreq=(size_t)(end-ctx->ibuf)+4;
			char *req=mymalloc(nreq+1, char);
			memcpy(req, ctx->ibuf, nreq);
			req[nreq]=0;
			http_consume(ctx, nreq);
			const int ans=http_request(ctx, req);
			free(req);
			if(ans){
				return http_conn_close(ctx);
			}
		}
		if(ctx->handler==ws_receive && ws_process(ctx)){//frames that arrived after the upgrade request
			return -1;//closed by ws_fail
		}
		if(eof){
			return http_conn_close(ctx);
		}
	}
	if(ctx->aborted || (ctx->closing && !ctx->ohead)){
		return http_conn_close(ctx);
	}
	return 0;
}
/**
   Responder for listen_port() for a new connection on the http port. Creates an
   http (or https) context for the socket and installs http_handler() for
   subsequent data.

   @param[in] pfd Poll entry of the new connection.
   @param[in] flag -1 closes the connection.
   @return -1 if the protocol is not supported, 0 otherwise.
*/
int http_handshake(struct pollfd *pfd, int flag){
	http_context_t *ctx=http_context_create(pfd->fd);
	if(!ctx){
		warning_time("http_context creat failed for %d, protocol not supported.\n", pfd->fd);
		return -1;
	}
	http_set_handler(ctx, http_handler, "http_handler");
	if(flag==-1){
		http_close(ctx);
		return 0;
	}
	return 0;//the request (or TLS handshake) is handled by http_handler as data arrives
}
