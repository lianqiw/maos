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
#ifndef AOS_TOOLS_SCHEDULER_H
#define AOS_TOOLS_SCHEDULER_H
#ifdef HAVE_CONFIG_H
#include "config.h" 
#endif
#include <poll.h>
typedef struct ws_proxy_t{
	int fd_remote;//socket passed to maos
	int fd;//socket to read from maos
	int ismonitor;//this is a direct monitor server
	int extfd;//fd is the client socket owned by libwebsockets. It is not removed from listen_port.
	int (*send)(char* buf, int nlen, int mode, void *userdata);
	int (*forward)(char *buf, int nlen, int mode, void *userdata);//forward a complete message read from fd to the client
	void (*close_client)(void *userdata);//ask the websocket client to close, e.g., when its link to maos ends.
	void *userdata;
	//state of the message being read from fd, which is read as data arrives (ws_proxy_read)
	int rhead[3];//message header: DRAW_ENTRY, payload length, -1 (text) or draw command (binary)
	int nrhead;//bytes of rhead received
	char *rbuf;//the message being received
	int nrbuf;//bytes of rbuf received
	int rlen;//length of rbuf (payload, plus rhead for binary data)
	//A drawing link whose client dropped without a websocket close (e.g., the browser lost the network) is kept
	//for WS_ORPHAN_SEC, queuing what maos sends, and handed to a client that asks DRAW for the same pid.
	int pid;//pid of the process drawing on the link (from its DRAW_PID message)
	double orphan;//time the client dropped (myclockd()), 0 if the link has a client
	int ended;//the sender closed the link while it is orphaned
	struct ws_msg_t *qhead;//messages queued while orphaned
	struct ws_msg_t *qtail;//last queued message
	size_t nq;//bytes of droppable messages queued
}ws_proxy_t;
void runned_remove(int pid);
void running_kill(int pid);
void runned_restart(int pid);
int  maos_command(int pid, int sock, int cmd);
int send_draw_sock(int sock, int pid);
void monitor_add(int sock, int flag, int (*func)(char*buf, int nlen, int mode, void *userdata), void* userdata);
void monitor_remove(int sock);
void monitor_activity(int sock, int what);
void ws_proxy_command(char* in, size_t len, ws_proxy_t ws);
void ws_proxy_remove(void *userdata, int toclose, int keep_draw);
void ws_proxy_expire(void);
#if HAS_LWS
int  start_lws(short port);
#endif
extern const int http_padding;
char *http_auth_expected(char **cookie);
int http_ssl_files(char *fn_crt, char *fn_key, size_t n);
#if HAVE_LIBZSTD
void* compress_buffer(const void* srcPtr, size_t srcSize, size_t dstOffset, size_t* dstSizeOut, int level);
#endif
int http_handshake(struct pollfd *pfd, int flag);
#endif
