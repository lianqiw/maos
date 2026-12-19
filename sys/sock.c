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
   Routines to establish socket connection

   use ioctl with SIOCETHTOOL detect whether line is connected.

   Note for TCP socket:

   Applications that require lower latency on every packet sent should be run on
   sockets with TCP_NODELAY enabled. It can be enabled through the
   setsockopt command with the sockets API.

   For this to be used effectively, applications must avoid doing small,
   logically related buffer writes. Because TCP_NODELAY is enabled, these
   small writes will make TCP send these multiple buffers as individual
   packets, which can result in poor overall performance.

   Note on TCP server/client connection 3-step establishment process:
   0) Server creates a socket and bind() on a port, and then starts listen() on the port
   1) Client connects to the server by calling connect(), which send a SYN to the server.
   2) The server receives the SYN. It sends SYN+ACK to the client.
   3) The client receives SYN+ACK. It sends back ACK, and then moves to established state
   *) Server receives ACK and moves to estibalished state.

   Note on TCP peer to peer simultaneous open process:
   1) peer 1 and peer 2 send SYN to each other
   2) Each received SYN and send back ACK
   3) Each received ACK and move to estibalished stat.

   Note on TCP 4-step shutdown process:
   1) peer 1 send a FIN using shutdown(socket, SHUT_WR) or close() to active close
   2) peer 2 recieve the FIN and send back ACK. It can still write the data for peer 1 to use.
   3) peer 2 send a FIN using shutdown(socket, SHUT_WR) or close() to passive close
   4) peer 1 receives the FIN and (ACK before or after the FIN) and send back ACK.
   *) peer 2 receive ACK and now connection is closed.
   peer 1 now is in TIME_WAIT state (always) to avoid delayed packets confusing the system.

   In order for the server to close the port and reopen it immediately, it has
   to be peer 2 instead of peer 1. This requires it to first notify the client
   to shutdown the connection.

   shutdown(socket, SHUR_RD) doesn't send anything to its peer. It just blocking reading the socket.
   close() destroys the socket in addition to call shutdown on it.

   Changelog:
   2012-10-25:
   New creation. Migrated from scheduler_client.c and scheduler_server.c
   Make scheduler multi-threaded so that select() is not blocked due to pending handling requests.

*/
#include <unistd.h>
#include <fcntl.h> 
#include <errno.h>
#include <string.h>
#include <netdb.h>
#include <netinet/tcp.h> /*SOL_TCP */
#include <netinet/in.h>
#include <arpa/inet.h>
#include <sys/un.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/socket.h>
#include <poll.h>
#ifndef SOL_TCP
#define SOL_TCP IPPROTO_TCP
#endif
#include "misc.h"
#include "common.h"
#include "sock.h"
#include "thread.h"
#include "sockio.h"
#include "scheduler_client.h"
/**
   When the keepalive flag is on, the socket will receive notice when the
   connection to remote socket is disrupted.

   \todo Find keepalive options in mac.

   @param[in] sock Socket file descriptor. Ignored if -1.
*/
static void socket_tcp_keepalive(int sock){
	if(sock==-1) return;
	int keeplive=1;
#ifdef __linux__
	int keepidle=1;/*second before try to probe */
	int keepintvl=1;/*wait this seconds before repeat */
	int keepcnt=2;/*repeat before declare dead */
#endif
	if(!setsockopt(sock, SOL_SOCKET, SO_KEEPALIVE, &keeplive, sizeof(int))
#if defined(__linux__) 
		&&!setsockopt(sock, SOL_TCP, TCP_KEEPCNT, &keepcnt, sizeof(int))
		&&!setsockopt(sock, SOL_TCP, TCP_KEEPIDLE, &keepidle, sizeof(int))
		&&!setsockopt(sock, SOL_TCP, TCP_KEEPINTVL, &keepintvl, sizeof(int))
#endif
		){
		//success
	} else{
		if(errno!=EOPNOTSUPP){
			warning_time("Keepalive failed. sock=%d: %s\n", sock, strerror(errno));
		}
	}
}
/**
   Set SO_REUSEADDR so that the port can be bound again immediately.

   @param[in] sock Socket file descriptor. Ignored if -1.
*/
static void socket_reuse_addr(int sock){
	if(sock==-1) return;
	const int one=1;
	if(setsockopt(sock, SOL_SOCKET, SO_REUSEADDR, &one, sizeof(int))){
		perror("socket_reuse_addr");
	}
}
/**
   Prevent SIGPIPE when writing to a closed socket, using SO_NOSIGPIPE if
   available or ignoring SIGPIPE otherwise (except on linux, which uses
   MSG_NOSIGNAL).

   @param[in] sock Socket file descriptor.
   @return 0 on success, -1 on failure or if sock is -1.
*/
int socket_nopipe(int sock){
	if(sock==-1) return -1;
#ifdef SO_NOSIGPIPE
	const int one=1;
	if(setsockopt(sock, SOL_SOCKET, SO_NOSIGPIPE, &one, sizeof(int))==-1) return -1;
#else
#if ! defined(__linux__)
	if(signal(SIGPIPE, SIG_IGN)==SIG_ERR) return -1;
#endif
	(void)sock;
#endif
	return 0;
}
/**
   Set socket to blocking or non-blocking mode.

   @param[in] sock Socket file descriptor.
   @param[in] block 1 for blocking mode, 0 for non-blocking mode.
   @return 0 on success, -1 on failure.
*/
int socket_block(int sock, int block){
	if(sock==-1) return -1;
	int arg=fcntl(sock, F_GETFL);
	if(arg==-1){
		perror("fcntl");
		return -1;
	}
	if(block){
		arg&=~O_NONBLOCK;
	} else{
		arg|=O_NONBLOCK;
	}
	if(fcntl(sock, F_SETFL, arg)==-1){
		perror("fcntl");
		return -1;
	}
	return 0;
}

#if defined(__INTEL_COMPILER)
/*with htons defined in glibc 2.4, intel compiler complains
  about conversion from in to uint16. THis is an ugly workaround*/
#undef htons
#define htons myhtons
/**
   Convert a 16 bit integer from host to network byte order.

   @param[in] port Value in host byte order.
   @return Value in network byte order.
*/
static inline uint16_t myhtons(uint16_t port){
	uint16_t ans;
#if __BYTE_ORDER == __BIG_ENDIAN
	ans=(port);
#else
	ans=(unsigned short int)
		((((port)>>8)&0xff)|(unsigned short int)(((port)&0xff)<<8));
#endif
	return ans;
}
#endif

/**
   Tune socket for more real time by enabling TCP_NODELAY.

   @param[in] sock Socket file descriptor. Ignored if -1.
*/
static void socket_tcp_nodelay(int sock){
	if(sock==-1) return;
	int one=1;
	setsockopt(sock, SOL_TCP, TCP_NODELAY, &one, sizeof(one));
}
/**
   Set receive timeout.

   @param[in] sock Socket file descriptor.
   @param[in] sec Timeout in seconds.
   @return 0 on success, negative on failure.
*/
int socket_recv_timeout(int sock, long sec){
	if(sock==-1) return -1;
	struct timeval val={sec,0};
	int ans;
	if((ans=setsockopt(sock, SOL_SOCKET, SO_RCVTIMEO, &val, sizeof(val)))<0){
		warning_time("socket_recv_timeout: setsockopt failed\n");
	}
	return ans;
}
/**
   Set send timeout.

   @param[in] sock Socket file descriptor.
   @param[in] sec Timeout in seconds.
   @return 0 on success, negative on failure.
*/
int socket_send_timeout(int sock, long sec){
	if(sock==-1) return -1;
	struct timeval val={sec,0};
	int ans;
	if((ans=setsockopt(sock, SOL_SOCKET, SO_SNDTIMEO, &val, sizeof(val)))<0){
		perror("socket_send_timeout: setsockopt failed:");
	}
	return ans;
}
/**
   make a server port and bind to sockpath. AF_UNIX.

   @param[in] sockpath Path of the unix socket.
   @return Socket file descriptor, or -1 on failure.
*/
static int bind_socket_unix(const char* sockpath){
	int sock=socket(AF_UNIX, SOCK_STREAM, 0);
	socket_nopipe(sock);
	struct sockaddr_un addr={0};
	addr.sun_family=AF_UNIX;
	strscpy(addr.sun_path, sockpath, sizeof(addr.sun_path));
	if(bind(sock, (struct sockaddr*)&addr, sizeof(struct sockaddr_un))==-1){
		perror("bind_socket_unix");
		warning_time("(%d) bind to %s failed\n", sock, sockpath);
		close(sock);
		sock=-1;
	} else{
		dbg_time("(%d) binded to %s at sock %d\n", sock, sockpath, sock);
	}
	return sock;
}
/**
   make a server port and bind to localhost on all addresses. Retries every
   10 seconds, up to 100 times, if bind fails.

   @param[in] protocol Socket type, usually SOCK_DGRAM or SOCK_STREAM.
   @param[in] ipaddr IP address to bind to. NULL binds to all addresses.
   @param[in] port Port to bind to. If 0, the system assigns a port.
   @return Socket file descriptor, or -1 on failure. Exits if socket creation fails.
*/
int bind_socket(int protocol, const char* ipaddr, uint16_t port){
	struct sockaddr_in name;
	/* Create the socket. */
	int sock=socket(PF_INET, protocol, 0);//tcp
	if(sock<0){
		perror("bind_socket");
		exit(EXIT_FAILURE);
	}
	if(protocol==SOCK_STREAM&&port){
		socket_tcp_keepalive(sock);
		socket_reuse_addr(sock);
	}
	socket_nopipe(sock);
	cloexec(sock);

	/* Give the socket a name. */
	name.sin_family=AF_INET;
	name.sin_port=htons(port);
	if(ipaddr){
		name.sin_addr.s_addr=inet_addr(ipaddr);
	} else{
		name.sin_addr.s_addr=htonl(INADDR_ANY);
	}
	int count=0;
	while(bind(sock, (struct sockaddr*)&name, sizeof(name))<0){
		dbg_time("errno=%d. port=%d,sock=%d: %s. Sleep 10 seconds and then retry.\n", errno, port, sock, strerror(errno));
		sleep(10);
		count++;
		if(count>100){
			warning_time("Failed to bind to port %d\n", port);
			close(sock);
			sock=-1;
			break;
		}
	}
	if(sock!=-1){
		dbg_time("binded to port %hd at socket %d\n", port, sock);
	}
	return sock;
}
/**
   Determine the local port of a socket.

   @param[in] sock Socket file descriptor.
   @return Port number in host byte order, or -1 on failure.
*/
int socket_port(int sock){
	struct sockaddr_in name;
	socklen_t addrlen=sizeof(name);
	if(!getsockname(sock, (struct sockaddr*)&name, &addrlen)){
		return ntohs(name.sin_port);
	} else{
		return -1;
	}
}

/**
   Determine the IP address of the socket peer.

   @param[in] sock Socket file descriptor.
   @return Peer IPv4 address in network byte order, or 0 on failure.
*/
in_addr_t socket_peer(int sock){
	struct sockaddr_in name;
	socklen_t addrlen=sizeof(name);
	if(!getpeername(sock, (struct sockaddr*)&name, &addrlen)){
		return name.sin_addr.s_addr;
	} else{
		return 0;
	}
}
/**
   Convert in_addr_t to host name for print out.

   @param[in] s_addr IPv4 address in network byte order.
   @return Host name or dotted address string from lookup_hostname().
*/
const char* addr2name(in_addr_t s_addr){
	struct in_addr addr;
	addr.s_addr=s_addr;
	return lookup_hostname((const char*)inet_ntoa(addr));
}

static volatile int quit_listen=0;
/**
   quit listening upon signal and do clean up.

   @param[in] sig Signal number.
   @return 1 to indicate the signal is handled.
*/
static int listen_signal_handler(int sig){
	dbg_time("scheduler caught: %s(%d)\n", strsignal(sig), sig);
	quit_listen=1;
	return 1;
}
struct pollfd* pfd=NULL;
struct pfd_handler_t{
	int(*handler)(struct pollfd*, int);
	const char *name;
}*pfd_handler=NULL;
int npfd=0;
/**
   Placeholder handler for a newly accepted connection whose type (tcp or
   http) is not yet determined. listen_port() replaces it after detecting the
   type. It is an error if it is ever called.

   @param[in] fd Unused.
   @param[in] flag Unused.
   @return Does not return normally.
*/
int pending_handler(struct pollfd *fd, int flag){
	(void)flag;
	(void)fd;
	error("panding_handler should be replaced before use.\n");
	return 0;
}
//Add a port with handler. if handler is NULL, it is handled internally.
/**
   Add a socket to the pollfd array for event monitoring.

   If the socket is already present, updates its events, handler and name.
   Allocates memory for new entries as needed.

   @param[in] sock The socket file descriptor to add.
   @param[in] events The events to monitor (e.g., POLLIN, POLLOUT).
   @param[in] handler The function to handle events on this socket (NULL for internal handling of a listening socket).
   @param[in] name A descriptive name for this socket (for debugging/logging). The pointer is stored.
*/
void listen_port_add(int sock, short events, int(*handler)(struct pollfd*, int), const char *name){
	int jfd=-1;//insert location
	for(int ifd=0; ifd<npfd; ifd++){
		if(pfd[ifd].fd==sock){
			if(handler!=pfd_handler[ifd].handler){
				dbg_time("fd=%2d %c%c (%s->%s).\n", sock , (events&POLLIN)?'r':' ', (events&POLLOUT)?'w':' ', pfd_handler[ifd].name, name);
			}
			jfd=ifd;
			break;
		}else if(jfd==-1 && pfd[ifd].fd==-1){
			jfd=ifd;
		}
	}
	if(jfd==-1){//no open slot.
		jfd=npfd;
		npfd++;
		pfd=myrealloc(pfd, npfd, struct pollfd);
		pfd_handler=myrealloc(pfd_handler, npfd, struct pfd_handler_t);
		if(!pfd || !pfd_handler){
			npfd=0;
			error("Unable to allocate memory for pollfd or pfd_handler\n");
			return;
		}
		pfd[jfd].fd=-1;//new slot
	}
	if(pfd[jfd].fd!=sock && handler!=pending_handler){
		dbg_time("fd=%2d %c%c (%s).\n", sock , (events&POLLIN)?'r':' ', (events&POLLOUT)?'w':' ', name);
	}
	if(pfd[jfd].fd!=sock){
		pfd[jfd].revents=0;
	}else{//only the events change (e.g., POLLOUT is toggled during the current poll round): keep the pending revents that are still requested.
		pfd[jfd].revents&=(short)(events|POLLHUP|POLLERR|POLLNVAL);
	}
	pfd[jfd].fd=sock;
	pfd[jfd].events=events;
	pfd_handler[jfd].handler=handler;
	pfd_handler[jfd].name=name;
}
//remove a port form pollfd. it is not closed. if sock==-2, remove all
/**
   Remove a socket from the pollfd array, optionally closing it.

   This function does not close the socket if toclose is zero. If sock is -2, all sockets are removed.

   @param[in] sock The socket file descriptor to remove; if -2, remove all sockets.
   @param[in] toclose If nonzero, close the socket(s) before removing.
   @param[in] caller A string indicating the caller for logging/debugging purposes.
*/
void listen_port_del(int sock, int toclose, const char *caller){
	int ifd;
	for(ifd=0; ifd<npfd; ifd++){
		if(pfd[ifd].fd==sock || sock==-2){
			if(pfd[ifd].fd>=0){
				if(toclose){
					close(pfd[ifd].fd);//sends FIN
				}
				dbg_time("fd=%2d    (%s) by %s\n", pfd[ifd].fd, pfd_handler[ifd].name, caller);
				pfd_handler[ifd].handler=NULL;//prevent stale handler
				pfd_handler[ifd].name=NULL;
				pfd[ifd].fd=-1;//-1 is ignored in polling.
				pfd[ifd].revents=0;//do not handle pending events in the current loop of listen_port().
				if(sock>=0){//just this one
					break;
				}
			}
		}
	}
	if(sock>=0 && ifd==npfd){
		warning_time("not found fd=%d by %s\n", sock, caller);
	}
}
/**
   Open a port and listen to it. Calls respond(sock) to handle data. If
   timeout_fun is not NULL, it will be called when 1) connection is
   establed/handled, 2) every timeout_sec if timeout_sec>0. This function only
   return at error, upon a quit signal, or when all sockets are closed.
   All sockets are closed and the poll arrays are freed upon return, so it can be called again.
   if localpath is not null and start with /, open the local unix port also.
   If ipaddr is not null, only bind to that ip address.

   @param[in] opt Listening options: port, ipaddr, localpath, fd, responder,
   http_responder, timeout_fun, timeout_sec, and nodelay.
*/
void listen_port(listen_opt_t opt){
	/*uint16_t port, char* localpath, int (*responder)(struct pollfd*, int),
	double timeout_sec, void (*timeout_fun)(), int nodelay){*/
	
	int sock_local=-1;
	int sock=-1;
	int local_bound=0;//whether opt.localpath is created by us
	if(opt.port){
		if((sock=bind_socket(SOCK_STREAM, opt.ipaddr, opt.port))==-1){
			warning_time("(%d) bind_socket failed\n", opt.port);
			return;
		}
		if(opt.nodelay){//turn off tcp caching.
			dbg_time("Turn on tcp nodelay\n");
			socket_tcp_nodelay(sock);
		}
		if(listen(sock, 10)<0){
			perror("listen (sock)");
			exit(EXIT_FAILURE);
		}
		listen_port_add(sock, POLLIN, NULL, "listen_tcp");
		socket_recv_timeout(sock, 60);
		socket_send_timeout(sock, 60);
	}
	if(opt.fd){
		listen_port_add(opt.fd, POLLIN, opt.http_responder?pending_handler:opt.responder, "listen_fd");
	}
	if(opt.localpath){
		if(opt.localpath[0]=='/'){
			//also bind to AF_UNIX
			remove(opt.localpath);//if tcp port bind is success, no other process is running
			sock_local=bind_socket_unix(opt.localpath);
			if(sock_local==-1){
				dbg_time("(%d) bind to %s failed\n", sock, opt.localpath);
			} else{
				local_bound=1;
				if(!listen(sock_local, 10)){
					listen_port_add(sock_local, POLLIN, NULL, "listen_local");
					socket_send_timeout(sock_local, 60);
					socket_recv_timeout(sock_local, 60);
				} else{
					perror("listen (sock_local)");
					close(sock_local);
					sock_local=-1;
				}
			}
		}else{
			warning("localpath={%s} is ignored: must start with /\n", opt.localpath);
		}
	}
	if(opt.timeout_fun){
		if(opt.timeout_sec<0.001){
			warning("timeout_sec is set to 0.001 from %g\n", opt.timeout_sec);
			opt.timeout_sec=0.001;
		}
	}else{
		opt.timeout_sec=-1;
	}

	quit_listen=0;//reset from a previous call
	register_signal_handler(listen_signal_handler);
	int nlisten=2;
	double lasttime=0;
	double quit_time=0;
	//quit_listen is set by listen_signal_handler to 1 when need to quit
	while(quit_listen<3&&nlisten){
		//int new_connection=0;
		if(quit_listen==1){
			/*
			  shutdown(sock, SHUT_WR) sends a FIN to the peer, therefore
			  initialize a active close and the port will remain in TIME_WAIT state.

			  shutdown(sock, SHUT_RD) sends nothing, just mark the scoket as not readable.

			  accept() create a new socket on the existing port. A socket is identified by client ip/port and server ip/port.

			  It is the port that remain in TIME_WAIT state.
			 */
			dbg_time("(%d) terminate pending: ask all clients (count=%d) to close.\n", sock, nlisten);
			if(!quit_time) quit_time=myclockd();
			//stop listening. It is ok to actively shutdown the listening port
			if(sock!=-1){
				listen_port_del(sock, 1, "quit_listen==1");sock=-1;
			}
			if(sock_local!=-1){
				listen_port_del(sock_local, 1, "quit_listen==1");sock_local=-1;
			}

			//We ask the client to actively close the connection to avoid the TCP port reuse issue.
			for(int ifd=0; ifd<npfd; ifd++){
				if(pfd[ifd].fd!=-1){
					if(!pfd_handler[ifd].handler||pfd_handler[ifd].handler==pending_handler){//type not yet detected
						listen_port_del(pfd[ifd].fd, 1, "quit_listen==1");
					}else{
						pfd_handler[ifd].handler(&pfd[ifd], -1);
					}
				}
			}
			opt.timeout_sec=0.1;//decrease timeout
			quit_listen=2;
			//don't break. Listen for connection close events.
		}else if(quit_listen==2 && myclockd()>quit_time+5){//wait for a few seconds before force terminate.
			dbg_time("(%d) force terminate while %d clients remaining.\n", sock, nlisten);
			quit_listen=3;//force quit.
			break;
		}
		int navail=poll(pfd, npfd, opt.timeout_sec*1e3);
		if(navail<0){//select failed
			if(errno==EINTR){
				dbg_time("(%d) select failed: %s\n", sock, strerror(errno));
				continue;
			} else if(errno==EBADF){
				warning_time("(%d) bad file descriptor: %s\n", sock, strerror(errno));
				break;//bad file descriptor
			} else{
				warning_time("(%d) unknown error: %s\n", sock, strerror(errno));
				break;
			}
		} else if(navail>0){
			for(int ifd=0; ifd<npfd; ifd++){//let handler handle poll errors.
				if(pfd[ifd].revents){//available
					if(!pfd_handler[ifd].handler){//internal port without handler
						union{
							struct sockaddr_un un;
							struct sockaddr_in in;
						} client;
						socklen_t size=sizeof(client);
						int sock2=accept(pfd[ifd].fd, (struct sockaddr*)&client, &size);
						if(sock2<0){
							warning_time("(%d) accept failed: %s.\n", sock, strerror(errno));
						} else{
							if(opt.http_responder){
								listen_port_add(sock2, POLLIN, pending_handler, "pending");//pending type detection
							}else{
								listen_port_add(sock2, POLLIN, opt.responder, "responder");
							}
							socket_tcp_keepalive(sock2);
							//socket_recv_timeout(sock2, 5);//do not set recv timeout. The socket may be passed to draw() that does not use select.
							//socket_send_timeout(sock2, 60);//fails with errno= 16 on macos
							//new_connection=1;
						}
					} else{
						if(pfd_handler[ifd].handler==pending_handler){//check whether client is tcp or http
							char buf[5]={0};
							int len=(int)recv(pfd[ifd].fd, buf, 4, MSG_PEEK);
							if((len==4 && !strcmp(buf, "GET "))
								||(len>=3 && buf[0] == 0x16 && buf[1] == 0x03 &&
    							(buf[2] == 0x00 || buf[2] == 0x01 || buf[2] == 0x02 || buf[2] == 0x03))){
								listen_port_add(pfd[ifd].fd, POLLIN, opt.http_responder, "http_responder");
							}else{
								listen_port_add(pfd[ifd].fd, POLLIN, opt.responder, "responder");
							}
						}
						/* Data arriving on an already-connected socket. Call responder to handle.
						   On return:
						   negative value: Close read of socket.
						   -1: also close the socket.
						 */
						int ans=pfd_handler[ifd].handler(&pfd[ifd], 0);
						if(ans<0 && pfd[ifd].fd!=-1){
							listen_port_del(pfd[ifd].fd, 1, "handler");
							//dbg_time("(%d) close socket, ans=%d.\n", pfd[ifd].fd, ans);
							//new_connection=-1;
						}
					}
				}
			}
		}
		double thistime=myclockd();
		if(opt.timeout_fun && (navail==0 || thistime>=lasttime+opt.timeout_sec)){
			lasttime=thistime;
			opt.timeout_fun();
		}
		nlisten=0;
		for(int ifd=0; ifd<npfd; ifd++){
			if(pfd[ifd].fd!=-1){
				if(quit_listen==1){
					info_time("sock %d is pending\n", pfd[ifd].fd);
				}
				nlisten++;
			}
		}
		if(!nlisten){
			dbg_time("(%d) all clients have closed.\n", sock);
		}
	}
	/* Error happened. We close all connections and this server socket.*/
	if(sock_local!=-1){
		listen_port_del(sock_local, 1, "shutdown"); sock_local=-1;
	}
	if(sock!=-1){
		listen_port_del(sock,  1, "shutdown"); sock=-1;
	}
	info_time("listen_port exited\n");
	listen_port_del(-2, 1, "shutdown all");
	free(pfd); pfd=NULL;
	free(pfd_handler); pfd_handler=NULL;
	npfd=0;
	if(local_bound) remove(opt.localpath);
	//sync();
}

/**
  Connect to a host at port. If hostname already includes port after :, port is ignored.
  hostname may start with / to indicate a local UNIX port.
  In blocking mode, retries every 10 seconds up to 25 times.

  @param[in] hostname The hostname can be just name or name:port, or a unix socket path starting with /.
  @param[in] port The port if hostname does not include it.
  @param[in] block Whether to retry until connection is established. The
  returned socket is always in blocking mode.
  @param[in] nodelay Whether to set TCP nodelay flag.
  @return Connected socket file descriptor, or -1 on failure.
*/
int connect_port(const char* hostname, int port, int block, int nodelay){
	int sock=-1;
	if(hostname[0]=='/'){//connect locally so we can pass fd.
		sock=socket(PF_UNIX, SOCK_STREAM, 0);
		socket_nopipe(sock);
		socket_send_timeout(sock, 60);
		struct sockaddr_un addr={0};
		addr.sun_family=AF_UNIX;
		strscpy(addr.sun_path, hostname, sizeof(addr.sun_path));
		if(connect(sock, (struct sockaddr*)&addr, sizeof(struct sockaddr_un))<0){
			warning_time("connect locally (%s) failed: %s. \n", hostname, strerror(errno));
			close(sock);
			sock=-1;
		}
		return sock;
		//hostname="localhost";
	} else{
		//if(sock!=-1) return sock;
		struct sockaddr_in servername;
		struct addrinfo hints={0};
		hints.ai_family=AF_INET;
		hints.ai_socktype=SOCK_STREAM;
		for(int count=0; count<25; count++){
			const char *hostaddr=NULL;
			sock=socket(PF_INET, SOCK_STREAM, 0);
			socket_nopipe(sock);
			socket_send_timeout(sock, 60);//do not set recv timeout as client may rely on blocking read without using select()
			socket_tcp_keepalive(sock);
			if(nodelay){
				socket_tcp_nodelay(sock);
			}
			//Do not set O_NONBLOCK: connect() would return EINPROGRESS and
			//callers expect a blocking socket. block only controls retrying.
			int res=-1;
			struct addrinfo* result=NULL;
			char hoststr[512];
			char portstr[32];
			/*
				When a host is specified as hostname=hostaddress:port
				We first try hostname, if it fails, try hostaddress:port
			 */
			for(int lookup=0; lookup<2 && res<0; lookup++){
				if(lookup==1){
					hostaddr=lookup_hostaddr(hostname);
					if(!hostaddr || !strcmp(hostaddr, hostname)) continue;
				}else{
					hostaddr=hostname;
				}
				dbg2_time("lookup=%d, hostaddr=%s\n", lookup, hostaddr);
				const char* col=strchr(hostaddr, ':');
				if(col&&strlen(col+1)>0){//port is part of hostaddr
					size_t nn=col-hostaddr;
					if(nn+1>sizeof(hoststr)) nn=sizeof(hoststr)-1;
					strscpy(hoststr, hostaddr, nn+1);
					nn=strlen(col+1);
					if(nn+1>sizeof(portstr)) nn=sizeof(portstr)-1;
					strscpy(portstr, col+1, nn+1);
				} else{
					snprintf(hoststr, sizeof(hoststr), "%s", hostaddr);
					snprintf(portstr, sizeof(portstr), "%d", port);
				}
				if((res=getaddrinfo(hoststr, portstr, &hints, &result))){
					warning_time("getaddrinfo for %s failed with %d: %s\n", hostaddr, res, gai_strerror(res));
					res=-1;
				}else{
					dbg2_time("connect to %s at %s: trying\n", hoststr, portstr);
					res=connect(sock, result->ai_addr, sizeof(servername));
					freeaddrinfo(result);result=NULL;
					dbg2_time("connect to %s at %s: port=%d\n", hoststr, portstr, res);
				}
			}
			if(res<0){
				//warning_once("connect to %s at %d failed: %s\n", hostaddr, port, strerror(errno));
				close(sock);
				if(!block){
					return -1;
				}
				sleep(10);
			} else{
				return sock;
			}
		}
	}
	return -1;
}
