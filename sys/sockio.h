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
#ifndef AOS_SYS_SOCKIO_H
#define AOS_SYS_SOCKIO_H
#include "common.h"
#include <netinet/in.h>
/**
   \file sockio.h
   Routines handle socket i/o.
*/
ssize_t wrap_io(int sfd, void* p, const size_t len, int mode);
int stwrite(int sfd, const void *p, size_t len);
int stread(int sfd, void *p, size_t len);
/**
   Convert the return value of wrap_io() to 0 if all len bytes are
   transferred, -2 for partial transfer, or -1 on error.

   @param[in] ans Return value of wrap_io().
   @param[in] len Number of bytes requested.
   @return 0 on success, -2 for partial transfer, or -1 on error.
*/
static inline int convert_ans(ssize_t ans, size_t len){
	if(ans>=0){
		if(ans<(ssize_t)len){
			ans=-2;//partial writting. 
		}else{
			ans=0;//success
		}
	}
	return (int)ans;
}
/**
   Write an int to sfd.

   @param[in] sfd Socket or file descriptor.
   @param[in] cmd Value to write.
   @return 0 on success, -2 for partial write, -1 on error.
*/
static inline int stwriteint(int sfd, int cmd){
    return stwrite(sfd, &cmd, sizeof(int));
}
/**
   Write an array of len ints to sfd.

   @param[in] sfd Socket or file descriptor.
   @param[in] cmd Array to write.
   @param[in] len Number of ints.
   @return 0 on success, -2 for partial write, -1 on error.
*/
static inline int stwriteintarr(int sfd, int* cmd, unsigned int len){
    return stwrite(sfd,cmd,len*sizeof(int));
}
/**
   Read an int from sfd into cmd.

   @param[in] sfd Socket or file descriptor.
   @param[out] cmd Value read.
   @return 0 on success, -2 for partial read, -1 on error.
*/
static inline int streadint(int sfd, int *cmd){
    return stread(sfd, cmd, sizeof(int));
}
/**
   Read an array of len ints from sfd into cmd.

   @param[in] sfd Socket or file descriptor.
   @param[out] cmd Array to receive the values.
   @param[in] len Number of ints.
   @return 0 on success, -2 for partial read, -1 on error.
*/
static inline int streadintarr(int sfd, int* cmd, unsigned int len){
    return stread(sfd,cmd,len*sizeof(int));
}
int stwritestr(int sfd, const char *str);
int streadstr(int sfd, char **str);
int stwritestrarr(int sfd, const char *const *str, int nstr);
int streadstrarr(int sfd, char ***str, int *nstr);
int stwritefd(int sfd, int fd);
int streadfd(int sfd, int *fd);
int stcheck(int sfd);
typedef struct{
    struct sockaddr_in peer_addr;
    int sock;//client udp socket valid if >0
    int version;//version for udp communication
    int payload;//maximum payload size in bytes
    int header;//header size in bytes
}udp_t;
int udp_send(udp_t* info, char* buf, size_t len, int counter);
int udp_recv(udp_t* info, char** pbuf, size_t* len);
#endif
