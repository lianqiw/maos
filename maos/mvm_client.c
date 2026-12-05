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
#include <sys/file.h>
#include <sys/socket.h>
#include <netinet/tcp.h> /*SOL_TCP */
#include <netinet/in.h>
#include <errno.h>
#include "mvm_client.h"

static int sock_mvm=-1;
/*Read into real array until we get all*/
#define READ_ARR(p,n,type)				\
    {							\
	long nleft;				\
	char *start;					\
	nleft=(n)*sizeof(type);				\
	start=(char*)(p);				\
	do{						\
	    long nread=read(sock_mvm, start, nleft);	\
	    nleft-=nread;				\
	    start+=nread;				\
	    if(nread<=0){				\
		error("Read failed\n");			\
	    }						\
	}while(nleft>0);				\
    }

#define WRITE_ARR(p,n,type)						\
    {									\
	size_t ndone;							\
	if((ndone=write(sock_mvm, p, sizeof(type)*(n)))!=sizeof(type)*(n)){ \
	    perror("write");						\
	    error("error writing. want %ld wrote %zu\n",(long)(n)*sizeof(type), ndone); \
	}								\
    }
#define READ_CMD(p) READ_ARR(p,N_CMD,int)
#define WRITE_CMD(p) WRITE_ARR(p,N_CMD,int)

/**
   It is called by maos to send mvm matrix to mvm server

   @param[in] mvmd The MVM control matrix. It is converted to float with scaling before sending.
   @param[in] ngpu Number of GPUs for the server to use.
*/
void mvm_client_send_m(dmat* mvmd, int ngpu){
	int cmd[N_CMD]={GPU_MVM_M, 0, 0, 0};
	cmd[1]=ngpu;
	cmd[2]=(int)NX(mvmd);
	cmd[3]=(int)NY(mvmd);
	info2("sending mvm %dx%d ...", cmd[2], cmd[3]);
	WRITE_CMD(cmd);
	float* fmvm=mymalloc((NX(mvmd)*NY(mvmd)), float);
	for(long i=0; i<NX(mvmd)*NY(mvmd); i++){
		fmvm[i]=(float)(P(mvmd,i)*GSCALE1*ASCALE);
	}
	WRITE_ARR(fmvm, NX(mvmd)*NY(mvmd), float);
	free(fmvm);
	info2(" done\n");
}
/**
   Initialize connection and send the matrix.

   @param[in] host Host name of the MVM server.
   @param[in] port Port of the MVM server.
   @param[in] mvm The MVM control matrix.
   @param[in] ngpu Number of GPUs for the server to use.
*/
void mvm_client_init(const char* host, int port, dmat* mvm, int ngpu){
	if((sock_mvm=connect_port(host, port, 1, 1))<0){
		error("Unable to connect to mvm server\n");
	}
	mvm_client_send_m(mvm, ngpu);
}
/**
   Send gradients grad to the MVM server and receive DM commands into dm.

   @param[in] mvmsize The number of gradients sent each time (<=0 to scan different sizes for timing).
   @param[in,out] nscan The size used by the last call when scanning (mvmsize<=0). Start with 0.
   @param[out] dm DM commands. Must be preallocated; the content is overwritten.
   @param[in] grad Gradients of each WFS.
*/
void mvm_client_recon(int mvmsize, int *nscan, dcell* dm, dcell* grad){
	if(sock_mvm<0){
		error("please call mvm_client_init first\n");
	}
	/* first move gradients to continuous buffer with correct numerical type.*/
	int nwfs=(int)NX(grad);
	long ngtot=0;
	for(int iwfs=0; iwfs<nwfs; iwfs++){
		if(P(grad,iwfs)){
			long n=P(grad,iwfs)->nx;
			ngtot+=n;
		}
	}
	GReal* gall=mymalloc(ngtot, GReal);
	GReal* pgall=gall;
	for(int iwfs=0; iwfs<nwfs; iwfs++){
		if(!P(grad,iwfs)) continue;
		long ng=P(grad,iwfs)->nx;
		for(long ig=0; ig<ng; ig++){
			*(pgall++)=(GReal)(P(P(grad,iwfs),ig)*GSCALE);
		}
	}
	long natot=0;
	for(int idm=0; idm<NX(dm); idm++){
		if(P(dm,idm)){
			natot+=P(dm,idm)->nx;
		}
	}
	AReal* dmall=mymalloc(natot, AReal);
	AReal* pdmall=dmall;
	int neach=mvmsize;//testing parms->sim.mvmsize;
	if(neach<=0){//scan different sizes.
		if(*nscan<10) *nscan=10;
		neach=(*nscan+=10);
	}
	if(neach>ngtot) neach=(int)ngtot;
	TIC;real tk0=tic;
	int cmd[N_CMD]={GPU_MVM_G, 0, 0, 1};
	cmd[1]=0;//NGPU
	cmd[2]=neach;//Number of grads each time.
	WRITE_CMD(cmd);
#if 0 //write set of data each time.
	for(int i=0; i<ngtot; i+=neach){
		WRITE_ARR(gall+i, MIN(neach, ngtot-i), GReal);
	}
#else //write all the data once
	WRITE_ARR(gall, ngtot, GReal);
#endif
	real tim_gsend=toc3;
	//Read computed DM command
	READ_ARR(dmall, natot, AReal);
	real tim_aread=toc3;
	//Copy DM command to the right place.
	for(int idm=0; idm<NX(dm); idm++){
		if(P(dm,idm)){
			long nact=P(dm,idm)->nx;
			real* restrict pdm=P(P(dm,idm));
			for(long i=0; i<nact; i++){
				pdm[i]=(real)(*(pdmall++)*ASCALE1);
			}
		}
	}
	real tim_acp=toc3; tic;
	info2("k=%d, gsend %3.0f, dmread %4.0f, dmcopy %2.0f, total %4.0f\n", neach,
		tim_gsend*1e6, tim_aread*1e6, tim_acp*1e6, (myclockd()-tk0)*1e6);
	free(dmall);
	free(gall);
}
/**
   Close connection to the MVM server.
*/
void mvm_client_close(void){
	if(sock_mvm!=-1){
		close(sock_mvm);
		sock_mvm=-1;
	}
}
/**
   Close connection to the MVM server at program exit.
*/
static __attribute__((destructor))void deinit(){
	if(sock_mvm!=-1){
		close(sock_mvm);
	}
}
