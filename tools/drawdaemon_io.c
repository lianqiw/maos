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
#include <errno.h>
#include "drawdaemon.h"
#include <unistd.h>
/*
  Routines in this file handles I/O.

  Todo: fread does not block when there are no more data available, and simply
  return EOF. Consider changing to read, which blocks when no data available.
 */
 //minimum internet maximum MTU is 576. IP header is 20-60. UDP header os 8. 508 is safest. We round up to 512.
#define UDP_PAYLOAD 512 //maximum size of UDP payload in bytes
#define UDP_HEADER 12 //size of UDP sub frame header in bytes
int ndrawdata=0;
int count=0;
/**default to float until client changes it.*/
int byte_float=sizeof(float);
udp_t udp_client={0};
/**client udp port*/
int client_port=-1;
in_addr_t client_addr;
/**server udp socket*/
int udp_sock=-1;
/**time the latest drawdata is receievd*/
float io_time1=0;
/**time the previous drawdata is receveid*/
float io_time2=0;
/**plots*/
float io_timeclear=0;
int io_heartbeat=0;
/**session counter*/
int session=1;
/**do not allow legend ellipsis.*/
int noellipsis=1;
//This file does not link to math folder
/**
   Find the maximum and minimum of an array, ignoring NaN.

   @param[in] p Array.
   @param[in] n Number of elements.
   @param[out] pmax Maximum value (-INFINITY if no valid value). May be NULL.
   @param[out] pmin Minimum value (INFINITY if no valid value). May be NULL.
*/
void fmaxmin(const float *p, long n, float *pmax, float *pmin){
	float max=-INFINITY, min=INFINITY;
	for(long i=0; i<n; i++){
		if(!isnan(p[i])){//not NAN
			if(p[i]>max){
				max=p[i];
			}
			if(p[i]<min){
				min=p[i];
			}
		}
	}
	if(pmax) *pmax=max;
	if(pmin) *pmin=min;
}
/**
   Color map ramp: triangular function of x centered at x0, clipped to [0, 1]
   and scaled to an 8 bit color component.

   @param[in] x Normalized value.
   @param[in] x0 Center of the ramp.
   @return Color component between 0 and 255.
*/
static unsigned int crp(float x, float x0){
	float res=1.5-4.*fabs(x-x0);
	if(res>1) res=1.;
	else if(res<0) res=0.;
	return (unsigned int)(res*255.);
}

/*Automatic color limits (also in tools/monitor_draw_utils.js, updateclim). To avoid changing the color bar
  often, the limits stay fixed while the data fit. They widen at once when a frame exceeds them, and narrow only
  when the range of the recent frames has become much smaller. They are the recent range with a margin, rounded
  outwards.*/
#define CLIM_PLO 0.005f /*lower percentile of the data range*/
#define CLIM_PHI 0.995f /*upper percentile of the data range. A few outlier pixels are shown saturated.*/
#define CLIM_NSAMPLE 4096 /*maximum number of pixels sampled to compute the percentiles*/
#define CLIM_TAU 3. /*the recent range is that of the frames in this time (s)*/
#define CLIM_PAD 0.1 /*margin added on each side of the recent range, as a fraction of its width*/
#define CLIM_OVER 0.05 /*the limits widen when a frame exceeds them by more than this fraction of the width*/
#define CLIM_SHRINK 0.6 /*the limits narrow when the recent range needs less than this fraction of the width*/
#define CLIM_NMIN 4 /*the recent range covers at least this number of bins (frames, if they are slow)*/
/**
   Compare two floats for qsort.
*/
static int clim_cmp(const void *a, const void *b){
	const float x=*(const float*)a, y=*(const float*)b;
	return x<y?-1:(x>y?1:0);
}
/**
   The CLIM_PLO and CLIM_PHI percentiles of the finite values (log10 of the
   absolute value if zlog), using up to CLIM_NSAMPLE samples.

   @param[in] p The data.
   @param[in] n Number of elements.
   @param[in] zlog Whether to use log10 of the absolute value.
   @param[out] r The range, with r[0]<r[1].
   @return 0 on success, -1 if there is no finite value.
*/
static int clim_range(const float *p, long n, int zlog, double r[2]){
	float v[CLIM_NSAMPLE];
	const long stride=MAX(1, (n+CLIM_NSAMPLE-1)/CLIM_NSAMPLE);
	int m=0;
	for(long i=0; i<n && m<CLIM_NSAMPLE; i+=stride){
		float x=zlog?log10f(fabsf(p[i])):p[i];
		if(isfinite(x)) v[m++]=x;
	}
	if(!m) return -1;
	qsort(v, m, sizeof(float), clim_cmp);
	double lo=v[(int)floor(CLIM_PLO*(m-1))];
	double hi=v[(int)ceil(CLIM_PHI*(m-1))];
	if(!(hi>lo)){//all equal (or nearly): use the full range, or a small range around the value
		lo=v[0]; hi=v[m-1];
		if(!(hi>lo)){
			double d=fabs(lo)*1e-3;
			if(!(d>0)) d=1e-6;
			lo-=d; hi+=d;
		}
	}
	r[0]=lo; r[1]=hi;
	return 0;
}
/**
   Round the limits outwards to a step that is 1% to 10% of the width.
*/
static void clim_round(const double lim[2], double out[2]){
	const double step=pow(10., floor(log10(lim[1]-lim[0]))-1);
	out[0]=floor(lim[0]/step)*step;
	out[1]=ceil(lim[1]/step)*step;
}
/**
   Update the automatic color limits of an image with a new frame and return
   the limits to display. A frame that is converted again (same frame) does not
   change the state.

   @param[in,out] cs The state.
   @param[in] p The data.
   @param[in] nx Number of elements along x.
   @param[in] ny Number of elements along y.
   @param[in] zlog Whether to use log10 of the absolute value.
   @param[in] frame Frame counter of the data.
   @param[out] out The limits to display.
   @return 0 on success, -1 if there is no finite value and no previous limits.
*/
static int clim_update(climstate_t *cs, const float *p, long nx, long ny, int zlog, int frame, float out[2]){
	if(cs->valid && cs->frame==frame && cs->nx==nx && cs->ny==ny){
		out[0]=(float)cs->display[0]; out[1]=(float)cs->display[1];
		return 0;
	}
	double r[2];
	if(clim_range(p, nx*ny, zlog, r)){
		if(!cs->valid) return -1;
		out[0]=(float)cs->display[0]; out[1]=(float)cs->display[1];
		return 0;
	}
	const double t=myclockd();
	cs->frame=frame;
	if(!cs->valid || cs->nx!=nx || cs->ny!=ny){//first frame, or different data: start over
		cs->nx=nx; cs->ny=ny;
		cs->nbin=0;
		cs->valid=0;
	}
	//record the range in time bins of CLIM_TAU/(CLIM_NBIN/2)
	double *last=cs->nbin?cs->bin[cs->nbin-1]:NULL;
	if(last && t-last[0]<CLIM_TAU*2/CLIM_NBIN){
		last[1]=t;
		last[2]=MIN(last[2], r[0]);
		last[3]=MAX(last[3], r[1]);
	}else{
		if(cs->nbin==CLIM_NBIN){
			memmove(cs->bin[0], cs->bin[1], sizeof(cs->bin[0])*(CLIM_NBIN-1));
			cs->nbin--;
		}
		double *b=cs->bin[cs->nbin++];
		b[0]=b[1]=t;
		b[2]=r[0]; b[3]=r[1];
	}
	double env[2]={r[0], r[1]};//the recent range
	for(int i=0; i<cs->nbin; i++){
		if(t-cs->bin[i][1]<=CLIM_TAU || i>=cs->nbin-CLIM_NMIN){
			env[0]=MIN(env[0], cs->bin[i][2]);
			env[1]=MAX(env[1], cs->bin[i][3]);
		}
	}
	const double pad=CLIM_PAD*(env[1]-env[0]);
	double target[2]={env[0]-pad, env[1]+pad};
	clim_round(target, target);
	const double *d=cs->display;
	const double w=d[1]-d[0];
	if(!cs->valid || r[0]<d[0]-CLIM_OVER*w || r[1]>d[1]+CLIM_OVER*w || target[1]-target[0]<CLIM_SHRINK*w){
		cs->display[0]=target[0]; cs->display[1]=target[1];
		cs->valid=1;
	}
	out[0]=(float)cs->display[0]; out[1]=(float)cs->display[1];
	return 0;
}
/**
   Convert float to colored (ARGB32) or gray scale (8 bit) pixels with color
   map. Updates zlim automatically (clim_update) unless it is set manually.

   @param[in] p Input data of nx*ny elements.
   @param[out] pix Output pixels: nx*ny int for color, or nx*ny unsigned char for gray.
   @param[in] nx Number of elements along x.
   @param[in] ny Number of elements along y.
   @param[in] gray Whether to output gray scale.
   @param[in,out] zlim Color scale limits (2 elements). Updated automatically unless zlim_manual is set and zlim is valid.
   @param[in] zlim_manual Whether zlim is set manually.
   @param[in] zlog Whether to use log10 of the absolute value.
   @param[in,out] clim State of the automatic limits for this zlog.
   @param[in] frame Frame counter of the data, to tell a new frame from a conversion of the same one.
*/
void flt2pix(const float *restrict p, void *pix, long nx, long ny, int gray, float *zlim, int zlim_manual, int zlog, climstate_t *clim, int frame){
	float max, min;
	const int zlim_valid=zlim[0]<zlim[1]&&isfinite(zlim[0])&&isfinite(zlim[1]);
	if(!zlim_manual || !zlim_valid){
		float lim[2];
		if(!clim_update(clim, p, nx, ny, zlog, frame, lim)){
			zlim[0]=lim[0];
			zlim[1]=lim[1];
		}else if(!zlim_valid){//no finite value
			zlim[0]=0;
			zlim[1]=1;
		}
	}
	//round_limit(zlim, zlim+1, 0);
	min=zlim[0];
	max=zlim[1];
	if(!gray){/*colored */
		int *pi=(int *)pix;
		float scale, offset;
		if(fabs(max-min)>1.e-4*fabs(min)){
			scale=1./(max-min);
			offset=0;
		} else{
			scale=0;
			offset=0.5;
		}
		for(int i=0; i<nx*ny; i++){
			float xi=p[i];
			if(isnan(xi)){
				pi[i]=0;
			} else{
				if(zlog) xi=log10(fabs(xi));
				float x=(xi-min)*scale+offset;
				pi[i]=255<<24|crp(x, 0.75)<<16|crp(x, 0.5)<<8|crp(x, 0.25);
			}
		}
	} else{/*b/w */
		unsigned char *pc=(unsigned char *)pix;
		float scale, offset;
		if(fabs(max-min)>1.e-4*fabs(min)){
			scale=255./(max-min);
			offset=0;
		} else{//avoid division by zero
			scale=0;
			offset=127.5;
		}
		for(int i=0; i<nx*ny; i++){
			float xi=p[i];
			if(isnan(xi)){
				pc[i]=0;
			}else{
				if(zlog) xi=log10(fabs(xi));
				pc[i]=(unsigned char)((xi-min)*scale+offset);
			}
		}
	}
}

/**
   Thread function that receives UDP packets from the client into a buffer until
   reception fails. Experimental; the data is not yet used.

   @param[in] dummy Unused.
   @return NULL.
*/
void *listen_udp(void *dummy){
	(void)dummy;
	dbg_time("listen_dup listening at socket %d\n", udp_sock);
	char *buf=0;
	size_t bufsize=0;
	int counter=0;
	do{
		counter=udp_recv(&udp_client, &buf, &bufsize);
		info_time("listen_udp: %lu bytes received with counter %d.\n", bufsize, counter);
	} while(counter>0);
	return NULL;
}
/**
   Set the default zoom, legend, and axis scale settings of a newly allocated
   drawdata and initialize its mutex.

   @param[out] drawdata The drawdata to initialize.
*/
void drawdata_init(drawdata_t *drawdata){
	drawdata->zoomx=1;
	drawdata->zoomy=1;
	drawdata->square=-1;
	drawdata->legendbox=1;
	drawdata->legendcurve=1;
	drawdata->legendoffx=1;
	drawdata->legendoffy=0;
	drawdata->xylog[0]='n';
	drawdata->xylog[1]='n';
	drawdata->cumulast=-1;/*mark as unknown. */
	pthread_mutex_init(&drawdata->mutex, NULL);
	pthread_mutex_init(&drawdata->datamutex, NULL);
}
/**
   Free content but keep for reuse.

   @param[in,out] drawdata The drawdata whose content is freed.
*/
static void drawdata_freecontent(drawdata_t *drawdata){
	/*Only free the input received via fifo from draw.c */
	if(!drawdata->fig) return;
	pthread_mutex_lock(&drawdata->datamutex);//wait for cairo_draw_thread() to finish
	FREE(drawdata->fig);
	FREE(drawdata->name);
	FREE(drawdata->title);
	FREE(drawdata->xlabel);
	FREE(drawdata->ylabel);
	free_strarr(drawdata->legend, drawdata->nptsmax); drawdata->legend=NULL;
	free_strarr(drawdata->legend_ellipsis, drawdata->nptsmax); drawdata->legend_ellipsis=NULL;
	FREE(drawdata->filename);
	FREE(drawdata->filename_gif);
	FREE(drawdata->p0);
	FREE(drawdata->p1);
	FREE(drawdata->p);

	if(drawdata->npts>0){
		for(int ipts=0; ipts<drawdata->nptsmax; ipts++){
			FREE(drawdata->pts[ipts]);
		}
		FREE(drawdata->pts);
		FREE(drawdata->ptsdim);
	}
	if(drawdata->nstylemax>0){
		FREE(drawdata->style);
	}
	if(drawdata->ncirmax>0){
		FREE(drawdata->cir);
	}
	FREE(drawdata->limit_data);
	FREE(drawdata->limit_cumu);
	pthread_mutex_unlock(&drawdata->datamutex);
	//info_time("Free content: %p\n", drawdata);
}

static drawdata_t *HEAD=NULL;
/**
   Find the drawdata matching fig and name in the list, or create a new one.
   Also frees drawdata recycled by the GUI.

   @param[in,out] fig Figure name. Ownership is transferred: stored in a new drawdata or freed; set to NULL.
   @param[in,out] name Page name. Ownership is transferred: stored in a new drawdata or freed; set to NULL.
   @param[in] reset Whether to request update of the plot limits.
   @return The drawdata. Owned by the list; do not free.
*/
static drawdata_t *drawdata_get(char **fig, char **name, int reset){
	drawdata_t *drawdata=0;
	for(drawdata_t **pp=&HEAD; *pp; ){
		drawdata_t *p=*pp;
		if(__atomic_load_n(&p->recycle,__ATOMIC_SEQ_CST)==2){
			drawdata_freecontent(p);
			if(p->io_time+10<myclockd()){//recycled by GUI. give 10 seconds before free to avoid race condition
				*pp=p->next;
				FREE(p);
			}else{
				pp=&p->next;
			}
		} else {
			if(!__atomic_load_n(&p->recycle,__ATOMIC_SEQ_CST) && p->fig && p->name && !strcmp(p->fig, *fig)&&!strcmp(p->name, *name)){
				drawdata=p;
			}
			pp=&p->next;
		}
	}
	if(!drawdata){
		//create a new node
		drawdata=mycalloc(1, drawdata_t);
		drawdata->next=HEAD;
		HEAD=drawdata;
		drawdata_init(drawdata);
		drawdata->fig=*fig; *fig=0;
		drawdata->name=*name; *name=0;
	} else{
		//reset image, npoints, to default. do not reset memory
		/*while(!drawdata->drawn && drawdata->ready){
			warning_time("Wait for previous data to draw before receiving new data\n");
			mysleep(1);
		}*/
		FREE(*fig);
		FREE(*name);
	}
	if(reset){
		drawdata->update_limit=1;
	}
	if(drawdata->session<session){
		drawdata->session=session;
		drawdata->limit_manual=0;
		drawdata->zlim_manual=0;
		//drawdata->cumu=0;
		drawdata->update_zoom=2;
		drawdata->update_limit=1;
	}
	return drawdata;
}
/**
   Replace common span of legends by ...

   @param[in] legends Array of legends.
   @param[in] npts Number of legends.
   @param[in] nmax Number of entries to allocate (nptsmax), so that it can be freed with free_strarr().
   @return Newly allocated array of newly allocated strings; the caller frees them. NULL if legends is empty.
*/
static char** char_ellipsis(char *legends[], int npts, int nmax){
	if(!legends || npts<1 || !legends[0]){
		return NULL;
	}
	char **legends2=mycalloc(nmax, char *);
	for(int ipts=0; ipts<npts; ipts++){
		if(legends[ipts]){
			legends2[ipts]=strdup(legends[ipts]);
		}
	}
	int slen=strlen(legends[0]);
	for(int ip=1; ip<npts; ip++){//use the shortest length to avoid reading beyond any string
		if(!legends[ip]) return legends2;
		int slen2=strlen(legends[ip]);
		if(slen2<slen) slen=slen2;
	}
	if(npts<1 || slen<20){
		return legends2;
	}
	
	int cstart=-1;//start of common string
	int clen=0;//length if common string
	for(int is=0; is<slen; is++){
		char c0=legends2[0][is];
		int eq=1;
		//check whether this position is common.
		for(int ip=1; ip<npts; ip++){
			if(c0!=legends2[ip][is]){
				eq=0;break;
			}
		}
		
		if(eq){//common
			if(cstart!=-1){//continuation
				clen++;
			}else{
				cstart=is;//mark the start
				clen=0;
			}
		}
		if(cstart!=-1 && (!eq || is+1==slen)){//end of common or end of str.
			if(clen>4){//turn to ellipsis 
				for(int ip=0; ip<npts; ip++){
					for(int j=cstart; j<cstart+3; j++){
						legends2[ip][j]='.';
					}
					memmove(legends2[ip]+cstart+3, legends2[ip]+cstart+clen+1, strlen(legends2[ip])-cstart-clen);
				}
			}
			is=cstart+2;
			if(clen>4) slen-=clen-2;//all strings are shortened by the same amount
			cstart=-1;
		}
	}
	return legends2;
}
/**
   Delete pages that are not updated between DRAW_INIT and DRAW_FINAL

   @param[in] timclear Pages with io_time older than this (s) are deleted.
*/
static void drawdata_clear_older(float timclear){
	if(!HEAD) return;
	for(drawdata_t *p=HEAD; p; p=p->next){
		if(p->drawarea && p->io_time<timclear){
			info_time("Request deleting page %s %s\n", p->fig, p->name);
			g_idle_add((GSourceFunc)delete_page, p);
		}
	}
}
//CATCH_TO handles time out. BUF_CHECK closes the connection if a command reads beyond the message.
#define BUF_CHECK(len) if((long)(len)<0 || boff+(long)(len)>blen){close(sock); sock=-1; warning_time("invalid message: read %ld bytes at %d of %d.\n", (long)(len), boff, blen); break;}
#define READ_BUF_INT(p) BUF_CHECK(sizeof(int)); memcpy(&p, buf+boff, sizeof(int)); boff+=sizeof(int)
#define READ_BUF_N(p, len) BUF_CHECK(len); memcpy(p, buf+boff,len); boff+=len
#define CATCH_TO(A,p) if(A) {if(errno==EAGAIN ||errno==EWOULDBLOCK){continue;}else{ close(sock); sock=-1; dbg_time("read " #p " failed %s.", strerror(errno)); break;}}
#define CATCH(A,p) if(A) {close(sock); sock=-1; dbg_time("read " #p " failed %s.", strerror(errno)); break;}
#define STREADINT_TO(p) if(boff<blen){READ_BUF_INT(p);} else CATCH_TO(streadint(sock, &p), p)
#define STREADINT(p) if(boff<blen){READ_BUF_INT(p);} else CATCH(streadint(sock, &p),p)
#define STREAD(p,len) if(boff<blen){READ_BUF_N(p, len);} else CATCH(stread(sock,p,len),p)
#define STREADSTR(p)  if(boff<blen){int len; READ_BUF_INT(len); BUF_CHECK(len); p=(char*)realloc(p, len); READ_BUF_N(p, len);}else CATCH(streadstr(sock, &p),p)
//read and convert incoming data to float. The buffers are allocated with FLT_BYTES per element, the largest
//byte_float, as byte_float can change between plots while the capacity is tracked in elements.
#define FLT_BYTES sizeof(double)
#define STREADFLT(p,len) if(boff<blen){READ_BUF_N(p, len*byte_float);}else CATCH(stread(sock, p, len*byte_float),p) \
if(byte_float==8){								\
	for(int i=0; i<len; i++){					\
	    ((float*)p)[i]=(float)(((double*)p)[i]);\
	}											\
}
/**
   Replace client_path and client_path_full (~ expanded) in the GUI thread, which uses them, and update the title.
   Called through g_idle_add().

   @param[in] path The new path. Ownership is taken.
   @return FALSE so that it runs once.
*/
static gboolean set_client_path(gpointer path){
	free(client_path); client_path=(char*)path;
	free(client_path_full);
	if(client_path && client_path[0]=='~'){
		client_path_full=stradd(HOME, client_path+1, NULL);
	}else{
		client_path_full=client_path?strdup(client_path):NULL;
	}
	update_title(NULL);
	return FALSE;
}
/**
   Replace client_exename in the GUI thread, which uses it. Called through g_idle_add().

   @param[in] exename The new name. Ownership is taken.
   @return FALSE so that it runs once.
*/
static gboolean set_client_exename(gpointer exename){
	free(client_exename); client_exename=(char*)exename;
	return FALSE;
}
/**socket*/
int sock;
/**client PID. -1: disconnected. 0: idle. >1: active plotting*/
int client_pid=-1;
/**old client PID.*/
int client_pidold=-1;
int draw_id=0; //1: maos, 2: drawres.
/**set to 0 to stop listening*/
int keep_listen=1;
/**whether client only wants to draw to the active tab.*/
int draw_single=0;
/**current*/
static drawdata_t *drawdata=NULL;
/**previous*/
static drawdata_t *drawdata_prev=NULL;
char *client_hostname=NULL;
/**received*/
char *client_path=NULL;
/**with ~ expanded.*/
char *client_path_full=NULL;
/**client executable name.*/
char *client_exename=NULL;
int npts=0;
/**
   Thread function that receives drawing commands from the client and queues each
   completed page to the GUI with addpage(). user_data is either a socket number
   or a hostname; with a hostname the socket is obtained through the scheduler
   (CMD_DRAWSER with -draw_id), retrying every 60 seconds on failure, and
   reconnects after disconnection. Runs until keep_listen is cleared.

   Protocol (see lib/draw.c): each message is DRAW_ENTRY, the payload length,
   and the command, followed by the payload, which is read into a buffer and
   parsed from it with the STREAD* macros (an older client sends commands
   without DRAW_ENTRY, which are read from the socket directly). A page is
   DRAW_START, DRAW_FIG, DRAW_NAME, then data and attribute commands, and
   DRAW_END. DRAW_NAME selects (or creates) the drawdata with drawdata_get()
   and locks its datamutex, which is held until DRAW_END so that
   cairo_draw_thread() does not use data that is being updated. Floating point
   arrays are sent with byte_float bytes per element (DRAW_FLOAT) and are
   converted to float in place. DRAW_HEARTBEAT is sent by the scheduler every
   10 seconds; the socket has a 30 second receive timeout.

   @param[in] user_data Socket number or hostname as a string. If NULL, uses previous information.
   @return NULL.
*/
void *listen_draw(void *user_data){
	if(user_data){
		char *str2=0;
		sock=strtol((char *)user_data, &str2, 10);
		if(str2!=user_data){//argument is a number
			if(sock<0){
				error("sock=%d is invalid\n", sock);
			}
			client_hostname=strdup(addr2name(socket_peer(sock)));
		} else{//not a number, hostname
			client_hostname=strdup((char *)user_data);
			sock=-1;
		}
	}//else: use previous information
	while(keep_listen){
		client_pid=-1;
		if(sock<0&&client_hostname){
#ifdef MAOS_DISABLE_SCHEDULER
			error("Must use socket when scheduler is disabled\n");
#endif
			dbg_time("Connecting to %s\n", client_hostname);
			sock=scheduler_connect(client_hostname);
			if(sock==-1){
				warning_time("connect to %s failed, retry in 60 seconds.\n", client_hostname);
				mysleep(60);
				continue;
			}
			int cmd[2]={CMD_DRAWSER, -draw_id};
			if(stwriteintarr(sock, cmd, 2)||streadintarr(sock, cmd, 1)||cmd[0]){
				warning_time("Failed to register sock in scheduler, retry in 60 seconds.\n");
				close(sock);
				mysleep(60);
				continue;
			}
		}
		g_idle_add(update_fpslabel, GINT_TO_POINTER(0));//run once
		if(sock!=-1){
			client_pid=0;
			//we set socket timeout to check disconnection.
			//server sends heartbeat every 10 seconds (since 2021-09-29).
			if(socket_block(sock, 1)||socket_recv_timeout(sock, 30)){//was 600. changed to 30 to detect disconnection.
				sock=-1;
				warning("Set sock block and timout failed.\n");
			}
		}
		draw_single=0;
		char *fig=0;
		char *name=0;
		int cmd=0;
		int nlen=0;
		char *buf=0;//read socket into buffer
		int boff=0;//buffer read offset
		int blen=0;//content length
		int bsize=0;//memory allocation size
		//int pid=getpid();
		if(sock!=-1) dbg_time("listen_draw is listening at %d\n", sock);
		while(sock!=-1){
			if(boff>blen){
				error("buffer over use: boff=%d, blen=%d, bsize=%d\n", boff, blen, bsize);
			}
			STREADINT_TO(cmd);//handles time out.
			if(cmd==DRAW_ENTRY){//every message in new format start with DRAW_ENTRY.
				STREADINT(nlen);
				STREADINT(cmd);
				if(nlen<0){
					close(sock); sock=-1; warning_time("invalid message length %d\n", nlen); break;
				}
				if(1 && nlen && boff>=blen){//read into buffer
					if(nlen>bsize){
						buf=(char*)realloc(buf, nlen);
						bsize=nlen;
					}
					STREAD(buf, nlen);
					blen=nlen;
					boff=0;//reset position in buffer
				}
			}
			//if(cmd!=DRAW_HEARTBEAT) dbg_time("%d received %d\n", pid, cmd);

			switch(cmd){
			case DRAW_FRAME:{//in new format, every frame start with this. Place holder to handle UDP.
				int sizes[4];
				STREAD(sizes, sizeof(int)*4);
			};break;
			case DRAW_START://0
				//tic;
				if(drawdata) warning_time("listen_draw: drawdata=%p, should be NULL.\n", drawdata);
				if(fig) warning_time("fig=%s, should be NULL.\n", fig);
				if(name) warning_time("name=%s\n, should be NULL.\n", name);
				break;
			case DRAW_DATA:/*image data. */
			{
				int32_t header[2];
				STREAD(header, 2*sizeof(int32_t));
				long tot=header[0]*header[1];
				if(drawdata->nmax<tot){
					drawdata->nmax=tot;
					drawdata->p0=(float*)realloc(drawdata->p0, tot*FLT_BYTES);
					free(drawdata->p1);//recreate below when lpf<1. p1 is NULL or has nmax elements.
					drawdata->p1=NULL;
					drawdata->p=(char*)realloc(drawdata->p, tot*sizeof(int));
				}
				if(tot>0){
					if(lpf<1&&drawdata->p1){
						STREADFLT(drawdata->p1, tot);
						for(long i=0; i<tot; i++){
							drawdata->p0[i]=drawdata->p0[i]*(1.-lpf)+drawdata->p1[i]*lpf;
						}
					}else{
						STREADFLT(drawdata->p0, tot);
						if(lpf<1&&!drawdata->p1){
							drawdata->p1=(float*)malloc(drawdata->nmax*FLT_BYTES);
						}
					}
				}
				drawdata->nx=header[0];
				drawdata->ny=header[1];
			}
			break;
			case DRAW_HEARTBEAT:/*no action*/
				io_heartbeat=myclocki();
				//dbg_time("heatbeat=%d\n", io_heartbeat);
				break;
			case DRAW_POINTS:
			{
				int ipts=npts;
				npts++;
				if(npts>drawdata->nptsmax){
					drawdata->pts=myrealloc(drawdata->pts, npts, float *);
					drawdata->style_pts=myrealloc(drawdata->style_pts, npts, int);
					drawdata->ptsdim=(int(*)[2])realloc(drawdata->ptsdim, npts*2*sizeof(int));
					drawdata->legend=myrealloc(drawdata->legend, npts, char *);
					if(drawdata->legend_ellipsis){//keep it with nptsmax entries
						drawdata->legend_ellipsis=myrealloc(drawdata->legend_ellipsis, npts, char *);
					}
					for(; drawdata->nptsmax<npts; drawdata->nptsmax++){
						drawdata->pts[drawdata->nptsmax]=NULL;
						drawdata->style_pts[drawdata->nptsmax]=0;
						drawdata->ptsdim[drawdata->nptsmax][0]=0;
						drawdata->ptsdim[drawdata->nptsmax][1]=0;
						drawdata->legend[drawdata->nptsmax]=NULL;
						if(drawdata->legend_ellipsis) drawdata->legend_ellipsis[drawdata->nptsmax]=NULL;
					}
				}
				int nptsx, nptsy;

				STREADINT(nptsx);
				STREADINT(nptsy);
				STREADINT(drawdata->square);
				drawdata->grid=1;
				if(drawdata->ptsdim[ipts][0]*drawdata->ptsdim[ipts][1]<nptsx*nptsy){
					drawdata->pts[ipts]=(float*)realloc(drawdata->pts[ipts], nptsx*nptsy*FLT_BYTES);
					//drawdata->icumu=0;
				}
				drawdata->ptsdim[ipts][0]=nptsx;
				drawdata->ptsdim[ipts][1]=nptsy;
				if(nptsx*nptsy>0){
					STREADFLT(drawdata->pts[ipts], nptsx*nptsy);

#define FIND_ICUMU(T)\
	T sumc=0; T *p=(T*)drawdata->pts[ipts];\
		for(isim0=nptsx-1; isim0>1; isim0--){\
			sumc+=p[isim0];\
			if((nptsx-isim0)>25 && p[isim0-1]*(nptsx-isim0)>sumc*1.2){\
				break;\
			}\
		}
					if(!drawdata->icumu||drawdata->icumu>nptsx){
						int isim0=0;
						if(byte_float==4){
							FIND_ICUMU(float);
						}else if(byte_float==8){
							FIND_ICUMU(double);
						}else{
							isim0=nptsx/5;
						}
						drawdata->icumu=isim0;
					}
				}
				//info("%s %s: %dx%d\n", drawdata->fig, drawdata->name, nptsx, nptsy);
			}
			break;
			case DRAW_STYLE:
				STREADINT(drawdata->nstyle);
				if(drawdata->nstylemax<drawdata->nstyle){
					drawdata->style=myrealloc(drawdata->style, drawdata->nstyle, uint32_t);
					drawdata->nstylemax=drawdata->nstyle;
				}
				STREAD(drawdata->style, sizeof(uint32_t)*drawdata->nstyle);
				break;
			case DRAW_CIRCLE:
				STREADINT(drawdata->ncir);
				if(drawdata->ncirmax<drawdata->ncir){
					drawdata->cir=(float(*)[4])realloc(drawdata->cir, 4*drawdata->ncir*FLT_BYTES);
					drawdata->ncirmax=drawdata->ncir;
				}
				STREADFLT(drawdata->cir, 4*drawdata->ncir);
				break;
			case DRAW_LIMIT:
				if(!drawdata->limit_data){
					drawdata->limit_data=(float*)malloc(4*FLT_BYTES);
				}
				STREADFLT(drawdata->limit_data, 4);
				drawdata->limit_manual=1;
				break;
			case DRAW_FIG:
				STREADSTR(fig);
				break;
			case DRAW_NAME:
				STREADSTR(name);
				if(fig&&name){
					if(drawdata){//previous page is not finished with DRAW_END
						pthread_mutex_unlock(&drawdata->datamutex);
					}
					drawdata=drawdata_get(&fig, &name, 0);
					//hold datamutex until DRAW_END so that cairo_draw_thread() does not use the data while it is being updated.
					pthread_mutex_lock(&drawdata->datamutex);
					npts=0;
				} else{
					warning_time("Invalid usage: fig should be provided before name.\n");
				}
				break;
			case DRAW_TITLE:
				STREADSTR(drawdata->title);
				break;
			case DRAW_XLABEL:
				STREADSTR(drawdata->xlabel);
				break;
			case DRAW_YLABEL:
				STREADSTR(drawdata->ylabel);
				break;
			case DRAW_ZLIM:
				if(drawdata->zlim_manual!=2){
					STREADFLT(drawdata->zlim, 2);
					drawdata->zlim_manual=1;
					drawdata->zlog_last=0;//zlim is not in log format.
				}else{
					double temp[2];
					STREADFLT(temp, 2);
				}
				break;
			case DRAW_LEGEND:
				for(int i=0; i<npts; i++){
					STREADSTR(drawdata->legend[i]);
				}
				break;
			case DRAW_XYLOG:
				STREAD(drawdata->xylog, sizeof(char)*2);
				break;
			case DRAW_FINAL:
				session++;
				//dbg_time("client is done\n");
				if(io_timeclear){
					drawdata_clear_older(io_timeclear);
				}
				client_pid=0;
				g_idle_add(finalize_gif, NULL);
				break;
			case DRAW_FLOAT:
				//notice that this value can change from plot to plot
				//currently, points uses real (default to double), while image uses float.
				//memory in drawdaemon are allocated ALWAYS using float
				STREADINT(byte_float);
				if(byte_float!=4 && byte_float!=8){
					error("invalid byte_float=%d\n", byte_float);
				}
				break;
			case DRAW_UDPPORT://received UDP port from client
			{
				STREADINT(client_port);
				client_addr=socket_peer(sock);
				info_time("received udp port %d fron client %s\n", client_port, addr2name(client_addr));

				if(udp_sock<=0){
					udp_sock=bind_socket(SOCK_DGRAM, 0, 0);
				}
				int server_port=socket_port(udp_sock);
				struct sockaddr_in add;
				add.sin_family=AF_INET;
				add.sin_addr.s_addr=client_addr;
				add.sin_port=htons(client_port);
				if(connect(udp_sock, (const struct sockaddr *)&add, sizeof(add))){
					warning_time("connect udp socket to client failed with error %d\n", errno);
				} else{
					//initial handshake with fixed buffer size of 64 ints. The length can not be increased.
					int cmd2[64]={0};
					cmd2[0]=DRAW_ENTRY;
					cmd2[1]=sizeof(int)*4;
					cmd2[2]=1;//protocol version
					cmd2[3]=server_port;
					cmd2[4]=UDP_PAYLOAD;
					cmd2[5]=UDP_HEADER;
					udp_client.header=UDP_HEADER;
					udp_client.payload=UDP_PAYLOAD;
					udp_client.peer_addr=add;
					udp_client.version=1;
					udp_client.sock=udp_sock;
					if(send(udp_sock, cmd2, sizeof(cmd2), 0)<(ssize_t)sizeof(cmd2)){
						warning_time("write to client failed with error %d\n", errno);
					} else{
						thread_new(listen_udp, NULL);
					}
				}
			}
			break;
			case DRAW_INIT:
			{
				io_timeclear=myclockd();//when DRAW_FINAL is called, plots older than this will will be cleared
			}
			break;
			case DRAW_PID:
			{
				STREADINT(client_pid);
				client_pidold=client_pid;
				g_timeout_add(2000, update_fpslabel, GINT_TO_POINTER(1));//will cancel when idle or disconnected
			}
			break;
			case DRAW_ZLOG://flip zlog
				STREADINT(drawdata->zlog);
				break;
			case DRAW_PATH:
			{//client_path is used by the GUI thread, so it is replaced there
				char *path=NULL;
				STREADSTR(path);
				g_idle_add(set_client_path, path);
			}
				break;
			case DRAW_EXENAME:
			{
				char *exename=NULL;
				STREADSTR(exename);
				g_idle_add(set_client_exename, exename);
			}
				break;
			case DRAW_DX:
			{
				int ndx=0;
				STREADINT(ndx);
				if(!drawdata->dx || ndx>drawdata->ndx){
					drawdata->dx=(float*)realloc(drawdata->dx, FLT_BYTES*ndx);
				}
				drawdata->ndx=ndx;
				STREADFLT(drawdata->dx, drawdata->ndx);
			}
			break;
			case DRAW_END:
			{
				drawdata->npts=npts;
				if(drawdata->npts>0){
					drawdata->cumuquad=1;
					if(drawdata->nstyle>1){
						if(drawdata->nstyle!=drawdata->npts){
							warning_time("nstyle must equal to npts\n");
							drawdata->nstyle=0;/*disable it. keep the buffer which is tracked by nstylemax.*/
						}
					}
					drawdata->update_limit=1; //data range may be changed. recompute.
					free_strarr(drawdata->legend_ellipsis, drawdata->nptsmax);
					drawdata->legend_ellipsis=char_ellipsis(drawdata->legend, npts, drawdata->nptsmax);
				}
				if(drawdata->nx&&drawdata->ny){/*draw image */
					if(!drawdata->limit_data){
						drawdata->limit_data=(float*)calloc(4, FLT_BYTES);//DRAW_LIMIT may read doubles into it
						drawdata->limit_manual=0;
					}
					if(!drawdata->limit_manual){
						drawdata->limit_data[0]=-0.5;
						drawdata->limit_data[1]=drawdata->nx-0.5;
						drawdata->limit_data[2]=-0.5;
						drawdata->limit_data[3]=drawdata->ny-0.5;
					}
					if(drawdata->nx_last!=drawdata->nx || drawdata->ny_last!=drawdata->ny){
						drawdata->update_zoom=2;
						drawdata->nx_last=drawdata->nx;
						drawdata->ny_last=drawdata->ny;
					}
					if(drawdata->square==-1) drawdata->square=1;//default to square for images.
					drawdata->zlim_changed=1;//ask cairo_draw to reconvert the data
				}
				drawdata->frame_io++;
				drawdata->ready=1;
				
				if(drawdata_prev&&drawdata_prev==drawdata){//same drawdata is updated, enable computing framerate.
					io_time2=io_time1;
				} else{
					io_time2=0;//this disables frame rate printing
				}
				io_time1=myclockd();
				drawdata->io_time=io_time1;
				drawdata_prev=drawdata;//for computing time
				pthread_mutex_unlock(&drawdata->datamutex);
				g_idle_add((GSourceFunc)addpage, drawdata);//race condition: it may happen after drawdata was destroyed in the GUI.
				//info("Queuing %p: %s, %s\n", drawdata, drawdata->fig, drawdata->name);
				drawdata=NULL;
			}
			break;
			case -1://read failed or server request close.
				close(sock);
				sock=-1;
				break;
			default:
				warning_time("Unknown cmd: %d with size %d\n", cmd, nlen);
				if(nlen && blen){
					boff=blen;//ignore the message
				}
			}/*switch */
			cmd=-1;
			nlen=0;
		}/*while */
		if(drawdata){//disconnected before DRAW_END
			pthread_mutex_unlock(&drawdata->datamutex);
			drawdata=NULL;
		}
	}
	g_idle_add(update_fpslabel, GINT_TO_POINTER(0));//run once
	dbg_time("Stop listening.\n");
	if(sock!=-1) close(sock);
	sock=-1;
	client_pid=-1;
	return NULL;
}
