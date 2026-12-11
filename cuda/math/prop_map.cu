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
#include "prop_map.h"
/**
   Interpolation weight of an input point at offset k from the point (floor) of
   the fractional position f: bilinear (k=0, 1) or cubic (k=-1 to 2) with
   coefficients cc.
*/
__device__ static inline Real map2map_wt(Real f, int k, const Real* cc){
	if(!cc) return k==0?(1.f-f):f;
	switch(k){
	case -1: return (1.f-f)*(1.f-f)*(cc[3]+cc[4]*(1.f-f));
	case 0: return cc[0]+f*f*(cc[1]+cc[2]*f);
	case 1: return cc[0]+(1.f-f)*(1.f-f)*(cc[1]+cc[2]*(1.f-f));
	default: return f*f*(cc[3]+cc[4]*f);
	}
}
/**
   Clamp an index to [lo, hi].
*/
__device__ static inline int map2map_clamp(int i, int lo, int hi){
	return i<lo?lo:(i>hi?hi:i);
}
/**
   The weights w and input points t of the stencil along one axis of the point
   with floor index j and fraction f, on an input with points [lo, hi]:
   bilinear with a neighbor beyond the edge replaced by the edge point
   (renormalized weights), or zero (mode 1, reverse), or cubic with the stencil
   cut and the weights renormalized, as prop() and mkh() in CPU.

   @return The number of input points.
*/
__device__ static inline int map2map_axis(Real* w, int* t, int j, Real f, const Real* cc, int lo, int hi, int mode){
	int n=0;
	if(!cc){
		if(mode==1){//zero beyond the edge
			if(j>=lo&&j<=hi){ w[n]=1.f-f; t[n++]=j; }
			if(j+1>=lo&&j+1<=hi){ w[n]=f; t[n++]=j+1; }
		} else{
			const int a=map2map_clamp(j, lo, hi), b=map2map_clamp(j+1, lo, hi);
			if(a==b){
				w[0]=1; t[0]=a; n=1;
			} else{
				w[0]=1.f-f; t[0]=a; w[1]=f; t[1]=b; n=2;
			}
		}
	} else{
		Real sum=0;
		for(int k=-1; k<3; k++){
			if(j+k>=lo&&j+k<=hi){
				w[n]=map2map_wt(f, k, cc);
				t[n]=j+k;
				sum+=w[n];
				n++;
			}
		}
		if(n<4){//cut: renormalize
			for(int i=0; i<n; i++) w[i]/=sum;
		}
	}
	return n;
}
/**
   One point (ix, iy) of map2map_do() whose stencil is not within the input,
   with the weights of map2map_axis():
   - mode 0, forward: pdir+=alpha*H*pps.
   - mode 1, reverse (the reverse entry of a matched bilinear transpose, which
     interpolates pdir onto pps): pps+=alpha*H'*pdir, where H is of the forward
     entry: the points of pdir beyond its edge are zero.
   - mode 2, scatter (CUDA_ATOMIC_TRANSPOSE): pps+=alpha*H'*pdir with atomicAdd.

   The other parameters are those of map2map_gather().
*/
__device__ static void map2map_edge_point(Real* pps, Real* pdir, const map2map_t* datai, Real alpha,
	int ix, int iy, int mode){
	const Real* cc=datai->cc;
	//the input of the interpolation and its points along x and y
	const Real* in=mode==1?pdir:pps;
	const int nxin=mode==1?datai->nxdir:datai->nxps;
	const int lox=mode==1?-datai->offdirx:-datai->offpsx;
	const int loy=mode==1?-datai->offdiry:-datai->offpsy;
	const int hix=lox-1+(mode==1?datai->nxdir:datai->nxps);
	const int hiy=loy-1+(mode==1?datai->nydir:datai->nyps);
	const Real y=datai->dispy+iy*datai->yratio;
	const int jy=(int)Z(floor)(y);
	const Real x=datai->dispx+ix*datai->xratio;
	const int jx=(int)Z(floor)(x);
	Real wx[4], wy[4];
	int tx[4], ty[4];
	const int nkx=map2map_axis(wx, tx, jx, x-jx, cc, lox, hix, mode);
	const int nky=map2map_axis(wy, ty, jy, y-jy, cc, loy, hiy, mode);
	if(mode==2){
		const Real v=alpha*pdir[ix+iy*datai->nxdir];
		for(int ky=0; ky<nky; ky++){
			for(int kx=0; kx<nkx; kx++){
				atomicAdd(&pps[tx[kx]+ty[ky]*nxin], v*wx[kx]*wy[ky]);
			}
		}
	} else{
		Real sum=0;
		for(int ky=0; ky<nky; ky++){
			for(int kx=0; kx<nkx; kx++){
				sum+=wx[kx]*wy[ky]*in[tx[kx]+ty[ky]*nxin];
			}
		}
		if(mode==1){
			pps[ix+iy*datai->nxps]+=alpha*sum;
		} else{
			pdir[ix+iy*datai->nxdir]+=alpha*sum;
		}
	}
}
/**
   map2map_edge_point() for bilinear interpolation without scatter (mode 0 or
   1), inline: the four points with clamped indices, whose weights are zero
   beyond the edge for the reverse (mode 1).
*/
__device__ static inline void map2map_edge_linear(Real* pps, Real* pdir, const map2map_t* datai, Real alpha,
	int ix, int iy, int mode){
	const Real* in=mode==1?pdir:pps;
	const int nxin=mode==1?datai->nxdir:datai->nxps;
	const int lox=mode==1?-datai->offdirx:-datai->offpsx;
	const int loy=mode==1?-datai->offdiry:-datai->offpsy;
	const int hix=lox-1+(mode==1?datai->nxdir:datai->nxps);
	const int hiy=loy-1+(mode==1?datai->nydir:datai->nyps);
	const Real x=datai->dispx+ix*datai->xratio;
	const Real y=datai->dispy+iy*datai->yratio;
	const int jx=(int)Z(floor)(x), jy=(int)Z(floor)(y);
	Real fx=x-jx, fy=y-jy;
	Real gx=1.f-fx, gy=1.f-fy;
	if(mode==1){//zero beyond the edge
		if(jx<lox) gx=0;
		if(jx+1>hix) fx=0;
		if(jy<loy) gy=0;
		if(jy+1>hiy) fy=0;
	}//else: clamped, both points are the edge point
	const int x0=map2map_clamp(jx, lox, hix), x1=map2map_clamp(jx+1, lox, hix);
	const int y0=map2map_clamp(jy, loy, hiy)*nxin, y1=map2map_clamp(jy+1, loy, hiy)*nxin;
	const Real sum=(in[x0+y0]*gx+in[x1+y0]*fx)*gy+(in[x0+y1]*gx+in[x1+y1]*fx)*fy;
	if(mode==1){
		pps[ix+iy*datai->nxps]+=alpha*sum;
	} else{
		pdir[ix+iy*datai->nxdir]+=alpha*sum;
	}
}
/**
   The first index from i0 in steps of step that is not below lo.
*/
__device__ static inline int map2map_first(int i0, int lo, int step){
	return i0>=lo?i0:i0+((lo-i0+step-1)/step)*step;
}
/**
   The range [a, b) of the output points along one axis whose stencil,
   [floor-kin0, floor+kin1] of their input index disp+i*ratio, is within the
   input points [lo, hi], less one point on each side against round off, within
   the n points.
*/
__device__ static inline void map2map_inner(int& a, int& b, Real disp, Real ratio, int lo, int hi, int kin0, int kin1, int n){
	a=(int)Z(ceil)((lo+kin0-disp)/ratio)+1;
	b=(int)Z(ceil)((hi-kin1+1-disp)/ratio)-1;
	if(a<0) a=0;
	if(b>n) b=n;
	if(b<a) b=a;
}
/**
   Call f(ix, iy) for the points [0, nx)x[0, ny) outside [xa, xb)x[ya, yb),
   distributed evenly over the threads (thread tid of nthread): the rows below
   ya, those from yb, and the columns before xa and from xb of the others.
*/
template<typename F>
__device__ static void map2map_frame(int nx, int ny, int xa, int xb, int ya, int yb, int tid, int nthread, F f){
	const int nside=xa+nx-xb;//points of a middle row
	const long nbot=(long)ya*nx;
	const long nmid=(long)(yb-ya)*nside;
	const long ntot=nbot+nmid+(long)(ny-yb)*nx;
	for(long k=tid; k<ntot; k+=nthread){
		if(k<nbot){
			f((int)(k%nx), (int)(k/nx));
		} else if(k<nbot+nmid){
			const int ix=(int)((k-nbot)%nside);
			f(ix<xa?ix:xb+ix-xa, ya+(int)((k-nbot)/nside));
		} else{
			const long k2=k-nbot-nmid;
			f((int)(k2%nx), yb+(int)(k2/nx));
		}
	}
}
#if !CUDA_ATOMIC_TRANSPOSE
/**
   The weight of input point p along one axis in the interpolation of a point
   with floor index j and fraction f, on an input with points [lo, hi], as prop()
   and mkh() in CPU: bilinear with a neighbor beyond the edge replaced by the edge
   point (renormalized weights), or cubic with the stencil cut and the weights
   renormalized. Separable: the 2d weight is the product of those of x and y.
*/
__device__ static inline Real map2map_wt_edge(int p, int j, Real f, const Real* cc, int lo, int hi){
	if(!cc){
		Real w=0;
		if(map2map_clamp(j, lo, hi)==p) w+=1.f-f;
		if(map2map_clamp(j+1, lo, hi)==p) w+=f;
		return w;
	}
	const int k=p-j;
	if(k<-1||k>2||p<lo||p>hi) return 0;
	const Real w=map2map_wt(f, k, cc);
	if(j-1>=lo&&j+2<=hi) return w;//the stencil is not cut
	Real s=0;
	for(int k2=(lo-j>-1?lo-j:-1); k2<=(hi-j<2?hi-j:2); k2++){
		s+=map2map_wt(f, k2, cc);
	}
	return w/s;
}
/**
   One point (px, py) of the screen in map2map_gather() whose contributing
   points may be clamped or cut at the edge [lox, hix]x[loy, hiy]: with the
   weights of map2map_wt_edge().
*/
__device__ static void map2map_gather_edge(Real* pps, const Real* pdir, const map2map_t* datai, Real alpha,
	int px, int py, int lox, int hix, int loy, int hiy){
	const Real* cc=datai->cc;
	const int kmin=cc?-1:0;
	const int kmax=cc?2:1;
	const Real dispx=datai->dispx, dispy=datai->dispy;
	const Real xratio=datai->xratio, yratio=datai->yratio;
	const int ndirx=datai->nxdir;
	int mylo=(int)Z(ceil)((py-kmax-dispy)/yratio)-1;
	int myhi=(int)Z(floor)((py-kmin+1-dispy)/yratio)+1;
	if(mylo<0) mylo=0;
	if(myhi>datai->ny-1) myhi=datai->ny-1;
	int mxlo=(int)Z(ceil)((px-kmax-dispx)/xratio)-1;
	int mxhi=(int)Z(floor)((px-kmin+1-dispx)/xratio)+1;
	if(mxlo<0) mxlo=0;
	if(mxhi>datai->nx-1) mxhi=datai->nx-1;
	//the weights along x, which are the same for each row, kept if there are not too many
	const int NWX=64;
	Real wtx[NWX];
	const int keep=mxhi-mxlo<NWX;
	if(keep){
		for(int mx=mxlo; mx<=mxhi; mx++){
			const Real x=dispx+mx*xratio;
			const int jx=(int)Z(floor)(x);
			wtx[mx-mxlo]=map2map_wt_edge(px, jx, x-jx, cc, lox, hix);
		}
	}
	Real sum=0;
	for(int my=mylo; my<=myhi; my++){
		const Real y=dispy+my*yratio;
		const int jy=(int)Z(floor)(y);
		const Real wty=map2map_wt_edge(py, jy, y-jy, cc, loy, hiy);
		if(wty==0) continue;
		for(int mx=mxlo; mx<=mxhi; mx++){
			Real wt;
			if(keep){
				wt=wtx[mx-mxlo]*wty;
			} else{
				const Real x=dispx+mx*xratio;
				const int jx=(int)Z(floor)(x);
				wt=map2map_wt_edge(px, jx, x-jx, cc, lox, hix)*wty;
			}
			if(Z(fabs)(wt)>EPS){
				sum+=wt*pdir[mx+my*ndirx];
			}
		}
	}
	pps[px+py*datai->nxps]+=alpha*sum;
}
/**
   Transpose of the interpolation of map2map_do() (bilinear with any ratio, or
   cubic) as a gather: each point of pps sums, in a fixed order, the points of
   pdir that the forward operation interpolates from it, instead of each point
   of pdir adding to pps with atomicAdd. The result does not change between
   runs. The input points of an output point are found by recomputing their
   position as the forward operation does.

   @param[in,out] pps Phase screen (output), accumulated into.
   @param[in] pdir Direction (input).
   @param[in] datai Propagation parameters.
   @param[in] alpha Scaling factor.
   @param[in] ix0, iy0 First output point of this thread.
   @param[in] stepx, stepy Stride between the points of this thread.
*/
__device__ static void map2map_gather(Real* pps, const Real* pdir, const map2map_t* datai, Real alpha,
	int ix0, int iy0, int stepx, int stepy){
	const Real* cc=datai->cc;
	const int kmin=cc?-1:0;//stencil around the point
	const int kmax=cc?2:1;
	const Real dispx=datai->dispx;
	const Real dispy=datai->dispy;
	const Real xratio=datai->xratio;
	const Real yratio=datai->yratio;
	const int nx=datai->nx;
	const int ny=datai->ny;
	const int ndirx=datai->nxdir;
	const int npsx=datai->nxps;
	//range of output points touched by the forward operation, within the screen (clamped at the edge).
	int pxmin=(int)Z(floor)(dispx)+kmin;
	int pxmax=(int)Z(floor)(dispx+(nx-1)*xratio)+kmax;
	int pymin=(int)Z(floor)(dispy)+kmin;
	int pymax=(int)Z(floor)(dispy+(ny-1)*yratio)+kmax;
	if(pxmax<-datai->offpsx) pxmax=-datai->offpsx;//all points beyond the edge: clamped to it
	if(pymax<-datai->offpsy) pymax=-datai->offpsy;
	if(pxmin>npsx-datai->offpsx-1) pxmin=npsx-datai->offpsx-1;
	if(pymin>datai->nyps-datai->offpsy-1) pymin=datai->nyps-datai->offpsy-1;
	if(pxmin<-datai->offpsx) pxmin=-datai->offpsx;
	if(pymin<-datai->offpsy) pymin=-datai->offpsy;
	if(pxmax>=npsx-datai->offpsx) pxmax=npsx-datai->offpsx-1;
	if(pymax>=datai->nyps-datai->offpsy) pymax=datai->nyps-datai->offpsy-1;
	//with points near the edge (datai->edge): the points of the screen whose contributing points may be clamped or cut
	const int lox=-datai->offpsx, hix=npsx-datai->offpsx-1;
	const int loy=-datai->offpsy, hiy=datai->nyps-datai->offpsy-1;
	const int bw=cc?3:1;
	//with points near the edge: the interior, [pxa, pxb)x[pya, pyb), here, the others by map2map_gather_edge() after
	int pxa=pxmin, pxb=pxmax+1, pya=pymin, pyb=pymax+1;
	if(datai->edge){
		if(pxa<lox+bw) pxa=lox+bw;
		if(pxb>hix-bw+1) pxb=hix-bw+1;
		if(pya<loy+bw) pya=loy+bw;
		if(pyb>hiy-bw+1) pyb=hiy-bw+1;
		if(pxb<pxa) pxb=pxa;
		if(pyb<pya) pyb=pya;
	}
	for(int py=map2map_first(pymin+iy0, pya, stepy); py<pyb; py+=stepy){
		//input rows whose point is within py-kmax to py-kmin, with one more on each side for round off.
		int mylo=(int)Z(ceil)((py-kmax-dispy)/yratio)-1;
		int myhi=(int)Z(floor)((py-kmin+1-dispy)/yratio)+1;
		if(mylo<0) mylo=0;
		if(myhi>ny-1) myhi=ny-1;
		for(int px=map2map_first(pxmin+ix0, pxa, stepx); px<pxb; px+=stepx){
			int mxlo=(int)Z(ceil)((px-kmax-dispx)/xratio)-1;
			int mxhi=(int)Z(floor)((px-kmin+1-dispx)/xratio)+1;
			if(mxlo<0) mxlo=0;
			if(mxhi>nx-1) mxhi=nx-1;
			Real sum=0;
			for(int my=mylo; my<=myhi; my++){
				const Real y0=dispy+my*yratio;
				const int jy=(int)Z(floor)(y0);
				const Real y=y0-jy;
				const int ky=py-jy;
				if(ky<kmin||ky>kmax) continue;
				const Real wty=map2map_wt(y, ky, cc);
				for(int mx=mxlo; mx<=mxhi; mx++){
					const Real x0=dispx+mx*xratio;
					const int jx=(int)Z(floor)(x0);
					const Real x=x0-jx;
					const int kx=px-jx;
					if(kx<kmin||kx>kmax) continue;
					const Real wt=map2map_wt(x, kx, cc)*wty;
					if(Z(fabs)(wt)>EPS){
						sum+=wt*pdir[mx+my*ndirx];
					}
				}
			}
			pps[px+py*npsx]+=alpha*sum;
		}
	}
	if(datai->edge&&pxmax>=pxmin&&pymax>=pymin){
		map2map_frame(pxmax-pxmin+1, pymax-pymin+1, pxa-pxmin, pxb-pxmin, pya-pymin, pyb-pymin,
			ix0+iy0*stepx, stepx*stepy, [&](int ix, int iy){
				map2map_gather_edge(pps, pdir, datai, alpha, pxmin+ix, pymin+iy, lox, hix, loy, hiy);
			});
	}
}
#endif

/**
  One kernel that maximizes parallelism for map to map propagation, linear or
  cubic to enable fully parallelization across the full GPU. 
  
  let XLOC be ps (phase screen) 
  let WFS be dir (each WFS traces along a direction) 
  There are three types of propagation:
  - XLOC to WFS Forward: Propagate from XLOC to WFS (Parallel across each WFS). Launch successive kernels for each layer.
  - WFS to XLOC Backward (Transpose): Propagate from WFS to XLOC (Parallel across each Layer). Launch successive kernels for
  each direction.
  - Layer to layer cache: Fully parallel. 

  Do not separate the function branches because each layer/wfs combination may
  use different branches.

  The output grid x/y is parallel with the input grid x/y axis. There cannot be rotation
  or higher order distortion effects.

  2024-07-25: Do not loop over layers (forward) or directions (backward) inside
  the kernel because they may have different offset and therefore requires block
  to block synchronization between loop steps (which is not possible).

  @param[in] data Prepared parameters for the propagation (device memory).
  @param[in,out] pdirs Data pointers for each WFS dir (dir). Accumulated into for forward propagation.
  @param[in,out] ppss Data pointers for each XLOC layer (ps). Accumulated into for backward propagation.
  @param[in] ii The layer (forward) or direction (backward) to propagate. Unused for layer to layer (ndir==0).
  @param[in] ndir Number of directions. 0 for layer to layer propagation.
  @param[in] nps Number of phase screens (XLOC).
  @param[in] alpha1 OPD value scaling factor.
  @param[in] alpha2 Additional scaling defined on dir (layer weighting). May be NULL.
  @param[in] trans 't' for transpose operation (backward propagation).
*/
__global__ void
map2map_do(map2map_t* data, Real* const* pdirs, Real* const* ppss, int ii, int ndir, int nps, Real alpha1, const Real* alpha2, char trans){
	/*Using shared memory to reduce register spill */
	__shared__ map2map_shared_t shared;
	int& stepx=shared.stepx;
	int& stepy=shared.stepy;
	Real& dispx=shared.dispx;
	Real& dispy=shared.dispy;
	Real& xratio=shared.xratio;
	Real& yratio=shared.yratio;
	int& ndirx=shared.ndirx;
	int& ndiry=shared.ndiry;
	int& nx=shared.nx;
	int& ny=shared.ny;
	int& npsx=shared.npsx;
	Real*& pps=shared.pps;
	Real*& pdir=shared.pdir;

	int& ix0=shared.ix0[threadIdx.x];
	int& iy0=shared.iy0[threadIdx.y];

	map2map_t* datai;
	int ips, idir;
	if(ndir==0){//plane to plane. no direction. can go fully parallel
		ips=idir=blockIdx.z;
		datai=data+blockIdx.z;
	} else{
		if(trans=='t'){
			ips=blockIdx.z;
			idir=ii;
		} else{
			idir=blockIdx.z;
			ips=ii;
		}
		datai=data+idir+ndir*ips;
	}
	const int match=Z(fabs)(datai->xratio-1.f)<EPS&&Z(fabs)(datai->yratio-1.f)<EPS;
	//The transpose of matched bilinear propagation is the reverse propagation, unless points are clamped at the edge.
	const int reverse=!datai->cc&&trans=='t'&&match&&!datai->edge;
	if(reverse){
		datai=datai->reverse;
	}
	if(datai->nx==0) return;//skip empty wfs
	const Real alpha=(alpha2?(alpha2[idir]*alpha1):alpha1)*datai->alpha;
	const Real* cc=datai->cc;
	if(threadIdx.x==0&&threadIdx.y==0){//only update shared variables by a single thread
		stepx=blockDim.x*gridDim.x;
		stepy=blockDim.y*gridDim.y;
		dispx=datai->dispx;
		dispy=datai->dispy;
		xratio=datai->xratio;
		yratio=datai->yratio;
		ndirx=datai->nxdir;
		ndiry=datai->nydir;
		nx=datai->nx;
		ny=datai->ny;
		npsx=datai->nxps;
		pdir=pdirs[idir]+datai->offdir;
		pps=ppss[ips]+datai->offps;
	}
	if(threadIdx.y==0){
		ix0=blockIdx.x*blockDim.x+threadIdx.x;
	}
	if(threadIdx.x==0){
		iy0=blockIdx.y*blockDim.y+threadIdx.y;
	}
	__syncthreads();
#if !CUDA_ATOMIC_TRANSPOSE
	if(trans=='t'&&!reverse){
		map2map_gather(pps, pdir, datai, alpha, ix0, iy0, stepx, stepy);
		return;
	}
#endif
	/*With points near the edge of the input (datai->edge), the loops below do
	  the points whose stencil is within the input, [xa, xb)x[ya, yb), and
	  map2map_edge_point() the others, after them.*/
	const int edge=datai->edge;
	const int mode=reverse?1:(trans=='t'?2:0);
	int xa=0, xb=nx, ya=0, yb=ny;
	if(edge){
		const int lox=reverse?-datai->offdirx:-datai->offpsx;
		const int loy=reverse?-datai->offdiry:-datai->offpsy;
		const int hix=lox-1+(reverse?datai->nxdir:datai->nxps);
		const int hiy=loy-1+(reverse?datai->nydir:datai->nyps);
		if(!cc&&match){//exact: the input point of output point i is i+floor(disp)
			const int sx=(int)Z(floor)(dispx), sy=(int)Z(floor)(dispy);
			xa=lox-sx; xb=hix-sx;
			ya=loy-sy; yb=hiy-sy;
			if(xa<0) xa=0;
			if(ya<0) ya=0;
			if(xb>nx) xb=nx;
			if(yb>ny) yb=ny;
			if(xb<xa) xb=xa;
			if(yb<ya) yb=ya;
		} else{
			map2map_inner(xa, xb, dispx, xratio, lox, hix, cc?1:0, cc?2:1, nx);
			map2map_inner(ya, yb, dispy, yratio, loy, hiy, cc?1:0, cc?2:1, ny);
		}
	}
	const int ixs=map2map_first(ix0, xa, stepx);
	const int iys=map2map_first(iy0, ya, stepy);
	if(!cc&&match&&(trans!='t'||reverse)){
		/* Matched bilinear propagation.  Reverse propagation is converted
			into forward ray tracing. But atomic operation is necessary
			because different thead blocks may be handling different
			directions that have different offset and therefore have
			concurrent memory access

			If different layers have different offset, even forward
			propagation require atomic operation. The best way is to avoid
			looping in the kernel.
			*/

		//with edge, the floor of the displacement is -1 if the first point is within one step before the input
		const int sx=edge?(int)Z(floor)(dispx):0;
		const int sy=edge?(int)Z(floor)(dispy):0;
		const Real dispx0=dispx-sx;
		const Real dispy0=dispy-sy;
		const Real dispx1=1.-dispx0;
		const Real dispy1=1.-dispy0;

		if(trans=='t'){
			const Real* pin=pdir+sx+sy*ndirx;
			for(int iy=iys; iy<yb; iy+=stepy){
				for(int ix=ixs; ix<xb; ix+=stepx){
					Real res=alpha*(+(pin[ix+  iy*ndirx]*dispx1
										+pin[ix+1+iy*ndirx]*dispx0)*dispy1
									+(pin[ix  +(iy+1)*ndirx]*dispx1
										+pin[ix+1+(iy+1)*ndirx]*dispx0)*dispy0);
						pps[ix+iy*npsx]+=res;
				}
			}
		} else{
			const Real* pin=pps+sx+sy*npsx;
			for(int iy=iys; iy<yb; iy+=stepy){
				for(int ix=ixs; ix<xb; ix+=stepx){
					Real res=alpha*(+(pin[ix+iy*npsx]*dispx1
							+pin[ix+1+iy*npsx]*dispx0)*dispy1
							+(pin[ix+(iy+1)*npsx]*dispx1
								+pin[ix+1+(iy+1)*npsx]*dispx0)*dispy0);
					pdir[ix+iy*ndirx]+=res;
				}
			}
		}
	} else if(cc){//cubic
		if(trans=='t'){
			/*A special case for xratio=yratio=0.5 that avoided atomic operations
			  was removed: it gave a transpose that did not match the forward
			  operation for fractional displacements (e.g., an altitude DM in an
			  off axis direction).*/
			{
				const int xmaxps=npsx-datai->offpsx;
				const int ymaxps=datai->nyps-datai->offpsy;
				const int xminps=-datai->offpsx;
				const int yminps=-datai->offpsy;
				Real fy[4]; Real fx[4];
				for(int my=iys; my<yb; my+=stepy){
					Real jy;
					const Real y=Z(modf)(dispy+my*yratio, &jy);
					const int iy=(int)jy;
					fy[0]=(1.f-y)*(1.f-y)*(cc[3]+cc[4]*(1.f-y));
					fy[1]=cc[0]+y*y*(cc[1]+cc[2]*y);
					fy[2]=cc[0]+(1.f-y)*(1.f-y)*(cc[1]+cc[2]*(1.f-y));
					fy[3]=y*y*(cc[3]+cc[4]*y);
					for(int mx=ixs; mx<xb; mx+=stepx){
						Real jx;
						const Real x=Z(modf)(dispx+mx*xratio, &jx);
						const int ix=(int)jx;
						const Real value=pdir[mx+my*ndirx]*alpha;
						//cc need to be in device memory for sm_13 to work.
						//	if(threadIdx.x==0 && threadIdx.y==0){
						fx[0]=(1.f-x)*(1.f-x)*(cc[3]+cc[4]*(1.f-x));
						fx[1]=cc[0]+x*x*(cc[1]+cc[2]*x);
						fx[2]=cc[0]+(1.f-x)*(1.f-x)*(cc[1]+cc[2]*(1.f-x));
						fx[3]=x*x*(cc[3]+cc[4]*x);
						//	}
						//__syncthreads();
						const int ky0=(yminps-iy)>-1?(yminps-iy):-1;
						const int ky1=(ymaxps-iy)<3?(ymaxps-iy):3;
						for(int ky=ky0; ky<ky1; ky++){
							int kx0=(xminps-ix)>-1?(xminps-ix):-1;
							int kx1=(xmaxps-ix)<3?(xmaxps-ix):3;
							for(int kx=kx0; kx<kx1; kx++){
								Real wt;
								if(Z(fabs)(wt=fx[kx+1]*fy[ky+1])>EPS){
									atomicAdd(&pps[(iy+ky)*npsx+(kx+ix)], wt*value);
								}
							}
						}
					}
				}
			}
		} else{//CC, non trans
			const int xmaxps=npsx-datai->offpsx;
			const int ymaxps=datai->nyps-datai->offpsy;
			const int xminps=-datai->offpsx;
			const int yminps=-datai->offpsy;
			Real fy[4]; Real fx[4];
			for(int my=iys; my<yb; my+=stepy){
				Real jy;
				const Real y=Z(modf)(dispy+my*yratio, &jy);
				const int iy=(int)jy;
				fy[0]=(1.f-y)*(1.f-y)*(cc[3]+cc[4]*(1.f-y));
				fy[1]=cc[0]+y*y*(cc[1]+cc[2]*y);
				fy[2]=cc[0]+(1.f-y)*(1.f-y)*(cc[1]+cc[2]*(1.f-y));
				fy[3]=y*y*(cc[3]+cc[4]*y);
				for(int mx=ixs; mx<xb; mx+=stepx){
					Real jx;
					const Real x=Z(modf)(dispx+mx*xratio, &jx);
					const int ix=(int)jx;
					Real sum=0;
					fx[0]=(1.f-x)*(1.f-x)*(cc[3]+cc[4]*(1.f-x));
					fx[1]=cc[0]+x*x*(cc[1]+cc[2]*x);
					fx[2]=cc[0]+(1.f-x)*(1.f-x)*(cc[1]+cc[2]*(1.f-x));
					fx[3]=x*x*(cc[3]+cc[4]*x);
					const int ky0=(yminps-iy)>-1?(yminps-iy):-1;
					const int ky1=(ymaxps-iy)<3?(ymaxps-iy):3;
					for(int ky=ky0; ky<ky1; ky++){
						int kx0=(xminps-ix)>-1?(xminps-ix):-1;
						int kx1=(xmaxps-ix)<3?(xmaxps-ix):3;
						for(int kx=kx0; kx<kx1; kx++){
							Real wt;
							if(Z(fabs)(wt=fx[kx+1]*fy[ky+1])>EPS)
								sum+=wt*pps[(iy+ky)*npsx+(kx+ix)];
						}
					}
					pdir[mx+my*ndirx]+=sum*alpha;
				}
			}
		}/*else trans*/
	} else if(trans=='t'){//linear, transpose
		for(int iy=iys; iy<yb; iy+=stepy){
			Real jy;
			const Real fracy=Z(modf)(dispy+iy*yratio, &jy);
			const int ky=(int)jy;
			for(int ix=ixs; ix<xb; ix+=stepx){
				Real jx;
				const Real fracx=Z(modf)(dispx+ix*xratio, &jx);
				const int kx=(int)jx;
				const Real temp=pdir[ix+iy*ndirx]*alpha;
				Real wt;
				if((wt=(1.f-fracx)*(1.f-fracy))>EPS)
					atomicAdd(&pps[kx+ky*npsx], temp*wt);
				if((wt=fracx*(1.f-fracy))>EPS)
					atomicAdd(&pps[kx+1+ky*npsx], temp*wt);
				if((wt=(1.f-fracx)*fracy)>EPS)
					atomicAdd(&pps[kx+(ky+1)*npsx], temp*wt);
				if((wt=fracx*fracy)>EPS)
					atomicAdd(&pps[kx+1+(ky+1)*npsx], temp*wt);
			}
		}
	} else{//linear, regular
		for(int iy=iys; iy<yb; iy+=stepy){
			Real jy;
			const Real fracy=Z(modf)(dispy+iy*yratio, &jy);
			const int ky=(int)jy;

			for(int ix=ixs; ix<xb; ix+=stepx){
				Real jx;
				const Real fracx=Z(modf)(dispx+ix*xratio, &jx);
				const int kx=(int)jx;
				Real tmp=0;
				Real wt;
				if((wt=1.f-fracy)>EPS){
					tmp+=(pps[kx+ky*npsx]*(1.f-fracx)+
						pps[kx+1+ky*npsx]*fracx)*wt;
				}
				if((wt=fracy)>EPS){
					tmp+=(pps[kx+(ky+1)*npsx]*(1.f-fracx)+
						pps[kx+1+(ky+1)*npsx]*fracx)*wt;
				}
				pdir[ix+iy*ndirx]+=alpha*tmp;
			}
		}
	}
	if(edge){
		if(!cc&&mode!=2){
			map2map_frame(nx, ny, xa, xb, ya, yb, ix0+iy0*stepx, stepx*stepy, [&](int ix, int iy){
				map2map_edge_linear(pps, pdir, datai, alpha, ix, iy, mode);
			});
		} else{
			map2map_frame(nx, ny, xa, xb, ya, yb, ix0+iy0*stepx, stepx*stepy, [&](int ix, int iy){
				map2map_edge_point(pps, pdir, datai, alpha, ix, iy, mode);
			});
		}
	}
}
/**
   The output points of map2map_prep() along one axis: the first one, i0, and
   the number n of points from it whose input index disp+i*ratio is within
   (lo, hi), limited to the nout output points.
*/
static void map2map_range(int* i0, int* n, Real disp, Real ratio, Real lo, Real hi, int nout){
	int i=disp>lo?0:(int)ceil((lo-disp)/ratio);
	while(i>0&&disp+(i-1)*ratio>lo) i--;
	while(disp+i*ratio<=lo) i++;
	int i1=(int)ceil((hi-disp)/ratio);//the first point at or beyond hi
	if(i1<0) i1=0;
	while(i1>0&&disp+(i1-1)*ratio>=hi) i1--;
	while(disp+i1*ratio<hi) i1++;
	if(i1>nout) i1=nout;
	*i0=i;
	*n=i1>i?i1-i:0;
}
/**
  Prepare data and copy to GPU so that one kernel (map2map_do) can handle multiple independent ray tracing, without
  range checking unless some points are near the edge of the input (edge).
  Forward: ps->dir (xloc -> wfs or dm->floc)
  Backward: dir->ps (wfs -> xloc or floc->dm)

  @param[in,out] res Propagation parameters to fill (host memory). A reverse
  entry is allocated for matched bilinear propagation.
  @param[in] g_dir Grid of the direction (output for forward propagation).
  @param[in] g_ps Grid of the phase screen (input for forward propagation).
  @param[in] dispx Displacement of g_dir relative to g_ps along x (m).
  @param[in] dispy Displacement of g_dir relative to g_ps along y (m).
  @param[in] cc Cubic interpolation coefficients. Empty for bilinear.
*/
void map2map_prep(map2map_t* res, const cugrid_t& g_dir, const cugrid_t& g_ps,
	Real dispx, Real dispy, const curmat& cc){
	assert(g_ps.ny!=1);
	res->alpha=1;//init_l2d() sets the angle of incidence effect
	const Real uxi=1.f/g_ps.dx;
	const Real uyi=1.f/g_ps.dy;
	Real xratio=g_dir.dx*uxi;
	Real yratio=g_dir.dy*uyi;
	/*remove round off errors that causes trouble in nx, ny.*/
	if(Z(fabs)(xratio-1.f)<EPS&&Z(fabs)(yratio-1.f)<EPS){
		xratio=yratio=1.f;
		if(!cc&&!res->isreverse){
			res->reverse=new map2map_t;
			res->reverse->isreverse=1;
			map2map_prep(res->reverse, g_ps, g_dir, -dispx, -dispy, cc);
		}
	} else if(Z(fabs)(xratio-0.5f)<EPS&&Z(fabs)(yratio-0.5f)<EPS){
		xratio=yratio=0.5f;
	}
	const int nxdir=g_dir.nx;
	const int nydir=g_dir.ny;
	const int nxps=g_ps.nx;
	const int nyps=g_ps.ny;
	const Real xratio1=1.f/xratio;
	const Real yratio1=1.f/yratio;
	/*offset of origin in input grid spacing. */
	dispx=(dispx-g_ps.ox+g_dir.ox)*uxi;
	dispy=(dispy-g_ps.oy+g_dir.oy)*uyi;
	/*The output points covered, as prop() and mkh() in CPU: bilinear within one
	  input grid step beyond the edge (the edge value with renormalized weights,
	  or, for the reverse of a matched transpose, zero beyond the edge), cubic
	  within the input (the stencil is cut and the weights renormalized).*/
	const Real lo=cc?-EPS:(-1+EPS);
	int offx1, offy1, nx, ny;
	map2map_range(&offx1, &nx, dispx, xratio, lo, cc?(nxps-1+EPS):(nxps-EPS), nxdir);
	map2map_range(&offy1, &ny, dispy, yratio, lo, cc?(nyps-1+EPS):(nyps-EPS), nydir);
	if(nx==0||ny==0){
		nx=ny=0;
	}
	dispx+=offx1*xratio;
	dispy+=offy1*yratio;
	/*Whether some points need the edge treatment: their stencil, [floor-1,
	  floor+2] for cubic or [floor, floor+1] for bilinear, is not within the input.*/
	const int kin0=cc?1:0, kin1=cc?2:1;
	res->edge=nx>0&&(dispx<kin0||dispy<kin0||dispx+(nx-1)*xratio>=nxps-kin1||dispy+(ny-1)*yratio>=nyps-kin1);
	/*the first input point used, within the input*/
	int offx2=nx>0?(int)Z(floor)(dispx):0;
	int offy2=nx>0?(int)Z(floor)(dispy):0;
	if(cc){
		if(offx2>0) offx2--;
		if(offy2>0) offy2--;
	}
	if(offx2<0) offx2=0;
	if(offy2<0) offy2=0;
	dispx-=offx2;/*for input. coarse sampling. Negative for the points within one step before the input.*/
	dispy-=offy2;
	if(res->isreverse){//We un-reverse the naming
		res->offpsx=offx1;
		res->offpsy=offy1;
		res->offdirx=offx2;
		res->offdiry=offy2;
		res->offps=offy1*nxdir+offx1;
		res->offdir=offy2*nxps+offx2;
		res->nxps=nxdir;
		res->nyps=nydir;
		res->nxdir=nxps;
		res->nydir=nyps;
	} else{
		res->offdirx=offx1;
		res->offdiry=offy1;
		res->offpsx=offx2;
		res->offpsy=offy2;
		res->offdir=offy1*nxdir+offx1;
		res->offps=offy2*nxps+offx2;
		res->nxdir=nxdir;
		res->nydir=nydir;
		res->nxps=nxps;
		res->nyps=nyps;
	}
	res->dispx=dispx;
	res->dispy=dispy;
	res->xratio=xratio;
	res->yratio=yratio;
	res->nx=nx;
	res->ny=ny;
	res->cc=cc?cc():NULL;
	if(nx>0&&(offx1+nx>nxdir||offy1+ny>nydir||offx2+dispx+(nx-1)*xratio>=nxps||offy2+dispy+(ny-1)*yratio>=nyps)){
		info("input: offset=%d, %d, size %d, %d\n", offx2, offy2, nxps, nyps);
		info("output: offset=%d, %d, to %d, %d, size %d, %d\n", offx1, offy1, offx1+nx, offy1+ny, nxdir, nydir);
		error("overflow\n");
	}
}

/**
   Initialize for ps to dir ray tracing, e.g., turbulence to WFS

   @param[in] out Output grid (at the ground).
   @param[in] dir Directions and star height.
   @param[in] _ndir Number of directions.
   @param[in] in Input grids (layers).
   @param[in] delay Unused. The delay of each direction is taken from dir.
*/
void map2map::init_l2d(const cugrid_t& out, const dir_t* dir, int _ndir, const cugridcell& in, Real delay){
	if(hdata){
		deinit();
	}
	nlayer=in.N();
	ndir=_ndir;
	map2map_t* hdata_cpu=new map2map_t[nlayer*ndir];
	DO(cudaMalloc(&hdata, sizeof(map2map_t)*nlayer*ndir));
	for(int ilayer=0; ilayer<nlayer; ilayer++){
		const Real ht=in[ilayer].ht;
		for(int idir=0; idir<ndir; idir++){
			if(!dir[idir].skip&&1.f-ht/dir[idir].hs>0.01){//entry is left zero (no-op) otherwise
				const Real scale=1.f-ht/dir[idir].hs;
				const Real dispx=dir[idir].thetax*ht+in[ilayer].vx*dir[idir].delay+dir[idir].misregx*scale;
				const Real dispy=dir[idir].thetay*ht+in[ilayer].vy*dir[idir].delay+dir[idir].misregy*scale;
				cugrid_t outscale=out.Scale(scale);
				map2map_t* res=hdata_cpu+idir+ilayer*ndir;
				map2map_prep(res, outscale, in[ilayer], dispx, dispy, in[ilayer].cubic_cc);
				//angle of incidence effect as prop_prep() in CPU
				const Real theta=sqrt(dir[idir].thetax*dir[idir].thetax+dir[idir].thetay*dir[idir].thetay);
				res->alpha=cos(theta*in[ilayer].dratio+in[ilayer].aoi);
				if(res->reverse) res->reverse->alpha=res->alpha;
			}
			hdata_cpu[idir+ilayer*ndir].togpu(hdata+idir+ilayer*ndir);
		}
	}
	delete[] hdata_cpu;
}
/**
   Initialize for ps to ps ray tracing, e.g., for caching

   @param[in] out Output grids (layers).
   @param[in] in Input grids (layers). Must have the same heights as out.
*/
void map2map::init_l2l(const cugridcell& out, const cugridcell& in){
	if(nlayer) error("Already initialized\n");
	nlayer=in.N();
	ndir=0;//this is laye to layer.
	map2map_t* hdata_cpu=new map2map_t[nlayer];
	DO(cudaMalloc(&hdata, sizeof(map2map_t)*nlayer));
	for(int ilayer=0; ilayer<nlayer; ilayer++){
		if(Z(fabs)(out[ilayer].ht-in[ilayer].ht)>EPS){
			error("Layer height mis-match.\n");
		}
		map2map_prep(hdata_cpu+ilayer, out[ilayer], in[ilayer],
			0, 0, in[ilayer].cubic_cc);
		hdata_cpu[ilayer].togpu(hdata+ilayer);
	}
	delete[] hdata_cpu;
}
/**
   Rotate each OPD array by theta CCW (dir=-1) or CW (dir=1) around point (cx, cy)
   using bilinear interpolation. blockIdx.z indexes the array.

   @param[in,out] outs Output arrays, accumulated into. NULL entries are skipped.
   @param[in] ins Input arrays. NULL entries are skipped.
   @param[in] cx Rotation center x index.
   @param[in] cy Rotation center y index.
   @param[in] nx Size of each array along x.
   @param[in] ny Size of each array along y.
   @param[in] wfsrot cos and sin of the rotation angle for each array (2 per array).
   @param[in] dir Rotation direction (1 or -1).
*/
__global__ static void
map_rot_do(Real* const* outs, const Real* const* ins, Real cx, Real cy, long nx, long ny, const Real* wfsrot, int dir){
	const Real* in=ins[blockIdx.z];
	Real* out=outs[blockIdx.z];
	if(!in||!out) return;
	long nx1=nx-1;
	long ny1=ny-1;
	Real cs=wfsrot[blockIdx.z*2];
	Real ss=wfsrot[blockIdx.z*2+1]*dir;
	const int norot=(ss==0&&cs==1);//not rotated: copy all the points

	for(int iy=threadIdx.y+blockDim.y*blockIdx.y; iy<ny; iy+=blockDim.y*gridDim.y){
		for(int ix=threadIdx.x+blockDim.x*blockIdx.x; ix<nx; ix+=blockDim.x*gridDim.x){
			if(norot){
				out[ix+iy*nx]+=in[ix+iy*nx];
				continue;
			}
			//Rotated index in the opposite direction
			Real ixnew=(ix-cx)*cs+(iy-cy)*ss+cx;
			Real iynew=-(ix-cx)*ss+(iy-cy)*cs+cy;
			//the points within the array, including its last row and column, as dembed() in CPU
			if(ixnew>=0&&iynew>=0&&ixnew<=nx1&&iynew<=ny1){
				const int ix2=(int)floor(ixnew);
				const int iy2=(int)floor(iynew);
				ixnew-=ix2;
				iynew-=iy2;
				const int ix3=ixnew>0?ix2+1:ix2;//the second point has no weight on the last row or column
				const int iy3=iynew>0?iy2+1:iy2;
				out[ix+iy*nx]+=
					+(in[ix2+iy2*nx]*(1-ixnew)+in[ix3+iy2*nx]*ixnew)*(1-iynew)
					+(in[ix2+iy3*nx]*(1-ixnew)+in[ix3+iy3*nx]*ixnew)*(iynew);
			}
		}
	}
}
/**
   Rotate each OPD array by theta around the array center (nx/2, ny/2). See
   map_rot_do().

   @param[out] out Output cell array, preallocated. Zeroed before rotation.
   @param[in] in Input cell array. All nonempty blocks must have the same size.
   @param[in] wfsrot cos and sin of the rotation angle for each block (2 per block).
   @param[in] dir 1: rotate CW. -1: rotate CCW.
   @param[in] stream Stream to run in.
*/
void map_rot(curcell& out, const curcell& in, const curmat& wfsrot, int dir, stream_t& stream){
	long nx=0;
	long ny=0;
	long nb=in.N();
	for(long ib=0; ib<nb; ib++){
		if(in[ib].N()){
			if(!nx){
				nx=in[ib].Nx();
				ny=in[ib].Ny();
			} else if(nx!=in[ib].Nx()||ny!=in[ib].Ny()){
				error("Different cell has different dimensions (%ldx%ld) vs (%ldx%ld)\n",
					nx, ny, in[ib].Nx(), in[ib].Ny());
			}
		}
	}
	long cx=nx/2;//Fixed on 2024-07-18 
	long cy=ny/2;
	if(out.M()){
		out.M().Zero(stream);
	} else{
		out.Zero(stream);
	}
	map_rot_do<<<DIM3(nx, ny, 16, nb), 0, stream>>>
		(out.pm, in.pm, cx, cy, nx, ny, wfsrot, dir);

		/*static int count=-1; count++;
		if(count<10){
		cuwrite(in, stream, "in_%d_%d", count, dir);
		cuwrite(out, stream, "out_%d_%d", count, dir);
		}*/
}


