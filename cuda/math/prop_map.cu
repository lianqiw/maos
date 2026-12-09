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
#if !CUDA_ATOMIC_TRANSPOSE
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
	//range of output points touched by the forward operation, within the screen.
	int pxmin=(int)Z(floor)(dispx)+kmin;
	int pxmax=(int)Z(floor)(dispx+(nx-1)*xratio)+kmax;
	int pymin=(int)Z(floor)(dispy)+kmin;
	int pymax=(int)Z(floor)(dispy+(ny-1)*yratio)+kmax;
	if(pxmin<-datai->offpsx) pxmin=-datai->offpsx;
	if(pymin<-datai->offpsy) pymin=-datai->offpsy;
	if(pxmax>=npsx-datai->offpsx) pxmax=npsx-datai->offpsx-1;
	if(pymax>=datai->nyps-datai->offpsy) pymax=datai->nyps-datai->offpsy-1;
	for(int py=pymin+iy0; py<=pymax; py+=stepy){
		//input rows whose point is within py-kmax to py-kmin, with one more on each side for round off.
		int mylo=(int)Z(ceil)((py-kmax-dispy)/yratio)-1;
		int myhi=(int)Z(floor)((py-kmin+1-dispy)/yratio)+1;
		if(mylo<0) mylo=0;
		if(myhi>ny-1) myhi=ny-1;
		for(int px=pxmin+ix0; px<=pxmax; px+=stepx){
			int mxlo=(int)Z(ceil)((px-kmax-dispx)/xratio)-1;
			int mxhi=(int)Z(floor)((px-kmin+1-dispx)/xratio)+1;
			if(mxlo<0) mxlo=0;
			if(mxhi>nx-1) mxhi=nx-1;
			Real sum=0;
			for(int my=mylo; my<=myhi; my++){
				Real jy;
				const Real y=Z(modf)(dispy+my*yratio, &jy);
				const int ky=py-(int)jy;
				if(ky<kmin||ky>kmax) continue;
				const Real wty=map2map_wt(y, ky, cc);
				for(int mx=mxlo; mx<=mxhi; mx++){
					Real jx;
					const Real x=Z(modf)(dispx+mx*xratio, &jx);
					const int kx=px-(int)jx;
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
	if(!datai->cc&&trans=='t'&&match){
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
	if(trans=='t'&&(cc||!match)){
		map2map_gather(pps, pdir, datai, alpha, ix0, iy0, stepx, stepy);
		return;
	}
#endif
	if(!cc&&match){
		/* Matched bilinear propagation.  Reverse propagation is converted
			into forward ray tracing. But atomic operation is necessary
			because different thead blocks may be handling different
			directions that have different offset and therefore have
			concurrent memory access

			If different layers have different offset, even forward
			propagation require atomic operation. The best way is to avoid
			looping in the kernel.
			*/

		const Real dispx1=1.-dispx;
		const Real dispy1=1.-dispy;

		if(trans=='t'){
			for(int iy=iy0; iy<ny; iy+=stepy){
				for(int ix=ix0; ix<nx; ix+=stepx){
					Real res=alpha*(+(pdir[ix+  iy*ndirx]*dispx1
										+pdir[ix+1+iy*ndirx]*dispx)*dispy1
									+(pdir[ix  +(iy+1)*ndirx]*dispx1
										+pdir[ix+1+(iy+1)*ndirx]*dispx)*dispy);
						pps[ix+iy*npsx]+=res;
				}
			}
		} else{
			for(int iy=iy0; iy<ny; iy+=stepy){
				for(int ix=ix0; ix<nx; ix+=stepx){
					Real res=alpha*(+(pps[ix+iy*npsx]*dispx1
							+pps[ix+1+iy*npsx]*dispx)*dispy1
							+(pps[ix+(iy+1)*npsx]*dispx1
								+pps[ix+1+(iy+1)*npsx]*dispx)*dispy);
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
				for(int my=iy0; my<ny; my+=stepy){
					Real jy;
					const Real y=Z(modf)(dispy+my*yratio, &jy);
					const int iy=(int)jy;
					fy[0]=(1.f-y)*(1.f-y)*(cc[3]+cc[4]*(1.f-y));
					fy[1]=cc[0]+y*y*(cc[1]+cc[2]*y);
					fy[2]=cc[0]+(1.f-y)*(1.f-y)*(cc[1]+cc[2]*(1.f-y));
					fy[3]=y*y*(cc[3]+cc[4]*y);
					for(int mx=ix0; mx<nx; mx+=stepx){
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
			for(int my=iy0; my<ny; my+=stepy){
				Real jy;
				const Real y=Z(modf)(dispy+my*yratio, &jy);
				const int iy=(int)jy;
				fy[0]=(1.f-y)*(1.f-y)*(cc[3]+cc[4]*(1.f-y));
				fy[1]=cc[0]+y*y*(cc[1]+cc[2]*y);
				fy[2]=cc[0]+(1.f-y)*(1.f-y)*(cc[1]+cc[2]*(1.f-y));
				fy[3]=y*y*(cc[3]+cc[4]*y);
				for(int mx=ix0; mx<nx; mx+=stepx){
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
		for(int iy=iy0; iy<ny; iy+=stepy){
			Real jy;
			const Real fracy=Z(modf)(dispy+iy*yratio, &jy);
			const int ky=(int)jy;
			for(int ix=ix0; ix<nx; ix+=stepx){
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
		for(int iy=iy0; iy<ny; iy+=stepy){
			Real jy;
			const Real fracy=Z(modf)(dispy+iy*yratio, &jy);
			const int ky=(int)jy;

			for(int ix=ix0; ix<nx; ix+=stepx){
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
}
/**
  Prepare data and copy to GPU so that one kernel (map2map_do) can handle multiple independent ray tracing without range checking.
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
	int offx1=0, offy1=0;/*for output. fine sampling. */
	/*if output is bigger than input, limit output grid. */
	if(dispx<0){
		offx1=(int)ceilf(-dispx*xratio1);
		dispx+=offx1*xratio;
	}
	if(dispy<0){
		offy1=(int)ceilf(-dispy*yratio1);
		dispy+=offy1*yratio;
	}
	int nd=cc?-1:1;//cubic allows extra points to be interpolated
	/*convert offset into input grid coordinate. -EPS to avoid laying on the last point. */
	int nx=(int)Z(floor)((nxps-nd-dispx-EPS)*xratio1+1);
	int ny=(int)Z(floor)((nyps-nd-dispy-EPS)*yratio1+1);
	//Sanity check.
	while((nx-1)*xratio+dispx+nd>=nxps){
		nx--;
	}
	while((nx)*xratio+dispx+nd<nxps){
		nx++;
	}
	while((ny-1)*yratio+dispy+nd>=nyps){
		ny--;
	}
	while((ny)*yratio+dispy+nd<nyps){
		ny++;
	}
	if(nx>nxdir-offx1) nx=nxdir-offx1;
	if(ny>nydir-offy1) ny=nydir-offy1;
	int offx2=(int)Z(floor)(dispx); 
	int offy2=(int)Z(floor)(dispy);
	if(cc){
		if(offx2>0) offx2--;
		if(offy2>0) offy2--;
	}
	dispx-=offx2;/*for input. coarse sampling. */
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
	{
		Real nxps2, nyps2;
		Real fxps2=modf(offx2+dispx+(nx-1)*xratio, &nxps2);
		Real fyps2=modf(offy2+dispy+(ny-1)*yratio, &nyps2);
		if(offx1+nx>nxdir||offy1+ny>nydir||nxps2>=nxps-1||nyps2>=nyps-1){
			info("input: offset=%d, %d, to %g+%g, %g+%g, size %d, %d\n", offx2, offy2, nxps2, fxps2, nyps2, fyps2, nxps, nyps);
			info("output: offset=%d, %d, to %d, %d, size %d, %d\n", offx1, offy1, offx1+nx, offy1+ny, nxdir, nydir);
			error("overflow\n");
		}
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
			int ix2=(int)floor(ixnew);
			int iy2=(int)floor(iynew);
			if(ix2>=0&&iy2>=0&&ix2<nx1&&iy2<ny1){
				ixnew-=ix2;
				iynew-=iy2;
				out[ix+iy*nx]+=
					+(in[ix2+iy2*nx]*(1-ixnew)+in[(1+ix2)+iy2*nx]*ixnew)*(1-iynew)
					+(in[ix2+(1+iy2)*nx]*(1-ixnew)+in[(1+ix2)+(1+iy2)*nx]*ixnew)*(iynew);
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


