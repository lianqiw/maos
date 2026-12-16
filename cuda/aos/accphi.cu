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
#include "accphi.h"
/*
   Ray tracing from maps to locations, used by both the aos GPU routines and
   cuda/sim.
*/
/**
   Ray tracing from map to loc with boundary check. Real input. Points within one
   grid step beyond the edge get the edge value (renormalized weights, see
   edge_clamp()), as prop() in CPU.
   This is memory bound. So increasing # of points processed does not help.

   @param[in,out] out OPD at loc, accumulated into.
   @param[in] in Input map, nx*ny.
   @param[in] nx Map size along x.
   @param[in] ny Map size along y.
   @param[in] loc Coordinates of output points.
   @param[in] nloc Number of output points.
   @param[in] dxi Scaling of loc x to map grid index (scale/dx).
   @param[in] dyi Scaling of loc y to map grid index (scale/dy).
   @param[in] dispx Displacement along x in map grid index.
   @param[in] dispy Displacement along y in map grid index.
   @param[in] alpha Scaling factor.
*/
__global__ void map2loc_linear(Real* restrict out, const Real* restrict in,
	const int nx, const int ny, KARG_COMMON){
	int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=step){
		Real x=loc[i][0]*dxi+dispx;
		Real y=loc[i][1]*dyi+dispy;
		int ix=Z(floor)(x);
		int iy=Z(floor)(y);
		x=x-ix; y=y-iy;
		int ix0, ix1, iy0, iy1;
		if(edge_clamp(ix0, ix1, ix, x, nx)&&edge_clamp(iy0, iy1, iy, y, ny)){
			Real tmp=((+in[iy0*nx+ix0]*(1.f-x)+in[iy0*nx+ix1]*x)*(1.f-y)
				+(+in[iy1*nx+ix0]*(1.f-x)+in[iy1*nx+ix1]*x)*y);
			add_valid(out[i], alpha, tmp);
		}
	}
}

/**
   Ray tracing from map to loc with boundary check. Complex input. Points within
   one grid step beyond the edge get the edge value, see the real version.

   @param[in,out] out OPD at loc, accumulated into.
   @param[in] in Input map (only the real part is used), nx*ny.
   @param[in] nx Map size along x.
   @param[in] ny Map size along y.
   @param[in] loc Coordinates of output points.
   @param[in] nloc Number of output points.
   @param[in] dxi Scaling of loc x to map grid index (scale/dx).
   @param[in] dyi Scaling of loc y to map grid index (scale/dy).
   @param[in] dispx Displacement along x in map grid index.
   @param[in] dispy Displacement along y in map grid index.
   @param[in] alpha Scaling factor.
*/
__global__ void map2loc_linear(Real* restrict out, const Comp* restrict in,
	const int nx, const int ny, KARG_COMMON){
	int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=step){
		Real x=loc[i][0]*dxi+dispx;
		Real y=loc[i][1]*dyi+dispy;
		int ix=Z(floor)(x);
		int iy=Z(floor)(y);
		x=x-ix; y=y-iy;
		int ix0, ix1, iy0, iy1;
		if(edge_clamp(ix0, ix1, ix, x, nx)&&edge_clamp(iy0, iy1, iy, y, ny)){
			Real tmp=((+in[iy0*nx+ix0].x*(1.f-x)+in[iy0*nx+ix1].x*x)*(1.f-y)
				+(+in[iy1*nx+ix0].x*(1.f-x)+in[iy1*nx+ix1].x*x)*y);
			add_valid(out[i], alpha, tmp);
		}
	}
}
/**
   Ray tracing from map to loc without boundary check. Real input.

   @param[in,out] out OPD at loc, accumulated into.
   @param[in] in Input map, nx*ny.
   @param[in] nx Map size along x.
   @param[in] ny Map size along y.
   @param[in] loc Coordinates of output points.
   @param[in] nloc Number of output points.
   @param[in] dxi Scaling of loc x to map grid index (scale/dx).
   @param[in] dyi Scaling of loc y to map grid index (scale/dy).
   @param[in] dispx Displacement along x in map grid index.
   @param[in] dispy Displacement along y in map grid index.
   @param[in] alpha Scaling factor.
*/
__global__ void map2loc_linear_nocheck(Real* restrict out, const Real* restrict in,
	const int nx, const int ny, KARG_COMMON){
	int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=step){
		Real x=loc[i][0]*dxi+dispx;
		Real y=loc[i][1]*dyi+dispy;
		int ix=Z(floor)(x);
		int iy=Z(floor)(y);
		x=x-ix; y=y-iy;
		out[i]+=alpha*((in[iy*nx+ix]*(1-x)+in[iy*nx+ix+1]*x)*(1-y)
			+(in[(iy+1)*nx+ix]*(1-x)+in[(iy+1)*nx+ix+1]*x)*y);
	}
}
/**
   Ray tracing from map to loc with wrapping. Real input.

   @param[in,out] out OPD at loc, accumulated into.
   @param[in] in Input map, nx*ny.
   @param[in] nx Map size along x.
   @param[in] ny Map size along y.
   @param[in] loc Coordinates of output points.
   @param[in] nloc Number of output points.
   @param[in] dxi Scaling of loc x to map grid index (scale/dx).
   @param[in] dyi Scaling of loc y to map grid index (scale/dy).
   @param[in] dispx Displacement along x in map grid index.
   @param[in] dispy Displacement along y in map grid index.
   @param[in] alpha Scaling factor.
*/
__global__ void map2loc_linear_wrap(Real* restrict out, const Real* restrict in,
	const int nx, const int ny, KARG_COMMON){
	int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=step){
		Real x=loc[i][0]*dxi+dispx;
		Real y=loc[i][1]*dyi+dispy;
		int ix=Z(floor)(x);
		int iy=Z(floor)(y);
		x=x-ix; y=y-iy;
		while(ix<0) ix+=nx;
		while(iy<0) iy+=ny;
		while(ix>nx-1) ix-=nx;
		while(iy>ny-1) iy-=ny;
		int ix1=(ix==nx-1)?0:(ix+1);
		int iy1=(iy==ny-1)?0:(iy+1);
		out[i]+=alpha*((in[iy*nx+ix]*(1.f-x)+in[iy*nx+ix1]*x)*(1.f-y)
			+(in[(iy1)*nx+ix]*(1.f-x)+in[(iy1)*nx+ix1]*x)*y);
	}
}

/**
   Ray tracing from map to loc with cubic interpolation and boundary check.
   Points within the map are covered; near its edge, the stencil is cut and the
   weights renormalized, as prop_grid_cubic() in CPU.
   This is memory bound. So increasing # of points processed does not help.

   @param[in,out] out OPD at loc, accumulated into.
   @param[in] in Input map, nx*ny.
   @param[in] nx Map size along x.
   @param[in] ny Map size along y.
   @param[in] loc Coordinates of output points.
   @param[in] nloc Number of output points.
   @param[in] dxi Scaling of loc x to map grid index (scale/dx).
   @param[in] dyi Scaling of loc y to map grid index (scale/dy).
   @param[in] dispx Displacement along x in map grid index.
   @param[in] dispy Displacement along y in map grid index.
   @param[in] alpha Scaling factor.
   @param[in] cc Cubic interpolation coefficients (5 elements) in device memory.
*/
__global__ void map2loc_cubic(Real* restrict out, const Real* restrict in,
	const int nx, const int ny, KARG_COMMON, const Real* cc){
	int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=step){
		Real x=loc[i][0]*dxi+dispx;
		Real y=loc[i][1]*dyi+dispy;
		if(!(x>=0&&x<=nx-1&&y>=0&&y<=ny-1)){
			continue;/*out of range. */
		}
		int ix=Z(floor)(x); x=x-ix;
		int iy=Z(floor)(y); y=y-iy;
		Real fx[4], fy[4];
		/*cc need to be in device memory for sm_13 to work.*/
		fx[0]=(1.f-x)*(1.f-x)*(cc[3]+cc[4]*(1.f-x));
		fx[1]=cc[0]+x*x*(cc[1]+cc[2]*x);
		fx[2]=cc[0]+(1.f-x)*(1.f-x)*(cc[1]+cc[2]*(1.f-x));
		fx[3]=x*x*(cc[3]+cc[4]*x);
		fy[0]=(1.f-y)*(1.f-y)*(cc[3]+cc[4]*(1.f-y));
		fy[1]=cc[0]+y*y*(cc[1]+cc[2]*y);
		fy[2]=cc[0]+(1.f-y)*(1.f-y)*(cc[1]+cc[2]*(1.f-y));
		fy[3]=y*y*(cc[3]+cc[4]*y);
		Real sum=0;
		if(ix>=1&&ix<=nx-3&&iy>=1&&iy<=ny-3){
#pragma unroll
			for(int ky=-1; ky<3; ky++){
#pragma unroll
				for(int kx=-1; kx<3; kx++){
					sum+=fx[kx+1]*fy[ky+1]*in[(iy+ky)*nx+kx+ix];
				}
			}
		} else{//near the edge: the stencil is cut and the weights renormalized, as prop_grid_cubic() in CPU
			int kx0, kx1, ky0, ky1;
			cubic_range(kx0, kx1, ix, nx);
			cubic_range(ky0, ky1, iy, ny);
			Real sumwt=0;
			for(int ky=ky0; ky<ky1; ky++){
				for(int kx=kx0; kx<kx1; kx++){
					const Real wt=fx[kx+1]*fy[ky+1];
					sum+=wt*in[(iy+ky)*nx+kx+ix];
					sumwt+=wt;
				}
			}
			if(Z(fabs)(sumwt)<=EPS) continue;
			sum/=sumwt;
		}
		add_valid(out[i], alpha, sum);
	}
}

/**
   Ray tracing from several maps to loc, in one pass: out+=sum of the layers,
   each as map2loc_linear_wrap(), map2loc_linear_nocheck(), map2loc_linear(), or
   map2loc_cubic() (per its mode), in order. The sum is kept in a register, so
   that out is read and written once instead of once per layer, and loc read
   once when the layers share it (the kernels are memory bound). The result is
   the same as calling the kernels one after another.

   @tparam cubic Whether any layer is cubic (mode 3): without, the kernel uses
   fewer registers.
   @param[in,out] out OPD at loc, accumulated into.
   @param[in] nloc Number of output points.
   @param[in] layers The layers.
*/
template<bool cubic>
__global__ void map2loc_layers(Real* restrict out, const int nloc, const map2loc_layers_t layers){
	int step=bdim_x()*gdim_x();
	for(int i=bid_x()*bdim_x()+tid_x(); i<nloc; i+=step){
		const Real(*lastloc)[2]=NULL;
		Real lx=0, ly=0;
		Real acc=out[i];
		for(int il=0; il<layers.n; il++){
			const map2loc_layer_t& L=layers.l[il];
			if(L.loc!=lastloc){//uniform branch
				lastloc=L.loc;
				lx=lastloc[i][0];
				ly=lastloc[i][1];
			}
			const Real* restrict in=L.map;
			const int nx=L.nx;
			const int ny=L.ny;
			Real x=lx*L.dxi+L.dispx;
			Real y=ly*L.dyi+L.dispy;
			if(cubic&&L.mode==3){//as map2loc_cubic()
				if(!(x>=0&&x<=nx-1&&y>=0&&y<=ny-1)){
					continue;/*out of range. */
				}
				const Real* cc=L.cc;
				int ix=Z(floor)(x); x=x-ix;
				int iy=Z(floor)(y); y=y-iy;
				Real fx[4], fy[4];
				fx[0]=(1.f-x)*(1.f-x)*(cc[3]+cc[4]*(1.f-x));
				fx[1]=cc[0]+x*x*(cc[1]+cc[2]*x);
				fx[2]=cc[0]+(1.f-x)*(1.f-x)*(cc[1]+cc[2]*(1.f-x));
				fx[3]=x*x*(cc[3]+cc[4]*x);
				fy[0]=(1.f-y)*(1.f-y)*(cc[3]+cc[4]*(1.f-y));
				fy[1]=cc[0]+y*y*(cc[1]+cc[2]*y);
				fy[2]=cc[0]+(1.f-y)*(1.f-y)*(cc[1]+cc[2]*(1.f-y));
				fy[3]=y*y*(cc[3]+cc[4]*y);
				Real sum=0;
				if(ix>=1&&ix<=nx-3&&iy>=1&&iy<=ny-3){
#pragma unroll
					for(int ky=-1; ky<3; ky++){
#pragma unroll
						for(int kx=-1; kx<3; kx++){
							sum+=fx[kx+1]*fy[ky+1]*in[(iy+ky)*nx+kx+ix];
						}
					}
				} else{
					int kx0, kx1, ky0, ky1;
					cubic_range(kx0, kx1, ix, nx);
					cubic_range(ky0, ky1, iy, ny);
					Real sumwt=0;
					for(int ky=ky0; ky<ky1; ky++){
						for(int kx=kx0; kx<kx1; kx++){
							const Real wt=fx[kx+1]*fy[ky+1];
							sum+=wt*in[(iy+ky)*nx+kx+ix];
							sumwt+=wt;
						}
					}
					if(Z(fabs)(sumwt)<=EPS) continue;
					sum/=sumwt;
				}
				add_valid(acc, L.alpha, sum);
				continue;
			}
			int ix=Z(floor)(x);
			int iy=Z(floor)(y);
			x=x-ix; y=y-iy;
			if(L.mode==0){//as map2loc_linear_wrap()
				while(ix<0) ix+=nx;
				while(iy<0) iy+=ny;
				while(ix>nx-1) ix-=nx;
				while(iy>ny-1) iy-=ny;
				int ix1=(ix==nx-1)?0:(ix+1);
				int iy1=(iy==ny-1)?0:(iy+1);
				acc+=L.alpha*((in[iy*nx+ix]*(1.f-x)+in[iy*nx+ix1]*x)*(1.f-y)
					+(in[(iy1)*nx+ix]*(1.f-x)+in[(iy1)*nx+ix1]*x)*y);
			} else if(L.mode==1){//as map2loc_linear_nocheck()
				acc+=L.alpha*((in[iy*nx+ix]*(1-x)+in[iy*nx+ix+1]*x)*(1-y)
					+(in[(iy+1)*nx+ix]*(1-x)+in[(iy+1)*nx+ix+1]*x)*y);
			} else{//as map2loc_linear()
				int ix0, ix1, iy0, iy1;
				if(edge_clamp(ix0, ix1, ix, x, nx)&&edge_clamp(iy0, iy1, iy, y, ny)){
					Real tmp=((+in[iy0*nx+ix0]*(1.f-x)+in[iy0*nx+ix1]*x)*(1.f-y)
						+(+in[iy1*nx+ix0]*(1.f-x)+in[iy1*nx+ix1]*x)*y);
					add_valid(acc, L.alpha, tmp);
				}
			}
		}
		out[i]=acc;
	}
}
/**
   A layer of map2loc_layers() for map2loc() without wrapping: cubic if
   map.cubic_cc is set, otherwise bilinear with boundary check.

   @param[in] map Input map.
   @param[in] loc Output locations.
   @param[in] alpha Scaling factor.
   @param[in] dispx Displacement along x (m).
   @param[in] dispy Displacement along y (m).
   @param[in] scale Scaling of loc (cone effect).
*/
map2loc_layer_t map2loc_layer(const cumap_t& map, const culoc_t& loc, Real alpha, Real dispx, Real dispy, Real scale){
	map2loc_layer_t L;
	L.loc=loc();
	L.map=map();
	L.nx=map.nx;
	L.ny=map.ny;
	L.dxi=scale/map.dx;
	L.dyi=scale/map.dy;
	L.dispx=(dispx-map.ox)/map.dx;
	L.dispy=(dispy-map.oy)/map.dy;
	L.alpha=alpha;
	L.cc=map.cubic_cc?map.cubic_cc():NULL;
	L.mode=map.cubic_cc?3:2;
	return L;
}
/**
   Adds a layer to layers, and ray traces them into phiout if layers is full.
   Call map2loc_layers_done() after the last one.

   @param[in,out] layers The layers not yet ray traced.
   @param[in] layer The layer to add.
   @param[in,out] phiout OPD, accumulated into.
   @param[in] nloc Number of output points.
   @param[in] stream CUDA stream.
*/
void map2loc_layers_add(map2loc_layers_t& layers, const map2loc_layer_t& layer, Real* phiout, int nloc, cudaStream_t stream){
	layers.l[layers.n++]=layer;
	if(layers.n==MAP2LOC_NLAYER){
		map2loc_layers_done(layers, phiout, nloc, stream);
	}
}
/**
   Ray traces the layers into phiout in one kernel, and empties layers.

   @param[in,out] layers The layers.
   @param[in,out] phiout OPD, accumulated into.
   @param[in] nloc Number of output points.
   @param[in] stream CUDA stream.
*/
void map2loc_layers_done(map2loc_layers_t& layers, Real* phiout, int nloc, cudaStream_t stream){
	if(layers.n){
		bool cubic=false;
		for(int il=0; il<layers.n; il++){
			if(layers.l[il].mode==3) cubic=true;
		}
		if(cubic){//128 is a good number for cubic.
			map2loc_layers<true><<<DIM(nloc, 128), 0, stream>>>(phiout, nloc, layers);
		}else{
			map2loc_layers<false><<<DIM(nloc, 256), 0, stream>>>(phiout, nloc, layers);
		}
		layers.n=0;
	}
}
/**
   Ray tracing from map to loc: phiout+=alpha*map evaluated at loc*scale+(dispx, dispy).
   Uses cubic interpolation if map.cubic_cc is set (wrap not supported),
   otherwise bilinear, with wrapping around the map if wrap is set. Does nothing if
   scale<0. Asynchronous on stream.

   @param[in] map Input map.
   @param[in] loc Output locations.
   @param[in,out] phiout OPD at loc, accumulated into.
   @param[in] alpha Scaling factor.
   @param[in] dispx Displacement along x (m).
   @param[in] dispy Displacement along y (m).
   @param[in] scale Scaling of loc (cone effect).
   @param[in] wrap Whether to wrap around the map.
   @param[in] stream CUDA stream.
*/
void map2loc(const cumap_t& map, const culoc_t& loc, Real* phiout,
	Real alpha, Real dispx, Real dispy, Real scale, int wrap, cudaStream_t stream){
	if(scale<0) return;
	dispx=(dispx-map.ox)/map.dx;
	dispy=(dispy-map.oy)/map.dy;
	const int nloc=loc.Nloc();
	if(map.cubic_cc){//128 is a good number for cubic. 
		if(wrap){
			error("Not supported\n");
		} else{
			map2loc_cubic<<<DIM(nloc, 128), 0, stream>>>
				(phiout, map(), map.nx, map.ny, loc(), loc.Nloc(), scale/map.dx, scale/map.dy, dispx, dispy, alpha,
					map.cubic_cc());
		}
	} else{
		if(wrap){
			map2loc_linear_wrap<<<DIM(nloc, 256), 0, stream>>>
				(phiout, map(), map.nx, map.ny, loc(), loc.Nloc(), scale/map.dx, scale/map.dy, dispx, dispy, alpha);
		} else{
			map2loc_linear<<<DIM(nloc, 256), 0, stream>>>
				(phiout, map(), map.nx, map.ny, loc(), loc.Nloc(), scale/map.dx, scale/map.dy, dispx, dispy, alpha);
		}
	}
}

/**
   Ray tracing of dm. use a different loc for each dm. so that distortion can be
   properly accounted for. Use the other version if no distortion.

   @param[in,out] phiout OPD, accumulated into.
   @param[in] locondm Output locations for each DM, mapped onto the DM.
   @param[in] cudm DM commands on grids.
   @param[in] hs Guide star height (m).
   @param[in] hc Conjugate height of the output (m).
   @param[in] thetax Direction along x (rad).
   @param[in] thetay Direction along y (rad).
   @param[in] misregx Misregistration along x (m).
   @param[in] misregy Misregistration along y (m).
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
*/
void mapcell2loc(Real* phiout, const Array<culoc_t>& locondm, const cumapcell& cudm, 
	Real hs, Real hc, Real thetax, Real thetay, Real misregx, Real misregy, Real alpha, cudaStream_t stream){
	const Real theta=RSS(thetax, thetay);
	map2loc_layers_t layers;//the DMs are ray traced in one kernel, in order
	layers.n=0;
	const int nloc=locondm[0].Nloc();//the same for each DM
	for(int idm=0; idm<cudm.N(); idm++){
		assert(cudm[idm].ny>1);//prevent accidentally pass in a vector
		const Real ht=cudm[idm].ht;
		const Real scale=1.-(ht-hc)/(hs-hc);
		if(scale<0) continue;
		map2loc_layers_add(layers, map2loc_layer(cudm[idm], locondm[idm], alpha*cos(theta*cudm[idm].dratio+cudm[idm].aoi), ht*thetax+scale*misregx, ht*thetay+scale*misregy, scale), phiout, nloc, stream);
	}
	map2loc_layers_done(layers, phiout, nloc, stream);
}
/**
   Ray tracing of dm: phiout+=alpha*DM.

   @param[in,out] phiout OPD at locout, accumulated into.
   @param[in] locout Output locations.
   @param[in] cudm DM commands on grids.
   @param[in] hs Guide star height (m).
   @param[in] hc Conjugate height of the output (m).
   @param[in] thetax Direction along x (rad).
   @param[in] thetay Direction along y (rad).
   @param[in] misregx Misregistration along x (m).
   @param[in] misregy Misregistration along y (m).
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
*/
void mapcell2loc(Real* phiout, const culoc_t& locout, const cumapcell& cudm, 
	Real hs, Real hc, Real thetax, Real thetay, Real misregx, Real misregy, Real alpha, cudaStream_t stream){
	const Real theta=RSS(thetax, thetay);
	map2loc_layers_t layers;//the DMs are ray traced in one kernel, in order
	layers.n=0;
	const int nloc=locout.Nloc();
	for(int idm=0; idm<cudm.N(); idm++){
		assert(cudm[idm].ny>1);//prevent accidentally pass in a vector
		const Real ht=cudm[idm].ht;
		const Real scale=1.-(ht-hc)/(hs-hc);
		if(scale<0) continue;
		map2loc_layers_add(layers, map2loc_layer(cudm[idm], locout, alpha*cos(theta*cudm[idm].dratio+cudm[idm].aoi), ht*thetax+scale*misregx, ht*thetay+scale*misregy, scale), phiout, nloc, stream);
	}/*idm */
	map2loc_layers_done(layers, phiout, nloc, stream);
}
