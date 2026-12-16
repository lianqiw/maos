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
   \file cuda/aos/atm.cu
   Turbulence layers in GPU. See cuda/aos/atm.h.
*/
#include "atm.h"
#include "accphi.h"
/**
   Copy the complete layers to the current GPU.

   @param[in] atmc The layers, with the height, wind velocity, and origin of each.
*/
void cuatm_t::set_full(const mapcell* atmc){
	cp2gpu(atm, atmc);
	full=1;
}
/**
   Copy the complete layers from another cuatm_t, e.g., on another GPU, which
   avoids converting the data again.

   @param[in] other The layers.
*/
void cuatm_t::set_full(const cuatm_t& other){
	Copy(atm, other.atm);
	full=1;
}
/**
   Allocate (if the size changes) the windows of nx0*ny0 points of the layers
   and set their height, wind velocity, and sampling. The data and origin are
   set by set_window().

   @param[in] atmc The complete layers in CPU.
   @param[in] nx0 Size of the windows along x.
   @param[in] ny0 Size of the windows along y.
*/
void cuatm_t::init_window(const mapcell* atmc, long nx0, long ny0){
	const long nl=PN(atmc);
	if(atm.N()!=nl||full||(nl&&(atm[0].nx!=nx0||atm[0].ny!=ny0))){
		atm=cumapcell(nl, 1);
		for(long ips=0; ips<nl; ips++){
			atm[ips].p=curmat(nx0, ny0);
			atm[ips].nx=nx0;
			atm[ips].ny=ny0;
		}
	}
	full=0;
	for(long ips=0; ips<nl; ips++){
		const map_t* map=P(atmc, ips);
		atm[ips].vx=map->vx;
		atm[ips].vy=map->vy;
		atm[ips].ht=map->ht;
		atm[ips].dx=map->dx;
		atm[ips].dy=map->dx;
		atm[ips].ox=INFINITY;/*place holder until set_window() */
		atm[ips].oy=INFINITY;
	}
}
/**
   Copy the window of layer ips from CPU memory and set its origin.
   Synchronous.

   @param[in] ips The layer.
   @param[in] data The window, nx0*ny0 points (as init_window()).
   @param[in] ox Origin along x (m) of the window.
   @param[in] oy Origin along y (m) of the window.
*/
void cuatm_t::set_window(long ips, const Real* data, real ox, real oy){
	atm[ips].ox=ox;
	atm[ips].oy=oy;
	cu_h2d(atm[ips](), data, (size_t)atm[ips].nx*atm[ips].ny);
}
/**
   Set the scaling of the layers in time.

   @param[in] atmscale_ Scaling of each time step (r0 variation, not used with dtrat). NULL for 1. Copied.
   @param[in] dtrat_ If not 0: the layers are frames in time, each used for dtrat_ time steps.
   @param[in] interp_ Interpolation between the frames (atm_interp()).
   @param[in] nps_ Number of frames used at a time with dtrat_.
*/
void cuatm_t::set_time(const dmat* atmscale_, int dtrat_, int interp_, int nps_){
	dfree(atmscale);
	atmscale=atmscale_?ddup(atmscale_):NULL;
	dtrat=dtrat_;
	interp=interp_;
	nps=nps_;
}
/**
   Ray tracing of the layers: phiout+=alpha*atm. The layers are shifted by the
   wind and optionally interpolated in time (dtrat) and scaled (atmscale).

   @param[in,out] phiout OPD at loc, accumulated into.
   @param[in] loc Output locations.
   @param[in] hs Height of the source (m).
   @param[in] hc Conjugate height of loc (m).
   @param[in] thetax Direction along x (rad).
   @param[in] thetay Direction along y (rad).
   @param[in] misregx Misregistration along x (m).
   @param[in] misregy Misregistration along y (m).
   @param[in] dt Time step (s).
   @param[in] isim Time step index.
   @param[in] alpha0 Scaling factor. Nothing is done if it is zero.
   @param[in] stream CUDA stream.
*/
void cuatm_t::prop(Real* phiout, const culoc_t& loc, Real hs, Real hc, Real thetax, Real thetay,
	Real misregx, Real misregy, Real dt, int isim, Real alpha0, cudaStream_t stream) const{
	if(!atm.N()) return;
	Real alpha=alpha0;
	if(Z(fabs)(alpha)<EPS) return;
	if(atmscale&&!dtrat){
		alpha*=P(atmscale, isim);
	}
	const int nl=dtrat?nps:atm.N();
	real wt=1;
	map2loc_layers_t layers;//all the layers are ray traced in one kernel (in order, as one kernel per layer).
	layers.n=0;
	const int nloc=loc.Nloc();
	for(int jps=0; jps<nl; jps++){
		int ips;
		if(dtrat){
			ips=atm_interp(&wt, jps, isim, dtrat, atm.N(), interp);
		}else{
			ips=jps;
		}
		const cumap_t& map=atm[ips];
		const Real dx=map.dx;
		const Real dy=map.dy;
		const Real ht=map.ht;
		const Real scale=1.f-(ht-hc)/(hs-hc);
		if(scale<0) continue;
		//computed in double: the wind displacement grows with isim.
		real dispx=((real)ht*thetax+(real)scale*misregx-(real)map.vx*dt*isim-map.ox)/dx;
		real dispy=((real)ht*thetay+(real)scale*misregy-(real)map.vy*dt*isim-map.oy)/dy;
		if(full){//the screen is periodic: keep the displacement within one period for precision.
			dispx-=map.nx*floor(dispx/map.nx);
			dispy-=map.ny*floor(dispy/map.ny);
		}
		map2loc_layer_t& L=layers.l[layers.n++];
		L.loc=loc();
		L.map=map();
		L.cc=NULL;
		L.nx=map.nx;
		L.ny=map.ny;
		L.dxi=scale/dx;
		L.dyi=scale/dy;
		L.dispx=dispx;
		L.dispy=dispy;
		L.alpha=alpha*wt;
		if(full){
			L.mode=0;
		} else{/*the caller keeps the window covering loc*/
			if(loc.xmin/dx*scale+dispx>=0&&loc.ymin/dy*scale+dispy>=0
				&&loc.xmax/dx*scale+dispx+1<map.nx&&loc.ymax/dy*scale+dispy+1<map.ny){
				L.mode=1;
			} else{
				warning("Unexpected: need to check boundary. min=(%g, %g), max=(%g, %g), map: (%ld, %ld)\n",
					loc.xmin/dx+dispx, loc.ymin/dx+dispy,
					loc.xmax/dx+dispx+1, loc.ymax/dx+dispy+1, map.nx, map.ny);
				print_backtrace();
				L.mode=2;
			}
		}
		if(layers.n==MAP2LOC_NLAYER){
			map2loc_layers_done(layers, phiout, nloc, stream);
		}
	}
	map2loc_layers_done(layers, phiout, nloc, stream);
}
