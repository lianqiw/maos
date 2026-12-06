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
#include "cudata.h"
/**
   Ray tracing of atm: phiout+=atmalpha*atm. Layers are shifted by wind and
   optionally interpolated in time (atm_dtrat) and scaled by cuglobal->atmscale.

   @param[in,out] phiout OPD at loc, accumulated into.
   @param[in] loc Output locations.
   @param[in] hs Guide star height (m).
   @param[in] hc Conjugate height of loc (m).
   @param[in] thetax Direction along x (rad).
   @param[in] thetay Direction along y (rad).
   @param[in] misregx Misregistration along x (m).
   @param[in] misregy Misregistration along y (m).
   @param[in] dt Simulation time step (s).
   @param[in] isim Simulation step index.
   @param[in] atmalpha0 Scaling factor. Nothing is done if it is zero.
   @param[in] stream CUDA stream.
*/
void atm2loc(Real* phiout, const culoc_t& loc, Real hs, Real hc, Real thetax, Real thetay,
	Real misregx, Real misregy, Real dt, int isim, Real atmalpha0, cudaStream_t stream){
	cumapcell& cuatm=cudata->atm;
	if(!cuatm.N()) return;
	Real atmalpha=atmalpha0;
	if(Z(fabs)(atmalpha)<EPS) return;
	const int atm_dtrat=cuglobal->atm_dtrat;
	if(cuglobal->atmscale&&!atm_dtrat){
		atmalpha*=cuglobal->atmscale->p[isim];
	}
	int nps=atm_dtrat?cuglobal->atm_nps:cuatm.N();
	real wt=1;
	for(int jps=0; jps<nps; jps++){
		int ips;
		if(atm_dtrat){
			ips=atm_interp(&wt, jps, isim, atm_dtrat, cuatm.N(), cuglobal->atm_interp);
			/*ips=wrap_seq(isim/atm_dtrat+jps, cuatm.N());
			Real wt2=0;
			if(nps>1&&atm_interp){
				wt2=(real)(isim%atm_dtrat)/atm_dtrat;
				if(atm_interp==2){
					wt2=pow(sin(wt2*M_PI/2), 2);//smoother interp with sin^2 function
				}
			}*/
			//dbg("isim=%d, atmalpha=%g\n", isim, atmalpha);
		}else{
			ips=jps;
		}
		const Real dx=cuatm[ips].dx;
		const Real dy=cuatm[ips].dy;
		const Real ht=cuatm[ips].ht;
		const Real vx=cuatm[ips].vx;
		const Real vy=cuatm[ips].vy;
		const Real scale=1.f-(ht-hc)/(hs-hc);
		if(scale<0) continue;
		//computed in double: the wind displacement grows with isim.
		real dispx=((real)ht*thetax+(real)scale*misregx-(real)vx*dt*isim-cuatm[ips].ox)/dx;
		real dispy=((real)ht*thetay+(real)scale*misregy-(real)vy*dt*isim-cuatm[ips].oy)/dy;
		if(cuglobal->atm_full){//the screen is periodic: keep the displacement within one period for precision.
			dispx-=cuatm[ips].nx*floor(dispx/cuatm[ips].nx);
			dispy-=cuatm[ips].ny*floor(dispy/cuatm[ips].ny);
		}
		const int nloc=loc.Nloc();

#define COMM loc(),loc.Nloc(),scale/dx,scale/dy, dispx, dispy, atmalpha*wt
		if(cuglobal->atm_full){
			map2loc_linear_wrap<<<DIM(nloc, 256), 0, stream>>>
				(phiout, cuatm[ips](), cuatm[ips].nx, cuatm[ips].ny, COMM);
		} else{/*we are gauranteed. */
			//check boundary
			if(loc.xmin/dx*scale+dispx>=0&&loc.ymin/dy*scale+dispy>=0
				&&loc.xmax/dx*scale+dispx+1<cuatm[ips].nx&&loc.ymax/dy*scale+dispy+1<cuatm[ips].ny){
				map2loc_linear_nocheck<<<DIM(nloc, 256), 0, stream>>>
					(phiout, cuatm[ips](), cuatm[ips].nx, cuatm[ips].ny, COMM);
			} else{
				warning("Unexpected: need to check boundary. min=(%g, %g), max=(%g, %g), map: (%ld, %ld)\n",
					loc.xmin/dx+dispx, loc.ymin/dx+dispy,
					loc.xmax/dx+dispx+1, loc.ymax/dx+dispy+1, cuatm[ips].nx, cuatm[ips].ny);
				print_backtrace();
				map2loc_linear<<<DIM(nloc, 256), 0, stream>>>
					(phiout, cuatm[ips](), cuatm[ips].nx, cuatm[ips].ny, COMM);
			}
		}
#undef COMM
	}
}
/**
   Convert NGS mode vector to aperture grid for science directions:
   opd+=alpha*NGS modes.

   @param[in,out] opd OPD, accumulated into.
   @param[in] loc Coordinates of the OPD points in device memory.
   @param[in] ngsmod NGS mode definition.
   @param[in] mod NGS mode vector.
   @param[in] thetax Direction along x (rad).
   @param[in] thetay Direction along y (rad).
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
*/
void ngsmod2loc(curmat& opd, Real(*restrict loc)[2], const ngsmod_t* ngsmod, const real* mod,
	real thetax, real thetay, real alpha, cudaStream_t stream){
	if(ngsmod->nmod==2){
		curaddptt(opd, loc, 0, mod[0]*alpha, mod[1]*alpha, stream);
	} else{
		const Real ht=ngsmod->hdm;
		const Real scale=ngsmod->scale;

		Real focus=0, ps1=0, ps2=0, ps3=0, astigx=0, astigy=0;
		if(ngsmod->indfocus){
			focus=mod[ngsmod->indfocus];
		}
		if(ngsmod->indastig){
			astigx=mod[ngsmod->indastig];
			astigy=mod[ngsmod->indastig+1];
		}

		if(ngsmod->indps){
			ps1=mod[ngsmod->indps];
			ps2=mod[ngsmod->indps+1];
			ps3=mod[ngsmod->indps+2];
			if(!ngsmod->ahst_focus){
				focus+=ps1*(1.f-scale);
			}
			if(ngsmod->ahst_focus!=2){
				astigx+=ps2*(1.f-scale);
				astigy+=ps3*(1.f-scale);
			}
		}

		add_ngsmod_do<<<DIM(opd.N(), 256), 0, stream>>>
			(opd(), loc, opd.N(),
				mod[0], mod[1], ps1, ps2, ps3, astigx, astigy, focus,
				thetax, thetay, scale, ht, alpha);
	}
}
