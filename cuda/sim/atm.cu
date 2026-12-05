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
#include "cudata.h"

/*
  2019-09-03

  Separated from accphi.cu.

  Include routines that copy atm and dm from CPU to GPU memory
*/
#define TIMING 1
#ifdef TIMING
#define TIC_tm
#define tic_tm
#define toc_tm(A)
#else
#define TIC_tm TIC
#define tic_tm tic
#define toc_tm(A) toc2(A);tic
#endif


/**
   Thread worker that copies the nx0*ny0 subset of a turbulence layer starting
   at (offx, offy), with wrapping, into data->next_atm in Real precision.

   @param[in,out] pdata Preparation data for one layer. data->next_atm must be
   allocated and is filled.
   @return Always NULL.
*/
static void* atm_prep(void *pdata){
	atm_prep_t *data=(atm_prep_t *)pdata;
	PNEW(lock);
	LOCK(lock);/*make sure we only read one layer at a time. */
	//TIC;tic;
	const int nx0=data->nx0;
	const int ny0=data->ny0;
	const map_t* atm=data->atm;
	const int nxi=atm->nx;
	const int nyi=atm->ny;
	int offx=data->offx;
	int offy=data->offy;
	offx=offx%nxi; if(offx<0) offx+=nxi;
	offy=offy%nyi; if(offy<0) offy+=nyi;

	int mx, my;
	if(offx+nx0>nxi){
		mx=nxi-offx;
	} else{
		mx=nx0;
	}
	if(offy+ny0>nyi){
		my=nyi-offy;
	} else{
		my=ny0;
	}
	
	for(int iy=0; iy<my; iy++){
		for(int ix=0; ix<mx; ix++){
			data->next_atm(ix,iy)=(Real)P(atm, ix+offx, iy+offy);
		}
		for(int ix=mx; ix<nx0; ix++){
			data->next_atm(ix,iy)=(Real)P(atm, ix+offx-nxi, iy+offy);
		}
	}
	for(int iy=my; iy<ny0; iy++){
		for(int ix=0; ix<mx; ix++){
			data->next_atm(ix,iy)=(Real)P(atm, ix+offx, iy+offy-nyi);
		}
		for(int ix=mx; ix<nx0; ix++){
			data->next_atm(ix,iy)=(Real)P(atm, ix+offx-nxi, iy+offy-nyi);
		}
	}
	//toc2("Step %d: Layer %d: Preparing atm for step %d", data->isim, ips, data->isim_next);
	UNLOCK(lock);
	return NULL;
}
/**
   Transfer the full atmospheric data to all GPUs.

   @param[in] atm Turbulence layers. Nothing is done if NULL.
*/
static void gpu_atm2gpu_full(const mapcell* atm){
	if(!atm) return;
	TIC;tic;
	for(int im=0; im<NGPU; im++){
		gpu_set(im);
		//gpu_print_mem("atm in full");
		if(im==0){
			cp2gpu(cudata->atm, atm);
		}else{//avoids converting data again
			Copy(cudata->atm, cudata_all[0]->atm);
		}
		//gpu_print_mem("atm out");
	}
	toc2("atm to gpu");
}
/**
   Minimum number of points along each side of a turbulence layer that has to be
   hosted in GPU. It is the meta-pupil size, parms->atm.nxn, enlarged when
   needed to cover the uplink beam of side launched LGS which may be outside of
   the meta-pupil.

   @param[in] parms Simulation parameters.
   @param[in] ips Layer index.
   @return The number of points.
*/
static long atm_nxn_gpu(const parms_t* parms, int ips){
	long nxn=P(parms->atm.nxn, ips);
	const real ht=P(parms->atm.ht, ips);
	const real dx=parms->atm.dx;
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		const int ipowfs=parms->wfs[iwfs].powfs;
		const llt_cfg_t* llt=parms->powfs[ipowfs].llt;
		if(!llt) continue;
		const real scale=1.-ht/parms->wfs[iwfs].hs;
		if(scale<0) continue;
		const int illt=P(llt->i, P(parms->powfs[ipowfs].wfsind, iwfs));
		//center of the uplink beam at this layer. See wfsgrad.c
		const real cx=ht*parms->wfs[iwfs].thetax+scale*P(llt->ox, illt);
		const real cy=ht*parms->wfs[iwfs].thetay+scale*P(llt->oy, illt);
		const real r=MAX(fabs(cx), fabs(cy))+scale*llt->d*0.5;
		const long nxl=2*(long)ceil(r/dx)+6;//6: guard like map_metapupil
		if(nxn<nxl) nxn=nxl;
	}
	return nxn;
}
/**
   Transfer atmosphere or update atmosphere in GPU. If GPU memory is
   sufficient, the full screens are copied once per seed. Otherwise only a
   subset covering the meta-pupil is kept in GPU and refreshed in advance by
   background threads as the screens move with the wind.

   @param[in] atmc Turbulence layers. Nothing is done if NULL.
   @param[in] atmscale Per step scaling of the atmosphere, or NULL.
   @param[in] parms Simulation parameters.
   @param[in] iseed Seed index. A change triggers a full update.
   @param[in] isim Simulation step index.
*/
void gpu_atm2gpu(const mapcell* atmc, const dmat* atmscale, const parms_t* parms, int iseed, int isim){
	if(!atmc) return;
	map_t** atm=P(atmc);
	const int nps=parms->atm.nps;
	cuglobal->atm_dtrat=parms->atm.dtrat;
	cuglobal->atm_interp=parms->atm.interp;
	cuglobal->atm_nps=parms->atm.nps;
	int &iseed0=cuglobal->atm_iseed;
	if(iseed0!=iseed){
		dfree(cuglobal->atmscale);
		if(atmscale) cuglobal->atmscale=ddup(atmscale);
	}
	/*The minimum size to cover the meta-pupil*/
	int &nx0=cuglobal->atm_nx0, &ny0=cuglobal->atm_ny0;
	int atm_match=1;//whether atm matches parms. mismatch happens when atm is loaded from file 
	if(PN(atmc)!=parms->atm.nps){
		atm_match=0;
	}else{
		for(int ips=0; ips<parms->atm.nps; ips++){
			if(NX(atm[ips])!=parms->atm.nx||NY(atm[ips])!=parms->atm.ny){
				atm_match=0;
				break;
			}
		}
	}
	if(!atm_match || parms->dbg.fullatm){
		nx0=parms->atm.nx;
		ny0=parms->atm.ny;
	}
	if(!nx0){
		long avail_min=LONG_MAX, avail_max=0;
		for(int igpu=0; igpu<NGPU; igpu++){
			gpu_set(igpu);
			long availi=gpu_get_free_mem();
			if(avail_min>availi){
				avail_min=availi;
			}
			if(avail_max<availi){
				avail_max=availi;
			}
		}
		//avail_min-=256<<19;//reserve 128MiB 
		//avail_max-=256<<19;
		long nxn=parms->atm.nxnmax;
		for(int ips=0; ips<nps; ips++){
			nxn=MAX(nxn, atm_nxn_gpu(parms, ips));
		}
		long need=nps*sizeof(Real)*nxn*nxn;
		dbg("Min atm is %ldx%ld, available memory is %ld~%ld MB, need at least %ldMB\n",
			nxn, nxn, avail_min>>20, avail_max>>20, need>>20);
		if(avail_min<need){
			if(avail_max<need){
				error("No GPU has enough memory\n");
			} else{
				char* gcmd=NULL;
				for(int igpu=0; igpu<NGPU; igpu++){
				//extern Array<int> GPUS;
					gpu_set(igpu);
					if(gpu_get_free_mem()>need){
						char tmp[8];
						snprintf(tmp, 8, " -g%d", GPUS[igpu]);
						char* tmp2=gcmd;
						gcmd=stradd(tmp, tmp2, (void*)NULL);
						free(tmp2);
					}
				}
				error("Insufficient memory on some GPUs. Please rerun maos with %s\n", gcmd);
			}
			_Exit(0);
		} else{
			/*we are able to host this amount. */
			long nxa=(long)floor(sqrt((avail_min)/nps/sizeof(Real)));
			nxa=MIN(nxa, nxn*2);
			nx0=MIN(parms->atm.nx, nxa);
			ny0=MIN(parms->atm.ny, nxa);
		}
		dbg("We will host %dx%d in GPU, taking %zd MiB\n",	nx0, ny0, (nx0*ny0*nps*sizeof(Real))>>20);
	}
	/*The atm in GPU is the same as in CPU. */
	if(nx0==parms->atm.nx&&ny0==parms->atm.ny){
		cuglobal->atm_full=1;
		if(iseed0!=iseed){
			gpu_atm2gpu_full(atmc);
			iseed0=iseed;
		}
		return;
	}
	cuglobal->atm_full=0;
	const real dt=parms->sim.dt;
	const real dx=parms->atm.dx;

	if(iseed0==-1){//Initializing data
	/*The atm in GPU is smaller than in CPU. */
		cuglobal->atm_prep_data.init(nps);
		for(int ips=0; ips<nps; ips++){
			cuglobal->atm_prep_data[ips].nx0=nx0;
			cuglobal->atm_prep_data[ips].ny0=ny0;
		}
		for(int im=0; im<NGPU; im++){/*Loop over all GPUs. */
			gpu_set(im);
			cudata->atm=cumapcell(nps, 1);
			for(int ips=0; ips<nps; ips++){
				cudata->atm[ips].p=curmat(nx0, ny0);
				cudata->atm[ips].nx=nx0;
				cudata->atm[ips].ny=ny0;
			}
		}/*for im */
	}/*if need_init; */
	Array<atm_prep_t>& prep_data=cuglobal->atm_prep_data;
	if(iseed0!=iseed){/*A new seed or initialization update vx, vy, ht, etc. */
		iseed0=iseed;
		for(int im=0; im<NGPU; im++){
			gpu_set(im);
			cumapcell& cuatm=cudata->atm;
			for(int ips=0; ips<nps; ips++){
			/*Do not copy over nx, ny from atm as cuatm is smaller*/
				cuatm[ips].vx=atm[ips]->vx;
				cuatm[ips].vy=atm[ips]->vy;
				cuatm[ips].ht=atm[ips]->ht;
				cuatm[ips].dx=atm[ips]->dx;
				cuatm[ips].dy=atm[ips]->dx;
				cuatm[ips].ox=INFINITY;/*place holder */
				cuatm[ips].oy=INFINITY;
			}
		}
		for(int ips=0; ips<nps; ips++){
			if(prep_data[ips].next_atm){
				warning("next_atm is not empty\n");
				prep_data[ips].next_atm.deinit();
			}
			prep_data[ips].isim_next=isim;/*right now. */
		}
	}
	for(int ips=0; ips<nps; ips++){
	/*Load atmosphere to Real memory in advance. This takes time if atm is stored in file.*/
		if(isim+100>prep_data[ips].isim_next&&!prep_data[ips].next_atm){
			const int nxni=atm_nxn_gpu(parms, ips);
			prep_data[ips].next_atm.init(nx0, ny0);
			const int margin=1;//to avoid going out of range due to interpolation.
			//Compute the origin of the subset phase screen to be copied to GPU.
			if(atm[ips]->vx>0){/*align right */
				prep_data[ips].ox=(nxni/2+1-nx0+margin)*dx-atm[ips]->vx*dt*prep_data[ips].isim_next;
			} else{/*align left */
				prep_data[ips].ox=(-nxni/2-margin)*dx-atm[ips]->vx*dt*prep_data[ips].isim_next;
			}
			if(atm[ips]->vy>0){/*align top */
				prep_data[ips].oy=(nxni/2+1-ny0+margin)*dx-atm[ips]->vy*dt*prep_data[ips].isim_next;
			} else{/*align bottom */
				prep_data[ips].oy=(-nxni/2-margin)*dx-atm[ips]->vy*dt*prep_data[ips].isim_next;
			}
			//Compute the offset of the subset phase screen
			int offx=(int)round((prep_data[ips].ox-atm[ips]->ox)/dx);
			int offy=(int)round((prep_data[ips].oy-atm[ips]->oy)/dx);
			prep_data[ips].ox=atm[ips]->ox+offx*dx;
			prep_data[ips].oy=atm[ips]->oy+offy*dx;

			//Wrapping
			const int nxi=atm[ips]->nx;
			const int nyi=atm[ips]->ny;
			offx=offx%nxi; if(offx<0) offx+=nxi;
			offy=offy%nyi; if(offy<0) offy+=nyi;

			prep_data[ips].ips=ips;
			prep_data[ips].isim=isim;
			prep_data[ips].offx=offx;
			prep_data[ips].offy=offy;
			prep_data[ips].atm=atm[ips];

			/*launch an independent thread to pull data in. thread will be joined when needed.*/
			pthread_create(&prep_data[ips].threads, NULL, atm_prep, prep_data+ips);
		}/*need to cpy atm to next_atm. */
	}
	for(int ips=0; ips<nps; ips++){
		if(isim==prep_data[ips].isim_next){
			/*need to copy atm to gpu. and update next_isim */
			//TIC;tic;
			pthread_join(prep_data[ips].threads, NULL);
			for(int im=0; im<NGPU; im++){
				gpu_set(im);
				cumapcell& cuatm=cudata->atm;
				cuatm[ips].ox=prep_data[ips].ox;
				cuatm[ips].oy=prep_data[ips].oy;
				DO(cudaMemcpy(cuatm[ips](), prep_data[ips].next_atm(),
					nx0*ny0*sizeof(Real), H2D));
			}/*for im */
			prep_data[ips].next_atm.deinit();
			/*Update next_isim. */
			long isim1, isim2;
			const int nxni=atm_nxn_gpu(parms, ips);
			if(fabs(atm[ips]->vx)<EPS){
				isim1=INT_MAX;
			} else if(atm[ips]->vx>0){/*align right. */
				isim1=(long)floor(-(prep_data[ips].ox+(nxni/2)*dx)/(atm[ips]->vx*dt));
			} else{/*align left */
				isim1=(long)floor(-(prep_data[ips].ox+(nx0-(nxni/2+1))*dx)/(atm[ips]->vx*dt));
			}
			if(fabs(atm[ips]->vy)<EPS){
				isim2=INT_MAX;
			} else if(atm[ips]->vy>0){/*align right. */
				isim2=(long)floor(-(prep_data[ips].oy+(nxni/2)*dx)/(atm[ips]->vy*dt));
			} else{/*align left */
				isim2=(long)floor(-(prep_data[ips].oy+(ny0-(nxni/2+1))*dx)/(atm[ips]->vy*dt));
			}
			prep_data[ips].isim_next=isim1<isim2?isim1:isim2;
			if(prep_data[ips].isim_next>=parms->sim.end){/*no need to do */
				prep_data[ips].isim_next=INT_MAX;
			}

			//toc2("Step %d: Layer %d transfered. next in step %d. ",isim, ips, prep_data[ips].isim_next); 
		}//if isim
	}//for ips
}
/**
   Copy the actual DM commands (dmreal) to every GPU (cudata->dmreal).

   @param[in] dmreal DM commands on grids.
*/
void gpu_dmreal2gpu(mapcell* dmreal){
	for(int im=0; im<NGPU; im++){
		gpu_set(im);
		cp2gpu(cudata->dmreal, dmreal);
	}
}
/**
   Copy the projected DM commands (dmproj) to every GPU (cudata->dmproj).

   @param[in] dmproj Projected DM commands on grids.
*/
void gpu_dmproj2gpu(mapcell* dmproj){
	for(int im=0; im<NGPU; im++){
		gpu_set(im);
		cp2gpu(cudata->dmproj, dmproj);
	}
}
