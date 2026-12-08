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
#include "../sim/accphi.h"
#include "recon_geom.h"



/**
   Set up the reconstruction geometry in GPU: DM grids, tomography grids,
   fitting grid, and the W0/W1 weighting.

   @param[in] parms Simulation parameters.
   @param[in] recon Reconstruction data.
*/
curecon_geom::curecon_geom(const parms_t* parms, const recon_t* recon)
	:npsr(parms->sim.idealtomo?parms->atm.nps:recon->npsr),
	ndm(parms->ndm), 
	delay(2), 
	reconisim(0), 
	dt(parms->sim.dt), 
	anx(P(recon->anx)),
	any(P(recon->any)),
	anloc(P(recon->anloc)),
	ngrad(P(recon->ngrad)),
	pmap(recon->pmap), 
	fmap(recon->fmap),
	W01(recon->W0, recon->W1, recon->fmap->nx){
	dbg("cuda reconstructor geometry.\n");
	/*Setup various grid*/
	amap=cugridcell(ndm, 1);
	for(int idm=0; idm<ndm; idm++){
		amap[idm]=(recon->amap->p[idm]);
	}
	if(recon->xloc){
		xmap=cugridcell(npsr, 1);
		for(int ipsr=0; ipsr<npsr; ipsr++){
			xmap[ipsr]=recon->xmap->p[ipsr];
		}
		xnx=P(recon->xnx);
		xny=P(recon->xny);
	}
	if(recon->xcmap){
		xcmap=cugridcell(npsr, 1);
		for(int ipsr=0; ipsr<npsr; ipsr++){
			xcmap[ipsr]=(recon->xcmap->p[ipsr]);
		}
	}

	
}


