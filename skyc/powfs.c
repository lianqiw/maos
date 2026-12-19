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
#include "skyc.h"
#include "parms.h"
#include "types.h"
#include "powfs.h"
/**
   \file skyc/powfs.c
*/
/**
   Setup the detector transfer functions. See maos/setup_powfs.c

   @param[in,out] powfs Array of npowfs WFS types. The dtf field is allocated and filled.
   @param[in] parms Simulation parameters.
 */
static void setup_powfs_dtf(powfs_s* powfs, const parms_s* parms){
	const int npowfs=parms->maos.npowfs;
	dmat* wvls=dnew(parms->maos.nwvl, 1);
	for(int iwvl=0; iwvl<parms->maos.nwvl; iwvl++){
		P(wvls, iwvl)=parms->maos.wvl[iwvl];
	}
	for(int ipowfs=0; ipowfs<npowfs; ipowfs++){
		const int ncomp=parms->maos.ncomp[ipowfs];
		const int ncomp2=ncomp>>1;
		const int pixpsa=parms->skyc.pixpsa[ipowfs];
		const real pixtheta=parms->skyc.pixtheta[ipowfs];
		dmat* pixoffx=dnew(1, 1); P(pixoffx, 0)=parms->skyc.pixoffx[ipowfs];
		dmat* pixoffy=dnew(1, 1); P(pixoffy, 0)=parms->skyc.pixoffy[ipowfs];
		powfs[ipowfs].dtf=mkdtf(wvls, parms->maos.dxsa[ipowfs], parms->maos.embfac[ipowfs], ncomp, ncomp, pixpsa, pixpsa,
			pixtheta, pixtheta, pixoffx, pixoffy, parms->skyc.pixblur[ipowfs], NULL);
		dfree(pixoffx);
		dfree(pixoffy);
		for(int iwvl=0; iwvl<parms->maos.nwvl; iwvl++){
			dmat* nominal=P(powfs[ipowfs].dtf[iwvl].nominal, 0);
			if(parms->skyc.fnpsf1[ipowfs]){
				const real dtheta=powfs[ipowfs].dtf[iwvl].dtheta;
				warning("powfs %d has additional otf to be multiplied\n", ipowfs);
				dcell* psf1c=dcellread("%s", parms->skyc.fnpsf1[ipowfs]);
				dmat* psf1=NULL;
				if(psf1c->nx==1){
					psf1=dref(P(psf1c,0));
				} else if(psf1c->nx==parms->maos.nwvl){
					psf1=dref(P(psf1c,iwvl));
				} else{
					error("skyc.fnpsf1 has wrong dimension\n");
				}
				dcellfree(psf1c);
				if(psf1->ny!=2){
					error("skyc.fnpsf1 has wrong dimension\n");
				}
				dmat* psf1x=drefcols(psf1, 0, 1);
				dmat* psf1y=drefcols(psf1, 1, 1);
				dmat* psf2x=dnew(ncomp*ncomp, 1);
				for(int iy=0; iy<ncomp; iy++){
					int jy=iy-ncomp2;
					for(int ix=0; ix<ncomp; ix++){
						int jx=ix-ncomp2;
						P(psf2x,ix+iy*ncomp)=sqrt(jx*jx+jy*jy)*dtheta;
					}
				}
				dbg("powfs %d, iwvl=%d, dtheta=%g\n", ipowfs, iwvl, dtheta*RAD2MAS);
				dmat* psf2=dinterp1(psf1x, psf1y, psf2x, 0);
				dnormalize_sumabs(psf2, 1);
				psf2->nx=ncomp; psf2->ny=ncomp;
				cmat* otf2=cnew(ncomp, ncomp);
				ccp_real(&otf2, psf2);//peak in center
				cfftshift(otf2);//peak in corner
				cfft2(otf2, -1);//OTF of the radially symmetric PSF (real), peak in corner
				/*The nominal is treated with dtf_otf(), which moves the peak from the
				  center to the corner and embeds a chess pattern; so the treated
				  product with an OTF centered as nominal is the treated nominal times
				  the OTF with the peak in the corner.*/
				for(int i=0; i<ncomp*ncomp; i++){
					P(nominal, i)*=creal(P(otf2, i));
				}
				dfree(psf1x);
				dfree(psf1y);
				dfree(psf2x);
				dfree(psf1);
				cfree(otf2);
				dfree(psf2);
			}
			if(parms->skyc.dbg>3){
				writebin(nominal, "%s/powfs%d_dtf%d_nominal", dirsetup, ipowfs, iwvl);
				writebin(powfs[ipowfs].dtf[iwvl].sx, "%s/powfs%d_dtf%d_sx", dirsetup, ipowfs, iwvl);
				writebin(powfs[ipowfs].dtf[iwvl].sy, "%s/powfs%d_dtf%d_sy", dirsetup, ipowfs, iwvl);
			}
		}/*iwvl */
	}/*ipowfs */
	dfree(wvls);
}
/**
   Read in the WFS grid and amplitude map and compute the amplitude weighted subaperture centers.

   @param[in,out] powfs Array of npowfs WFS types. The loc, amp, saloc, and sacent fields are filled.
   @param[in] parms Simulation parameters.
 */
static void read_powfs_locamp(powfs_s* powfs, const parms_s* parms){
	const int npowfs=parms->maos.npowfs;
	for(int ipowfs=0; ipowfs<npowfs; ipowfs++){
		powfs[ipowfs].loc=locread("%s", parms->maos.fnwfsloc[ipowfs]);
		powfs[ipowfs].amp=dread("%s", parms->maos.fnwfsamp[ipowfs]);
		powfs[ipowfs].saloc=locread("%s", parms->maos.fnsaloc[ipowfs]);
		if(!powfs[ipowfs].loc||!powfs[ipowfs].amp||!powfs[ipowfs].saloc){
			error("WFS type %d: maos.fnwfsloc=%s, maos.fnwfsamp=%s, or maos.fnsaloc=%s cannot be read. "
				"Run skyc in the folder where maos saved maos.conf and the files for sky coverage.\n",
				ipowfs, parms->maos.fnwfsloc[ipowfs], parms->maos.fnwfsamp[ipowfs], parms->maos.fnsaloc[ipowfs]);
		}
		powfs[ipowfs].saloc->dx=parms->maos.dxsa[ipowfs];
		powfs[ipowfs].saloc->dy=parms->maos.dxsa[ipowfs];
		const loc_t* loc=powfs[ipowfs].loc;
		const dmat* amp=powfs[ipowfs].amp;
		const long nsa=parms->maos.nsa[ipowfs];
		const long ptspsa=loc->nloc/nsa;
		if(loc->nloc!=nsa*ptspsa){
			error("loc %ld does not divide to %ld sa\n", loc->nloc, nsa);
		}
		powfs[ipowfs].sacent=dnew(nsa, 2);
		for(long isa=0; isa<nsa; isa++){
			const real* iamp=P(amp)+isa*ptspsa;
			const real* locx=loc->locx+isa*ptspsa;
			const real* locy=loc->locy+isa*ptspsa;
			real ampsum=0, locxamp=0, locyamp=0;
			for(long iloc=0; iloc<ptspsa; iloc++){
				ampsum+=iamp[iloc];
				locxamp+=iamp[iloc]*locx[iloc];
				locyamp+=iamp[iloc]*locy[iloc];
			}
			P(powfs[ipowfs].sacent, isa, 0)=locxamp/ampsum;
			P(powfs[ipowfs].sacent, isa, 1)=locyamp/ampsum;
		}
	}
}
/**
   Setup powfs_s struct.

   @param[in,out] powfs Array of npowfs WFS types, allocated by the caller, to be filled.
   @param[in] parms Simulation parameters.
*/
void setup_powfs(powfs_s* powfs, const parms_s* parms){
	for(int ipowfs=0; ipowfs<parms->maos.npowfs; ipowfs++){
		powfs[ipowfs].ipowfs=ipowfs;
		powfs[ipowfs].nxwvf=parms->maos.ncomp[ipowfs]/parms->maos.embfac[ipowfs];
		powfs[ipowfs].dxwvf=parms->maos.dxsa[ipowfs]/powfs[ipowfs].nxwvf;
	}
	setup_powfs_dtf(powfs, parms);
	read_powfs_locamp(powfs, parms);
}
/**
   Release memory held by the powfs_s array. The array itself is not freed.

   @param[in,out] powfs Array of npowfs WFS types.
   @param[in] parms Simulation parameters.
 */
void free_powfs(powfs_s* powfs, const parms_s* parms){
	const int npowfs=parms->maos.npowfs;
	for(int ipowfs=0; ipowfs<npowfs; ipowfs++){
		dtf_free(powfs[ipowfs].dtf);
		locfree(powfs[ipowfs].loc);
		locfree(powfs[ipowfs].saloc);
		dfree(powfs[ipowfs].amp);
		dfree(powfs[ipowfs].sacent);
	}
}
