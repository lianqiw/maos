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
#include "shwfs.h"
#include "mkg.h"
#include "libmisc.h"
#include "gensei.h"
#include "mtch.h"

/**
   Create the lower left corner of the subapertures of a Shack-Hartmann WFS on a
   square grid centered on the aperture. A subaperture is kept if it overlaps
   with the annular aperture enlarged by the misregistration. Subapertures with
   insufficient illumination are removed later with shwfs_sa_isolated() and the
   area threshold.

   @param[in] order Number of subapertures across the aperture.
   @param[in] dsa Subaperture size in meter.
   @param[in] din Inner diameter of the aperture (central obscuration) in meter.
   @param[in] misreg Maximum misregistration of the WFS (lenslet array) in meter.
   @param[in] misreg_aper Misregistration of the telescope aperture in meter.
   @return The subaperture grid with spacing dsa. Newly allocated; the caller frees it.
*/
loc_t* shwfs_saloc(int order, real dsa, real din, real misreg, real misreg_aper){
	/*Offset of the coordinate of the center most subaperture from the center. */
	real offsetx=((order&1)?-0.5:0);
	real offsety=((order&1)?-0.5:0);
	//make sure orderpad has the same evenness as order. orderpad is larger than order to handle misregistration.
	const int orderpad=order+(order>2?(1+misreg/dsa)*2:0);//2*MAX(fabs(offsetx), fabs(offsety)); //to avoid missing subapertures when there is saoffx/saoffy
	dbg("saloc: offsetx=%g, offsety=%g, order=%d, orderpad=%d\n", offsetx, offsety, order, orderpad);
	/*Keep a subaperture if it overlaps with the annular aperture, enlarged
	  by WFS and aperture misregistration (in unit of dsa). Subapertures
	  with insufficient illumination are removed later by saat.*/
	const real rmargin=(misreg+misreg_aper)/dsa;
	/*r2max: Maximum distance^2 from the center to keep a subaperture */
	const real r2max=pow(order*0.5+rmargin, 2);
	/*r2min: subapertures entirely within this distance^2 are obscured. */
	const real rin=din/dsa/2-rmargin;
	const real r2min=(dsa<din&&rin>0)?pow(rin, 2):-1;
	/*the lower left *grid* coordinate of the subaperture */
	loc_t* saloc=locnew(orderpad*orderpad, dsa, dsa);
	int count=0;
	/*Collect all the subapertures that are within the allowed radius*/
	for(int j=-orderpad/2; j<=(orderpad-1)/2; j++){
		for(int i=-orderpad/2; i<=(orderpad-1)/2; i++){
			//Normalized coordinate in uniq of sa size
			real xc=((real)i+offsetx);
			real yc=((real)j+offsety);
			//Minimum distance^2 from the center to the subaperture
			const real dxmin=xc>0?xc:(xc+1<0?-(xc+1):0);
			const real dymin=yc>0?yc:(yc+1<0?-(yc+1):0);
			const real rmin2=dxmin*dxmin+dymin*dymin;
			//Maximum distance^2 from the center to the subaperture (farthest corner)
			const real dxmax=MAX(fabs(xc), fabs(xc+1));
			const real dymax=MAX(fabs(yc), fabs(yc+1));
			const real rmax2=dxmax*dxmax+dymax*dymax;
			//Keep it if it is partially inside the outer edge and not entirely inside the inner obscuration.
			if(rmin2<r2max && rmax2>r2min){
				saloc->locx[count]=xc*dsa;
				saloc->locy[count]=yc*dsa;
				count++;
			}
		}
	}
	locresize(saloc, count);//also moves locy. Do not set nloc directly.
	return saloc;
}
/**
   Create the points in each subaperture. The number of points along each side
   of a subaperture is made even (for FFT) and the sampling is adjusted so that
   it divides dsa. The points are offset by half of the sampling from the lower
   left corner so that they are inside the subaperture.

   @param[in] saloc Lower left corner of each subaperture.
   @param[in] dsa Subaperture size in meter.
   @param[in] dx Requested sampling of the points in meter.
   @return The points. Its nxsa and dx are the number of points along each side and the adjusted sampling. Newly allocated; the caller frees it.
*/
pts_t* shwfs_pts(const loc_t* saloc, real dsa, real dx){
	/*Number of OPD pixels in 1 direction in each
	  subaperture. Make it even to do fft.*/
	const int nxsa=2*(int)round(0.5*dsa/dx);
	const real dx2=dsa/nxsa;/*adjust dx. */
	const real dxoffset=dx2*0.5;//Always keep points inside subaperture for simulation.
	if(fabs(dx-dx2)>dx2*0.01){
		info("Adjusting dx from %g to %g\n", dx, dx2);
	}
	if(fabs(dsa-nxsa*dx2)>dx2*0.01){
		warning("nx=%d,dsa=%f,dx=%f not agree\n", nxsa, dsa, dx2);
	}
	dbg("There are %dx%d points in each subaperture of %gm.\n", nxsa, nxsa, dsa);
	pts_t* pts=ptsnew(saloc->nloc, dsa, dsa, nxsa, nxsa, dx2, dx2);
	for(int isa=0; isa<saloc->nloc; isa++){
		pts->origx[isa]=saloc->locx[isa]+dxoffset;
		pts->origy[isa]=saloc->locy[isa]+dxoffset;
	}
	return pts;
}
/**
   Create the amplitude map of a subaperture that simulates the lenslet fill
   factor: the points along the edge are turned off, and the outermost points
   that are kept are partially transmitting, so that the sum is
   nxsa*nxsa*safill2d.

   @param[in] nxsa Number of points along each side of the subaperture.
   @param[in] safill2d Fill factor of the lenslet in 2-d, between 0 and 1.
   @return nxsa*nxsa amplitude map. Newly allocated; the caller frees it.
*/
dmat* shwfs_safill(int nxsa, real safill2d){
	int nedge=1;
	while((nxsa-2*nedge)*(nxsa-2*nedge)>nxsa*nxsa*safill2d){
		nedge++;
	}
	dmat* ampi=dnew(nxsa, nxsa);
	real alpha=(nxsa*nxsa*safill2d-(nxsa-2*nedge)*(nxsa-2*nedge))
		/((nxsa-2*(nedge-1))*(nxsa-2*(nedge-1))-(nxsa-2*nedge)*(nxsa-2*nedge));
	for(int iy=nedge-1; iy<nxsa-nedge+1; iy++){
		for(int ix=nedge-1; ix<nxsa-nedge+1; ix++){
			P(ampi, ix, iy)=1;
			if(ix==nedge-1||ix==nxsa-nedge||iy==nedge-1||iy==nxsa-nedge){
				P(ampi, ix, iy)=alpha;
			}
		}
	}
	return ampi;
}
/**
   Convert amplitude map of subapertures to normalized subaperture area.

   @param[in] amp Amplitude map of all subapertures, ordered by subaperture.
   @param[in] npsa Number of points per subaperture.
   @return Subaperture area normalized by the full subaperture area. Newly allocated; the caller frees it.
*/
dmat* shwfs_saa(const dmat* amp, long npsa){
	real areanormfactor=1./(real)npsa;
	long nsa=NX(amp)/npsa;
	dmat* saa=dnew(nsa, 1);
	for(int isa=0; isa<nsa; isa++){
		const real* ampi=P(amp)+isa*npsa;
		real area=0;
		for(int iamp=0; iamp<npsa; iamp++){
			area+=ampi[iamp]*ampi[iamp];
		}
		P(saa, isa)=area*areanormfactor;
	}
	return saa;
}
/**
   Compute saa[isa]=max(P(P(saa, iwfs), isa)) over iwfs.

   @param[in] saa Subaperture area (or any value) of each WFS.
   @param[in] alpha 1 to compute the maximum. -1 to compute the minimum.
   @return The element wise maximum (or minimum). Newly allocated (or a reference to saa[0] if saa has a single element); the caller frees it. NULL if saa is NULL.
*/
dmat* shwfs_saa_max(const dcell* saa, real alpha){
	if(!saa) return NULL;
	if(PN(saa)==1) return dref(P(saa,0));
	long nsa=P(saa, 0)->nx;
	dmat *saamax=dnew(nsa, 1);dset(saamax, -INFINITY);
	for(long iwfs=0; iwfs<NX(saa); iwfs++){
		for(long isa=0; isa<nsa; isa++){
			if(P(saamax, isa)<P(P(saa, iwfs), isa)*alpha){
				P(saamax, isa)=P(P(saa, iwfs), isa)*alpha;
			}
		}
	}
	dscale(saamax, 1./alpha);
	return saamax;
}
/**
   Turn off isolated subapertures: a subaperture with area above the threshold
   is turned off (its area set to 0) if at most two of its eight neighbors are
   above the threshold. Repeated until nothing changes. Nothing is done if there
   are 4 or fewer subapertures.

   @param[in] pts The subapertures. Its map is created and freed.
   @param[in,out] saa Normalized area of each subaperture.
   @param[in] saat Threshold of the normalized area.
*/
void shwfs_sa_isolated(pts_t* pts, dmat* saa, real saat){
	if(pts->nsa<=4) return;
	loc_t* ptsloc=LOC(pts);
	loc_create_map(ptsloc);
	real dx1=1./ptsloc->dx;
	real dy1=1./ptsloc->dy;
	int changed=0;
	const real thresarea2=0.1;//secondary threshold to enable being surrounded subaperturs.
	do{//validata subapertures that have enough neighbors. Disable isolated subapertures
		changed=0;
		for(long isa=0; isa<ptsloc->nloc; isa++){
			long ix=round((ptsloc->locx[isa]-ptsloc->map->ox)*dx1);
			long iy=round((ptsloc->locy[isa]-ptsloc->map->oy)*dy1);
			int nedge=0;
			int ncorner=0;
			int nself=0;
			if(P(saa, isa)>=saat){
				nself=1;
			}
			for(int jx=-1; jx<2; jx++){
				for(int jy=-1; jy<2; jy++){
					if(jx==0&&jy==0){
						continue;
					}
					long jsa=loc_map_get(ptsloc->map, ix+jx, iy+jy);
					if(jsa>0&&P(saa, jsa-1)>=saat){
						if(abs(jx+jy)==1){//edge
							nedge++;
						} else{//corner
							ncorner++;
						}
					}
				}
			}
			if(nself){//disable isolated valid subaperture
				if(ncorner+nedge<=2){
					P(saa, isa)=0;
					changed++;
				}
			} else if(0){//enable isolated in-valid subaperture
				if(nedge+ncorner>=6&&P(saa, isa)>=thresarea2){
					P(saa, isa)=1;
					changed++;
				}
			}
		}
	} while(changed);
	loc_free_map(ptsloc);
}
/**
   Remove the subapertures whose area, the maximum over the WFS, is below a
   threshold, after turning off isolated subapertures (shwfs_sa_isolated()).
   The remaining subapertures keep their order.

   @param[in,out] pts The subapertures.
   @param[in,out] saloc Lower left corner of each subaperture.
   @param[in,out] loc The points of all subapertures (pts2loc()).
   @param[in,out] amp The amplitude on loc of each WFS.
   @param[in,out] saa Normalized area of each subaperture of each WFS (same dimension as amp).
   @param[in,out] loc_tel The points of each WFS mapped onto the pupil (same order as loc). May be NULL or have NULL entries.
   @param[in] saat Threshold of the normalized area.
   @return The number of remaining subapertures. It is an error if none remains.
*/
long shwfs_sa_reduce(pts_t *pts, loc_t *saloc, loc_t *loc, dcell *amp, dcell *saa, loccell *loc_tel, real saat){
	dmat *saamax=shwfs_saa_max(saa, 1);//maximum area of all wfs. modified below.
	if(dmax(saamax)>1.01){
		warning("The sa area maxes to %g, which should be leq 1 (misregistration can cause this).\n", dmax(saamax));
	}
	if(PN(saa)==1){//shwfs_saa_max() returns a reference
		dmat *tmp=ddup(saamax); dfree(saamax); saamax=tmp;
	}
	shwfs_sa_isolated(pts, saamax, saat);
	const long npsa=pts->nxsa*pts->nysa;
	const long nsa=saloc->nloc;
	long count=0;
#define MOVE(p, n) memmove((p)+(n)*count, (p)+(n)*isa, sizeof(*(p))*(n))
	for(long isa=0; isa<nsa; isa++){
		if(P(saamax, isa)<saat) continue;
		if(count!=isa){
			MOVE(pts->origx, 1); MOVE(pts->origy, 1);
			MOVE(saloc->locx, 1); MOVE(saloc->locy, 1);
			MOVE(loc->locx, npsa); MOVE(loc->locy, npsa);
			for(long jwfs=0; jwfs<NX(saa); jwfs++){
				MOVE(P(P(amp, jwfs)), npsa);
				MOVE(P(P(saa, jwfs)), 1);
				if(loc_tel&&P(loc_tel, jwfs)){
					MOVE(P(loc_tel, jwfs)->locx, npsa); MOVE(P(loc_tel, jwfs)->locy, npsa);
				}
			}
		}
		count++;
	}
#undef MOVE
	dfree(saamax);
	if(count==0){
		error("there are no subapertures above threshold.\n");
	}
	ptsresize(pts, count);
	locresize(saloc, count);
	locresize(loc, count*npsa);
	for(long jwfs=0; jwfs<NX(saa); jwfs++){
		dresize(P(amp, jwfs), count*npsa, 1);
		dresize(P(saa, jwfs), count, 1);
		if(loc_tel&&P(loc_tel, jwfs)){
			locresize(P(loc_tel, jwfs), count*npsa);
		}
	}
	return count;
}
/**
   Create the geometric gradient operator (average gradient over each
   subaperture) from OPD on loc to the gradients of the subapertures for each WFS.

   @param[in] loc The points of all subapertures (pts2loc()).
   @param[in] amp The amplitude on loc for each WFS.
   @param[in] saloc Lower left corner of each subaperture.
   @param[in] saa Normalized subaperture area for each WFS.
   @param[in] saat Subapertures with saa below saat have no gradient.
   @return The operator for each WFS, which gives x gradients of all subapertures followed by y. Newly allocated; the caller frees it.
*/
dspcell* shwfs_mkg(const loc_t* loc, const dcell* amp, const loc_t* saloc, const dcell* saa, real saat){
	dspcell* GS0=dspcellnew(NX(amp), 1);
OMP_FOR(NX(amp))
	for(int jwfs=0; jwfs<(int)NX(amp); jwfs++){
		P(GS0, jwfs)=mkg(loc, loc, P(amp, jwfs), saloc, PR(saa, jwfs), saat, 1, 0, 0, 1);
	}
	return GS0;
}
/**
   Create the inverse of the piston, tip, and tilt mode covariance of each
   subaperture for each WFS, used by shwfs_grad_geom() to compute the zernike tilt
   (best fit tip/tilt) gradients.

   @param[in] pts The subapertures.
   @param[in] amp The amplitude of the points in pts for each WFS.
   @return The 3x3 inverse covariance of each subaperture for each WFS. Newly allocated; the caller frees it.
*/
dccell* shwfs_saimcc(const pts_t* pts, const dcell* amp){
	dccell* saimcc=(dccell*)cellnew(PN(amp), 1);
	for(int imcc=0; imcc<PN(amp); imcc++){
		dcell* mcc=pts_mcc_ptt(pts, P(P(amp, imcc)));
		P(saimcc, imcc)=dcellinvspd_each(mcc);
		dcellfree(mcc);
	}
	return saimcc;
}
/**
   Compute the geometric gradients of a Shack-Hartmann WFS from the OPD and add
   them to grad: the zernike tilt (best fit) if imcc is set, otherwise the
   average gradient with GS0.

   @param[in,out] grad Gradients, x of all subapertures followed by y. Allocated if NULL.
   @param[in] pts The subapertures.
   @param[in] opd OPD on the points of pts (pts2loc()).
   @param[in] amp Amplitude on the points of pts. Used with imcc.
   @param[in] GS0 Average gradient operator from shwfs_mkg(). Used if imcc is NULL.
   @param[in] imcc Inverse mode covariance of each subaperture from shwfs_saimcc(), or NULL.
*/
void shwfs_grad_geom(dmat** grad, const pts_t* pts, const dmat* opd, const dmat* amp, const dsp* GS0, const dcell* imcc){
	if(imcc){
		pts_ztilt(grad, pts, imcc, P(amp), P(opd));
	} else{
		dspmm(grad, GS0, opd, "nn", 1);
	}
}
/**
   Compute the polar angle and distance of the center of each subaperture from
   a point, such as the laser launch location for the elongation of the
   laser guide star or the radial direction of radial pixels.

   @param[out] srot The polar angle (radian) of each subaperture. Allocated if NULL.
   @param[out] srsa The distance (m) of each subaperture. Allocated if NULL.
   @param[in] saloc Lower left corner of each subaperture.
   @param[in] dsa Subaperture size (m).
   @param[in] ox The point (m) along x.
   @param[in] oy The point (m) along y.
*/
void shwfs_srot(dmat **srot, dmat **srsa, const loc_t *saloc, real dsa, real ox, real oy){
	const long nsa=saloc->nloc;
	dinit(srot, nsa, 1);
	dinit(srsa, nsa, 1);
	/*the point relative to the corner of the subapertures*/
	const real ox2=ox-dsa*0.5;
	const real oy2=oy-dsa*0.5;
	for(long isa=0; isa<nsa; isa++){
		real ddx=(saloc->locx[isa]-ox2);
		real ddy=(saloc->locy[isa]-oy2);
		P(*srot, isa)=atan2(ddy, ddx);
		P(*srsa, isa)=sqrt(pow(ddx, 2)+pow(ddy, 2));
	}
}
/**
   Select the subapertures at regular distances from a point (such as the laser
   launch location) closest to the direction from the point to the center, for
   example to print the NEA of the elongated spots.

   @param[in] srot The polar angle of each subaperture from the point (shwfs_srot()).
   @param[in] srsa The distance of each subaperture from the point (shwfs_srot()).
   @param[in] saa Normalized area of each subaperture.
   @param[in] saamin Only subapertures with saa above saamin are selected.
   @param[in] dprint Spacing (m) of the distances.
   @param[in] ox The point (m) along x. Within a subaperture of the center, the direction is +x.
   @param[in] oy The point (m) along y.
   @param[in] dsa Subaperture size (m).
   @return The subaperture at each distance (index into saloc), -1 if none. Newly allocated; the caller frees it.
*/
lmat *shwfs_sprint(const dmat *srot, const dmat *srsa, const dmat *saa, real saamin, real dprint, real ox, real oy, real dsa){
	const long nsa=PN(srsa);
	const long pnsa=(long)ceil(dmax(srsa)/dprint)+1;
	lmat *sprint=lnew(pnsa, 1);
	lset(sprint, -1);
	real prot[pnsa];
	for(long ind=0; ind<pnsa; ind++){
		prot[ind]=INFINITY;
	}
	real desrot=0;//polar angle of the direction to the center
	if(fabs(ox)>=dsa||fabs(oy)>=dsa){
		desrot=atan2(0-oy, 0-ox);//not -oy: atan2(-0., -1) is -pi
	}
	for(long isa=0; isa<nsa; isa++){
		long ind=(long)round(P(srsa, isa)/dprint);
		real irot=fabs(P(srot, isa)-desrot);
		if(irot<prot[ind]&&P(saa, isa)>saamin){
			prot[ind]=irot;
			P(sprint, ind)=isa;
		}
	}
	return sprint;
}
/**
   Determine the size of the OTF (PSF) of a subaperture: at least the embedded
   wavefront, and large enough for the PSF, sampled at the shortest wavelength,
   to cover the detector field of view. Rounded up to an FFT friendly size.

   @param[in] nxsa Number of points across the wavefront of a subaperture.
   @param[in] dsa Subaperture size (m).
   @param[in] embfac Embedding factor of the wavefront.
   @param[in] wvlmin Shortest wavelength (m).
   @param[in] fov Field of view (radian) of the detector.
   @return The size of the OTF along each dimension.
*/
long shwfs_notf(long nxsa, real dsa, int embfac, real wvlmin, real fov){
	const real dtheta=wvlmin/(dsa*embfac);/*PSF sampling. */
	return nextfftsize((long)MAX(nxsa*embfac, ceil(fov/dtheta)));
}
/**
   Offset (pixel) of the image of each subaperture caused by a rotation of the
   detector with respect to the lenslet array around the center.

   @param[out] pixoffx Offset along x (0 for radial pixels) of each subaperture. Allocated if NULL.
   @param[out] pixoffy Offset along y (or the magnitude for radial pixels) of each subaperture. Allocated if NULL.
   @param[in] saloc Lower left corner of each subaperture.
   @param[in] dsa Subaperture size (m).
   @param[in] angle The rotation (radian, counter clockwise).
   @param[in] pixtheta Pixel size (radian).
   @param[in] radpix Radial pixels.
*/
void shwfs_pixoff_rot(dmat **pixoffx, dmat **pixoffy, const loc_t *saloc, real dsa, real angle, real pixtheta, int radpix){
	const long nsa=saloc->nloc;
	dinit(pixoffx, nsa, 1);
	dinit(pixoffy, nsa, 1);
	const real dsah=dsa*0.5;
	const real ctm1=-2*pow(sin(angle*0.5), 2);//cos(angle)-1 without cancellation for small angles
	const real st=sin(angle);
	for(long isa=0; isa<nsa; isa++){
		real ox=saloc->locx[isa]+dsah;
		real oy=saloc->locy[isa]+dsah;
		real dx=ox*ctm1-oy*st;
		real dy=ox*st+oy*ctm1;
		if(radpix){//radial coordinate.
			dy=sqrt(dx*dx+dy*dy);
			dx=0;
		}
		P(*pixoffx, isa)=dx/pixtheta;
		P(*pixoffy, isa)=dy/pixtheta;
	}
}
/**
   Offset (pixel) of the image of each subaperture caused by a global shift of
   the detector with respect to the lenslet array, in the pixel coordinate of
   each subaperture.

   @param[out] pixoffx Offset along x (or radial) of each subaperture. Allocated if NULL.
   @param[out] pixoffy Offset along y (or azimuthal) of each subaperture. Allocated if NULL.
   @param[in] nsa Number of subapertures.
   @param[in] gx The shift (pixel) along x.
   @param[in] gy The shift (pixel) along y.
   @param[in] srot Angle of the radial direction of each subaperture for radial pixels. NULL: x/y pixels.
*/
void shwfs_pixoff_shift(dmat **pixoffx, dmat **pixoffy, long nsa, real gx, real gy, const dmat *srot){
	dinit(pixoffx, nsa, 1);
	dinit(pixoffy, nsa, 1);
	for(long isa=0; isa<nsa; isa++){
		real gxi=gx;
		real gyi=gy;
		if(srot){
			real ct=cos(P(srot, isa));
			real st=sin(P(srot, isa));
			gxi=gx*ct+gy*st;//XY->RA: CW
			gyi=-gx*st+gy*ct;
		}
		P(*pixoffx, isa)=gxi;
		P(*pixoffy, isa)=gyi;
	}
}
/**
   Create the mask (weighting) for the CoG of each subaperture image: the
   image normalized by thres and clipped to [0, 1]. A measured (averaged) image
   has negative pixels from noise after background removal, which must not get
   a negative weight.

   @param[in] i0 Subaperture images (nsa x nwfs).
   @param[in] thres The image value above which the weight is 1.
   @return The mask with the same dimensions as i0. Newly allocated; the caller frees it.
*/
dcell* shwfs_cog_mask(const dcell* i0, real thres){
	dcell* cogmask=dcellnew_same(NX(i0), NY(i0), NX(i0, 0), NY(i0,0));
	for(int icol=0; icol<NY(i0); icol++){
		for(int isa=0; isa<NX(i0); isa++){
			const dmat *i0i=P(i0, isa, icol);
			dmat *cogmaski=P(cogmask, isa, icol);
			for(int i=0; i<PN(i0i); i++){
				real ratio=P(i0i, i)/thres;
				if(ratio>1.) ratio=1.;
				else if(ratio<0.) ratio=0.;
				P(cogmaski, i)=ratio;
			}
		}
	}
	return cogmask;
}
/**
   Compute the noise equivalent angle (NEA) of the CoG of each subaperture of
   a WFS with a Monte Carlo simulation of the noise with shwfs_cog_nea_sa().

   @param[in] i0 Subaperture images of the WFS (nsa).
   @param[in] cogmask Mask for the CoG of each subaperture (nsa). May be NULL.
   @param[in] det The detector: background, read out noise, pixel size, and the
   rotation (srot) of the NEA of each subaperture for radial pixels.
   @param[in] icol The column of the background images and srot of det for this WFS.
   @param[in] nsa Number of subapertures.
   @param[in] cogthres Threshold of the CoG (see dcog()).
   @param[in] cogoff Offset subtracted in the CoG (see dcog()).
   @param[in] ntry Number of Monte Carlo trials.
   @param[in,out] rstat Random number generator.
   @return nsa x 3 matrix with the xx, yy, and xy NEA (radian^2) of each subaperture. Newly allocated; the caller frees it.
*/
dmat* shwfs_cog_nea(dmat** i0, dmat** cogmask, const shwfs_det_t *det, int icol, long nsa,
	real cogthres, real cogoff, int ntry, rand_t* rstat){
	dmat *const *bkgrnd2=det->bkgrnd2?PCOLR(det->bkgrnd2, icol):NULL;
	dmat *const *bkgrnd2c=det->bkgrnd2c?PCOLR(det->bkgrnd2c, icol):NULL;
	const real *srot=det->srot?P(PR(det->srot, icol, 0)):NULL;
	const real pixthetax=det->pixthetax;
	const real pixthetay=det->pixthetay;
	dmat* psanea=dnew(nsa, 3);
	dmat* nea=dnew(2, 2);
	for(long isa=0; isa<nsa; isa++){
		dmat* bkgrnd2i=bkgrnd2?bkgrnd2[isa]:NULL;
		dmat* bkgrnd2ic=bkgrnd2c?bkgrnd2c[isa]:NULL;
		dzero(nea);
		shwfs_cog_nea_sa(P(nea), i0[isa], cogmask?cogmask[isa]:NULL, cogthres, cogoff, ntry, rstat, det->bkgrnd, det->bkgrndc, bkgrnd2i, bkgrnd2ic, det->rne);
		P(nea, 0)=P(nea, 0)*pixthetax*pixthetax;
		P(nea, 3)=P(nea, 3)*pixthetay*pixthetay;
		P(nea, 1)=P(nea, 1)*pixthetax*pixthetay;
		P(nea, 2)=P(nea, 1);

		if(srot){
			dmat* nea2=0;
			drotcov(&nea2, nea, srot[isa]);
			dfree(nea); nea=nea2; nea2=0;
		}
		P(psanea, isa, 0)=P(nea, 0);//xx
		P(psanea, isa, 1)=P(nea, 3);//yy
		P(psanea, isa, 2)=P(nea, 1);//xy
	}
	dfree(nea);
	return psanea;
}
/**
   Add the CoG of the subaperture images of a WFS to its gradient offset, so
   that the CoG of these images gives zero gradient.

   @param[in,out] gradoff Gradient offset, x of all subapertures followed by y.
   @param[in] i0 Subaperture images of the WFS (nsa).
   @param[in] cogmask Mask for the CoG of each subaperture (nsa). May be NULL.
   @param[in] nsa Number of subapertures.
   @param[in] cogthres Threshold of the CoG (see dcog()).
   @param[in] cogoff Offset subtracted in the CoG (see dcog()).
   @param[in] det The detector (pixel size).
*/
void shwfs_cog_gradoff(dmat* gradoff, dmat** i0, dmat** cogmask, long nsa, real cogthres, real cogoff, const shwfs_det_t *det){
	const real pixthetax=det->pixthetax;
	const real pixthetay=det->pixthetay;
	for(long isa=0; isa<nsa; isa++){
		real grad[2];
		dcog(grad, i0[isa], 0, 0, cogthres, cogoff, 0, cogmask?cogmask[isa]:NULL);
		P(gradoff, isa)+=grad[0]*pixthetax;
		P(gradoff, isa+nsa)+=grad[1]*pixthetay;
	}
}
/**
   Compute the expected sum of the pixels included in the CoG of each
   subaperture image of a WFS with the residual background, to be used as the
   denominator of the CoG (shwfs_grad_cfg_t.cogsum) so that the threshold or the
   mask does not change the gain.

   @param[out] cogsum The sum of each subaperture (nsa).
   @param[in] i0 Subaperture images of the WFS (nsa).
   @param[in] cogmask Mask for the CoG of each subaperture (nsa). May be NULL, otherwise cogthres is not used.
   @param[in] det The detector (background levels and images).
   @param[in] icol The column of the background images of det for this WFS.
   @param[in] nsa Number of subapertures.
   @param[in] cogthres Threshold of the CoG (see dcog()).
   @param[in] cogoff Offset subtracted in the CoG (see dcog()).
*/
void shwfs_cog_sum(real *cogsum, dmat **i0, dmat **cogmask, const shwfs_det_t *det, int icol, long nsa,
	real cogthres, real cogoff){
	dmat *const *bkgrnd2=det->bkgrnd2?PCOLR(det->bkgrnd2, icol):NULL;
	dmat *const *bkgrnd2c=det->bkgrnd2c?PCOLR(det->bkgrnd2c, icol):NULL;
	dmat *im=NULL;
	for(long isa=0; isa<nsa; isa++){
		dcp(&im, i0[isa]);
		dadds(im, det->bkgrnd-det->bkgrndc);
		if(bkgrnd2) dadd(&im, 1, bkgrnd2[isa], 1);
		if(bkgrnd2c) dadd(&im, 1, bkgrnd2c[isa], -1);
		real gtmp[2];
		cogsum[isa]=dcog(gtmp, im, 0, 0, cogmask?0:cogthres, cogoff, 0, cogmask?cogmask[isa]:NULL);
	}
	dfree(im);
}
/**
   Check the input of shwfs_grad().
*/
static void shwfs_grad_check(const dcell *ints, const shwfs_grad_cfg_t *cfg){
	if(!cfg||!cfg->saa||!cfg->det||!(cfg->det->pixthetax>0)||!(cfg->det->pixthetay>0)){
		error("saa and det (with pixthetax and pixthetay) of cfg are required.\n");
	}
	const shwfs_model_t model0={0};
	const shwfs_model_t *model=cfg->model?cfg->model:&model0;
	const long nsa=PN(cfg->saa);
#define CHECK_COL(A) if((A)&&(NX(A)!=nsa||(NY(A)>1&&cfg->icol>=NY(A)))){\
		error(#A " is %ldx%ld, but there are %ld subapertures and icol=%d.\n", NX(A), NY(A), nsa, cfg->icol);}
	if(!ints) error("ints is required.\n");
	CHECK_COL(ints);
	CHECK_COL(model->mtche);
	CHECK_COL(model->i0sum);
	CHECK_COL(model->cogmask);
	CHECK_COL(model->cogsum);
	CHECK_COL(model->i0);
#undef CHECK_COL
	if(cfg->det->srot&&PN(PR(cfg->det->srot, cfg->icol, 0))!=nsa){
		error("srot has %ld elements, but there are %ld subapertures.\n", PN(PR(cfg->det->srot, cfg->icol, 0)), nsa);
	}
	switch(cfg->type){
	case PTYPE_MF:
		if(!model->mtche){
			error("mtche is required for the matched filter.\n");
		}
		if(NX(P(model->mtche, 0))!=3){
			error("mtche has %ld rows, expect 3 (see mtch()).\n", NX(P(model->mtche, 0)));
		}
		if(cfg->sigmatch==SIGMATCH_GLOBAL&&!model->i0sumsum){
			error("i0sumsum is required for the matched filter with sigmatch=2.\n");
		}
		break;
	case PTYPE_COG:
		if(cfg->sigmatch==SIGMATCH_NONE&&!model->i0sum&&!model->cogsum&&!(cfg->siglev>0)){
			error("i0sum, cogsum, or siglev is required for CoG with sigmatch=0.\n");
		}
		break;
	case PTYPE_CORR:
		if(!model->i0){
			error("i0 is required for correlation.\n");
		}
		break;
	default:
		error("Invalid type=%d.\n", cfg->type);
	}
	if(cfg->sigmatch<0||cfg->sigmatch>2){
		error("Invalid sigmatch=%d.\n", cfg->sigmatch);
	}
}
/**
   The algorithm and the model arrays of shwfs_grad() for one column, prepared
   to compute the gradients of each subaperture with shwfs_grad_sa().
*/
typedef struct{
	const shwfs_grad_cfg_t *cfg;
	const real *srot;      /**<Angle of the radial direction of each subaperture. NULL: x/y pixels.*/
	dmat *const *mtche;    /**<Matched filter of each subaperture.*/
	dmat *const *cogmask;  /**<CoG mask of each subaperture.*/
	dmat *const *i0;       /**<Model image of each subaperture.*/
	const real *i0sum;     /**<Sum of the model image (or of its pixels in CoG) of each subaperture.*/
	real cogthres;         /**<Threshold of CoG (0 with cogmask).*/
	int rb;                /**<The images contain a residual background (cfg->bkgrnd), removed for the matched filter.*/
	real bres;             /**<Residual of the global background (bkgrnd-bkgrndc).*/
	dmat *const *b2;       /**<Background image of each subaperture. May be NULL.*/
	dmat *const *b2c;      /**<Background image removed by calibration of each subaperture. May be NULL.*/
	real i1sum;            /**<sigmatch=2: total intensity of the images of all the subapertures (without the residual background).*/
	real sigtot;           /**<Expected total signal level of a fully illuminated subaperture.*/
}shwfs_grad_prep_t;
/**
   Prepare the model arrays of shwfs_grad() (which checks cfg).

   @param[out] g The prepared data.
   @param[in] cfg The algorithm and the model.
*/
static void shwfs_grad_prep(shwfs_grad_prep_t *g, const shwfs_grad_cfg_t *cfg){
	const int type=cfg->type;
	const int icol=cfg->icol;
	const shwfs_model_t model0={0};
	const shwfs_model_t *model=cfg->model?cfg->model:&model0;
	const dmat *i0sumc=(type==PTYPE_COG&&model->cogsum)?model->cogsum:model->i0sum;
	memset(g, 0, sizeof(*g));
	g->cfg=cfg;
	g->srot=cfg->det->srot?P(PR(cfg->det->srot, icol, 0)):NULL;
	g->mtche=model->mtche?PCOLR(model->mtche, icol):NULL;
	g->cogmask=(type==PTYPE_COG&&model->cogmask)?PCOLR(model->cogmask, icol):NULL;
	g->i0=model->i0?PCOLR(model->i0, icol):NULL;
	g->i0sum=i0sumc?PCOLR(i0sumc, icol):NULL;
	g->cogthres=g->cogmask?0:cfg->cogthres;
	g->sigtot=NAN;
	if(cfg->bkgrnd&&type==PTYPE_MF){
		const shwfs_det_t *det=cfg->det;
		g->bres=det->bkgrnd-det->bkgrndc;
		g->b2=det->bkgrnd2?PCOLR(det->bkgrnd2, icol):NULL;
		g->b2c=det->bkgrnd2c?PCOLR(det->bkgrnd2c, icol):NULL;
		g->rb=(g->bres||g->b2||g->b2c);
	}
}
/**
   The response of the three rows of the matched filter to the residual
   background of a subaperture, which is removed from the result of the filter
   applied to the image (see mtch()).

   @param[out] off The response (gradient x, y, and the relative intensity).
   @param[in] g The prepared data.
   @param[in] mtche The matched filter of the subaperture.
   @param[in] isa The subaperture.
*/
static void shwfs_grad_rb(real off[3], const shwfs_grad_prep_t *g, const dmat *mtche, long isa){
	const long npix=NY(mtche);
	for(int k=0; k<3; k++){
		real sum=0, sum2=0;
		for(long ip=0; ip<npix; ip++){
			sum+=P(mtche, k, ip);
			if(g->b2) sum2+=P(mtche, k, ip)*P(g->b2[isa], ip);
			if(g->b2c) sum2-=P(mtche, k, ip)*P(g->b2c[isa], ip);
		}
		off[k]=g->bres*sum+sum2;
	}
}
/**
   Set the total intensity of the images of all the subapertures, which
   sigmatch=2 uses, and the expected signal level of a fully illuminated
   subaperture.

   @param[in,out] g The prepared data.
   @param[in] ints The image of each subaperture of the column (nsa). Not used unless sigmatch=2.
*/
static void shwfs_grad_prep_sum(shwfs_grad_prep_t *g, dmat *const *ints){
	const shwfs_grad_cfg_t *cfg=g->cfg;
	const long nsa=PN(cfg->saa);
	real i1sum=0;
	if(cfg->sigmatch==SIGMATCH_GLOBAL){
		for(long isa=0; isa<nsa; isa++){
			if(cfg->type==PTYPE_COG){//only pixels included in CoG
				real gtmp[2];
				i1sum+=dcog(gtmp, ints[isa], 0, 0, g->cogthres, cfg->cogoff, 0, g->cogmask?g->cogmask[isa]:NULL);
			}else{
				i1sum+=dsum(ints[isa]);
			}
		}
		if(g->rb){//the model (i0sumsum) does not contain the residual background
			i1sum-=shwfs_det_bkgrnd_sum(cfg->det, nsa, PN(ints[0]), cfg->icol);
		}
	}
	g->i1sum=i1sum;
	//sigtot: expected total signal level for full subapertures
	switch(cfg->sigmatch){
	case 0:
		g->sigtot=cfg->siglev;
		break;
	case 2:
		g->sigtot=i1sum/dsum(cfg->saa);
		break;
	}
}
/**
   The gradient of a subaperture from its image (see shwfs_grad()).

   @param[out] geach The gradient (radian) along x and y.
   @param[in] g The prepared data.
   @param[in] ints The image of the subaperture.
   @param[in] isa The subaperture.
   @param[in,out] pcorr Work array of correlation.
*/
static void shwfs_grad_sa(real geach[2], const shwfs_grad_prep_t *g, const dmat *ints, long isa, dmat **pcorr){
	const shwfs_grad_cfg_t *cfg=g->cfg;
	const int type=cfg->type;
	const int icol=cfg->icol;
	const dmat *saa=cfg->saa;
	real gtmp[3]={0,0,1};
	switch(type){
	case PTYPE_MF:{//matched filter
		const dmat *mtche=g->mtche[isa];
		real off[3]={0,0,0};//response to the residual background, removed
		if(g->rb) shwfs_grad_rb(off, g, mtche, isa);
		real scale=1.;
		switch(cfg->sigmatch){
		case 0://no normalization
			break;
		case 1:{//match per subaperture by the intensity relative to i0 estimated by the third row (see mtch())
			real intensity=0;
			for(long ip=0; ip<PN(ints); ip++){
				intensity+=P(mtche, 2, ip)*P(ints, ip);
			}
			scale=1./(intensity-off[2]);
			//limit maximum scaling (randomly extremely low signal level)
			if(scale<=0||scale>10||!isfinite(scale)) scale=1;
		}
			break;
		case 2://match globally.
			scale=PR(cfg->model->i0sumsum, icol)/g->i1sum;
			break;
		}
		dmulvec(gtmp, mtche, P(ints), scale);
		if(g->rb){
			gtmp[0]-=off[0]*scale;
			gtmp[1]-=off[1]*scale;
		}
	}
		break;
	case PTYPE_COG:{//CoG
		real sumi=0;
		switch(cfg->sigmatch){
		case 0://normalization use model intensity (linear model)
			if(g->i0sum){
				sumi=g->i0sum[isa];
			} else{
				sumi=g->sigtot*P(saa, isa);
			}
			break;
		case 1://normalization use current intensity (usual method, non-linear)
			break;
		case 2://normalized use scaled current intensity (non-linear)
			sumi=g->sigtot*P(saa, isa);
			break;
		}
		dcog(gtmp, ints, 0., 0., g->cogthres, cfg->cogoff, sumi, g->cogmask?g->cogmask[isa]:NULL);
		gtmp[0]*=cfg->det->pixthetax;
		gtmp[1]*=cfg->det->pixthetay;
	}
		break;
	case PTYPE_CORR:{//Correlation. Peak first.
		dcorr(pcorr, ints, g->i0[isa]);
		dparabolic_peak_3x3(gtmp, *pcorr);
		if((fabs(gtmp[0])+fabs(gtmp[1]))>NX(ints)){
			warning_once("subaperture %ld has incorrect gradient measurement\n", isa);
			gtmp[0]=0;
			gtmp[1]=0;
		}
		gtmp[0]*=cfg->det->pixthetax;
		gtmp[1]*=cfg->det->pixthetay;
	}
		break;
	}
	if(type!=PTYPE_MF&&g->srot){//Matched filter already contains the rotation.
		real theta=g->srot[isa];
		real cx=cos(theta);
		real sx=sin(theta);
		real tmp=gtmp[0]*cx-gtmp[1]*sx;
		gtmp[1]=gtmp[0]*sx+gtmp[1]*cx;
		gtmp[0]=tmp;
	}
	geach[0]=gtmp[0];
	geach[1]=gtmp[1];
}
/**
   Compute the gradients of a Shack-Hartmann WFS from the subaperture images.

   @param[in,out] pgrad The gradients (radian), x of all the subapertures then
   y. Allocated if NULL. The gradients of subapertures with saa<saat are not changed.
   @param[in] ints The image of each subaperture, nsa*ncol (see shwfs_grad_cfg_t).
   @param[in] cfg The algorithm and the model of the images.
*/
void shwfs_grad(dmat **pgrad, const dcell *ints_in, const shwfs_grad_cfg_t *cfg){
	shwfs_grad_check(ints_in, cfg);
	const dmat *saa=cfg->saa;
	const long nsa=PN(saa);
	dmat *const *ints=PCOLR(ints_in, cfg->icol);
	if(!*pgrad){
		*pgrad=dnew(nsa*2, 1);
	}else if(PN(*pgrad)!=nsa*2){
		error("pgrad has %ld elements, but there are %ld subapertures.\n", PN(*pgrad), nsa);
	}
	real *pgradx=P(*pgrad);
	real *pgrady=pgradx+nsa;
	shwfs_grad_prep_t g;
	shwfs_grad_prep(&g, cfg);
	shwfs_grad_prep_sum(&g, ints);
	dmat *corr=0;
	for(long isa=0; isa<nsa; isa++){
		if(P(saa, isa)<cfg->saat) continue; //do not compute gradients for vignetted subapertures
		real geach[2];
		shwfs_grad_sa(geach, &g, ints[isa], isa, &corr);
		pgradx[isa]=geach[0];
		pgrady[isa]=geach[1];
	}//for isa
	dfree(corr);
}
/**
   Data of the threads of shwfs_mkg_phy().
*/
typedef struct{
	const shwfs_mkg_phy_cfg_t *cfg;
	const lmat *pmod;      /**<The mode of each (mode, subaperture) pair.*/
	const lmat *psa;       /**<The subaperture of each pair.*/
	const dmat *amp;       /**<The amplitude (m) of the step of each mode.*/
	const shwfs_grad_prep_t *g;/**<The prepared gradient algorithm.*/
	dmat *res;             /**<The response (x, y) of each pair, 2*npair.*/
}shwfs_mkg_phy_t;
/**
   Gradients of the pairs of a thread partition with the +/- step of the mode.
*/
static void *shwfs_mkg_phy_do(thread_t *thread_data){
	shwfs_mkg_phy_t *data=(shwfs_mkg_phy_t *)thread_data->data;
	const shwfs_mkg_phy_cfg_t *cfg=data->cfg;
	const dsp *modes=cfg->modes;
	const pts_t *pts=cfg->ints->lenslet->pts;
	const long nsa=pts->nsa;
	const long npsa=pts->nxsa*pts->nxsa;
	const shwfs_det_t *det=cfg->ints->det;
	dmat *opd=ddup(cfg->ints->opd);//the subaperture of a pair is modified and restored
	dcell *ints=dcellnew(nsa, 1);
	dmat *img=dnew(det->pixpsax, det->pixpsay);
	shwfs_ints_work_t *work=shwfs_ints_work_new();
	shwfs_ints_cfg_t icfg=*cfg->ints;
	icfg.opd=opd;
	dmat *corr=NULL;
	for(long ipair=thread_data->start; ipair<thread_data->end; ipair++){
		const long imod=P(data->pmod, ipair);
		const long isa=P(data->psa, ipair);
		const real amp=P(data->amp, imod);
		const long i0=isa*npsa;
		real grad[2][2];
		for(int is=0; is<2; is++){
			const real alpha=is?-amp:amp;
			memcpy(P(opd)+i0, P(cfg->ints->opd)+i0, sizeof(real)*npsa);
			for(spint ip=modes->pp[imod]; ip<modes->pp[imod+1]; ip++){
				const spint ir=modes->pi[ip];
				if(ir>=i0&&ir<i0+npsa){
					P(opd, ir)+=alpha*modes->px[ip];
				}
			}
			dzero(img);
			P(ints, isa)=img;
			shwfs_ints(ints, NULL, NULL, &icfg, isa, isa+1, work);
			P(ints, isa)=NULL;
			shwfs_grad_sa(grad[is], data->g, img, isa, &corr);
		}
		memcpy(P(opd)+i0, P(cfg->ints->opd)+i0, sizeof(real)*npsa);
		P(data->res, 0, ipair)=(grad[0][0]-grad[1][0])/(2*amp);
		P(data->res, 1, ipair)=(grad[0][1]-grad[1][1])/(2*amp);
	}
	dfree(corr);
	shwfs_ints_work_free(work);
	dfree(img);
	dcellfree(ints);
	dfree(opd);
	return NULL;
}
/**
   Images of all the subapertures at the operating point for the total
   intensity used by sigmatch=2.
*/
typedef struct{
	const shwfs_ints_cfg_t *cfg;
	dcell *ints;
}shwfs_mkg_phy_ints_t;
static void *shwfs_mkg_phy_ints_do(thread_t *thread_data){
	shwfs_mkg_phy_ints_t *data=(shwfs_mkg_phy_ints_t *)thread_data->data;
	shwfs_ints_work_t *work=shwfs_ints_work_new();
	shwfs_ints(data->ints, NULL, NULL, data->cfg, thread_data->start, thread_data->end, work);
	shwfs_ints_work_free(work);
	return NULL;
}
/**
   Compare two long for qsort().
*/
static int shwfs_mkg_phy_cmp(const void *a, const void *b){
	const long ia=*(const long *)a, ib=*(const long *)b;
	return ia<ib?-1:(ia>ib?1:0);
}
/**
   The physical optics interaction matrix of modes, such as segment piston and
   tip/tilt, of a Shack-Hartmann WFS: the response of the gradients to each mode
   at the operating point, computed with the images of shwfs_ints() and the
   gradients of shwfs_grad() (the algorithm and the model as used in the
   simulation) by central difference of a +/- step of the mode. Only the
   subapertures that a mode changes are computed (with saa at least saat and the
   mode not constant over the illuminated points), so modes that are local, as
   segment modes, are cheap. The images do not include noise, the turbulence,
   nor etf2 interpolation beyond what cfg->ints sets. The result does not depend
   on the number of threads.

   @param[in] cfg The WFS, the operating point, the gradient algorithm, and the modes.
   @return The interaction matrix (radian per unit of the mode), 2nsa*nmod, x of all the subapertures then y.
*/
dsp *shwfs_mkg_phy(const shwfs_mkg_phy_cfg_t *cfg){
	if(!cfg||!cfg->ints||!cfg->grad||!cfg->modes||!(cfg->step>0)||!cfg->ints->lenslet||!cfg->ints->lenslet->pts
		||!cfg->ints->amp||!cfg->ints->opd||!cfg->ints->det||cfg->ints->det!=cfg->grad->det){
		error("ints (with lenslet, amp, opd, and det), grad (with the same det), modes, and step are required.\n");
		return NULL;
	}
	const shwfs_ints_cfg_t *icfg=cfg->ints;
	const dsp *modes=cfg->modes;
	const pts_t *pts=icfg->lenslet->pts;
	const long nsa=pts->nsa;
	const long npsa=pts->nxsa*pts->nxsa;
	const long nmod=NY(modes);
	const dmat *saa=cfg->grad->saa;
	if(NX(modes)!=nsa*npsa||PN(saa)!=nsa){
		error("modes has %ld rows and saa %ld elements, but there are %ld subapertures of %ld points.\n",
			NX(modes), PN(saa), nsa, npsa);
	}
	const real *amp=P(icfg->amp);
	//Number of illuminated points of each subaperture
	lmat *nillu=lnew(nsa, 1);
	for(long isa=0; isa<nsa; isa++){
		for(long ip=0; ip<npsa; ip++){
			if(amp[isa*npsa+ip]>0) P(nillu, isa)++;
		}
	}
	//The subapertures that each mode changes
	lmat *cnt=lnew(nsa, 1);
	dmat *vmin=dnew(nsa, 1);
	dmat *vmax=dnew(nsa, 1);
	lmat *touched=lnew(nsa, 1);
	lmat *pmod=lnew(nsa, 1);
	lmat *psa=lnew(nsa, 1);
	long npair=0;
	dmat *mamp=dnew(nmod, 1);
	for(long imod=0; imod<nmod; imod++){
		long ntouch=0;
		real vabs=0;
		for(spint ip=modes->pp[imod]; ip<modes->pp[imod+1]; ip++){
			const spint ir=modes->pi[ip];
			if(!(amp[ir]>0)) continue;
			const long isa=ir/npsa;
			const real v=modes->px[ip];
			if(!P(cnt, isa)){
				P(touched, ntouch++)=isa;
				P(vmin, isa)=P(vmax, isa)=v;
			}else{
				if(v<P(vmin, isa)) P(vmin, isa)=v;
				if(v>P(vmax, isa)) P(vmax, isa)=v;
			}
			P(cnt, isa)++;
			if(fabs(v)>vabs) vabs=fabs(v);
		}
		qsort(P(touched), (size_t)ntouch, sizeof(long), shwfs_mkg_phy_cmp);
		for(long it=0; it<ntouch; it++){
			const long isa=P(touched, it);
			if(P(cnt, isa)<P(nillu, isa)){//other illuminated points are 0
				if(P(vmin, isa)>0) P(vmin, isa)=0;
				if(P(vmax, isa)<0) P(vmax, isa)=0;
			}
			if(P(saa, isa)>0&&P(saa, isa)>=cfg->grad->saat&&P(vmax, isa)-P(vmin, isa)>1e-10*vabs){
				if(npair>=PN(pmod)){
					lresize(pmod, PN(pmod)*2, 1);
					lresize(psa, PN(psa)*2, 1);
				}
				P(pmod, npair)=imod;
				P(psa, npair)=isa;
				npair++;
			}
			P(cnt, isa)=0;
		}
		P(mamp, imod)=vabs>0?cfg->step/vabs:0;
	}
	lfree(cnt);
	dfree(vmin);
	dfree(vmax);
	lfree(touched);
	lfree(nillu);
	shwfs_grad_prep_t g;
	shwfs_grad_prep(&g, cfg->grad);
	if(cfg->grad->sigmatch==SIGMATCH_GLOBAL){//the total intensity of all the images at the operating point
		dcell *ints=dcellnew_same(nsa, 1, icfg->det->pixpsax, icfg->det->pixpsay);
		shwfs_mkg_phy_ints_t idata={icfg, ints};
		thread_t *tdata=thread_prep(0, nsa, MAX(1, MIN((long)NTHREAD, nsa)), shwfs_mkg_phy_ints_do, &idata);
		CALL_THREAD(tdata, 1);
		free(tdata);
		shwfs_grad_prep_sum(&g, P(ints));
		dcellfree(ints);
	}else{
		shwfs_grad_prep_sum(&g, NULL);
	}
	dmat *res=dnew(2, npair);
	if(npair){
		shwfs_mkg_phy_t data={cfg, pmod, psa, mamp, &g, res};
		thread_t *tdata=thread_prep(0, npair, MAX(1, MIN((long)NTHREAD, npair)), shwfs_mkg_phy_do, &data);
		CALL_THREAD(tdata, 1);
		free(tdata);
	}
	//Assemble the sparse matrix: the pairs are ordered by mode and then by subaperture.
	dsp *G=dspnew(2*nsa, nmod, 2*npair);
	long ipair=0;
	long nz=0;
	for(long imod=0; imod<nmod; imod++){
		G->pp[imod]=nz;
		const long ip0=ipair;
		while(ipair<npair&&P(pmod, ipair)==imod) ipair++;
		for(int ixy=0; ixy<2; ixy++){
			for(long jp=ip0; jp<ipair; jp++){
				G->pi[nz]=P(psa, jp)+ixy*nsa;
				G->px[nz]=P(res, ixy, jp);
				nz++;
			}
		}
	}
	G->pp[nmod]=nz;
	dfree(res);
	dfree(mamp);
	lfree(pmod);
	lfree(psa);
	return G;
}
/**
   compute cog NEA using Monte Carlo realizations of noise

   @param[out] nea The NEA covariance (xx, xy, yx, yy) in pixel^2.
   @param[in] ints Noise free subaperture image.
   @param[in] cogmask Mask for CoG computation. May be NULL.
   @param[in] cogthres Threshold for CoG.
   @param[in] cogoff Offset (subtracted) for CoG.
   @param[in] ntry Number of Monte Carlo realizations.
   @param[in,out] rstat The random stream. Reseeded with 1 at start.
   @param[in] bkgrnd Real background in PDEs per pixel per frame.
   @param[in] bkgrndc Removed background in PDEs per pixel per frame.
   @param[in] bkgrnd2i Real background in PDEs of each pixel per frame. May be NULL.
   @param[in] bkgrnd2ic Removed background in PDEs of each pixel per frame. May be NULL.
   @param[in] rne Read out noise per pixel per read.
*/
void shwfs_cog_nea_sa(real nea[4], const dmat* ints, const dmat* cogmask, real cogthres, real cogoff, int ntry,
	rand_t* rstat, real bkgrnd, real bkgrndc, const dmat* bkgrnd2i, const dmat* bkgrnd2ic, real rne
){
	dmat* ints2=dnew(NX(ints), NY(ints));
	real gnf[2]={0,0};
	real gny[2]={0,0};
	dcog(gnf, ints, 0, 0, cogthres, cogoff, 0, cogmask);
	seed_rand(rstat, 1);/*reset the seed each time.*/
	nea[0]=0; nea[1]=0; nea[2]=0; nea[3]=0;
	for(int i=0; i<ntry; i++){
		dcp(&ints2, ints);
		addnoise(ints2, rstat, bkgrnd, bkgrndc, bkgrnd2i, bkgrnd2ic, 0, rne, 1);
		dcog(gny, ints2, 0, 0, cogthres, cogoff, 0, cogmask);
		real errx=gny[0]-gnf[0];
		real erry=gny[1]-gnf[1];
		nea[0]+=errx*errx;
		nea[1]+=errx*erry;
		nea[3]+=erry*erry;
	}
	dfree(ints2);
	real stry=1./ntry;
	nea[0]=nea[0]*stry;
	nea[3]=nea[3]*stry;
	nea[1]=nea[1]*stry;
	nea[2]=nea[1];
}
/**
   Data of the threads of shwfs_grad_frames().
*/
typedef struct{
	dmat *grad;           /**<The gradients of each frame (column).*/
	const dmat *ints;     /**<The images of each frame (column).*/
	const shwfs_grad_cfg_t *cfg;
}shwfs_grad_frames_t;
/**
   Gradients of the frames of a thread partition.
*/
static void *shwfs_grad_frames_do(thread_t *thread_data){
	shwfs_grad_frames_t *data=(shwfs_grad_frames_t *)thread_data->data;
	const long nsa=PN(data->cfg->saa);
	const int nx=data->cfg->det->pixpsax, ny=data->cfg->det->pixpsay;
	dcell *ints=dcellnew(nsa, 1);
	for(long isa=0; isa<nsa; isa++){
		P(ints, isa)=dnew_do(nx, ny, P(data->ints), 0);//weak reference: set below to each frame
	}
	for(long iframe=thread_data->start; iframe<thread_data->end; iframe++){
		for(long isa=0; isa<nsa; isa++){
			P(P(ints, isa))=PCOL(data->ints, iframe)+isa*nx*ny;
		}
		dmat *grad=dnew_do(nsa*2, 1, PCOL(data->grad, iframe), 0);//weak reference
		shwfs_grad(&grad, ints, data->cfg);
		dfree(grad);
	}
	dcellfree(ints);//weak references
	return NULL;
}
/**
   Gradients of many frames (shwfs_grad()), with the frames shared by the
   threads (NTHREAD).

   @param[in,out] pgrad The gradients (radian), x of all the subapertures then
   y, of each frame (column). Allocated (zero) if NULL or of another size. The
   gradients of subapertures with saa<saat are not changed.
   @param[in] ints The images, pixpsax*pixpsay of each subaperture in turn for
   each frame (column), as shwfs_ints_frames() makes them.
   @param[in] cfg The algorithm and the model of the images (shwfs_grad()).
*/
void shwfs_grad_frames(dmat **pgrad, const dmat *ints, const shwfs_grad_cfg_t *cfg){
	if(!pgrad||!ints||!cfg||!cfg->saa||!cfg->det){
		error("Invalid input: pgrad, ints, and cfg (with saa and det) are required.\n");
		return;
	}
	const long nsa=PN(cfg->saa);
	const long npix=(long)cfg->det->pixpsax*cfg->det->pixpsay;
	const long nframe=NY(ints);
	if(NX(ints)!=npix*nsa){
		error("ints has %ld rows, but there are %ld subapertures of %ld pixels.\n", NX(ints), nsa, npix);
	}
	if(*pgrad&&(NX(*pgrad)!=nsa*2||NY(*pgrad)!=nframe)){
		dfree(*pgrad);
	}
	if(!*pgrad){
		*pgrad=dnew(nsa*2, nframe);
	}
	shwfs_grad_frames_t data={*pgrad, ints, cfg};
	thread_t *tdata=thread_prep(0, nframe, MAX(1, MIN((long)NTHREAD, nframe)), shwfs_grad_frames_do, &data);
	CALL_THREAD(tdata, 1);
	free(tdata);
}
/**
   Add photon and read out noise (addnoise()) to the image of each subaperture
   of a WFS, with the background removed by calibration subtracted.

   @param[in,out] ints The image of each subaperture (nsa).
   @param[in,out] rstat Random number generator.
   @param[in] bkgrnd Background level per pixel.
   @param[in] bkgrndc Background level per pixel removed by calibration.
   @param[in] bkgrnd2 Background image of each subaperture (nsa). May be NULL.
   @param[in] bkgrnd2c Background image removed by calibration of each subaperture (nsa). May be NULL.
   @param[in] qe Quantum efficiency of each pixel. May be NULL.
   @param[in] rne Read out noise per pixel.
   @param[in] excess Excess noise factor (see addnoise()).
*/
void shwfs_ints_noise(dcell *ints, rand_t *rstat, real bkgrnd, real bkgrndc, dmat *const *bkgrnd2, dmat *const *bkgrnd2c,
	const dmat *qe, real rne, real excess){
	for(long isa=0; isa<NX(ints); isa++){
		addnoise(P(ints, isa), rstat, bkgrnd, bkgrndc, bkgrnd2?bkgrnd2[isa]:NULL, bkgrnd2c?bkgrnd2c[isa]:NULL, qe, rne, excess);
	}
}
/**
   Add photon and read out noise to the image of each subaperture with the
   noise and background levels of the detector (shwfs_ints_noise()).

   @param[in,out] ints The image of each subaperture (nsa).
   @param[in,out] rstat Random number generator (rand_new() from Python).
   @param[in] det The detector.
   @param[in] icol Column of the background images (det->bkgrnd2) to use.
*/
void shwfs_det_noise(dcell *ints, rand_t *rstat, const shwfs_det_t *det, int icol){
	if(!det) error("det is required.\n");
	shwfs_ints_noise(ints, rstat, det->bkgrnd, det->bkgrndc, det->bkgrnd2?PCOLR(det->bkgrnd2, icol):NULL,
		det->bkgrnd2c?PCOLR(det->bkgrnd2c, icol):NULL, det->qe, det->rne, det->excess);
}
/**
   Add alpha times the residual background of the detector, the mean that
   shwfs_det_noise() leaves in the images (bkgrnd-bkgrndc plus
   bkgrnd2-bkgrnd2c), to the image of each subaperture, e.g., alpha=-1 to
   remove it from images averaged from noisy frames before they are used as
   model images (which do not contain it, see mtch()).

   @param[in,out] ints The image of each subaperture, nsa*ncol: column icol is changed (column 0 if there is only one).
   @param[in] det The detector.
   @param[in] icol Column of ints and of the background images (det->bkgrnd2) to use.
   @param[in] alpha The scaling factor.
*/
void shwfs_det_bkgrnd(dcell *ints, const shwfs_det_t *det, int icol, real alpha){
	if(!ints||!det) return;
	const real bres=det->bkgrnd-det->bkgrndc;
	dmat *const *pints=PCOLR(ints, icol);
	dmat *const *b2=det->bkgrnd2?PCOLR(det->bkgrnd2, icol):NULL;
	dmat *const *b2c=det->bkgrnd2c?PCOLR(det->bkgrnd2c, icol):NULL;
	for(long isa=0; isa<NX(ints); isa++){
		dmat *im=pints[isa];
		if(bres) dadds(im, alpha*bres);
		if(b2) dadd(&im, 1, b2[isa], alpha);
		if(b2c) dadd(&im, 1, b2c[isa], -alpha);
	}
}
/**
   Sum over all the pixels of the residual background of the detector (see
   shwfs_det_bkgrnd()).

   @param[in] det The detector.
   @param[in] nsa Number of subapertures.
   @param[in] npix Number of pixels of each subaperture.
   @param[in] icol Column of the background images (det->bkgrnd2) to use.
   @return The sum (photon).
*/
real shwfs_det_bkgrnd_sum(const shwfs_det_t *det, long nsa, long npix, int icol){
	if(!det) return 0;
	real sum=(det->bkgrnd-det->bkgrndc)*nsa*npix;
	dmat *const *b2=det->bkgrnd2?PCOLR(det->bkgrnd2, icol):NULL;
	dmat *const *b2c=det->bkgrnd2c?PCOLR(det->bkgrnd2c, icol):NULL;
	for(long isa=0; isa<nsa; isa++){
		if(b2) sum+=dsum(b2[isa]);
		if(b2c) sum-=dsum(b2c[isa]);
	}
	return sum;
}
/**
   Make the lenslet array of a Shack-Hartmann WFS: the subapertures (pts), the
   amplitude, and the normalized area (saa) of each subaperture, optionally
   dropping the subapertures with small area, and the geometric gradient
   operators and field stop.

   saloc, loc, and amp are used if given (the caller keeps them consistent with
   pts), otherwise made: saloc by shwfs_saloc() from order, dsa, and din; loc
   from pts (pts2loc()); amp of an annular aperture of D and din on loc. When
   subapertures are dropped, saloc, loc, amp, saa, and cfg->loc_tel are reduced
   in place.

   @param[in,out] psaloc Lower left corner of the subapertures. Made if NULL.
   @param[in,out] ploc The OPD points of all subapertures. Made if NULL.
   @param[in,out] pamp Amplitude on loc, one for each WFS or one for all. Made if NULL.
   @param[out] psaa Normalized area of each subaperture, one for each amp.
   @param[in] cfg The configuration.
   @return The lenslet array, to be freed by shwfs_lenslet_free().
*/
shwfs_lenslet_t *shwfs_lenslet_new(loc_t **psaloc, loc_t **ploc, dcell **pamp, dcell **psaa, const shwfs_lenslet_cfg_t *cfg){
	if(!cfg||!psaloc||!ploc||!pamp||!psaa||(!cfg->pts&&!(cfg->dx>0))){
		error("Invalid input: psaloc, ploc, pamp, psaa, cfg, and cfg->dx or cfg->pts are required.\n");
		return NULL;
	}
	real dsa=cfg->dsa;
	if(!(dsa>0)){
		if(cfg->order>0&&cfg->D>0) dsa=cfg->D/cfg->order;
		else if(*psaloc) dsa=(*psaloc)->dx;
		else error("Either dsa, D and order, or saloc is required.\n");
	}
	if(!*psaloc){
		if(cfg->order<=0) error("order is required to make saloc.\n");
		*psaloc=shwfs_saloc(cfg->order, dsa, cfg->din, 0, 0);
	}
	shwfs_lenslet_t *lenslet=mycalloc(1, shwfs_lenslet_t);
	lenslet->pts=cfg->pts?cfg->pts:shwfs_pts(*psaloc, dsa, cfg->dx);
	pts_t *pts=lenslet->pts;
	if(!*ploc){
		*ploc=pts2loc(pts);
	}
	if(!*pamp){
		if(!(cfg->D>0)) error("D is required to make the amplitude.\n");
		*pamp=dcellnew(1, 1);
		P(*pamp, 0)=loc_amp(*ploc, NULL, 0, 0, cfg->D, cfg->din);
	}
	const int nxsa=pts->nxsa;
	const int npsa=nxsa*nxsa;/*Total Number of OPD points. */
	real saat=cfg->saat;/*The threshold for normalized area to keep subaperture. */
	if(cfg->safill2d>0&&cfg->safill2d<1){
		/*subaperture amplitude map to simulate lenslet fill factor*/
		dmat *ampi=shwfs_safill(nxsa, cfg->safill2d);
		for(int jwfs=0; jwfs<PN(*pamp); jwfs++){
			for(int isa=0; isa<(*psaloc)->nloc; isa++){
				for(int i=0; i<nxsa*nxsa; i++){
					P(P(*pamp, jwfs), nxsa*nxsa*isa+i)*=P(ampi, i);
				}
			}
		}
		/*do not multiply to siglev. Already handled automatically*/
		saat*=cfg->safill2d;
		dfree(ampi);
	}
	dcell *saa=dcellnew(PN(*pamp), 1);
	for(int jwfs=0; jwfs<PN(*pamp); jwfs++){
		P(saa, jwfs)=shwfs_saa(P(*pamp, jwfs), npsa);
	}
	/*
	  About physical optics imaging: The subaperture area (saa) has been
	  normalized against a square subaperture to scale the physical optics
	  i0. After FFT, the PSF sum to 1 for full square subapertures, but sum to
	  PI/4 for full circular TT or full quadrant circular TTF subapertures. The
	  areascale variable (1 for square subaperture and 4/M_PI for (quad)circular
	  sa) is therefore used to normalize the PSF so that it sums to 1 for either
	  full square or full (quadrant) circular subaperture.
	  The subaperture area (saa) is subsequently scaled so that the max is 1 for
	  full square or (quadrant) circular subaperture.
	*/
	const real areafulli=cfg->areascale>0?cfg->areascale:((cfg->order>2||cfg->order<=0)?1.:4./M_PI);
	lenslet->areascale=areafulli;
	if(fabs(areafulli-1)>EPS){
		dcellscale(saa, areafulli);
	}
	if(cfg->reduce&&saat>0){
		shwfs_sa_reduce(pts, *psaloc, *ploc, *pamp, saa, cfg->loc_tel, saat);
	}
	if(cfg->fieldstop>0){
		if(!cfg->wvl||PN(cfg->wvl)>1){
			error("The field stop needs one wavelength (phase unwrap is not implemented).\n");
		}
		lenslet->fieldstop=mycalloc(PN(*pamp), locfft_t*);
		lenslet->nfieldstop=(int)PN(*pamp);
		for(int jwfs=0; jwfs<PN(*pamp); jwfs++){
			lenslet->fieldstop[jwfs]=locfft_new(*ploc, P(*pamp, jwfs), cfg->wvl, NULL, 2, cfg->fieldstop);
		}
	}
	/*Geometric gradient operators from OPD on loc with the amplitude: the
	  average gradient (GS0, gtilt) or the inverse of the piston/tip/tilt
	  covariance of each subaperture (saimcc, ztilt).*/
	if(cfg->gs0){
		lenslet->GS0=shwfs_mkg(*ploc, *pamp, *psaloc, saa, cfg->saat);
	}
	if(cfg->saimcc){
		lenslet->saimcc=shwfs_saimcc(pts, *pamp);
	}
	dcellfree(*psaa);
	*psaa=saa;
	return lenslet;
}
/**
   Short exposure PSF of each subaperture and wavelength of a Shack-Hartmann
   WFS, blurred by turbulence of r0 and L0 (the average short exposure OTF,
   genseotf()) and, for a laser guide star, by the uplink beam through the
   same turbulence; for gensei(), which makes the model images (i0) and their
   derivatives (gx, gy) for pixel processing.

   @param[out] psepsf Short exposure PSF of each subaperture (peak in the center), one cell for each
   amp (or LLT) and wavelength (gensepsf()).
   @param[out] plltpsf Short exposure PSF of the uplink beam for each wavelength. May be NULL (not computed).
   @param[in] cfg The configuration.
*/
void shwfs_sepsf(dccell **psepsf, dccell **plltpsf, const shwfs_sepsf_cfg_t *cfg){
	if(!cfg||!psepsf||!cfg->lenslet||!cfg->amp||!cfg->saa||!cfg->wvl||!cfg->notfx||!cfg->notfy){
		error("Invalid input: psepsf, lenslet, amp, saa, wvl, notfx, and notfy are required.\n");
		return;
	}
	const int embfac=cfg->embfac?cfg->embfac:2;
	/*Gen short exposure OTFs due to atmosphere*/
	cccell* otf=genseotf(cfg->lenslet->pts, cfg->amp, cfg->opdbias, cfg->saa, cfg->wvl, cfg->r0, cfg->L0, embfac);
	cccell* lotf=NULL;
	if(cfg->uplink){
		lotf=genseotf(cfg->uplink->pts, cfg->uplink->amp, cfg->uplink->opd, NULL, cfg->wvl, cfg->r0, cfg->L0, embfac);
		if(plltpsf){
			gensepsf(plltpsf, lotf, NULL, NULL, cfg->wvl, 0, 0);
		}
	}
	/*Generating short exposure psfs for both uplink and downlink turbulence effect. */
	gensepsf(psepsf, otf, lotf, cfg->saa, cfg->wvl, cfg->notfx, cfg->notfy);
	/*Free short exposure otf. */
	ccellfree(lotf);
	cellfree(otf);
}
/**
   Make the model of the images with the short exposure PSFs of shwfs_sepsf().
   Then make i0, gx, and gy by shwfs_model_i0() and the matched filter by
   shwfs_model_mtch().

   @param[in] cfg The configuration of shwfs_sepsf().
   @return The model; free with shwfs_model_free().
*/
shwfs_model_t *shwfs_model_new(const shwfs_sepsf_cfg_t *cfg){
	shwfs_model_t *model=mycalloc(1, shwfs_model_t);
	shwfs_sepsf(&model->sepsf, NULL, cfg);
	return model;
}
/**
   Make the model images i0 and their derivatives gx and gy from the short
   exposure PSFs (model->sepsf) with the detector and, for an LGS, the
   elongation (gensei()).

   @param[in,out] model The model. i0, gx, and gy are replaced.
   @param[in] cfg The configuration.
*/
void shwfs_model_i0(shwfs_model_t *model, const shwfs_model_i0_cfg_t *cfg){
	if(!model||!model->sepsf||!cfg||!cfg->det||!cfg->saa||!cfg->siglev||!cfg->wvlwts){
		error("Invalid input: model with sepsf, det, saa, siglev, and wvlwts are required.\n");
		return;
	}
	gensei(&model->i0, &model->gx, &model->gy, NULL, model->sepsf, cfg->det->dtf, cfg->etf, cfg->saa,
		cfg->srot, cfg->siglev, cfg->wvlwts, NULL, cfg->i0scale, cfg->shift2center);
}
/**
   Replace the model images and their derivatives, e.g., with images measured
   or fitted (sodium_fit()) during the simulation, before shwfs_model_mtch().

   @param[in,out] model The model. i0, gx, and gy are replaced by copies.
   @param[in] i0 The images of each subaperture (nsa x ncol).
   @param[in] gx Derivative of i0 along x. May be NULL (the matched filter then uses FFT derivatives).
   @param[in] gy Derivative of i0 along y. May be NULL.
*/
void shwfs_model_set_i0(shwfs_model_t *model, const dcell *i0, const dcell *gx, const dcell *gy){
	if(!model||!i0){
		error("Invalid input: model and i0 are required.\n");
		return;
	}
	if(model->i0!=i0){
		dcellfree(model->i0);
		model->i0=dcelldup(i0);
	}
	if(model->gx!=gx){
		dcellfree(model->gx);
		model->gx=dcelldup(gx);
	}
	if(model->gy!=gy){
		dcellfree(model->gy);
		model->gy=dcelldup(gy);
	}
}
/**
   Make the matched filter of the model images (model->mtche, i0sum, and
   i0sumsum) and the noise equivalent angle (mtch_cell()).

   @param[in,out] model The model with i0, and gx and gy (without them, or with
   mtchfft, the derivatives of i0 are computed by FFT).
   @param[out] psanea The NEA of each subaperture (xx, yy, xy). May be NULL.
   @param[in] cfg The configuration.
*/
void shwfs_model_mtch(shwfs_model_t *model, dcell **psanea, const shwfs_model_mtch_cfg_t *cfg){
	if(!model||!model->i0||!cfg||!cfg->det||!(cfg->siglev>0)){
		error("Invalid input: model with i0, det, and siglev are required.\n");
		return;
	}
	real sigrecon=cfg->sigrecon;
	if(sigrecon<=0){
		if(cfg->siglev>1200){
			sigrecon=1200;
			info("sigrecon is limited to %g for too high siglev %g\n", sigrecon, cfg->siglev);
		}else{
			sigrecon=cfg->siglev;
		}
	}
	dcell *i0=model->i0;
	if(model->bkgrnd){//the matched filter models the images without the residual background (see mtch())
		i0=dcelldup(model->i0);
		for(int icol=0; icol<NY(i0); icol++){
			shwfs_det_bkgrnd(i0, cfg->det, icol, -1);
		}
	}
	mtch_cell(&model->mtche, psanea, &model->i0sum, &model->i0sumsum, i0,
		cfg->mtchfft?NULL:model->gx, cfg->mtchfft?NULL:model->gy, cfg->det, cfg->radgx, cfg->mtchcr, sigrecon/cfg->siglev);
	if(i0!=model->i0) dcellfree(i0);
}
/**
   The OPD of one subaperture of the lenslet array with spherical aberration
   of the lenslets, with focus and piston removed (as by focusing the
   lenslet), scaled to the given RMS.

   The OPD is Phi=f(r)-a*r^2-b, where r^2=x^2+y^2 and f(r)=r^4 for spherical
   aberration. a and b minimize the integral of Phi^2. For a circular lenslet,
   the result is the same as Z11. Let R2, R4, Rf, Rf2 be the integrals of r^2,
   r^4, f(r), and f(r)*r^2, and N the area. Then b=(R2*Rf2-R4*Rf)/(R2*R2-R4*N)
   and a=(Rf-b*N)/R2.

   @param[in] lenslet The lenslet array (its sampling, pts->nxsa).
   @param[in] fill2d Fill factor of the lenslet in two dimensions, which sets the radius r=1.
   @param[in] rms RMS of the OPD (m).
   @return The OPD (nxsa*nxsa). Newly allocated; the caller frees it.
*/
dmat *shwfs_lenslet_spherical(const shwfs_lenslet_t *lenslet, real fill2d, real rms){
	if(!lenslet||!lenslet->pts||!(fill2d>0)){
		error("Invalid input: lenslet and fill2d>0 are required.\n");
		return NULL;
	}
	const long nxsa=lenslet->pts->nxsa;
	//Can be upgraded to actual amplitude for fill factor, but need to use a full subaperture.
	dmat* ampw=dnew(nxsa, nxsa);
	for(int ix=0; ix<nxsa*nxsa; ix++){
		P(ampw, ix)=1;
	}
	dnormalize_sumabs(ampw, 1);

	real nx2=(nxsa-1)*0.5;
	real fill1d=sqrt(fill2d);
	//normalize x,y from -1 to 1 in clear aperture
	real Rx2=pow(fill1d*nxsa/2, -2);
	dmat* opdi=dnew(nxsa, nxsa);
	real R2=0, R4=0, RfR2=0, Rf=0, RN=0;
	for(int iy=0; iy<nxsa; iy++){
		for(int ix=0; ix<nxsa; ix++){
			real rr=((iy-nx2)*(iy-nx2)+(ix-nx2)*(ix-nx2))*Rx2;
			P(opdi, ix, iy)=rr*rr;//f(r) can be replaced by a measured lenslet aberration
			real amp=P(ampw, ix, iy);
			R2+=rr*amp;
			R4+=rr*rr*amp;
			Rf+=P(opdi, ix, iy)*amp;
			RfR2+=P(opdi, ix, iy)*rr*amp;
			RN+=amp;
		}
	}
	real b=(R2*RfR2-R4*Rf)/(R2*R2-R4*RN);//fixed in 8/27/2019
	real a=(Rf-b*RN)/R2;
	real var=0;
	for(int iy=0; iy<nxsa; iy++){
		for(int ix=0; ix<nxsa; ix++){
			real rr=((iy-nx2)*(iy-nx2)+(ix-nx2)*(ix-nx2))*Rx2;
			P(opdi, ix, iy)-=a*rr+b;
			var+=P(opdi, ix, iy)*P(opdi, ix, iy)*P(ampw, ix, iy);
		}
	}
	dfree(ampw);
	dscale(opdi, rms/sqrt(var));
	return opdi;
}
/**
   The OPD of one subaperture of the lenslet array with defocus of the given
   peak to valley over the subaperture (to the corners), e.g., caused by the
   misregistration of the detector along the axis.

   @param[in] lenslet The lenslet array (its sampling, pts->nxsa).
   @param[in] pv Peak to valley of the OPD (m).
   @return The OPD (nxsa*nxsa). Newly allocated; the caller frees it.
*/
dmat *shwfs_lenslet_focus(const shwfs_lenslet_t *lenslet, real pv){
	if(!lenslet||!lenslet->pts){
		error("Invalid input: lenslet is required.\n");
		return NULL;
	}
	const long nxsa=lenslet->pts->nxsa;
	real nx2=(nxsa-1)*0.5;
	real Rx2=pow(nx2, -2);//do not use fill2d here as defocus is caused by misregistration.
	real rmax2=2*nx2*nx2*Rx2;
	real scale=pv/rmax2;
	dmat *opdi=dnew(nxsa, nxsa);
	for(int iy=0; iy<nxsa; iy++){
		for(int ix=0; ix<nxsa; ix++){
			real rr=((iy-nx2)*(iy-nx2)+(ix-nx2)*(ix-nx2))*Rx2;
			P(opdi, ix, iy)=rr*scale;
		}
	}
	return opdi;
}
/**
   Free the lenslet array data and the struct.

   @param[in] lenslet The lenslet array. May be NULL.
*/
void shwfs_lenslet_free(shwfs_lenslet_t *lenslet){
	if(!lenslet) return;
	ptsfree(lenslet->pts);
	dspcellfree(lenslet->GS0);
	cellfree(lenslet->saimcc);
	if(lenslet->fieldstop){
		for(int i=0; i<lenslet->nfieldstop; i++){
			locfft_free(lenslet->fieldstop[i]);
		}
		free(lenslet->fieldstop);
	}
	free(lenslet);
}
/**
   Free the detector data and the struct.

   @param[in] det The detector. May be NULL.
*/
void shwfs_det_free(shwfs_det_t *det){
	if(!det) return;
	dfree(det->pixoffx);
	dfree(det->pixoffy);
	dtf_free(det->dtf);
	dcellfree(det->srot);
	dfree(det->qe);
	dcellfree(det->bkgrnd2);
	dcellfree(det->bkgrnd2c);
	free(det);
}
/**
   Make the detector of a Shack-Hartmann WFS: the pixels, noise, and
   background from cfg, the size of the OTF (cfg->notf, or large enough for
   the field of view of the detector at the PSF sampling of the shortest
   wavelength), and the detector transfer function of each wavelength
   (mkdtf()).

   @param[in] cfg The configuration.
   @return The detector, to be freed by shwfs_det_free().
*/
shwfs_det_t *shwfs_det_new(const shwfs_det_cfg_t *cfg){
	if(!cfg||!cfg->pts||!cfg->wvl||cfg->pixpsax<=0||cfg->pixpsay<=0||!(cfg->pixthetax>0)||!(cfg->pixthetay>0)){
		error("Invalid configuration: pts, wvl, pixpsax, pixpsay, pixthetax, pixthetay are required.\n");
		return NULL;
	}
	shwfs_det_t *det=mycalloc(1, shwfs_det_t);
	det->pixpsax=cfg->pixpsax;
	det->pixpsay=cfg->pixpsay;
	det->pixthetax=cfg->pixthetax;
	det->pixthetay=cfg->pixthetay;
	det->srot=dcellref(cfg->srot);
	det->embfac=cfg->embfac?cfg->embfac:2;
	det->rne=cfg->rne;
	det->qe=dref(cfg->qe);
	det->bkgrnd=cfg->bkgrnd;
	det->bkgrndc=cfg->bkgrndc;
	det->bkgrnd2=dcellref(cfg->bkgrnd2);
	det->bkgrnd2c=dcellref(cfg->bkgrnd2c);
	det->pixoffx=dref(cfg->pixoffx);
	det->pixoffy=dref(cfg->pixoffy);
	const real dsa=cfg->pts->dsa;
	/*to avoid aliasing, fft warping. usually 2. */
	const real safov=MAX(det->pixpsax*det->pixthetax, det->pixpsay*det->pixthetay);
	const real wvlmin=dmin(cfg->wvl);//shortest wavelength has the finest PSF sampling
	const real dtheta=wvlmin/(dsa*det->embfac);/*PSF sampling. */
	/*size required to form detector image. */
	int notf;
	const char *okind;
	if(cfg->notf){
		notf=(cfg->notf+1)/2*2;
		okind="input";
	} else{
		notf=(int)shwfs_notf(cfg->pts->nxsa, dsa, det->embfac, wvlmin, safov);
		okind="calculated";
	}
	det->notfx=notf;
	det->notfy=notf;
	info("OTF dimension is %dx%d (%s)\n", det->notfx, det->notfy, okind);
	if(safov>dtheta*notf){
		warning("Subaperture PSF size (%.3f\") is smaller than detector FoV (%.3f\").\n",
			dtheta*notf*RAD2AS, safov*RAD2AS);
	}
	det->dtf=mkdtf(cfg->wvl, dsa, det->embfac, det->notfx, det->notfy, det->pixpsax, det->pixpsay,
		det->pixthetax, det->pixthetay, det->pixoffx, det->pixoffy, cfg->pixblur, det->srot);
	return det;
}
/**
   Free the model of the subaperture images and the struct.

   @param[in] model The model. May be NULL.
*/
void shwfs_model_free(shwfs_model_t *model){
	if(!model) return;
	cellfree(model->sepsf);
	cellfree(model->i0);
	cellfree(model->gx);
	cellfree(model->gy);
	dfree(model->i0sum);
	dfree(model->i0sumsum);
	cellfree(model->mtche);
	dcellfree(model->cogmask);
	dfree(model->cogsum);
	free(model);
}
/**
   Clear one of the elongation transfer functions of the laser guide star
   (etfprep or etfsim) and free it unless the other one shares it.

   @param[in,out] lgs The laser guide star.
   @param[in,out] petf Pointer to one of the ETF members of lgs. Set to NULL.
*/
void shwfs_lgs_etf_release(shwfs_lgs_t *lgs, etf_t **petf){
	etf_t *etf=*petf;
	*petf=NULL;
	if(etf&&etf!=lgs->etfprep&&etf!=lgs->etfsim){
		etf_free_do(etf);
	}
}
/**
   Free the laser guide star data and the struct.

   @param[in] lgs The laser guide star. May be NULL.
*/
void shwfs_lgs_free(shwfs_lgs_t *lgs){
	if(!lgs) return;
	beam_free(lgs->llt);
	dcellfree(lgs->srot);
	dcellfree(lgs->srsa);
	dfree(lgs->srsamax);
	dcellfree(lgs->sodium);
	dcellfree(lgs->sodiumprep);
	shwfs_lgs_etf_release(lgs, &lgs->etfprep);
	shwfs_lgs_etf_release(lgs, &lgs->etfsim);
	cellfree(lgs->sodium_sepsf);
	free(lgs);
}
/**
   Make the laser guide star data of a Shack-Hartmann WFS: the polar angle
   (srot) and distance (srsa) of each subaperture from each launch location,
   and the beam launched by the laser launch telescope (uplink), with its
   amplitude (Gaussian or given), surface error, added focus, and removal of
   tip/tilt (and focus). The sodium profile and ETFs are set separately (see
   shwfs_lgs_etf()).

   @param[in] cfg The configuration.
   @return The LGS data, to be freed by shwfs_lgs_free().
*/
shwfs_lgs_t *shwfs_lgs_new(const shwfs_lgs_cfg_t *cfg){
	if(!cfg||!cfg->saloc||!cfg->ox||!cfg->oy||PN(cfg->ox)!=PN(cfg->oy)){
		error("Invalid input: saloc, ox, and oy (of the same length) are required.\n");
		return NULL;
	}
	shwfs_lgs_t *lgs=mycalloc(1, shwfs_lgs_t);
	const real dsa=cfg->dsa>0?cfg->dsa:cfg->saloc->dx;
	const int nllt=PN(cfg->ox);
	lgs->srot=dcellnew(nllt, 1);
	lgs->srsa=dcellnew(nllt, 1);
	lgs->srsamax=dnew(nllt, 1);
	for(int illt=0; illt<nllt; illt++){
		shwfs_srot(&P(lgs->srot, illt), &P(lgs->srsa, illt), cfg->saloc, dsa, P(cfg->ox, illt), P(cfg->oy, illt));
		P(lgs->srsamax, illt)=dmax(P(lgs->srsa, illt));
	}
	if(cfg->d>0&&cfg->dx>0){
		beam_t *llt=lgs->llt=beam_new(cfg->d, dsa, cfg->dx);//dx of the subapertures so that the OTF has the same sampling
		const int nxsa=llt->pts->nxsa;
		dmat *amp=NULL;
		if(cfg->amp){
			if(PN(cfg->amp)!=nxsa*nxsa){
				error("amp should have %d elements, but has %ld\n", nxsa*nxsa, PN(cfg->amp));
			}
			amp=ddup(cfg->amp);
		} else{
			amp=beam_amp_gauss(llt, cfg->d*0.5*cfg->widthp, cfg->misregx, cfg->misregy);
		}
		if(cfg->opd){
			llt->opd=dcelldup(cfg->opd);
		}
		/*find negative values in amp and transfer then to surface error.*/
		for(int i=0; i<NX(amp)*NY(amp); i++){
			if(P(amp, i)<0){
				if(!llt->opd){
					llt->opd=dcellnew(1, 1);
					P(llt->opd, 0)=dnew(nxsa, nxsa);
				}
				for(int ic=0; ic<NX(llt->opd); ic++){
					P(P(llt->opd, ic), i)+=cfg->wvl/2;
				}
				P(amp, i)=-P(amp, i);
			}
		}
		beam_set_amp(llt, amp);
		dfree(amp);
		if(cfg->focus){
			if(!llt->opd){
				llt->opd=dcellnew(1, 1);
				P(llt->opd, 0)=dnew(nxsa, nxsa);
			}
			for(int ic=0; ic<PN(llt->opd); ic++){
				loc_add_focus_rms(P(llt->opd, ic), llt->loc, llt->amp, cfg->focus*1e-9);
			}
		}
		/*Remove tip/tilt/focus from ncpa */
		if(llt->opd&&cfg->ttfr){
			for(int ic=0; ic<PN(llt->opd); ic++){
				loc_remove_pttf(P(llt->opd, ic), llt->loc, llt->amp, cfg->ttfr==2);
			}
		}
	}
	return lgs;
}
/**
   Elongation transfer function of the LGS for each wavelength of dtf (with
   the DTF nominal fused in) from column col of the sodium profile; a
   fractional col interpolates between two columns (exact, as the ETF is linear
   in the profile).

   @param[in] lgs The LGS data (srot and srsa).
   @param[in] dtf The detector transfer function of each wavelength (det->dtf).
   @param[in] sodium Sodium profile: the range (m) and the density of each column.
   @param[in] col Column of the profile (counting from 0 after the range); fractional to interpolate.
   @param[in] hs Height (m) of the sodium layer at zenith used as the reference (focus) range.
   @param[in] htel Altitude (m) of the telescope.
   @param[in] za Zenith angle (radian).
   @param[in] no_interp Use the profile without interpolation (mketf()).
   @return The ETF of each wavelength, to be freed by etf_free_do().
*/
etf_t *shwfs_lgs_etf(const shwfs_lgs_t *lgs, const dtf_t *dtf, const dcell *sodium, real col, real hs, real htel, real za,
	int no_interp){
	if(!lgs||!dtf||!sodium){
		error("lgs, dtf, and sodium are required.\n");
		return NULL;
	}
	const int icol0=(int)floor(col);
	const real frac=col-icol0;
	etf_t* etf=mketf(dtf, sodium, icol0, lgs->srot, lgs->srsa, hs, htel, za, no_interp);
	if(frac>0){//interpolate with the next column
		etf_t* etf2=mketf(dtf, sodium, icol0+1, lgs->srot, lgs->srsa, hs, htel, za, no_interp);
		for(int iwvl=0; iwvl<etf->nwvl; iwvl++){
			ccelladd(&etf[iwvl].etf, 1.-frac, etf2[iwvl].etf, frac);
			etf[iwvl].icol=INT_MIN;//not a single column. never matched.
		}
		etf_free_do(etf2);
	}
	return etf;
}
