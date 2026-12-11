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
#ifdef __clang__
#pragma clang diagnostic ignored "-Wunused-variable"
#elif defined __GNUC__
#pragma GCC diagnostic ignored "-Wunused-variable"
#endif

#include "accphi.h"
#undef  EPS
#define EPS 1.e-12 /**<A threashold*/

#define ARGIN_GRID						\
    const map_t *mapin, /**<[in] OPD grid*/\
	const real *phiin  /**<[in] OPD defind on the grid. may be null, in which case mapin->p will be used*/
#define ARGIN_GRID2 mapin, phiin

#define ARGIN_NONGRID							\
    const loc_t *locin,     /**<[in] Coordinate of iregular source grid*/	\
    const real *phiin/**<[in] Input OPD defined in locin*/
#define ARGIN_NONGRID2 locin, phiin
#define ARGOUT_LOC							\
    const loc_t *locout, /**<[in] Coordinate of irregular output grid*/	\
    real* phiout      /**<[in,out] Output OPD defined in locout*/
#define ARGOUT_LOC2 locout, phiout
#define ARGOUT_PTS							\
    const pts_t *pts,   /**<[in] coordinate of destination grid*/	\
    real *phiout     /**<[in,out] OPD defined on locout*/
#define ARGOUT_PTS2 pts, phiout
#define ARGOUT_MAP							\
    map_t *mapout,    /**<[in,out] Output OPD grid*/\
	real *phiout      /**<[in,out] Output OPD on the grid. may be null, in which case mapout->p will be used*/
#define ARGOUT_MAP2 mapout, phiout
#define ARGOUT_STAT							\
    const locstat_t *ostat,/**<[in] statics of columns in a loc_t*/	\
    real *phiout /**<[in, out] Output OPD defined on ostat*/
#define ARGOUT_STAT2 ostat, phiout
#define ARG_PROP							\
    const real alpha,     /**<[in] scaling of OPD*/			\
    real displacex, /**<[in] displacement of the ray */		\
    real displacey, /**<[in] displacement of the ray */		\
    const real scale     /**<[in] scaling of the beam diameter (cone)*/
#define ARG_PROP2 alpha, displacex, displacey, scale

#define ARG_INDEX                               \
    long start, /**<[in] start index*/           \
    long end /**<[ind] end index*/

#define ARG_PROP_WRAP                           \
    ARG_PROP,                                   \
    int wrap, /**<[in] warp around */           \
    ARG_INDEX

#define ARG_PROP_NOWRAP                         \
    ARG_PROP,                                   \
    ARG_INDEX

#define ARG_PROP_CUBIC                                          \
    ARG_PROP,                                                           \
    real cubic_iac, /**<[in] inter-actuator coupling coeffcient*/       \
    ARG_INDEX

void prop_grid     (ARGIN_GRID, ARGOUT_LOC, ARG_PROP_WRAP);
void prop_grid_map (ARGIN_GRID, ARGOUT_MAP, ARG_PROP_WRAP);
void prop_grid_pts (ARGIN_GRID, ARGOUT_PTS, ARG_PROP_WRAP);
void prop_grid_stat(ARGIN_GRID, ARGOUT_STAT,ARG_PROP_WRAP);

void prop_nongrid    (ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP_NOWRAP);
void prop_nongrid_map(ARGIN_NONGRID, ARGOUT_MAP, ARG_PROP_NOWRAP);
void prop_nongrid_pts(ARGIN_NONGRID, ARGOUT_PTS, ARG_PROP_NOWRAP);
void prop_nongrid_rot(ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP_NOWRAP, real theta/**<Angle of rotation*/);
/*
  A few cubic spline propagations.
*/
void prop_grid_cubic     (ARGIN_GRID, ARGOUT_LOC, ARG_PROP_CUBIC);
void prop_grid_map_cubic (ARGIN_GRID, ARGOUT_MAP, ARG_PROP_CUBIC);
void prop_grid_pts_cubic (ARGIN_GRID, ARGOUT_PTS, ARG_PROP_CUBIC);
void prop_grid_stat_cubic(ARGIN_GRID, ARGOUT_STAT,ARG_PROP_CUBIC);

void prop_nongrid_cubic    (ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP_CUBIC);
void prop_nongrid_pts_cubic(ARGIN_NONGRID, ARGOUT_PTS, ARG_PROP_CUBIC);
void prop_nongrid_map_cubic(ARGIN_NONGRID, ARGOUT_MAP, ARG_PROP_CUBIC);

/**
   Do the reverse propagation of prop_grid_map. If prop_grid_map does y+=H*x;
   This just does x+=H'*y; */
void prop_grid_map_transpose(map_t *mapin, /**<[out] OPD defind on a square grid*/
							real* phiin,
							const map_t *mapout, /**<[in] OPD defined in a square grid*/
							const real* phiout,
							ARG_PROP_WRAP);
/**
   Do the reverse propagation of prop_grid_stat. If prop_grid_stat does y+=H*x;
   This just does x+=H'*y; */
void prop_grid_stat_transpose(map_t *mapin, /**<[out] OPD defind on a square grid*/
							real* phiin,
							const locstat_t *ostat,/**<[in] statics of columns in a loc_t*/
							const real *phiout, /**<[in] Output OPD defined in locout*/
							ARG_PROP_WRAP);
/*
  the following routine is used to do down sampling by doing binning ray tracing.
  locout is coarse sampling, locint is fine sampling.
  phiin->phiout.
*/
void prop_nongrid_bin(ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP);

/**
   Identify the index of this ray tracing (the combination of input and output types).

   @param[in,out] propdata Ray tracing parameters. ostat is filled from locout->stat if available.
   @return Index of the ray tracing case (1-17), or 0 if propdata is NULL or no case matches.
*/
static int prop_index(propdata_t* propdata){
	if(!propdata) return 0;
	int index=0;
	if(propdata->mapin){
		if(propdata->mapin->iac){
			if(propdata->mapout){
				if(index) error("Invalid\n");
				index=10;
			}
			if(propdata->phiout){
				if(propdata->ptsout){
					if(index) error("Invalid\n");
					index=11;
				}
				if(!propdata->ostat && propdata->locout && propdata->locout->stat){
					propdata->ostat=propdata->locout->stat;
				}
				if(propdata->ostat){
					if(index) error("Invalid\n");
					index=14;
				}else if(propdata->locout){
					if(index) error("Invalid\n");
					index=12;
				}
			}
		} else{
			if(propdata->mapout){
				if(index) error("Invalid\n");
				index=13;
			}
			if(propdata->phiout){
				if(propdata->ptsout){
					if(index) error("Invalid\n");
					index=1;
				}
				if(propdata->locout){
					if(index) error("Invalid\n");
					index=2;
				}
				if(propdata->ostat){
					if(index) error("Invalid\n");
					index=3;
				}
			}
		}
	}
	if(propdata->locin){
		if(propdata->locin->iac){
			if(propdata->locout){
				if(index) error("Invalid\n");
				index=4;
			}
			if(propdata->mapout){
				if(index) error("Invalid\n");
				index=5;
			}
			if(propdata->ptsout){
				if(index) error("Invalid\n");
				index=6;
			}
		} else{
			if(propdata->locout){
				if(index) error("Invalid\n");
				index=7;
			}
			if(propdata->mapout){
				if(index) error("Invalid\n");
				index=8;
			}
			if(propdata->ptsout){
				if(index) error("Invalid\n");
				index=9;
			}
		}
	}
	if(propdata->rot){
		if(index==7){
			index=15;
		}else{
			error("Invalid\n");
		}
	}
	if(propdata->transpose){
		if(index==13){
			index=16;
		}else if(index==3){
			index=17;
		}else{
			error("Invalid\n");
		}
	}
	return index;
}
/**
   Compute the ray tracing geometry from propdata: the displacement
   (displacex, displacey) at the input layer, the amplitude scaling alpha (including
   angle of incidence), and the cone effect scaling factor scale. Fills defaults of
   propdata->alpha (1) and propdata->hs (infinity).

   @param[out] displacex Displacement along x at the input layer (m).
   @param[out] displacey Displacement along y at the input layer (m).
   @param[out] alpha Amplitude scaling including angle of incidence.
   @param[out] scale Cone effect scaling factor.
   @param[in,out] propdata Ray tracing parameters; defaults of alpha and hs are filled in.
   @return 1 if valid, 0 if the layer is above the guide star.
*/
int prop_prep(real* displacex, real* displacey,  real *alpha, real* scale, propdata_t* propdata){
	if(!propdata->alpha) propdata->alpha=1;//default to 1
	if(propdata->hs<=0) propdata->hs=INFINITY;//default to NGS
	const real ht=propdata->mapin?propdata->mapin->ht:propdata->locin->ht;
	const real hc=propdata->mapout?propdata->mapout->ht:(propdata->locout?propdata->locout->ht:0);
	if(hc>propdata->hs || ht>propdata->hs){
		warning("Layer is above guide star\n");
		return 0;
	}
	const real theta=RSS(propdata->thetax, propdata->thetay);
	const real dratio=propdata->mapin?propdata->mapin->dratio:propdata->locin->dratio;
	const real aoi=propdata->mapin?propdata->mapin->aoi:propdata->locin->aoi;
	*alpha=propdata->alpha*cos(theta*dratio+aoi);//angle of incidence effect
	*scale=propdata->hs?(1.-(ht-hc)/(propdata->hs-hc)):1.;
	*displacex=ht*propdata->thetax+*scale*propdata->misregx+propdata->shiftx;
	*displacey=ht*propdata->thetay+*scale*propdata->misregy+propdata->shifty;
	/*if(aoi){
		info_once("aoi=%g, theta=%g, dratio=%g, alpha=%g %g\n", aoi, theta, dratio, propdata->alpha, *alpha);
	} */
	return 1;
}
/**
   A wrapper prop routine that handles all the different cases by calling the
   different routines. Handles threading.

   @param[in,out] propdata Ray tracing parameters; the output OPD is accumulated into. alpha defaults to 1.
   @param[in] start First output index (point, subaperture, or row) to process.
   @param[in] end One past the last output index to process. 0 means all.
*/
void prop_range(propdata_t* propdata, long start, long end){
	if(!propdata) return;
	if(!propdata->alpha) propdata->alpha=1;//0 does not make sense. default to 1.
	int index=prop_index(propdata);
	if(index==0){
		error("Invalid input\n");
		return;
	}
	real displacex, displacey, alpha, scale;
	if(!prop_prep(&displacex, &displacey, &alpha, &scale, propdata)){
		dbg("Layer is above guide star\n");
		return;
	}
	if(propdata->bin){
		switch(index){
		case 7:
			if(start!=0 || (end!=0 && end!=propdata->locout->nloc)){
				error("Binning only support full range.\n");
			}else{
				prop_nongrid_bin(propdata->locin, propdata->phiin,
				propdata->locout, propdata->phiout,
				alpha, displacex, displacey, scale);
			}
			break;
		default:
			error("Binning is only implemented for nongrid.\n");
		}
	}else switch(index){
	case 1:
		prop_grid_pts(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin), propdata->ptsout, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->wrap,
			start, end);
		break;
	case 2:
		prop_grid(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin),propdata->locout, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->wrap,
			start, end);
		break;
	case 3:
		prop_grid_stat(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin),propdata->ostat, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->wrap,
			start, end);
		break;
	case 4:
		prop_nongrid_cubic(propdata->locin, propdata->phiin,
			propdata->locout, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->locin->iac,
			start, end);
		break;
	case 5:
		prop_nongrid_map_cubic(propdata->locin, propdata->phiin,
			propdata->mapout, propdata->phiout?propdata->phiout:P(propdata->mapout),
			alpha, displacex, displacey,
			scale, propdata->locin->iac,
			start, end);
		break;
	case 6:
		prop_nongrid_pts_cubic(propdata->locin, propdata->phiin,
			propdata->ptsout, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->locin->iac,
			start, end);
		break;
	case 7:
		prop_nongrid(propdata->locin, propdata->phiin,
			propdata->locout, propdata->phiout,
			alpha, displacex, displacey,
			scale,
			start, end);
		break;
	case 8:
		prop_nongrid_map(propdata->locin, propdata->phiin,
			propdata->mapout, propdata->phiout?propdata->phiout:P(propdata->mapout),
			alpha, displacex, displacey,
			scale,
			start, end);
		break;
	case 9:
		prop_nongrid_pts(propdata->locin, propdata->phiin,
			propdata->ptsout, propdata->phiout,
			alpha, displacex, displacey,
			scale,
			start, end);
		break;
	case 10:
		prop_grid_map_cubic(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin),propdata->mapout, propdata->phiout?propdata->phiout:P(propdata->mapout),
			alpha, displacex, displacey,
			scale, propdata->mapin->iac,
			start, end);
		break;
	case 11:
		prop_grid_pts_cubic(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin),propdata->ptsout, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->mapin->iac,
			start, end);
		break;
	case 12:
		prop_grid_cubic(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin),propdata->locout, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->mapin->iac,
			start, end);
		break;
	case 13:
		prop_grid_map(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin),propdata->mapout, propdata->phiout?propdata->phiout:P(propdata->mapout),
			alpha, displacex, displacey,
			scale, propdata->wrap, 
			start, end);
		break;
	case 14:
		prop_grid_stat_cubic(propdata->mapin, propdata->phiin?propdata->phiin:P(propdata->mapin),propdata->ostat, propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->mapin->iac,
			start, end);
		break;
	case 15:
		prop_nongrid_rot(propdata->locin, propdata->phiin,
			propdata->locout, propdata->phiout,
			alpha, displacex, displacey,
			scale,
			start, end, propdata->rot);
		break;
	case 16:
		prop_grid_map_transpose((map_t*)propdata->mapin, (real*)(propdata->phiin?propdata->phiin:P(propdata->mapin)),
			(const map_t*)propdata->mapout, (const real*)(propdata->phiout?propdata->phiout:P(propdata->mapout)),
			alpha, displacex, displacey,
			scale, propdata->wrap, 
			start, end);
		break;
	case 17:
		prop_grid_stat_transpose((map_t*)propdata->mapin, (real*)(propdata->phiin?propdata->phiin:P(propdata->mapin)),
			propdata->ostat, (const real*)propdata->phiout,
			alpha, displacex, displacey,
			scale, propdata->wrap,
			start, end);
		break;
	default:
		error("Invalid\n");
	}
}
/**
   Ray tracing as specified by propdata for the full output range. See prop_range().

   @param[in,out] propdata Ray tracing parameters; the output OPD is accumulated into.
*/
void prop(propdata_t* propdata){
	prop_range(propdata, 0, 0);
}
/**
   A unified wrapper of prop_range() for use with thread_t.

   @param[in] data Thread data with data->data pointing to propdata_t and the range in start, end.
   @return NULL.
*/
void* prop_thread(thread_t* data){
	if(!data) return NULL;
	prop_range((propdata_t*)data->data, data->start, data->end);
	return NULL;
}
#define PREPIN_NONGRID(nskip)				\
    /*padding to avoid test boundary*/		 \
    if(!locin->map) loc_create_map_npad(locin, nskip,0,0);	\
    const real dx_in1 = 1./locin->dx;				\
    const real dx_in2 = scale*dx_in1;				\
    const real dy_in1 = 1./locin->dy;				\
    const real dy_in2 = scale*dy_in1;				\
    displacex = (displacex-locin->map->ox)*dx_in1;	\
    displacey = (displacey-locin->map->oy)*dy_in1;	\
    map_t*  map=locin->map;					\
    /*the extent of the loc (nskip only pads a new map)*/\
    const long nxmin=locin->npad;	\
    const long nymin=nxmin;					\
    const long nxmax=locin->map->nx-nxmin-1;	\
    const long nymax=locin->map->ny-nymin-1;	\
    /*-1 because we count from 1 in the map*/\
    const real *phiin0=phiin-1;				\
    long missing=0;				
#define PREPIN_GRID(nskip)			\
    const real dx_in1 = 1./mapin->dx;		\
    const real dx_in2 = scale*dx_in1;		\
    const real dy_in1 = 1./mapin->dy;		\
    const real dy_in2 = scale*dy_in1;		\
    displacex = (displacex-mapin->ox)*dx_in1;	\
    displacey = (displacey-mapin->oy)*dy_in1;	\
    const long nxmin=nskip;					\
    const long nymin=nskip;					\
    const long nxmax  = mapin->nx-nskip-1;	\
    const long nymax  = mapin->ny-nskip-1;	\
    long missing=0; 
#define PREPOUT_LOC							\
    if(!locout) error("locout is NULL!");	\
    const real *px=locout->locx;			\
    const real *py=locout->locy;			\
    if(!end) end=locout->nloc;				\

#define PREPOUT_PTS							\
    const real dxout=pts->dx;				\
    const real dyout=pts->dy;				\
    if(!end) end=pts->nsa;

#define PREPOUT_MAP							\
    const real dxout=mapout->dx;			\
    const real dyout=mapout->dy;			\
    const real ox=mapout->ox;				\
    const real oy=mapout->oy;				\
    const long nxout=NX(mapout);				\
    if(!end) end=NY(mapout);

#define PREPOUT_STAT						\
    const real dxout  = ostat->dx;			\
    if(end==0) end = ostat->ncol;

#define RUNTIME_LINEAR						\
    real dplocx, dplocy;					\
    long nplocx, nplocy, nplocx1, nplocy1;	


#define PREP_CUBIC_PARAM					\
    const real cubicn=1./(1.+2.*cubic_iac);	\
    const real c0=1.*cubicn;				\
    const real c1=(4.*cubic_iac-2.5)*cubicn;\
    const real c2=(1.5-3.*cubic_iac)*cubicn;\
    const real c3=(2.*cubic_iac-0.5)*cubicn;\
    const real c4=(0.5-cubic_iac)*cubicn; 

#define WARN_MISSING(ntot)					\
    do{if(missing>0){						\
		dbg_once("%ld out of %ld points not covered by input screen\n",\
			missing, (long)(ntot));			\
    }}while(0)

#define LINEAR_ADD_NONGRID					\
    long iphi; real tmp=0; real wt=0; real wtsum=0;	\
    wt=(1.-dplocx)*(1.-dplocy);				\
    if(wt>EPS){/*this test fixed to top/right boundary defect*/	\
		if((iphi=labs(loc_map_get(map, nplocx, nplocy)))){/*bounds checked*/\
			tmp+=(phiin0[iphi]*wt);			\
			wtsum+=wt;						\
		}									\
    }										\
    wt=(dplocx)*(1.-dplocy);				\
    if(wt>EPS){								\
		if((iphi=labs(loc_map_get(map, nplocx1, nplocy)))){/*bounds checked*/	\
			tmp+=(phiin0[iphi]*wt);			\
			wtsum+=wt;						\
		}									\
    }										\
    wt=(1.-dplocx)*(dplocy);				\
    if(wt>EPS){								\
		if((iphi=labs(loc_map_get(map, nplocx, nplocy1)))){/*bounds checked*/		\
			tmp+=(phiin0[iphi]*wt);				\
			wtsum+=wt;						\
		}									\
    }										\
    wt=(dplocx)*(dplocy);					\
    if(wt>EPS){								\
		if((iphi=labs(loc_map_get(map, nplocx1, nplocy1)))){/*bounds checked*/\
			tmp+=(phiin0[iphi]*wt);			\
			wtsum+=wt;						\
		}									\
    }										\
    /*Wt use sum(opd*wt)/sum(wt) to avoid edge roll off*/	\
    if(wtsum>EPS) {							\
		phiout[iloc]+=alpha*tmp/wtsum;		\
    }else{									\
		missing++;							\
    }

#define RUNTIME_CUBIC						\
    real dplocx, dplocy, dplocx0, dplocy0;	\
    long nplocx, nplocy;

#define MAKE_CUBIC_COEFF_X					\
    real fx[4];								\
    fx[0]=dplocx0*dplocx0*(c3+c4*dplocx0);	\
    fx[1]=c0+dplocx*dplocx*(c1+c2*dplocx);	\
    fx[2]=c0+dplocx0*dplocx0*(c1+c2*dplocx0);	\
    fx[3]=dplocx*dplocx*(c3+c4*dplocx);		

#define MAKE_CUBIC_COEFF_Y					\
    real fy[4];								\
    fy[0]=dplocy0*dplocy0*(c3+c4*dplocy0);	\
    fy[1]=c0+dplocy*dplocy*(c1+c2*dplocy);	\
    fy[2]=c0+dplocy0*dplocy0*(c1+c2*dplocy0);	\
    fy[3]=dplocy*dplocy*(c3+c4*dplocy);			

/*The stencil is cut at the edge of the grid and the weights renormalized, as
  mkh_cubic(). The weights are negative near the edge of the stencil with iac<0.25.*/
/*The stencil within the grid (0<nplocx<nx-2): the same sums in the same order without branches.*/
#define CUBIC_ADD_INTERIOR					\
    real sum=0, sumwt=0;				\
    const real *restrict phiin2=phiin+(nplocx-1)+nx*(nplocy-1);\
    for(long ky=0; ky<4; ky++){				\
		for(long kx=0; kx<4; kx++){			\
			const real wt=fx[kx]*fy[ky];			\
			const real tmp=phiin2[kx+nx*ky];		\
			const int valid=fabs(wt)>EPS;			\
			sum+=valid?wt*tmp:0;sumwt+=valid?wt:0;	\
		}							\
    }								\
    if(fabs(sumwt)>EPS && sum==sum){					\
		if(fabs(sumwt-1)>EPS) sum/=sumwt;				\
		phiout[iloc]+=alpha*sum;				\
    }

#define CUBIC_ADD_GRID						\
    real sum=0, sumwt=0;				\
    for(long ky=MAX(-1, -nplocy); ky<MIN(3, ny-nplocy); ky++){	\
		for(long kx=MAX(-1, -nplocx); kx<MIN(3, nx-nplocx); kx++){	\
			real wt=fx[kx+1]*fy[ky+1];			\
			if(fabs(wt)>EPS){						\
				real tmp=phiin[(kx+nplocx)+nx*(ky+nplocy)];\
				sum+=wt*tmp;sumwt+=wt;				\
			}							\
		}							\
    }								\
    if(fabs(sumwt)>EPS && sum==sum){					\
		if(fabs(sumwt-1)>EPS) sum/=sumwt;				\
		phiout[iloc]+=alpha*sum;				\
    }

#define CUBIC_ADD_ANY						\
    if(nplocx>0&&nplocx+2<nx&&nplocy>0&&nplocy+2<ny){CUBIC_ADD_INTERIOR}else{CUBIC_ADD_GRID}

#define CUBIC_ADD_NONGRID					\
    real sum=0,sumwt=0;				\
    for(int jy=-1; jy<3; jy++){					\
		for(int jx=-1; jx<3; jx++){				\
			long iphi;						\
			real wt=fx[jx+1]*fy[jy+1];			\
			if(fabs(wt)>EPS){						\
				if((iphi=labs(loc_map_get(map, jx+nplocx, jy+nplocy)))){/*bounds checked*/	\
					sum+=wt*phiin0[iphi];			\
					sumwt+=wt;					\
				}						\
			}							\
		}							\
    }								\
    if(fabs(sumwt)>EPS){						\
		if(fabs(sumwt-1)>EPS) sum/=sumwt;				\
		phiout[iloc]+=alpha*sum;				\
    }

/**
   The two input points along one axis of the bilinear interpolation at index i+f
   (i=floor, 0<=f<1) on a grid of n points, without wrapping. A neighbor outside
   the grid is dropped and the weights are renormalized, as mkh() does: within
   one grid step beyond the edge, both are the edge point (the edge value).

   @param[out] i0 The first input point.
   @param[out] i1 The second input point.
   @param[in] i The integer part of the index.
   @param[in] f The fractional part of the index.
   @param[in] n Number of points of the grid.
   @return 0 if the point is not covered (its weight within the grid is below EPS).
*/
static inline int edge_clamp(long *i0, long *i1, long i, real f, long n){
	if(i>=0&&i<n-1){
		*i0=i; *i1=i+1;
	} else if(i==-1&&f>EPS){
		*i0=*i1=0;
	} else if(i==n-1&&f<1-EPS){
		*i0=*i1=n-1;
	} else{
		return 0;
	}
	return 1;
}
/**
   A building block for ray tracing onto a rectangular block of points
*/

DEF_ENV_FLAG(PROP_GRID_MAP_OPTIM, 1);

#define TRANSPOSE 0
#include "accphi_grid_do.c"
#undef  TRANSPOSE

#define TRANSPOSE 1
#include "accphi_grid_do.c"
#undef  TRANSPOSE

/**
   Propagate OPD defines on grid mapin to coordinate locout.  alpha is the
   scaling of data. displacex, displacy is the displacement of the center of the
   beam on the input grid.  scale is the cone effect.*/
void prop_grid(ARGIN_GRID, ARGOUT_LOC, ARG_PROP_WRAP){
	if(mapin->iac){
		if(wrap) error("wrap=1 is invalid for cubic\n");
		prop_grid_cubic(ARGIN_GRID2, ARGOUT_LOC2, ARG_PROP2, mapin->iac, start, end);
		return;
	}
	PREPIN_GRID(0);
	PREPOUT_LOC;
	(void)nxmin; (void)nymin;
	const long nx=NX(mapin);
	const long ny=NY(mapin);
	for(long iloc=start; iloc<end; iloc++){
		RUNTIME_LINEAR;
		dplocx=myfma(px[iloc], dx_in2, displacex);
		dplocy=myfma(py[iloc], dy_in2, displacey);
		SPLIT(dplocx, dplocx, nplocx);
		SPLIT(dplocy, dplocy, nplocy);
		if(wrap){
			//Comparing integers are faster than floating point numbers.
			while(nplocx<0)
				nplocx+=nx;
			while(nplocx>nxmax)
				nplocx-=nx;
			while(nplocy<0)
				nplocy+=ny;
			while(nplocy>nymax)
				nplocy-=ny;
			nplocx1=(nplocx==nxmax?0:nplocx+1);
			nplocy1=(nplocy==nymax?0:nplocy+1);
		} else if(!edge_clamp(&nplocx, &nplocx1, nplocx, dplocx, nx)||!edge_clamp(&nplocy, &nplocy1, nplocy, dplocy, ny)){
			//within one step beyond the edge, the edge value (renormalized weights)
			missing++;
			continue;
		}
		const real m00=phiin[nplocx +nx*nplocy];
		const real m10=phiin[nplocx1+nx*nplocy];
		const real m01=phiin[nplocx +nx*nplocy1];
		const real m11=phiin[nplocx1+nx*nplocy1];
		phiout[iloc]+=alpha*((m00+(m10-m00)*dplocx)*(1.-dplocy)
							+(m01+(m11-m01)*dplocx)*    dplocy);
	}
	WARN_MISSING(end-start);
}

/**
   Propagate OPD defines on coordinate locin to coordinate locout.  This is the
   <em>slowest</em>. alpha is the scaling of data. displacex, displacy is the
   displacement of the center of the beam on the input grid.  scale is the cone
   effect. See prop_grid() for definition of other parameters.*/
void prop_nongrid(ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP_NOWRAP){
	if(locin->iac){
		prop_nongrid_cubic(ARGIN_NONGRID2, ARGOUT_LOC2, ARG_PROP2, locin->iac, start, end);
		return;
	}
	PREPIN_NONGRID(0);
	PREPOUT_LOC;
//OMP_TASK_FOR(2)
	for(long iloc=start; iloc<end; iloc++){
		RUNTIME_LINEAR;
		dplocx=myfma(px[iloc], dx_in2, displacex);
		dplocy=myfma(py[iloc], dy_in2, displacey);
		//Boundary check is performed in LINEAR_ADD_NONGRID
		SPLIT(dplocx, dplocx, nplocx);
		SPLIT(dplocy, dplocy, nplocy);
		nplocx1=nplocx+1;
		nplocy1=nplocy+1;
		LINEAR_ADD_NONGRID;
	}
	WARN_MISSING(end-start);
}
/**
   Propagate OPD defines on locin to locout with rotation. locout is rotated by
   theta CW which means OPD is rotated CCW by theta. alpha is the scaling of
   data. displacex, displacy is the displacement of the center of the beam on
   the input grid.  scale is the cone effect. See prop_grid() for definition of
   other parameters. If locin->iac is set (cubic influence function), only
   theta=0 is supported (it errors out otherwise) and prop_nongrid_cubic() is used.

   @param[in] theta Rotation angle (radian).
*/
void prop_nongrid_rot(ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP_NOWRAP, real theta){
	if(locin->iac){
		if(theta){
			error("Rotation is not implemented for cubic influence function.\n");
		}
		prop_nongrid_cubic(ARGIN_NONGRID2, ARGOUT_LOC2, ARG_PROP2, locin->iac, start, end);
		return;
	}
	PREPIN_NONGRID(0);
	PREPOUT_LOC;
	real ct=cos(theta);//rotate coordinate CCW (points -CCW).
	real st=sin(theta);
//OMP_TASK_FOR(2)
	for(long iloc=start; iloc<end; iloc++){
		RUNTIME_LINEAR;
		real x2=px[iloc]*ct+py[iloc]*st;
		real y2=-px[iloc]*st+py[iloc]*ct;
		dplocx=myfma(x2, dx_in2, displacex);
		dplocy=myfma(y2, dy_in2, displacey);
		//Boundary check is performed in LINEAR_ADD_NONGRID
		SPLIT(dplocx, dplocx, nplocx);
		SPLIT(dplocy, dplocy, nplocy);
		nplocx1=nplocx+1;
		nplocy1=nplocy+1;
		LINEAR_ADD_NONGRID;
	}
	WARN_MISSING(end-start);
}
/**
   Propagate OPD defines on coordinate locin to grid mapout. alpha is the
   scaling of data. displacex, displacy is the displacement of the center of the
   beam on the input grid.  scale is the cone effect. */
void prop_nongrid_map(ARGIN_NONGRID,
	ARGOUT_MAP,
	ARG_PROP_NOWRAP
){
	if(locin->iac){
		prop_nongrid_map_cubic(ARGIN_NONGRID2, ARGOUT_MAP2, ARG_PROP2, locin->iac, start, end);
		return;
	}
	PREPIN_NONGRID(0);
	PREPOUT_MAP;
//OMP_TASK_FOR(2)	
	for(long iy=start; iy<end; iy++){
		RUNTIME_LINEAR;
		dplocy=myfma(oy+iy*dyout, dy_in2, displacey);
		//within one step beyond the edge, LINEAR_ADD_NONGRID renormalizes the weights
		if(dplocy>nymin-1&&dplocy<nymax+1){
			SPLIT(dplocy, dplocy, nplocy);
			nplocy1=nplocy+1;
			for(long ix=0; ix<nxout; ix++){
				long iloc=ix+iy*nxout;
				dplocx=myfma(ox+ix*dxout, dx_in2, displacex);
				if(dplocx>nxmin-1&&dplocx<nxmax+1){
					SPLIT(dplocx, dplocx, nplocx);
					nplocx1=nplocx+1;
					LINEAR_ADD_NONGRID;
				} else{
					missing++;
				}
			}
		} else{
			missing++;
		}
	}
	WARN_MISSING((end-start)*nxout);//will always be triggered.
}
/**
   Propagate OPD defines on coordinate locin to subapertures pts. alpha is the
   scaling of data. displacex, displacy is the displacement of the center of the
   beam on the input grid.  scale is the cone effect. See prop_groid().*/
void prop_nongrid_pts(ARGIN_NONGRID, ARGOUT_PTS, ARG_PROP_NOWRAP){
	if(locin->iac){
		prop_nongrid_pts_cubic(ARGIN_NONGRID2, ARGOUT_PTS2, ARG_PROP2, locin->iac, start, end);
		return;
	}
	PREPIN_NONGRID(0);
	PREPOUT_PTS;
//OMP_TASK_FOR(2)	
	for(long isa=start; isa<end; isa++){
		RUNTIME_LINEAR;
		const long iloc0=isa*pts->nxsa*pts->nysa;
		const real ox=pts->origx[isa];
		const real oy=pts->origy[isa];
		for(int iy=0; iy<pts->nysa; iy++){
			long iloc=iloc0+iy*pts->nxsa-1;
			dplocy=myfma(oy+iy*dyout, dy_in2, displacey);
			//within one step beyond the edge, LINEAR_ADD_NONGRID renormalizes the weights
			if(dplocy>nymin-1&&dplocy<nymax+1){
				SPLIT(dplocy, dplocy, nplocy);
				nplocy1=nplocy+1;
				for(int ix=0; ix<pts->nxsa; ix++){
					iloc++;
					dplocx=myfma(ox+ix*dxout, dx_in2, displacex);
					if(dplocx>nxmin-1&&dplocx<nxmax+1){
						SPLIT(dplocx, dplocx, nplocx);
						nplocx1=nplocx+1;
						LINEAR_ADD_NONGRID;
					} else{
						missing++;
					}
				}
			} else{
				missing++;
			}
		}
	}
	WARN_MISSING((end-start)*pts->nxsa*pts->nysa);
}


/**
   Propagate OPD defines on grid mapin to coordinate locout with cubic influence
   functions.  alpha is the scaling of data. displacex, displacy is the
   displacement of the center of the beam on the input grid.  scale is the cone
   effect. Points within the input grid are covered; the stencil is cut at its
   edge and the weights renormalized, as mkh_cubic().
*/
void prop_grid_cubic(ARGIN_GRID, ARGOUT_LOC, ARG_PROP_CUBIC){
	PREPIN_GRID(0);
	(void)nymin;
	PREPOUT_LOC;
	PREP_CUBIC_PARAM;
	const long nx=NX(mapin);
	const long ny=NY(mapin);
	for(long iloc=start; iloc<end; iloc++){
		RUNTIME_CUBIC;
		dplocx=myfma(px[iloc], dx_in2, displacex);
		dplocy=myfma(py[iloc], dy_in2, displacey);
		if(dplocx>=nxmin&&dplocx<=nxmax&&dplocy>=nxmin&&dplocy<=nymax){
			SPLIT(dplocx, dplocx, nplocx);
			SPLIT(dplocy, dplocy, nplocy);
			dplocy0=1.-dplocy;
			MAKE_CUBIC_COEFF_Y;
			dplocx0=1.-dplocx;
			MAKE_CUBIC_COEFF_X;
			CUBIC_ADD_ANY;
		} else{
			missing++;
		}
	}
	WARN_MISSING(end-start);
}
/**
   Propagate OPD defines on grid mapin to coordinate locout with cubic influence
   functions.  alpha is the scaling of data. displacex, displacy is the
   displacement of the center of the beam on the input grid.  scale is the cone
   effect. Points within the input grid are covered; the stencil is cut at its
   edge and the weights renormalized, as mkh_cubic().
*/
void prop_grid_pts_cubic(ARGIN_GRID,
	ARGOUT_PTS,
	ARG_PROP_CUBIC
){
	PREPIN_GRID(0);
	PREPOUT_PTS;
	PREP_CUBIC_PARAM;
	const long nx=NX(mapin);
	const long ny=NY(mapin);
	for(long isa=start; isa<end; isa++){
		RUNTIME_CUBIC;
		const long iloc0=isa*pts->nxsa*pts->nysa;
		const real ox=pts->origx[isa];
		const real oy=pts->origy[isa];

		for(int iy=0; iy<pts->nysa; iy++){
			long iloc=iloc0+iy*pts->nxsa-1;
			dplocy=myfma(oy+iy*dyout, dy_in2, displacey);
			if(dplocy>=nymin&&dplocy<=nymax){
				SPLIT(dplocy, dplocy, nplocy);
				dplocy0=1.-dplocy;
				MAKE_CUBIC_COEFF_Y;
				for(int ix=0; ix<pts->nxsa; ix++){
					iloc++;
					dplocx=myfma(ox+ix*dxout, dx_in2, displacex);
					if(dplocx>=nxmin&&dplocx<=nxmax){
						SPLIT(dplocx, dplocx, nplocx);
						dplocx0=1.-dplocx;
						MAKE_CUBIC_COEFF_X;
						CUBIC_ADD_ANY;
					} else{
						missing++;
					}
				}
			} else{
				missing++;
			}
		}
	}
	WARN_MISSING((end-start)*pts->nxsa*pts->nysa);
}
/**
   like prop_grid_map() but with cubic influence functions. cubic_iac is the
   inter-actuator-coupling. */
void prop_grid_map_cubic(ARGIN_GRID, ARGOUT_MAP, ARG_PROP_CUBIC){
	PREPIN_GRID(0);
	PREPOUT_MAP;
	PREP_CUBIC_PARAM;
	const long nx=NX(mapin);
	const long ny=NY(mapin);
	for(long iy=start; iy<end; iy++){
		RUNTIME_CUBIC;
		dplocy=myfma(oy+iy*dyout, dy_in2, displacey);
		if(dplocy>=nymin&&dplocy<=nymax){
			SPLIT(dplocy, dplocy, nplocy);
			dplocy0=1.-dplocy;
			MAKE_CUBIC_COEFF_Y;
			for(long ix=0; ix<nxout; ix++){
				long iloc=ix+iy*nxout;//output index
				dplocx=myfma(ox+ix*dxout, dx_in2, displacex);
				if(dplocx>=nxmin&&dplocx<=nxmax){
					SPLIT(dplocx, dplocx, nplocx);
					dplocx0=1.-dplocx;
					MAKE_CUBIC_COEFF_X;
					CUBIC_ADD_ANY;
				} else{
					missing++;
				}
			}
		} else{
			missing++;
		}
	}
	WARN_MISSING((end-start)*nxout);
}
/**
   like prop_grid_stat() but with cubic influence function.
*/
void prop_grid_stat_cubic(ARGIN_GRID,
	ARGOUT_STAT,
	ARG_PROP_CUBIC
){
	PREPIN_GRID(0);
	PREPOUT_STAT;
	PREP_CUBIC_PARAM;
	const long nx=NX(mapin);
	const long ny=NY(mapin);
	for(long icol=start; icol<end; icol++){
		RUNTIME_CUBIC;
		dplocy=myfma(ostat->cols[icol].ystart, dy_in2, displacey);
		if(dplocy>=nymin&&dplocy<=nymax){
			SPLIT(dplocy, dplocy, nplocy);
			dplocy0=1.-dplocy;
			MAKE_CUBIC_COEFF_Y;
			long nxout=ostat->cols[icol+1].pos-ostat->cols[icol].pos;
			for(long ix=0; ix<nxout; ix++){
				long iloc=ostat->cols[icol].pos+ix;//output index.
				dplocx=myfma(ostat->cols[icol].xstart+ix*dxout, dx_in2, displacex);
				if(dplocx>=nxmin&&dplocx<=nxmax){
					SPLIT(dplocx, dplocx, nplocx);
					dplocx0=1.-dplocx;
					MAKE_CUBIC_COEFF_X;
					CUBIC_ADD_ANY;
				} else{
					missing++;
				}
			}
			WARN_MISSING(nxout);
		} else{
			missing++;
		}
	}
}
/**
   like prop_nongrid() but with cubic influence functions. cubic_iac is the
   inter-actuator coupling. Consider embed the input into a map_t and call
   prop_grid_cubic instead, which is must faster.
*/
void prop_nongrid_cubic(ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP_CUBIC){
	PREPIN_NONGRID(1);
	PREPOUT_LOC;
	PREP_CUBIC_PARAM;
	for(long iloc=start; iloc<end; iloc++){
		RUNTIME_CUBIC;
		dplocy=myfma(py[iloc], dy_in2, displacey);
		dplocx=myfma(px[iloc], dx_in2, displacex);
		if(dplocy>=nymin&&dplocy<=nymax&&dplocx>=nxmin&&dplocx<=nxmax){
			SPLIT(dplocx, dplocx, nplocx);
			SPLIT(dplocy, dplocy, nplocy);
			dplocy0=1.-dplocy;
			MAKE_CUBIC_COEFF_Y;
			dplocx0=1.-dplocx;
			MAKE_CUBIC_COEFF_X;
			CUBIC_ADD_NONGRID;
		} else{
			missing++;
		}
	}
	WARN_MISSING(end-start);
}
/**
   like prop_nongrid_pts() but with cubic influence functions. cubic_iac is the
   inter-actuator-coupling.  */
void prop_nongrid_pts_cubic(ARGIN_NONGRID, ARGOUT_PTS, ARG_PROP_CUBIC){
	PREPIN_NONGRID(1);
	PREPOUT_PTS;
	PREP_CUBIC_PARAM;
	for(long isa=start; isa<end; isa++){
		RUNTIME_CUBIC;
		const long iloc0=isa*pts->nxsa*pts->nysa;
		const real ox=pts->origx[isa];
		const real oy=pts->origy[isa];
		for(int iy=0; iy<pts->nysa; iy++){
			long iloc=iloc0+iy*pts->nxsa-1;
			dplocy=myfma(oy+iy*dyout, dy_in2, displacey);
			if(dplocy>=nymin&&dplocy<=nymax){
				SPLIT(dplocy, dplocy, nplocy);
				dplocy0=1.-dplocy;
				MAKE_CUBIC_COEFF_Y;
				for(int ix=0; ix<pts->nxsa; ix++){
					iloc++;
					dplocx=myfma(ox+ix*dxout, dx_in2, displacex);
					if(dplocx>=nxmin&&dplocx<=nxmax){
						SPLIT(dplocx, dplocx, nplocx);
						dplocx0=1.-dplocx;
						MAKE_CUBIC_COEFF_X;
						CUBIC_ADD_NONGRID;
					} else{
						missing++;
					}
				}
			} else{
				missing++;
			}
		}
	}
	WARN_MISSING((end-start)*pts->nxsa*pts->nysa);
}
/**
   like prop_nongrid_map() but with cubic influence functions. cubic_iac is the
   inter-actuator-coupling. */
void prop_nongrid_map_cubic(ARGIN_NONGRID, ARGOUT_MAP, ARG_PROP_CUBIC){
	PREPIN_NONGRID(1);
	PREPOUT_MAP;
	PREP_CUBIC_PARAM;
	for(long iy=start; iy<end; iy++){
		RUNTIME_CUBIC;
		dplocy=myfma(oy+iy*dyout, dy_in2, displacey);
		if(dplocy>=nymin&&dplocy<=nymax){
			SPLIT(dplocy, dplocy, nplocy);
			dplocy0=1.-dplocy;
			MAKE_CUBIC_COEFF_Y;
			for(long ix=0; ix<nxout; ix++){
				long iloc=ix+iy*nxout;
				dplocx=myfma(ox+ix*dxout, dx_in2, displacex);
				if(dplocx>=nxmin&&dplocx<=nxmax){
					SPLIT(dplocx, dplocx, nplocx);
					dplocx0=1.-dplocx;
					MAKE_CUBIC_COEFF_X;
					CUBIC_ADD_NONGRID;
				} else{
					missing++;
				}
			}
		} else{
			missing++;
		}
	}
	WARN_MISSING((end-start)*nxout);//will always be triggered
}

/**
   The following routine is used to do down sampling by doing binning ray
   tracing using reverse interplation.  locout is coarse sampling, locin is fine
   sampling. phiout is the destination OPD. The weightings are obtained by
   interpolating from locout to locin, but the OPD are reversed computed. Simply
   replace prop_nongrid by prop_nongrid_bin without changing arguments, except
   removing start, end, will do the same ray tracing using reverse interpolation
   (binning).

   2011-04-27: Revised usage of alpha, displacex/y so that the result agrees with
   prop_nongrid when used in the same situation. Report missing does not make
   sense here since locin is usually bigger than locout.

   2014-06-04: Notice that this operation is not direct transpose of
   prop_nongrid() to avoid accumulate bumps around the edge.
*/
void prop_nongrid_bin(ARGIN_NONGRID, ARGOUT_LOC, ARG_PROP){
	if(locout->dx<locin->dx){
		error("This routine is designed for down sampling.\n");
	}
	loc_create_map_npad(locout, 1, 0, 0);
	real dplocx, dplocy;
	long nplocx, nplocy, nplocx1, nplocy1;
	const long nxmin=locout->npad;
	const long nymin=locout->npad;
	const long nxmax=locout->map->nx-nxmin-1;
	const long nymax=locout->map->ny-nymin-1;
	/*notice inverse of scale. */
	const real dx_out1=1./locout->dx;
	const real dx_out2=(1./scale)*dx_out1;
	const real dy_out1=1./locout->dy;
	const real dy_out2=(1./scale)*dy_out1;
	/*notice negative sign in displacex/y. */
	displacex=(-displacex/scale-locout->map->ox)*dx_out1;
	displacey=(-displacey/scale-locout->map->oy)*dy_out1;
	const real* px=locin->locx;
	const real* py=locin->locy;
	/*Scale alpha to cancel out scaling */
	real alpha2=alpha*(locin->dx/locout->dx/scale)*(locin->dy/locout->dy/scale);
	long iphi1, iphi2, iphi3, iphi4;
	map_t* map=locout->map;
	/*-1 because we count from 1 in the map. */
	real* phiout0=phiout-1;
	for(long iloc=0; iloc<locin->nloc; iloc++){
		dplocy=myfma(py[iloc], dy_out2, displacey);
		dplocx=myfma(px[iloc], dx_out2, displacex);

		SPLIT(dplocx, dplocx, nplocx);
		SPLIT(dplocy, dplocy, nplocy);
		if(nplocy>=nymin&&nplocy<nymax&&nplocx>=nxmin&&nplocx<nxmax){
			nplocx1=nplocx+1;
			nplocy1=nplocy+1;

			/*only proceed if all four points exist, otherwise we run the risk
			 * of accumulating edge results beyond the map to within the map. */
			iphi1=P(map, nplocx, nplocy);
			iphi2=P(map, nplocx1, nplocy);
			iphi3=P(map, nplocx, nplocy1);
			iphi4=P(map, nplocx1, nplocy1);
			if(iphi1>0&&iphi2>0&&iphi3>0&&iphi4>0){
				phiout0[iphi1]+=alpha2*(phiin[iloc]*(1.-dplocx)*(1.-dplocy));
				phiout0[iphi2]+=alpha2*(phiin[iloc]*(dplocx)*(1.-dplocy));
				phiout0[iphi3]+=alpha2*(phiin[iloc]*(1.-dplocx)*(dplocy));
				phiout0[iphi4]+=alpha2*(phiin[iloc]*(dplocx)*(dplocy));
			}
		}
	}
}
