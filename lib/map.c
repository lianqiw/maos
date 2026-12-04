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
#include "../math/mathdef.h"
#include "map.h"
/**
   Convert a dmat in place to map object. Ensure that the type is properly
   initialized. Keywords, if present, are parsed into the map fields.

   @param[in,out] A Input dmat object. It is reallocated in place and must no longer be used.
   @return The converted map_t, which takes over A; NULL if A is NULL or not a real matrix.
*/
map_t* map_convert(dmat *A){
	if(!A || A->id!=M_REAL) return NULL;
	map_t* map=myrecalloc(A, dmat, map_t);
	map->id=M_MAP;
	map->make_keywords=map_make_keywords;
	if(map->keywords) map_parse_keywords(map); 
	return map;
}
/**
   map_convert() with the signature required by cellconvert().

   @param[in,out] A Input dmat object as cell*. See map_convert().
   @return The converted map_t as cell*.
*/
cell* map_convert_cell(cell* A){
	return (cell*)map_convert(dmat_cast(A));
}

/**
   Convert a dmat in place to rmap object. Ensure that the type is properly
   initialized. Keywords, if present, are parsed into the rmap fields.

   @param[in,out] A Input dmat object. It is reallocated in place and must no longer be used.
   @return The converted rmap_t, which takes over A; NULL if A is NULL or not a real matrix.
*/
rmap_t* rmap_convert(dmat* A){
	if(!A || A->id!=M_REAL) return NULL;
	rmap_t* map=myrecalloc(A, dmat, rmap_t);
	map->id=M_RMAP;
	map->make_keywords=rmap_make_keywords;
	if(map->keywords) rmap_parse_keywords(map);
	return map;
}
/**
   create a new map_t object with zero data and origin at the center.

   @param[in] nx Number of points along x.
   @param[in] ny Number of points along y.
   @param[in] dx Sampling along x (m).
   @param[in] dy Sampling along y (m).
   @return Newly allocated map; the caller frees it with mapfree().
*/
map_t* mapnew(long nx, long ny, real dx, real dy){
	map_t* map=map_convert(dnew(nx, ny));
	map->ht=0;
	map->dx=dx;
	map->dy=dy;
	map->ox=-(map->nx/2)*map->dx;
	map->oy=-(map->ny/2)*map->dy;
	map->vx=0;
	map->vy=0;
	map->iac=0;
	map->dratio=0;
	map->aoi=0;
	return map;
}
/**
   Create a new map_t object from existing one. The metadata is copied and the
   data is set to zero.

   @param[in] A Map to copy dimension and metadata from.
   @return Newly allocated map; the caller frees it with mapfree(). NULL if A is empty.
*/
map_t* map_new_like(const map_t* A){
	if(isempty(A)) return NULL;
	map_t* map=mapnew(A->nx, A->ny, A->dx, A->dy);
	map->ht=A->ht;
	map->ox=A->ox;
	map->oy=A->oy;
	map->vx=A->vx;
	map->vy=A->vy;
	map->iac=A->iac;
	map->dratio=A->dratio;
	map->aoi=A->aoi;
	return map;
}
/**
   Create a new map_t that references (shares) the data of in and copies its
   metadata. Free with mapfree().

   @param[in] in Map to reference.
   @return Newly allocated map header sharing data with in; NULL if in is empty.
*/
map_t* mapref(const map_t* in){
	if(isempty(in)) return NULL;
	map_t* out=map_convert(dref(in->dmat));
	memcpy((char*)out+sizeof(dmat), (char*)in+sizeof(dmat), sizeof(map_t)-sizeof(dmat));
	return out;
}
/**
   Create a deep copy of map_t, including data and metadata.

   @param[in] in Map to copy.
   @return Newly allocated map; the caller frees it with mapfree(). NULL if in is empty.
*/
map_t* mapdup(const map_t* in){
	if(isempty(in)) return NULL;
	map_t* out=map_convert(ddup(in->dmat));
	memcpy((char*)out+sizeof(dmat), (char*)in+sizeof(dmat), sizeof(map_t)-sizeof(dmat));
	return out;
}

/**
   Create a circular aperture centered on the origin of map_t.

   @param[in,out] map Map to add the circle to.
   @param[in] r Radius of the circle (m).
   @param[in] val Value to add inside the circle.
*/
void map_circle_add(map_t* map, real r, real val){
	if(isempty(map)) return;
	dcircle(DMAT(map), (-map->ox), (-map->oy), map->dx, map->dy, r, val);
}

/**
   Find the inner and outer diameter of an amplitude map contained in map_t.

   @param[out] d Outer diameter (m).
   @param[out] din Inner diameter (m).
   @param[in] map Amplitude map.
*/
void map_d_din(real* d, real* din, const map_t* map){
	if(isempty(map)||!d||!din) return;
	real r2min=INFINITY, r2max=0;
	for(long iy=0; iy<map->ny; iy++){
		real y=iy*map->dy+map->oy;
		for(long ix=0; ix<map->nx; ix++){
			if(P(map, ix, iy)>EPS){
				real x=ix*map->dx+map->ox;
				real r2=x*x+y*y;
				if(r2>r2max) r2max=r2;
				if(r2<r2min) r2min=r2;
			}
		}
	}
	*d=sqrt(r2max)*2;
	*din=sqrt(r2min)*2;
}

/**
   create a metapupil map, with size nx*ny, origin at (ox,oy), sampling of dx, dy,
   height of ht, that can cover all the directions specified in dirs

   offset: distance in pixel from the point closest to the origin to origin (right side).
   0: there is a point on the origin.
   1/2: the closest point to origin is 1/2 pixel.

   pad!=0: round nx, ny to power of 2.

   @param[out] mapout Newly allocated map with 1 inside the covered area; the caller frees it. Skipped if NULL.
   @param[out] nxout Number of points along x. Skipped if NULL.
   @param[out] nyout Number of points along y. Skipped if NULL.
   @param[in] dirs All directions to cover, with rows (thetax, thetay, hs, hc). Required if ht0 is not 0.
   @param[in] D Diameter (m).
   @param[in] ht0 Conjugation height (m).
   @param[in] dx Sampling along x (m).
   @param[in] dy Sampling along y (m).
   @param[in] offset Fractional offset of point closest from origin, between [0, 1).
   @param[in] guard Width of guard area (m).
   @param[in] ninx Suggested size along x. 0 to use the minimal size.
   @param[in] niny Suggested size along y. 0 to use the minimal size.
   @param[in] pad Increase nx, ny to power of 2.
   @param[in] square 1: Full square grid, 2: circular, 0: minimal.
*/
void map_metapupil(map_t** mapout, long* nxout, long* nyout, const dmat* dirs, real D, real ht0, real dx, real dy,
	real offset, real guard, long ninx, long niny, int pad, int square){
	const real R=D/2;
	real ox=0, oy=0;
	long nx, ny;
	real maxR=0;//maximum R of all the foot prints
	{
		real minx=-R-guard, miny=-R-guard, maxx=R+guard, maxy=R+guard;
		if(dirs && ht0!=0){
			if(dirs->nx<4||dirs->ny<=0){
				error("dirs should have no less than 4 rows and positive number of cols.\n");
				if(nxout) *nxout=0;
				if(nyout) *nyout=0;
				return;
			}
			for(int idir=0; idir<dirs->ny; idir++){
				real ht=ht0-P(dirs,3, idir);//hc
				real RR=(1.-ht/P(dirs, 2, idir))*R+guard;
				const real xc=(P(dirs, 0, idir)*ht);
				const real yc=(P(dirs, 1, idir)*ht);
				real sx1=xc-RR;
				real sx2=xc+RR;
				real sy1=yc-RR;
				real sy2=yc+RR;
				//Need to work when ht<0;
				if(sx1<minx) minx=sx1;
				if(sx1>maxx) maxx=sx1;
				if(sx2<minx) minx=sx2;
				if(sx2>maxx) maxx=sx2;
				if(sy1<miny) miny=sy1;
				if(sy1>maxy) maxy=sy1;
				if(sy2<miny) miny=sy2;
				if(sy2>maxy) maxy=sy2;
				maxR=MAX(maxR, RR+sqrt(xc*xc+yc*yc));

			}
			//info("range is %g, %g; %g, %g, maxR=%g\n", minx, maxx, miny, maxy, maxR);
		}else if(ht0!=0){
			error("if ht0 is not 0, dirs must be set\n");
		}
		ox=floor(minx/dx)*dx;//round
		nx=ceil((maxx-ox)/dx)+1;
		oy=floor(miny/dy)*dy;
		ny=ceil((maxy-oy)/dy)+1;
		//info("ox=%g, oy=%g, nx=%ld, ny=%ld\n", ox, oy, nx, ny);
	}
	if(!maxR) maxR=R;
	if(square){//make it a square grid.
		ox=oy=MIN(ox,oy);
		nx=ny=MAX(nx,ny);
	}
	/*ajust central point offset*/
	offset=offset-floor(offset);//between 0 and 1
	if(offset){
		ox-=offset*dx; nx++;
		oy-=offset*dy; ny++;
	}
	if(pad){/*pad to power of 2 */
		long nx2=1<<iceil(log2((real)nx));
		long ny2=1<<iceil(log2((real)ny));
		ox-=(nx2-nx)/2*dx;
		oy-=(ny2-ny)/2*dy;
		nx=nx2;
		ny=ny2;
	}
	if(ninx){
		if(ninx<nx) warning("ninx=%ld is too small. need %ld\n", ninx, nx);
		ox-=(ninx-nx)/2*dx;
		nx=ninx;
	}
	if(niny){
		if(niny<ny)  warning("niny=%ld is too small. need %ld\n", niny, ny);
		oy-=(niny-ny)/2*dy;
		ny=niny;
	}
	if(nxout)
		*nxout=nx;
	if(nyout)
		*nyout=ny;
	if(mapout){
		*mapout=mapnew(nx, ny, dx, dy);
		(*mapout)->ox=ox;
		(*mapout)->oy=oy;
		(*mapout)->ht=ht0;
		dmat* dmap=DMAT((*mapout));
		if(square==1){/**Only want square grid*/
			dset(dmap, 1);
		}else if(square==2){
			dcircle(dmap, -ox, -oy, dx, dy, maxR, 1);
		} else if(square==0){/*Want non square grid*/
			if(dirs){
				for(int idir=0; idir<dirs->ny; idir++){
					real ht=ht0-P(dirs, 3, idir);
					real sx=-ox+(P(dirs, 0, idir)*ht);
					real sy=-oy+(P(dirs, 1, idir)*ht);
					real RR=R*(1.-ht/P(dirs, 2, idir))+guard;
					dcircle(dmap, sx, sy, dx, dy, RR, 1);
				}
			}else{
				dcircle(dmap, -ox, -oy, dx, dy, R, 1);
			}
			for(int i=0; i<nx*ny; i++){
				P(dmap,i)=(P(dmap,i))>1.e-15?1:0;
			}
		}else{
			error("square has wrong entry: %d. 0, 1, or 2 expected.\n", square);
		}
	}
}

/**
   parse keywords for map_t. 
   keywords are used to specify parameters:
   - the sampling (dx or D; strong recommended; default to 1/64; also specify dy if spacing is different.),
   - layer heiht (default to 0),
   - frozen flow speed (vx, vy)
   - origin (ox, oy; will use nx/2*dx or ny/2*dy if not specified)
   - for DM grid only: inter-actuator-coupling (iac)

   @param[in,out] map Map whose fields are set from its keywords.
*/
void map_parse_keywords(map_t* map){
	if(!map || map->id!=M_MAP || !map->keywords) return;
	const char* keywords=map->keywords;
	map->ox=search_keyword_num(keywords, "ox");
	map->oy=search_keyword_num(keywords, "oy");
	map->dx=search_keyword_num(keywords, "dx");
	map->dy=search_keyword_num(keywords, "dy");
	map->ht=search_keyword_num_default(keywords, "h", 0);
	map->vx=search_keyword_num_default(keywords, "vx", 0);
	map->vy=search_keyword_num_default(keywords, "vy", 0);
	map->iac=search_keyword_num_default(keywords, "iac", 0);
	map->dratio=search_keyword_num_default(keywords, "dratio", 0);
	map->aoi=search_keyword_num_default(keywords, "aoi", 0);
	real D=search_keyword_num(keywords, "D");
	real offset=search_keyword_num_default(keywords, "offset",0);

	if(isnan(map->dx)){
		if(isnan(D)){
			map->dx=1./64.;
			warning_once("dx and D are not specified. Set dx, dy to 1/%g.\n", 1./map->dx);
		}else{
			map->dx=D/map->nx;
			dbg2("dx is not specified, but D is. Set dx, dy to 1/%g.\n", 1/map->dx);
		}
	}
	if(isnan(map->dy)){
		map->dy=map->dx;
	}
	if(isnan(map->ox)){
		map->ox=(-map->nx/2+offset)*map->dx;
		dbg2("ox is not specified. set to %g\n", map->ox);
	}
	if(isnan(map->oy)){
		map->oy=(-map->ny/2+offset)*map->dy;
		dbg2("oy is not specified. set to %g\n", map->oy);
	}
}

/**
    Parse keywords for rmap_t.

  	keywords are used to specify parameters:
    - the sampling (dx or D; strong recommended; default to 1/64; also specify dy if spacing is different.),
    - origin (ox, oy; will use nx/2*dx or ny/2*dy if not specified)
    - txdeg, dydeg: tilt of surface in degree wrt beam. only 1 can be less than 90 degree.
	- ftel:  focal length of the telescope
	- fexit: distance from exit pupil to focus
	- fsurf  distance from surface to focu

   @param[in,out] map Map whose fields are set from its keywords.
*/
void rmap_parse_keywords(rmap_t* map){
	if(!map || map->id!=M_RMAP || !map->keywords) return;
	const char *keywords=map->keywords;
	map->ox=search_keyword_num(keywords, "ox");
	map->oy=search_keyword_num(keywords, "oy");
	map->dx=search_keyword_num(keywords, "dx");
	map->dy=search_keyword_num(keywords, "dy");
	map->txdeg=search_keyword_num(keywords, "txdeg");
	map->tydeg=search_keyword_num(keywords, "tydeg");
	map->ftel=search_keyword_num(keywords, "ftel");
	map->fexit=search_keyword_num(keywords, "fexit");
	map->fsurf=search_keyword_num(keywords, "fsurf");
	if(isnan(map->ox)||isnan(map->oy)||isnan(map->dx)||isnan(map->dy)||isnan(map->fsurf)){
		error("valid header is needed to construct rmap_t\n");
	}
}

/**
   convert fields to keyword string

   @param[in,out] p map_t whose keywords are regenerated. Ignored if not a map_t.
*/
void map_make_keywords(cell* p){
	if(!p || p->id!=M_MAP) return;
	map_t *map=(map_t *)p;
	if(map->keywords) free(map->keywords);
	char keywords[1024];
	int nk=snprintf(keywords, sizeof(keywords), "ox=%.15g\noy=%.15g\ndx=%.15g\ndy=%.15g\nh=%.15g\nvx=%.15g\nvy=%.15g\n",
		map->ox, map->oy, map->dx, map->dy, map->ht, map->vx, map->vy);
	//DM grid only parameters that are parsed by map_parse_keywords.
	if(map->iac&&nk>0&&nk<(int)sizeof(keywords)){
		nk+=snprintf(keywords+nk, sizeof(keywords)-nk, "iac=%.15g\n", map->iac);
	}
	if(map->dratio&&nk>0&&nk<(int)sizeof(keywords)){
		nk+=snprintf(keywords+nk, sizeof(keywords)-nk, "dratio=%.15g\n", map->dratio);
	}
	if(map->aoi&&nk>0&&nk<(int)sizeof(keywords)){
		nk+=snprintf(keywords+nk, sizeof(keywords)-nk, "aoi=%.15g\n", map->aoi);
	}
	map->keywords=strdup(keywords);
}

/**
   convert fields to keyword string

   @param[in,out] p rmap_t whose keywords are regenerated. Ignored if not a rmap_t.
*/
void rmap_make_keywords(cell* p){
	if(!p || p->id!=M_RMAP) return;
	rmap_t* map=(rmap_t*)p;
	if(map->keywords) free(map->keywords);
	char keywords[1024];
	snprintf(keywords, 1024, "ox=%.15g\noy=%.15g\ndx=%.15g\ndy=%.15g\ntxdeg=%.15g\ntydeg=%.15g\nftel=%.15g\nfexit=%.15g\nfsurf=%.15g\n",
		map->ox, map->oy, map->dx, map->dy, map->txdeg, map->tydeg, map->ftel, map->fexit, map->fsurf);
	map->keywords=strdup(keywords);
}

/**
   blend atm1 with atm2 according to wind direction angle and required
   overlapping region of at least overx*overy. Not used.

   @param[in,out] atm1 First screen. The overlapping region is blended.
   @param[in,out] atm2 Second screen. Its origin is updated and the overlapping region is blended.
   @param[in] overx Number of overlapping points along x.
   @param[in] overy Number of overlapping points along y.
*/
void map_blend(map_t* atm1, map_t* atm2, long overx, long overy){
	const long nx=NX(atm1);
	const long ny=NY(atm1);
	int ca=0;
	if(atm1->vx>EPS){
		ca=-1;/*reverse sign of vx */
	} else if(atm1->vx<-EPS){
		ca=1;
	}
	int sa=0;
	if(atm1->vy>EPS){
		sa=-1;/*reverse sign of vy */
	} else if(atm1->vy<-EPS){
		sa=1;
	}
	long rr;
	long offx=nx-overx;
	long offy=(ny-overy)*nx;
	if(ca==0){/*along y. */
		rr=ny-overy;/*distance between the origins. */
		atm2->oy=atm1->oy+rr*sa*atm1->dy;
		atm2->ox=atm1->ox;
		real wty=sa<0?1:0;
		real* p1=P(atm1)+(1-(long)wty)*offy;
		real* p2=P(atm2)+(long)wty*offy;
		real overyd=(real)overy;
		for(long iy=0; iy<overy; iy++){
			real wt1=fabs(wty-(real)(iy+1)/overyd);
			for(long ix=0; ix<nx; ix++){
				p1[ix+iy*nx]=(1-wt1)*p1[ix+iy*nx]+wt1*p2[ix+iy*nx];
				p2[ix+iy*nx]=p1[ix+iy*nx];
			}
		}
	} else if(sa==0){
		rr=nx-overx;/*distance between the origins. */
		atm2->ox=atm1->ox+rr*ca*atm1->dx;
		atm2->oy=atm1->oy;
		real wtx=ca<0?1:0;
		real* p1=P(atm1)+(1-(long)wtx)*offx;
		real* p2=P(atm2)+(long)wtx*offx;
		real wts[overx];
		real overxd=(real)overx;
		for(long ix=0; ix<overx; ix++){
			wts[ix]=fabs(wtx-(real)(ix+1)/overxd);
		}
		for(long iy=0; iy<ny; iy++){
			for(long ix=0; ix<overx; ix++){
				p1[ix+iy*nx]=(1-wts[ix])*p1[ix+iy*nx]+wts[ix]*p2[ix+iy*nx];
				p2[ix+iy*nx]=p1[ix+iy*nx];
			}
		}
	} else{
		error("We do not support this wind direction: ca=%d, sa=%d\n", ca, sa);
	}
}
