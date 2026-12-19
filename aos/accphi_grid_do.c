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
/*
  Included by accphi.c for prop_grid_map and prop_grid_map_tranpose
  derived from prop_grid_stat.c on 2011-10-05.
*/
#undef FUN_NAME_MAP
#undef FUN_NAME_PTS
#undef FUN_NAME_STAT
#undef FUN_NAME_BLOCK
#undef FUN_NAME_EDGE
#undef CONST_IN
#undef CONST_OUT

#if TRANSPOSE == 0
#define CONST_IN const
#define CONST_OUT 
#define FUN_NAME_MAP prop_grid_map
#define FUN_NAME_PTS prop_grid_pts
#define FUN_NAME_STAT prop_grid_stat
#define FUN_NAME_BLOCK prop_grid_block
#define FUN_NAME_EDGE prop_grid_edge
#else
#define CONST_IN 
#define CONST_OUT const
#define FUN_NAME_MAP prop_grid_map_transpose
#define FUN_NAME_PTS prop_grid_pts_transpose
#define FUN_NAME_STAT prop_grid_stat_transpose
#define FUN_NAME_BLOCK prop_grid_block_transpose
#define FUN_NAME_EDGE prop_grid_edge_transpose
#endif
//OMP_TASK_FOR in this file does not help with performance.
/**
   The points of an output block of FUN_NAME_BLOCK() without wrap that are
   outside the rectangle of rows [irow0, irow1) and columns [icol0, icol1) that
   it handles: those within one input grid step beyond the edge get the edge
   value (bilinear interpolation with the weights renormalized, see edge_clamp()).
   Only the output points near the input are visited. The other arguments are
   those of FUN_NAME_BLOCK().

   @return Number of output points that are covered here.
*/
static long
FUN_NAME_EDGE(CONST_IN real* phiin, long nxin, long nyin,
	CONST_OUT real* phiout, long nxout, long nyout,
	real dxout, real dyout, real oxout, real oyout, const real alpha,
	long irow0, long irow1, long icol0, long icol1){
	long ncover=0;
	//the output points within one input grid step of it (and one more against round off)
	const long icolmin=MAX(0, iceil((-1-oyout)/dyout)-1);
	const long icolmax=MIN(nyout, ifloor((nyin-oyout)/dyout)+2);
	const long irowmin=MAX(0, iceil((-1-oxout)/dxout)-1);
	const long irowmax=MIN(nxout, ifloor((nxin-oxout)/dxout)+2);
	for(long icol=icolmin; icol<icolmax; icol++){
		const int inside=icol>=icol0&&icol<icol1&&irow0<irow1;//within the rows of FUN_NAME_BLOCK()
		real dplocy=myfma(icol, dyout, oyout);
		long nplocy, iy0, iy1;
		SPLIT(dplocy, dplocy, nplocy);
		if(!edge_clamp(&iy0, &iy1, nplocy, dplocy, nyin)){
			continue;
		}
		CONST_OUT real* phiout2=phiout+icol*nxout;
		CONST_IN real* phicol=phiin+iy0*nxin;
		CONST_IN real* phicol2=phiin+iy1*nxin;
		for(long irow=irowmin; irow<irowmax; irow++){
			if(inside&&irow>=irow0&&irow<irow1){//skip the points handled by FUN_NAME_BLOCK()
				irow=irow1-1;
				continue;
			}
			real dplocx=myfma(irow, dxout, oxout);
			long nplocx, ix0, ix1;
			SPLIT(dplocx, dplocx, nplocx);
			if(!edge_clamp(&ix0, &ix1, nplocx, dplocx, nxin)){
				continue;
			}
			ncover++;
#if TRANSPOSE == 0
			phiout2[irow]+=alpha*((1.-dplocy)*((1.-dplocx)*phicol[ix0]+dplocx*phicol[ix1])
				+dplocy*((1.-dplocx)*phicol2[ix0]+dplocx*phicol2[ix1]));
#else
			real tmp=alpha*phiout2[irow];
			phicol[ix0]+=tmp*(1.-dplocy)*(1.-dplocx);
			phicol[ix1]+=tmp*(1.-dplocy)*dplocx;
			phicol2[ix0]+=tmp*dplocy*(1.-dplocx);
			phicol2[ix1]+=tmp*dplocy*dplocx;
#endif
		}
	}
	return ncover;
}
/**
   Ray tracing from phiin with size of nxin*nyin to
   phiout with size of nxout*nyout using bilinear interpolation. Coordinates are
   normalized by the input grid spacing. The transpose version accumulates into phiin instead.

   @param[in] phiin Input OPD on a grid of nxin*nyin (accumulated into in the transpose version).
   @param[in] nxin Number of input points along x.
   @param[in] nyin Number of input points along y.
   @param[in,out] phiout Output OPD of nxout*nyout; alpha times the interpolated input is added to it (read only in the transpose version).
   @param[in] nxout Number of output points along x.
   @param[in] nyout Number of output points along y.
   @param[in] dxout Output spacing along x, normalized by the input spacing.
   @param[in] dyout Output spacing along y, normalized by the input spacing.
   @param[in] oxout Output origin along x in input grid units.
   @param[in] oyout Output origin along y in input grid units.
   @param[in] alpha Scaling factor.
   @param[in] wrap Whether to wrap around the input grid periodically. Without
   wrap, the points within one grid step beyond the edge get the edge value
   (FUN_NAME_EDGE()).
   @return Number of output points that fall outside of the input grid.
*/
static long
FUN_NAME_BLOCK(CONST_IN real* phiin, long nxin, long nyin,
	CONST_OUT real* phiout, long nxout, long nyout,
	real dxout, real dyout, real oxout, real oyout,
	const real alpha, int wrap){

	const long wrapx=nxin-1;
	const long wrapy=nyin-1;
	long missing=0;
	//Without wrap, the rectangle of output points handled here; FUN_NAME_EDGE() does the others.
	const long nyout0=nyout;
	const real oxout0=oxout, oyout0=oyout;
	long irow0=0, irow1=0, icol0=0, icol1=0;
	if(PROP_GRID_MAP_OPTIM){
		if(fabs(dxout-1.)<EPS&&fabs(dyout-1.)<EPS){
			//loc_out and loc_in has the same sampling.
			long irows=0;
			real dplocx=oxout;
			real dplocy=oyout;
			int nplocx, nplocy0;
			if(wrap){
				dplocx-=floor(dplocx/(real)nxin)*nxin;
			} else if(dplocx<0){
				irows=iceil(-dplocx);
				missing+=irows*nyout;
			}
			SPLIT(dplocx, dplocx, nplocx);

			const int do_edge=dplocx<EPS||wrap;
			long rowdiv0=wrapx-nplocx;
			if(rowdiv0>nxout) rowdiv0=nxout;
			if(rowdiv0<0) rowdiv0=0;

			long icols=0;
			if(wrap){
				dplocy-=floor(dplocy/(real)nyin)*nyin;
			} else{
			//limit column range to within [0, wrapy]
				if(dplocy<0){
					icols=iceil(-dplocy);
					missing+=icols*nxout;
				}
				int coldiv=ifloor(wrapy-oyout)+1;
				if(coldiv<nyout){
					missing+=(nyout-coldiv)*nxout;
					nyout=coldiv;
				}
			}
			SPLIT(dplocy, dplocy, nplocy0);
			icol0=icols; icol1=nyout; irow0=irow1=irows;
			const real bl=dplocx*dplocy;
			const real br=(1.-dplocx)*dplocy;
			const real tl=dplocx*(1-dplocy);
			const real tr=(1.-dplocx)*(1-dplocy);
			phiin+=nplocx;

			for(long icol=icols; icol<nyout; icol++){
				CONST_IN real* restrict phicol, * restrict phicol2;
				CONST_OUT real* restrict phiout2=phiout+icol*nxout;//starting address of output
				long nplocy=nplocy0+icol;
				while(nplocy>=nyin){
					nplocy-=nyin;
				}
				//The points on [wrapy nyout) is handled correctly
				phicol=phiin+nplocy*nxin;
				phicol2=phiin+(nplocy==wrapy?(wrap?0:nplocy):(nplocy+1))*nxin;
#if TRANSPOSE == 0				
#define GRID_ADD(irow, offset)			\
				phiout2[irow]+=alpha*		\
					(bl*phicol2[irow+offset]	\
					+br*phicol2[irow]		\
					+tl*phicol[irow+offset]	\
					+tr*phicol[irow]);
#else
#define GRID_ADD(irow,offset)			\
					real tmp=alpha*phiout2[irow];	\
					phicol2[irow+offset]+=tmp*bl;	\
					phicol2[irow]+=tmp*br;		\
					phicol[irow+offset]+=tmp*tl;	\
					phicol[irow]+=tmp*tr;
#endif
				long irow=irows;
				long rowdiv=rowdiv0;
				do{
					//First handle points fall within [0, wrapx)
					for(; irow<rowdiv; irow++){
						GRID_ADD(irow, 1);
					}
					//Check if point in [wrapx, nxin) if wrap or  [wrapx, wrapx] if not wrap
					if(irow<nxout&&do_edge&&(wrap||irow+nplocx==wrapx)){
						GRID_ADD(irow, (wrap?-wrapx:0));
						irow++;
					}
					//wrap around the data
					rowdiv=irow+wrapx;
					phicol2-=nxin;
					phicol-=nxin;
					if(rowdiv>nxout) rowdiv=nxout;
				} while(wrap&&irow<nxout);
				irow1=irow;
#undef GRID_ADD
			}/*end for icol*/
		} else{
			//grid size of loc_in and loc_out doesn't agree
			assert(dyout>0);
			const real dxout1=1./dxout;
			const real dyout1=1./dyout;
			/*Figure out the array offset. icols is start of y. irows is start of x. */
			long icols=0;
			if(wrap){//wrap starting point to within the active region
				oyout-=floor(oyout/(real)nyin)*nyin;
			} else{
			//limit column range to within [0, wrapy]
				if(oyout<0){
					icols=iceil(-oyout*dyout1);
				}
				//ifloor()+1 gives [0, wrapy]. 
				//iceil() gives [0, wrapy)
				int coldiv=ifloor((wrapy-oyout)*dyout1)+1;
				if(coldiv<nyout){
					nyout=coldiv;
				}

			}
			long irows=0;
			if(wrap){
				oxout-=floor(oxout/(real)nxin)*nxin;
			} else if(oxout<0){
				irows=iceil(-oxout*dxout1);
			}
			//rowdiv is number of points falls within [0, wrapx)
			long rowdiv0=iceil((wrapx-oxout)*dxout1);
			if(rowdiv0<=0){
				rowdiv0=0;
				if(!wrap) nyout=icols;//no point within [0, wrapx): those on the edge are done by FUN_NAME_EDGE()
			} else if(rowdiv0>nxout){
				rowdiv0=nxout;
			}
			const real dplocx00=oxout+irows*dxout;
			//allow points falls between [wrapx, wrapx+xover)
			const real xover=wrap?1:EPS;
			enum{NCACHE=2000};
			//On the stack (32 KiB) to avoid allocation in each call, which is frequent.
			//Separate arrays (not an array of structs) so that the loops over them vectorize.
			real cache_dplocx[NCACHE];
			int cache_nplocx[NCACHE];
			int cache_nplocx2[NCACHE];//1 or -wrapx
			int interp_cache=0;
			long irowc=0;//end of the cached points
			if(nyout>10&&nxout<=NCACHE){//cache SPLIT() results
				interp_cache=1;
				real rowdiv=rowdiv0;
				real dplocx=dplocx00;
				long irow=irows;
				real dplocx0;
				int nplocx0;
				do{
					//First handle points fall within [0, wrapx)
					for(; irow<rowdiv; irow++, dplocx+=dxout){
						SPLIT(dplocx, dplocx0, nplocx0);
						cache_dplocx[irow]=dplocx0;
						cache_nplocx[irow]=nplocx0;
						cache_nplocx2[irow]=1;
					}
					//Then handle points fall within [wrapx, wrapx+xover)
					//xover is EPS if wrap==0, 1 if wrap==1.
					for(; irow<nxout&&dplocx<wrapx+xover; irow++, dplocx+=dxout){//right on edge
						SPLIT(dplocx, dplocx0, nplocx0);
						cache_dplocx[irow]=dplocx0;
						cache_nplocx[irow]=nplocx0;
						cache_nplocx2[irow]=wrap?(int)-wrapx:0;
					}
					//wrap the points around;
					dplocx-=nxin;
					rowdiv=irow+iceil((wrapx-dplocx)*dxout1);
					if(rowdiv>nxout) rowdiv=nxout;
				} while(wrap&&irow<nxout);
				irowc=irow;
			}
			icol0=icols; icol1=nyout; irow0=irow1=irows;
//OMP_TASK_FOR(4) //enable task loop hurts timing per step by 20%
			for(long icol=icols; icol<nyout; icol++){
				CONST_OUT real* restrict phiout2=phiout+icol*nxout;
				real dplocy=myfma(icol, dyout, oyout);
				real dplocx, dplocx0, dplocy0;
				int nplocx0, nplocy;
				long rowdiv;
				while(dplocy>=nyin){
					//only happens when wrap=1. wrap to within [0, nyin)
					dplocy-=nyin;
					oyout-=nyin;
				}
				SPLIT(dplocy, dplocy0, nplocy);
				CONST_IN real *restrict phicol=phiin+nplocy*nxin;
						//The points on [wrapy nyout) is handled correctly
				CONST_IN real *restrict phicol2=phiin+(nplocy==wrapy?(wrap?0:nplocy):(nplocy+1))*nxin;
				const real dplocy1=1.-dplocy0;

#if TRANSPOSE == 0
#define GRID_ADD(irow,offset)						\
				phiout2[irow]+=alpha*					\
					( dplocy1*((1.-dplocx0)*phicol[nplocx0]		\
						+dplocx0*phicol[nplocx0+offset])		\
					+dplocy0*((1.-dplocx0)*phicol2[nplocx0]		\
						+dplocx0*phicol2[nplocx0+offset]));
#else
#define GRID_ADD(irow,offset)					\
				real tmp=phiout2[irow]*alpha;			\
				phicol[nplocx0]+=tmp*dplocy1*(1.-dplocx0);	\
				phicol[nplocx0+offset]+=tmp*dplocy1*dplocx0;	\
				phicol2[nplocx0]+=tmp*dplocy0*(1.-dplocx0);	\
				phicol2[nplocx0+offset]+=tmp*dplocy0*dplocx0;
#endif

				rowdiv=rowdiv0;
				dplocx=dplocx00;

				if(interp_cache){//use cached results
					//First handle points fall within [0, wrapx)
#if TRANSPOSE == 0 && HAS_OPENMP_SIMD
					_Pragma("omp simd")//the points are independent (the transpose adds to shared points)
#endif
					for(long irow=irows; irow<rowdiv; irow++){//cache_nplocx2 is 1 here
						const real dplocx0i=cache_dplocx[irow];
						const int nplocx0i=cache_nplocx[irow];
#define dplocx0 dplocx0i
#define nplocx0 nplocx0i
						GRID_ADD(irow, 1);//hotspot for NFIRAOS simulation
#undef dplocx0
#undef nplocx0
					}
					//Then handle points fall within [wrapx, wrapx+xover) and the wrapped points.
					//xover is EPS if wrap==0, 1 if wrap==1.
					for(long irow=MAX(rowdiv, irows); irow<irowc; irow++){//right on edge
						dplocx0=cache_dplocx[irow];
						nplocx0=cache_nplocx[irow];
						GRID_ADD(irow, (cache_nplocx2[irow]));
					}
					irow1=MAX(rowdiv, irows);
					if(irow1<irowc) irow1=irowc;
				} else{
					long irow=irows;
					do{
					//First handle points fall within [0, wrapx)
						for(; irow<rowdiv; irow++, dplocx+=dxout){
							SPLIT(dplocx, dplocx0, nplocx0);
							GRID_ADD(irow, 1);
						}
						//Then handle points fall within [wrapx, wrapx+xover)
						//xover is EPS if wrap==0, 1 if wrap==1.
						for(; irow<nxout&&dplocx<wrapx+xover; irow++, dplocx+=dxout){//right on edge
							SPLIT(dplocx, dplocx0, nplocx0);
							GRID_ADD(irow, (wrap?-wrapx:0));
						}
						//wrap the points around;
						dplocx-=nxin;
						rowdiv=irow+iceil((wrapx-dplocx)*dxout1);
						if(rowdiv>nxout) rowdiv=nxout;
					} while(wrap&&irow<nxout);
					irow1=irow;
				}
#undef GRID_ADD
			}/*for icol*/
		}/*fabs(dx_in2*dxout-1)<EPS*/
	} else if(wrap){
	//warning_once("Using unoptmized prop_grid_map\n");
	/*non optimized case. slower, but hopefully accurate. Without wrap, FUN_NAME_EDGE() does all the points.*/
		for(long icol=0; icol<nyout; icol++){
			real dplocy1;
			real dplocx, dplocx0;
			int nplocx, nplocy, nplocy1, nplocx1;
			CONST_OUT real* phiout2=phiout+icol*nxout;
			real dplocy=oyout+icol*dyout;
			if(wrap){
				dplocy=dplocy-floor(dplocy/(real)nyin)*nyin;
			}
			if(dplocy>=0&&dplocy<=wrapy){
				SPLIT(dplocy, dplocy, nplocy);
				dplocy1=1.-dplocy;
				nplocy1=(nplocy==wrapy?0:nplocy+1);
				dplocx0=oxout;

				for(long irow=0; irow<nxout; irow++){
					dplocx=dplocx0+irow*dxout;
					if(wrap){
						dplocx=dplocx-floor(dplocx/(real)nxin)*nxin;
					}
					if(dplocx>=0&&dplocx<=wrapx){
						SPLIT(dplocx, dplocx, nplocx);
						nplocx1=(nplocx==wrapx?0:nplocx+1);
#if TRANSPOSE == 0
						phiout2[irow]+=alpha*
							(dplocx*(dplocy*phiin[(nplocx1)+(nplocy1)*nxin]
								+dplocy1*phiin[(nplocx1)+nplocy*nxin])
								+(1-dplocx)*(dplocy*phiin[nplocx+(nplocy1)*nxin]
									+dplocy1*phiin[nplocx+nplocy*nxin]));
#else
						real tmp=alpha*phiout2[irow];
						phiin[(nplocx1)+(nplocy1)*nxin]+=tmp*dplocx*dplocy;
						phiin[(nplocx1)+nplocy*nxin]+=tmp*dplocx*dplocy1;
						phiin[nplocx+(nplocy1)*nxin]+=tmp*(1-dplocx)*dplocy;
						phiin[nplocx+nplocy*nxin]+=tmp*(1-dplocx)*dplocy1;
#endif		
					} else{
						missing++;
					}
				}/*for irow*/
			} else{
				missing+=nxout;
			}
		}//FOR;
	}
	if(!wrap){
		if(icol1<icol0) icol1=icol0;
		missing=nxout*nyout0-(irow1-irow0)*(icol1-icol0)
			-FUN_NAME_EDGE(phiin, nxin, nyin, phiout, nxout, nyout0, dxout, dyout, oxout0, oyout0, alpha,
			irow0, irow1, icol0, icol1);
	}
	return missing;
}/*function*/



/**
   Propagate OPD defines on grid mapin to grid mapout.  alpha is the scaling of
   data. displacex, displacy is the displacement of the center of the beam on
   the input grid. scale is the cone effect.

   Implements prop_grid_map or prop_grid_map_transpose in a unified way.
   Let mapin be x, phiout be y. H be propagator.
   prop_grid_map does y+=H*x;
   prop_grid_map_transpose does x+=H'*y;
   Cubic interpolation is used if mapin->iac is set (not available for transpose).

   @param[in] mapin Input square grid (geometry, and OPD if phiin is the same data).
   @param[in] phiin Input OPD defined on mapin (accumulated into in the transpose version).
   @param[in] mapout Output square grid.
   @param[in,out] phiout Output OPD defined on mapout, accumulated into (read only in the transpose version).
*/
void FUN_NAME_MAP(CONST_IN map_t* mapin, CONST_IN real* phiin, CONST_OUT map_t* mapout, CONST_OUT real* phiout,
	ARG_PROP_WRAP){
	if(mapin->iac){
#if TRANSPOSE == 0
		if(wrap) error("wrap=1 is invalid for cubic\n");
		prop_grid_map_cubic(mapin, phiin, mapout, phiout, ARG_PROP2, mapin->iac, start, end);
		return;
#else
		error("transpose ray tracing is not available with iac\n");
#endif
	}

	/*With OpenMP compiler complained uninitialized value for the following
	  because they are treated as firstprivate*/
	if(end==0) end=NY(mapout);
	const long nxin=NX(mapin);
	const long nyin=NY(mapin);
	/*
	  convert to unitless variables
	*/
	const real dx_in1=1./mapin->dx;
	const real dy_in1=1./mapin->dy;
	const real dxout=mapout->dx*dx_in1*scale;
	const real dyout=mapout->dy*dy_in1*scale;
	displacex=(displacex-mapin->ox)*dx_in1;
	displacey=(displacey-mapin->oy)*dy_in1;
	const real oxout=mapout->ox*dx_in1*scale+displacex;
	const real oyout=mapout->oy*dy_in1*scale+displacey;
	const long nxout=NX(mapout);
	long missing=FUN_NAME_BLOCK(phiin, nxin, nyin,
		phiout+start*nxout, nxout, end-start,
		dxout, dyout, oxout, oyout+dyout*start,
		alpha, wrap);
	WARN_MISSING(nxout*(end-start));
}

/**
   Ray tracing from a square grid (mapin) to subaperture grids defined by pts,
   for subapertures start to end (end=0 means all). Implements prop_grid_pts or
   prop_grid_pts_transpose depending on TRANSPOSE. Cubic interpolation is used if mapin->iac is set.

   @param[in] mapin Input square grid.
   @param[in] phiin Input OPD defined on mapin (accumulated into in the transpose version).
   @param[in] pts Coordinate of destination subaperture grids.
   @param[in,out] phiout Output OPD defined on pts, accumulated into (read only in the transpose version).
*/
void FUN_NAME_PTS(CONST_IN map_t* mapin, CONST_IN real* phiin, const pts_t* pts, CONST_OUT real* phiout,
	ARG_PROP_WRAP){
	if(mapin->iac){
#if TRANSPOSE == 0
		if(wrap) error("wrap=1 is invalid for cubic\n");
		prop_grid_pts_cubic(mapin, phiin, pts, phiout, ARG_PROP2, mapin->iac, start, end);
		return;
#else
		error("transpose ray tracing is not available with iac\n");
#endif
	}
	const long nxin=NX(mapin);
	const long nyin=NY(mapin);
	/*
	  convert to unitless variables
	*/
	const real dx_in1=1./mapin->dx;
	const real dy_in1=1./mapin->dy;
	const real dxout=pts->dx*dx_in1*scale;
	const real dyout=pts->dy*dy_in1*scale;
	displacex=(displacex-mapin->ox)*dx_in1;
	displacey=(displacey-mapin->oy)*dy_in1;
	long nxout=pts->nxsa;
	long nyout=pts->nysa?pts->nysa:pts->nxsa;
	if(!end) end=pts->nsa;
	long missing=0;
	for(long isa=start; isa<end; isa++){
		const real oxout=pts->origx[isa]*dx_in1*scale+displacex;
		const real oyout=pts->origy[isa]*dy_in1*scale+displacey;
		missing+=FUN_NAME_BLOCK(phiin, nxin, nyin,
			phiout+isa*nxout*nyout, nxout, nyout,
			dxout, dyout, oxout, oyout,
			alpha, wrap);
	}
	WARN_MISSING((end-start)*nxout*nyout);
}

/**
   Ray tracing from a square grid (mapin) to an output loc described by its
   column statistics ostat, for columns start to end. Implements prop_grid_stat or
   prop_grid_stat_transpose depending on TRANSPOSE. Cubic interpolation is used if mapin->iac is set.
   Let mapin be x, phiout be y. H be propagator.
   prop_grid_stat does y+=H*x;
   prop_grid_stat_transpose does x+=H'*y;

   @param[in] mapin Input square grid.
   @param[in] phiin Input OPD defined on mapin (accumulated into in the transpose version).
   @param[in] ostat Information about each column of the output loc grid.
   @param[in,out] phiout Output OPD defined on ostat, accumulated into (read only in the transpose version).
*/
void FUN_NAME_STAT(CONST_IN map_t* mapin, CONST_IN real* phiin, const locstat_t* ostat, CONST_OUT real* phiout,
	ARG_PROP_WRAP){
	if(mapin->iac){
#if TRANSPOSE == 0
		prop_grid_stat_cubic(mapin, phiin, ostat, phiout, ARG_PROP2, mapin->iac, start, end);
		return;
#else
		error("transpose ray tracing is not available with iac\n");
#endif
	}
	const long nxin=NX(mapin);
	const long nyin=NY(mapin);
	/*
	  convert to unitless variables
	*/
	const real dx_in1=1./mapin->dx;
	const real dy_in1=1./mapin->dy;
	const real dxout=ostat->dx*dx_in1*scale;
	const real dyout=ostat->dy*dy_in1*scale;
	displacex=(displacex-mapin->ox)*dx_in1;
	displacey=(displacey-mapin->oy)*dy_in1;
	const long nyout=1;
	long missing=0;
	if(end==0) end=ostat->ncol;
	for(long icol=start; icol<end; icol++){	
		const long offset=ostat->cols[icol].pos;
		const long nxout=ostat->cols[icol+1].pos-offset;
		const real oxout=ostat->cols[icol].xstart*dx_in1*scale+displacex;
		const real oyout=ostat->cols[icol].ystart*dy_in1*scale+displacey;
		missing+=FUN_NAME_BLOCK(phiin, nxin, nyin,
			phiout+offset, nxout, nyout,
			dxout, dyout, oxout, oyout,
			alpha, wrap);
		WARN_MISSING(nxout);
	}
}
