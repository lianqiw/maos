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
#ifndef AOS_MATH_GEOMTYPE_H
#define AOS_MATH_GEOMTYPE_H
/**
   \file geomtype.h
   The types derived from dmat for grids and coordinates, map_t, rmap_t, loc_t,
   and pts_t, with their column statistics. Defined in math (included by
   type.h) so that the GPU math has them without libaos; their functions are in
   libaos (map.h, loc.h). The struct parser of the bindings (maos_parse.py) reads
   this file: keep locstat_t and locstatcol_t before the structs with a union.
*/
/**
   Store starting x,y for each col
*/
typedef struct locstatcol_t{
    real xstart; /**<starting x of this column*/
    real ystart; /**<starting y of this column*/
    long pos;    /**<starting index of this column*/
}locstatcol_t;

/**
   Stores array of locstatcol_t

*/
typedef struct locstat_t{
    locstatcol_t* cols; /**<Information about each column*/
    real dx;          /**<Sampling of the grid along x*/
    real dy;          /**<Sampling of the grid along y*/
    real xmin;        /**<Minimum x*/
    real ymin;        /**<Minimum y*/
    long ncol;        /**<Number of consecutive columns found*/
    long nx, ny;       /**<Size for embedding*/
}locstat_t;

/**
   OPD or Amplitude map defined on square/rectangular grids. with equal spacing
   on x/y. Can be casted to dmat.
*/
struct map_t{
    /*The OPD, takes the same form of dmat so can be casted. */
    union{
        MATARR(real,);
		dmat dmat[1]; //base[1] is conveniently used to return a pointer as cell without casting which is error prone
    };
    real ox;      /**<Origin in x*/
    real oy;      /**<Origin in y*/
    real dx;      /**<Sampling along x*/
    real dy;      /**<Sampling along y*/
    real ht;       /**<Heigh conjugation of this surface*/
    real vx;      /**Wind velocity. Useful for atmospheric grid*/
    real vy;      /**Wind velocity. Useful for atmospheric grid*/
    real iac;     /**<Inter-actuator coupling. >0: use cubic influence function*/
	real dratio;  /**<M1 to DM demagnification ratio (>1 for shrinking beam)*/
	real aoi;	  /**<Angle of incidence in radian for ray tracing input */
};

/**
   Map with different x/y sampling. Can be cased to dmat
*/
struct rmap_t{
    union{
        MATARR(real,);
        dmat dmat[1];
    };
    real ox;      /**<Origin in x*/
    real oy;      /**<Origin in y*/
    real dx;      /**<Sampling along x (first dimension)*/
    real dy;      /**<Sampling along y (second dimension)*/
    real txdeg;   /**<the x tilt angle in degree wrt beam (90 is prep), */
    real tydeg;   /**<the y tilt angle in degree wrt beam (90 is prep), */
    real ftel;    /**<Effective focal length of the telescope*/
    real fexit;   /**<The distance between the exit pupil and the focus*/
    real fsurf;   /**<The distance between the tilted surface (M3) and the focus*/
};

//map_t and rmap_t can be used as dmat
TYPE_ASSERT(offsetof(map_t, dmat)==0 && offsetof(map_t, ox)>=sizeof(dmat));
TYPE_ASSERT(offsetof(rmap_t, dmat)==0 && offsetof(rmap_t, ox)>=sizeof(dmat));


/**
   Struct for coordinates like plocs, xloc, aloc etc.
*/
struct loc_t{
    union{
        dmat dmat[1];
        struct{//must be the same as dmat
            M_ID id;
            real* locx;  /**< x coordinates of each point [allocates memory for both locx and locy]*/
            long nloc;   /**< number of points*/
            long two;    /**<Constant 2. to be binary compatble with rmat*/
            char *keywords; /**<The keywords as a string*/
		};
	};
	
	real* locy;  /**< y coordinates of each point*/
	locstat_t* stat;/**<points to column statistics*/
	map_t* map;    /**< point to the map used for identifying neihboring points.*/
	real dx;     /**< Sampling along x*/
	real dy;     /**< Sampling along y*/
	real ht;     /**< Conjugation height of the loc grid.*/
	real iac;    /**<Inter-actuator coupling. >0: use cubic influence function for ray tracing*/
	real dratio;  /**<M1 to DM demagnification ratio (>1 for shrinking beam)*/
	real aoi;	  /**<Angle of incidence in radian for ray tracing input */
	int npad;      /*padding when create map*/
};
/**
   low left point of each subaperture.

   don't change the leading elements. so that pts_t can be used as loc_t.
*/
struct pts_t{
	union{
		loc_t loc[1];
		struct{
			union{
				dmat dmat[1];
				struct{
					M_ID id;
					real* origx;    /**<The x origin of each subaperture. Contains memory for origy*/
					long nsa;       /**<number of subapertures.*/
					long two;       /**<Constant 2. to be binary compatble with rmat*/
					char *keywords; /**<The keywords as a string*/
				};
			};
	        real* origy; 		/**<The y origin of each subaperture*/
            locstat_t* stat;	/**<padding so that we can be casted to loc_t*/
            map_t* map;    		/**<treat pts_t as loc_t and compute the MAP*/
            union{
                real dsa;    /**<side length of subaperture*/
                real dsax;   /**<side length of subaperture*/
            };
            real dsay;   	 /**<side length of subaperture. */
            real dummy_ht; 	 /**<Place holder*/
            real dummy_iac;  /**<Place holder*/
			real dratio;  	 /**<M1 to DM demagnification ratio (>1 for shrinking beam)*/
			real aoi;	     /**<Angle of incidence in radian for ray tracing input */
            int npad;      	 /**<padding when create map*/
		};
	};
	//before this line same memory layout as loc_t
	//the following are specific to pts_t
	long nxsa;       /**<number of cols per subaperture*/
	long nysa;       /**<number of rows per subaperture*/
	real dx;     /**<sampling of points in each subaperture*/
	real dy;     /**<sampling of points in each subaperture. dy=dx normally required.*/
};
//loc_t can be used as dmat with nx=nloc and ny=2
TYPE_ASSERT_SAME(loc_t, id, dmat, id);
TYPE_ASSERT_SAME(loc_t, locx, dmat, p);
TYPE_ASSERT_SAME(loc_t, nloc, dmat, nx);
TYPE_ASSERT_SAME(loc_t, two, dmat, ny);
TYPE_ASSERT_SAME(loc_t, keywords, dmat, keywords);
TYPE_ASSERT(offsetof(loc_t, locy)>=sizeof(dmat));
//pts_t can be used as loc_t
TYPE_ASSERT_SAME(pts_t, origx, loc_t, locx);
TYPE_ASSERT_SAME(pts_t, nsa, loc_t, nloc);
TYPE_ASSERT_SAME(pts_t, origy, loc_t, locy);
TYPE_ASSERT_SAME(pts_t, stat, loc_t, stat);
TYPE_ASSERT_SAME(pts_t, map, loc_t, map);
TYPE_ASSERT_SAME(pts_t, dsax, loc_t, dx);
TYPE_ASSERT_SAME(pts_t, dsay, loc_t, dy);
TYPE_ASSERT_SAME(pts_t, dummy_ht, loc_t, ht);
TYPE_ASSERT_SAME(pts_t, dummy_iac, loc_t, iac);
TYPE_ASSERT_SAME(pts_t, dratio, loc_t, dratio);
TYPE_ASSERT_SAME(pts_t, aoi, loc_t, aoi);
TYPE_ASSERT_SAME(pts_t, npad, loc_t, npad);
TYPE_ASSERT(offsetof(pts_t, nxsa)>=sizeof(loc_t));
#endif
