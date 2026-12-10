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
#ifndef AOS_LIB_BEAM_H
#define AOS_LIB_BEAM_H
#include "loc.h"
/**
   \file beam.h
   A beam launched through a circular aperture, such as the laser launch
   telescope (LLT) of a laser guide star: the grid of the aperture, the
   amplitude of the beam, the surface error (OPD) of the aperture, and the
   tip/tilt of an OPD weighted by the amplitude.
*/
/**
   A beam launched through a circular aperture. Made by beam_new(), with the
   amplitude set by beam_set_amp(), and freed by beam_free().
*/
typedef struct beam_t{
    real d;              /**<Diameter of the aperture (m).*/
    pts_t *pts;          /**<The grid of the aperture as one square subaperture, at least d wide.*/
    loc_t *loc;          /**<The same points as pts, as a grid.*/
    dmat *amp;           /**<The amplitude of the beam on loc (beam_set_amp()).*/
    dcell *mcc;          /**<Cross coupling of piston, tip, and tilt weighted by amp.*/
    dcell *imcc;         /**<Inverse of mcc.*/
    dcell *opd;          /**<The surface error (OPD, m) on loc, one for each user or for all. May be NULL.*/
}beam_t;
beam_t *beam_new(real d, real dmin, real dx);
void beam_set_amp(beam_t *beam, const dmat *amp);
dmat *beam_amp_gauss(const beam_t *beam, real waist, real ox, real oy);
void beam_tt(real *ttx, real *tty, const beam_t *beam, const dmat *opd);
void beam_free(beam_t *beam);
#endif
