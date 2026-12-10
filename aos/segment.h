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
/**
   \file segment.h
   Pupils made of hexagonal segments: the segment centers, the pupil amplitude,
   and the piston/tip/tilt modes of each segment. A segment configuration is
   the vector [1 dseg dgap dout din rocscale rotdeg] described in segment_centers().
*/

#ifndef AOS_LIB_SEGMENT_H
#define AOS_LIB_SEGMENT_H

#include "../math/mathdef.h"
#include "map.h"
#include "loc.h"
dmat *segment_centers(const dmat *segment);
void segment_fill(map_t *A, real cx, real cy, real dseg, real value);
void segment_fill_gray(map_t *A, real cx, real cy, real dseg, real value);
map_t *segment_amp(const dmat *segment, real dx, int nx, int ny, int gray);
dsp *segment_ptt(const dmat *segment, real dx, int nx, int ny);
dsp *segment_ptt_loc(const dmat *segment, const loc_t *loc);
dmat *segment_rotate(const dmat *segment, real rot);
#endif
