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
#ifndef AOS_LIB_DMCLIP_H
#define AOS_LIB_DMCLIP_H
#include "loc.h"
/**
   \file dmclip.h

   Limits of deformable mirror (DM) commands: the stroke of each actuator and
   the difference between neighboring actuators (inter-actuator stroke). The commands are a vector of the actuators of a DM in the order
   of its grid aloc. All limits are in the unit of the commands.
*/
long dmclip_stroke(dmat *cmd, const dmat *stroke);
long dmclip_ia(dmat *cmd, const loc_t *aloc, real iastroke, const lmat *stuck);
#endif
