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
#ifndef AOS_LIB_PHASE_H
#define AOS_LIB_PHASE_H
#include "../math/mathdef.h"
void gerchberg_saxton(dmat **pphi1, dmat **mphi1, const dmat *amp1, const dmat *amp2, const dmat *phi1b, const dmat *mode, const dmat *rmod, const real fembed, int nrep);
void gerchberg_saxton_joint(dmat **mphi1, const dcell *amp1, const dcell *amp2, const dmat *mode, const dmat *rmod, const real fembed, int nrep);

#endif
