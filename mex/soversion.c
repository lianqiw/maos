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
  Octave (>=10) refuses to load a mex file that does not define
  __octave_mex_soversion__, which mkoctfile normally adds. configure reads the
  value from a mex file built by mkoctfile.
*/
#ifdef OCTAVE_MEX_SOVERSION
extern const int __octave_mex_soversion__;
const int __octave_mex_soversion__=OCTAVE_MEX_SOVERSION;
#endif
