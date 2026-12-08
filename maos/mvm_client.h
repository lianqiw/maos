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
#include "common.h"

/*
  \file mvm_client.h

  For testing MVM across two machines.
*/

#ifndef AOS_MAOS_MVM_CLIENT_H
#define AOS_MAOS_MVM_CLIENT_H
#include "mvm_protocol.h"
void mvm_client_init(const char *host, int port, dmat *mvm, int ngpu);
void mvm_client_send_m(dmat *mvm, int ngpu);
void mvm_client_recon(int mvmsize, int *nscan, dcell *dm, dcell *grad);
void mvm_client_close(void);
#endif
