/*============================================================================
 * This function is called at the end of each time step, and has a very
 *  general purpose
 *  (i.e. anything that does not have another dedicated user function)
 *==========================================================================*/

/* Code_Saturne version 5.1-alpha */

/*
  This file is part of Code_Saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2017 EDF S.A.

  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free Software
  Foundation; either version 2 of the License, or (at your option) any later
  version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
  FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
  details.

  You should have received a copy of the GNU General Public License along with
  this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
  Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/*----------------------------------------------------------------------------*/

#include "cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <cassert>
#include <cmath>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 * PLE library headers
 *----------------------------------------------------------------------------*/

#include <ple_coupling.h>

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "bft_mem.h"
#include "bft_error.h"
#include "bft_printf.h"

#include "cs_base.h"
#include "cs_balance_by_zone.h"
#include "cs_field.h"
#include "cs_field_pointer.h"
#include "cs_field_operator.h"
#include "cs_mesh.h"
#include "cs_mesh_quantities.h"
#include "cs_halo.h"
#include "cs_halo_perio.h"
#include "cs_log.h"
#include "cs_parall.h"
#include "cs_parameters.h"
#include "cs_prototypes.h"
#include "cs_rotation.h"
#include "cs_time_moment.h"
#include "cs_time_step.h"
#include "cs_turbomachinery.h"
#include "cs_selector.h"

#include "cs_post.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "cs_prototypes.h"
#include <climits>
#include <vector>
#include <Eigen/Dense>
#include "H5Cpp.h"
#include <omp.h>
#include <json/json.h>
#include "csuserfuns_config.hpp"
#include "csuserfuns.hpp"
#include "userdata.hpp"

using Eigen::Matrix;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Vector3d;
using Eigen::Map;
using namespace cs_user_funs;
using namespace std;

static void yamldump(const char *name,double *v,int n,FILE *stream=stdout) {
  fprintf(stdout,"   %s: [",name);
  for (int j=0; j<n-1; j++) fprintf(stream,"%.6g, ",v[j]);
  fprintf(stream,"%.6g]\n",v[n-1]);
}
    
static void yamldump(const char *name,evd_t &v,FILE *stream=stdout) {
  yamldump(name,v.data(),v.size(),stream);
}

static void yamldump(const char *name,emd_t &A,FILE *stream=stdout) {
  yamldump(name,A.data(),A.size(),stream);
}

#define YAMLD(x) yamldump(#x,x)
// #define YAMLD(x,...) yamldump(#x,x,__VA_ARGS__)

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void psys_t::rb_force(int j,double time,evd_t &force,
                      evd_t &torque) {
  udp->rb_force(j,time,force,torque);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void psys_t::rb_force(double time,
                      emd_t &forces,emd_t &torques) {
  emd_t xa,ua,wa;
  vector<quat_t> qav;
  udp->rb_force(time,xa,ua,qav,wa,forces,torques);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void psys2_t::rb_force(double time,emd_t &xa,emd_t &va,
              std::vector<quat_t> &q,emd_t &wa,
              emd_t &forces,emd_t &torques) {
  udp->rb_force(time,xa,va,q,wa,forces,torques);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void psys2_t::prtcl_force_pre(double talpha,evd_t &xa,evd_t &va) {
  udp->prtcl_force_pre(talpha,xa,va);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void psys2_t::prtcl_force(int j,double time,
                          evd_t &x,evd_t &v,evd_t &force) {
  udp->prtcl_force(j,time,x,v,force);
}
