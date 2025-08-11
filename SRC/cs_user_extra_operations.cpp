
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
#include <cstdlib>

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
#include "cs_stokes_model.h"

#include "cs_post.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "cs_prototypes.h"
#include <climits>
#include <iostream>
#include "userdata.hpp"

extern "C" void
cs_user_extra_operations(cs_domain_t*) {
  MYASSERT(user_datap.get(),"user_datap not initialized!!");
  ud_t &ud = *user_datap;
  // Normally inituser is called in cs_user_boundary_conditions,
  // but just include it here in any case...
  // ud.inituser();
  Json::Value &opts = ud.opts;

  const int ndim=3;
  cs_real_t *uvals = cs_field_by_name("velocity")->val;
  cs_real_t *uvals0 = cs_field_by_name("velocity")->val_pre;
#define UVALS(j,k) VEC2(uvals,j,k,ndim)
#define UVALS0(j,k) VEC2(uvals0,j,k,ndim)
  cs_real_t time = cs_glob_time_step->t_cur;
  int step = cs_glob_time_step->nt_cur;

  GETDD(Kdarcy);
  GETDD(Dt);
  GETDD(rhof);

  cs_lnum_t ncells = cs_glob_mesh->n_cells;
  cs_real_t *xcell = cs_glob_mesh_quantities->cell_cen;
#define XCELL(j,k) VEC2(xcell,j,k,ndim)
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_real_t *cell_vol = fvq->cell_vol;

  VectorXd
    // Force on cell J
    fj(ndim),
    // Position vector of cell J w.r.t. center of body XC
    dxj(ndim),
    // Body (rigid) velocity field  
    ubody(ndim);

  // FORCE and TORQUE are arrays in the user_data struct
  evd_t &force = ud.force;
  evd_t &torque = ud.torque;
  force.fill(0.0);
  torque.fill(0.0);
  fj.fill(0.0);
  dxj.fill(0.0);
  torque.fill(0.0);
  ubody.fill(0.0);

  // Compute the force and torque on the RBs Here we use the
  // RHOF density, i.e. the density used by CS. Then in 
  // STEP_PRE we scale by the proper density RHOFR.
  // Normally RHOF=1 and RHOFR=998. 
  vector<double> &frc = ud.frc;
#define FRC(cid,k) frc[(cid)*ndim+k]
  double vol=0.0;
  double xc =  ud.xc[0];
  GETDD(Lslab);
  for (cs_lnum_t j=0; j<ncells; j++) {
    // Cell mass of fluid
    double mj = rhof*cell_vol[j];
#if 0    
    int jrb = ud.issolid2(&XCELL(j,0));
#endif
    int jrb = (fabs(XCELL(j,0)-xc)<0.5*Lslab? 0 : -1);
    if (jrb>=0) {
      vol += cell_vol[j];
      for (int k=0; k<ndim; k++)
        dxj(k) = (XCELL(j,k)-ud.xc(k));
      evd_t 
        uc = ud.uc.segment(jrb*ndim,ndim),
        wvec = ud.wvec.segment(jrb*ndim,ndim);
      ubody = uc + cross(wvec,dxj);
      for (int k=0; k<ndim; k++) {
        // Discrete acceleration (backward difference)
        double accjk = (UVALS(j,k)-UVALS0(j,k))/Dt;
        // Net penalization force (discount embedded mass inertia)
        fj(k) = mj*(Kdarcy*(UVALS(j,k)-ubody(k))+accjk) - FRC(j,k);
      }
      force.segment(jrb*ndim,ndim) += fj;
      torque.segment(jrb*ndim,ndim) += cross(dxj,fj);
    }
  }
  int nrb = ud.nrb;
  cs_parall_sum(1,CS_DOUBLE,&vol);
  cs_parall_sum(ndim*nrb,CS_DOUBLE,force.data());
  cs_parall_sum(ndim*nrb,CS_DOUBLE,torque.data());

  GETID(CALL_STEP_PRE_IN_EXTRA);
  if (CALL_STEP_PRE_IN_EXTRA) ud.step_pre(step,time);
}
