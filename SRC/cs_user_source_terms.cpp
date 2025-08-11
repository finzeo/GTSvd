/* GITVERSION<<undef>> */
/*============================================================================
 * User definition of boundary conditions.
 *============================================================================*/

/* VERS */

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

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft_mem.h"
#include "bft_error.h"
#include "bft_printf.h"

#include "cs_base.h"
#include "cs_boundary_zone.h"
#include "cs_field.h"
#include "cs_field_pointer.h"
#include "cs_field_operator.h"
#include "cs_elec_model.h"
#include "cs_log.h"
#include "cs_mesh.h"
#include "cs_mesh_location.h"
#include "cs_mesh_quantities.h"
#include "cs_mesh_quantities.h"
#include "cs_parameters.h"
#include "cs_time_step.h"
#include "cs_selector.h"
#include "cs_parall.h"

/*----------------------------------------------------------------------------
 * Header for the current file
 *----------------------------------------------------------------------------*/

#include "cs_prototypes.h"
#include "csuserfuns_config.hpp"
#include "csuserfuns.hpp"
#include "./userdata.hpp"

using namespace std;
using namespace cs_user_funs;
using namespace Eigen;

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// Angle of rotation of ellipse
void ud_t::position(double time,VectorXd &pos_) { }

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
int ud_t::issolid2(double *x_) {
  // Convert double* to Eigen vector
  evd_t xx(ndim);
  for (int j=0; j<ndim; j++) xx(j) = x_[j];
  for (int jrb=0; jrb<nrb; jrb++) {
    if (psys2.rigid_bodies[jrb]->issolid(xx))
      return jrb;
  }
  return -1;
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
extern "C"
void ustsnv_(int *nvar, int *nscal, int *ncepdp, int *ncesmp,
             int *ivar, int *icepdc, int *icetsm,
             int *itypsm, double *dt, double *ckupdc,
             double *smacel, double *crvexp, double *crvimp) {
  cs_real_t *uvals = cs_field_by_name("velocity")->val;
#define UVALS(j,k) VEC2(uvals,j,k,ndim)
  cs_lnum_t ncells = cs_glob_mesh->n_cells;
  cs_real_t *xcell = cs_glob_mesh_quantities->cell_cen;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_real_t *cell_vol = fvq->cell_vol;
  const int ndim=3;
  cs_real_t time = cs_glob_time_step->t_cur;
  int step = cs_glob_time_step->nt_cur;
  
#define XCELL(cid,k) xcell[(cid)*ndim+k]
  // #define CRVEXP(cid,k) crvexp[(cid)*ndim+k]
#define CRVEXP(cid,k) VEC2(crvexp,cid,k,ndim)
#define CRVIMP(j,k,l) VEC3(crvimp,j,k,ndim,l,ndim)
  
  MYASSERT(user_datap.get(),"Not initialized!!");
  ud_t &ud = *user_datap;
  // ud.init();
  Json::Value &opts = ud.opts;

  GETDD(Kdarcy);
  GETDD(rhof);
  GETDD(Dt);

  GETID(CALL_STEP_PRE_IN_EXTRA);
  if (!CALL_STEP_PRE_IN_EXTRA) {
    // We set LAST_TIME so that to check that step_pre is called
    // just one time per time_step
    static double last_time=NAN;
    if (ISNAN(last_time) || time>last_time) {
      ud.step_pre(step,time);
      last_time=time;
    }
  }

#if 0
  // Velocity vector at each cell center
  double vol=0.0;
  VectorXd ubody(ndim),xb(ndim),xcj(ndim),dxj(ndim),xz(ndim);
  int nrb = ud.nrb;
  vector<double> vols(nrb,0.0);
  for (cs_lnum_t j=0; j<ncells; j++) {
    int jrb = ud.issolid2(&XCELL(j,0));
    if (jrb>=0) {
      vol += cell_vol[j];
      vols[jrb] += cell_vol[j];
      for (int l=0; l<ndim; l++) xcj(l) = XCELL(j,l);
      xz += xcj*cell_vol[j];
      // This cell is inside the solid, add the Darcy term
      // Velocity of body at this cell center
      xb = ud.xc.segment(jrb*ndim,ndim);
      // Relative position of cell w.r.t. to body CG
      dxj = xcj-xb;
      // CG velocity and angular velocity of this body
      evd_t 
        uc = ud.uc.segment(jrb*ndim,ndim),
        wvec = ud.wvec.segment(jrb*ndim,ndim);
      // Rigid body velocity field at this cell
      ubody = uc + cross(wvec,dxj);
      // Add Darcy terms
      for (int k=0; k<ndim; k++) {
        CRVEXP(j,k) = +Kdarcy*rhof*cell_vol[j]*ubody[k];
        CRVIMP(j,k,k) = -Kdarcy*rhof*cell_vol[j];
      }
    }
  }
#else
  // Store the accumulated penalization force.  Right now
  // the force has dimensions of N, i.e. it is the total
  // force on the cell, not a density.
  vector<double> &frc = ud.frc;
  vector<double> &frc1 = ud.frc1;
  if (frc.empty()) {
    frc.resize(ndim*ncells,0.0);
    frc1.resize(ndim*ncells,0.0);
  }
#define FRC(cid,k) frc[(cid)*ndim+k]
#define FRC1(cid,k) frc1[(cid)*ndim+k]
  // JUST FOR THE SLAB CASE
  // Velocity vector at each cell center
  double vol=0.0;
  VectorXd ubody(ndim),xb(ndim),xcj(ndim),dxj(ndim),xz(ndim);
  int nrb = ud.nrb;
  vector<double> vols(nrb,0.0);
  double xc =  ud.xc[0];
  GETDD(Lslab);
  // Rigid body velocity field at this cell
  ubody << ud.uc[0],0,0;
  // A cnst gravity force
  evd_t gb(ndim);
  gb << 2*regheavis(time,0.1),0,0;
  // Norm of accumulated force and increment in this step
  double afrc=0.0,adfrc=0.0;
  for (cs_lnum_t j=0; j<ncells; j++) {
    int jrb=0;
    if (fabs(XCELL(j,0)-xc)<0.5*Lslab) {
      vol += cell_vol[j];
      vols[jrb] += cell_vol[j];
      // Add Darcy terms
      for (int k=0; k<ndim; k++) {
        // Accumulated penalization force in the solid volume
        double mask = 1.0;
        double dfrc = -mask*rhof*Kdarcy*(UVALS(j,k)-ubody[k])*cell_vol[j];
        FRC(j,k) += dfrc;
        
        afrc = max(afrc,fabs(FRC(j,k)));
        adfrc = max(adfrc,fabs(dfrc));
        double fjk = 
        CRVEXP(j,k) = rhof*Kdarcy*ubody[k]*cell_vol[j] + FRC(j,k);
        CRVIMP(j,k,k) = -Kdarcy*rhof*cell_vol[j];
      }
    } else {
      // Set the accumulated penalization force to null in
      // the free fluid
      for (int k=0; k<ndim; k++) FRC(j,k) = 0.0;
    }
    frc1 = frc;
    // Add an explicit source term in all cells
    for (int k=0; k<ndim; k++) 
      CRVEXP(j,k) += rhof*gb(k)*cell_vol[j];
  }
#endif
  cs_parall_max(1,CS_DOUBLE,&adfrc);
  cs_parall_max(1,CS_DOUBLE,&afrc);
  // PPRINTF("step %d, time %g, afrc %g, adfrc %g\n",step,time,afrc,adfrc);
  cs_parall_sum(ndim,CS_DOUBLE,xz.data());
  cs_parall_sum(1,CS_DOUBLE,&vol);
  cs_parall_sum(nrb,CS_DOUBLE,vols.data());
  if (step==0) PPRINTF("Total solid vol %f\n",vol);
  xz /= vol;
}

extern "C"
void ustssc_(int *nvar, int *nscal, int *ncepdp, int *ncesmp,
             int *iscal, int *icepdc, int *icetsm,
             int *itypsm, double *dt, double *ckupdc,
             double *smacel, double *crvexp, double *crvimp) { }
