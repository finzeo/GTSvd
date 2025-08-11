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

#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
// #include <vector>
// #include <algorithm>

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

extern "C" void
cs_user_boundary_conditions(int         nvar,
                            int         bc_type[],
                            int         icodcl[],
                            cs_real_t   rcodcl[]) {
  cs_field_t *f;
  const int keyvar = cs_field_key_id("variable_id");

  f = cs_field_by_name("velocity");
  // int uvar = cs_field_get_key_int(f,keyvar);
  f = cs_field_by_name("temperature");
  int tvar = cs_field_get_key_int(f,keyvar);
  // cs_real_t *temps = cs_field_by_name("boundary_temperature")->val;
  cs_lnum_t nfaces = cs_glob_mesh->n_b_faces;

#define BFNOR(fid,k) bfnor[3*fid+k]
#define BFCOG(fid,k) bfcog[3*fid+k]
#define ICODCL(fid,var) icodcl[((var)-1)*nfaces+(fid)]
#define RCODCL(fid,var,typ) rcodcl[((typ)-1)*nfaces*nvar+((var)-1)*nfaces+(fid)]

  cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  // cs_real_t *bfcog = fvq->b_face_cog;
  cs_real_t *bfnor = fvq->b_face_normal;
  cs_real_t *b_face_surf = fvq->b_face_surf;

  // double tol=1e-6;
  // cs_real_t time = cs_glob_time_step->t_cur;
  int step = cs_glob_time_step->nt_cur;
  do_trace = 0;

  if (!user_datap) {
    // Read the JSON options file, just to call the
    // appropriate constructor
    Json::Value opts;
    ifstream in("data.json");
    in >> opts;
    string udclass = opts["udclass"].asString();
    if (udclass == "ud_buoy_t") user_datap.reset(new ud_buoy_t);
    else if (udclass == "ud_vehicle_t") user_datap.reset(new ud_vehicle_t);
    else MYASSERT(0,"Unknown user data class \"%s\"",udclass.c_str());
  }
  
  user_datap->inituser();
  Json::Value &opts = user_datap->opts;

  int ndim=3;
  cs_real_t Asym=0.0,Awall=0.0;
  vector<cs_real_t> Asymi(ndim,0.0), Awalli(ndim,0.0);

  GETID(dim);
  for (cs_lnum_t fid = 0; fid<nfaces; fid++) {
    int iswall = 1;
    if (dim==2) {
      double
        anorxz = fabs(BFNOR(fid,0)) + fabs(BFNOR(fid,2)),
        anory = fabs(BFNOR(fid,1));
      iswall = anory<(1e8*anorxz);
    }
    vector<double> *Ap=NULL;
    if (iswall) {
      bc_type[fid] = CS_SMOOTHWALL;
      Ap = &Awalli;
      Awall += b_face_surf[fid];
    } else {
      bc_type[fid] = CS_SYMMETRY;
      Ap = &Asymi;
      Asym += b_face_surf[fid];
    }
    ICODCL(fid,tvar) = 3;
    RCODCL(fid,tvar,3) = 0.0;
    for (int l=0; l<ndim; l++)
      (*Ap)[l] += fabs(BFNOR(fid,l));
  }

  cs_parall_sum(1,CS_DOUBLE,&Asym);
  cs_parall_sum(3,CS_DOUBLE,Asymi.data());
  cs_parall_sum(1,CS_DOUBLE,&Awall);
  cs_parall_sum(3,CS_DOUBLE,Awalli.data());
  if (step==0) 
    PPRINTF("step %d, Asym %g (%g %g %g), Awall %g (%g %g %g)\n",
            step,Asym,Asymi[0],Asymi[1],Asymi[2],
            Awall,Awalli[0],Awalli[1],Awalli[2]);
}
