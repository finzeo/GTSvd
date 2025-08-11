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

#include <json/json.h>
#include <ANN/ANN.h>
#include "cs_prototypes.h"
#include "csuserfuns_config.hpp"
#include "csuserfuns.hpp"
#include "./userdata.hpp"

using namespace std;
using namespace cs_user_funs;
using namespace Json;

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_buoy_t::inituser() {
  // DATA initially is null so this can be checked as
  // a flag of whether the problem was initialized or not.
  if (!opts) {
    PPRINTF("init %s@%s\n", __PRETTY_FUNCTION__,__FILE__);
    init();
    psys2.opts = opts;
    psys2.udp = this;
    Value &rbs = opts["rigid_bodies"];
    nrb = rbs.size();
    MYASSERT(nrb==1,"nrb %d",nrb);
    GETID(nstep);
    GETDD(Dt);
    GETSNR(embcase);

    json_getv(opts,"Lvec",Lvec);

    ndim = 3;
    nrbp = 4;
    nrbq = 4;
    nprtcl = nrbp*nrb;
    ndof = nprtcl*ndim;
    int nq = nrb*nrbq;
    nz = 0;

    GETDD(D);
    GETDD(rhos);
    GETDD(deltas);
    GETDD(deltaf);
    GETDD(Lslab);
    double delta = 0.5*(deltas+deltaf);

    double R=0.5*D;
    // Arrays containing the CG,velocity,rotation, and angular
    // velocity of all the RBs
    xc.resize(nrb*ndim);
    uc.resize(nrb*ndim);
    wvec.resize(nrb*ndim);
    qv.resize(nq);
    xc.fill(0.0);
    uc.fill(0.0);
    wvec.fill(0.0);
    x.resize(ndof);
    v.resize(ndof);
    x.fill(0.0);
    v.fill(0.0);
    fres.resize(ndof);
    force.resize(nrb*ndim);
    force.fill(0.0);
    torque.resize(nrb*ndim);
    torque.fill(0.0);

    // Anchor point
    evd_t xca;
    json_getv(opts,"xca",xca);
    GETDD(Lchord);
    xc = xca;

    // If we have moving frame we have to compute the
    // movement of the displacement of the frame
    GETD(mvbox);
    GETD(Dt);
    GETD(gz);
    double Dt2=sqr(Dt);
    MYASSERT(mvbox==1);
    GETD(Abox);
    GETD(Tbox);
    GETD(Tboxrelax);
    wbox = 2*M_PI/Tbox;
    gx0 = Abox*sqr(wbox);
    tepsln = 1e-2*Dt;
    if (cs_glob_rank_id<=0) {
      xbox.resize(nstep,0.0);
      abox.resize(nstep,0.0);
      for (int j=0; j<nstep; j++) {
        double time=j*Dt;
        xbox[j] = xboxfun(time);
        abox[j] = (xboxfun(time+tepsln)
                   -2*xboxfun(time)+xboxfun(time-tepsln))/Dt2;
      }
      const char *f="xbox.h5";
      if (access(f,F_OK)==0) unlink(f);
      vector_h5write(f,"xbox",xbox);
      vector_h5write(f,"abox",abox);
    }
    
    // All the spheres have the same mass and this mass is
    // divide equally among the 4 prtcls
    masses.resize(nprtcl);
    GETDD(rhofr);
    vol=(1.0/6.0)*M_PI*pow(D,3.0); // Vol of buoy
    mass=vol*rhos;                 // Mass of buoy
    mdisp=vol*rhofr;                 // Displaced mass
    opts["mass"]=mass;

    GETID(do_fake_loop);
    
    string inertia_case = "";
    GETSNR(inertia_case);
    double Ixxanly=NAN;
    evd_t IIa;
    typedef unique_ptr<mechsys2_t> ms2p_t;
    typedef unique_ptr<mechsys_t> msp_t;
    // For special case "equilibrist"
    // This case represents an "equilibrist toy" as shown in this video
    // of "Date Un Short" (Javier Santaolalla) YoutTube Channel
    // https://youtube.com/shorts/xhMejjrOlt4?feature=share
    // Also this https://youtu.be/2I6j5vsYwH4
    GETID(equil_case);
    Json::Value *eqdatap = NULL;
    emd_t xbref;
    if (equil_case) eqdatap = &opts["eqdata"];
      
    for (int jrb=0; jrb<nrb; jrb++) {
      // These will be all instantiated with 4 prtcls for each RB
      Value &rb = rbs[jrb];
      rigid_body_t *e = NULL;
      string typ = rb["type"].asString();
      if (typ=="ellipsoid_t") e = new ellipsoid_t;
      else if (typ=="box_t") e = new box_t;
      else MYASSERT(0,"unknown RB type %s",typ.c_str());
      // Initialize the RB
      psys2.rigid_bodies.emplace_back(e);
    
      // Fill the indices. Right now we assume that
      // we have all RBs consecutive
      for (int l=0; l<nrbp; l++) {
        // Particle index of local prtcl L of RB indx JRB
        int lp=jrb*nrbp+l;
        e->indices.push_back(lp);
      }

      if (!rb["xpostb"].isNull())
        json_getm(rb["xpostb"],e->xpostb);
      // ESHV(e->xpostb);
      // FIXME:= so far we assume that we have only
      // ellipsoid_t and box_t
      ellipsoid_base_t *eb = dynamic_cast<ellipsoid_base_t*>(e);
      // Ref position and masses of the individual particles
      evd_t mp;
      emd_t xp;
      evd_t axis(ndim),II(ndim),JJ(ndim);

      json_getv(rb,"axis",axis);
      json_getv(rb,"II",II);
      
      JJ = -II;
      JJ.array() += 0.5*II.sum();
      IIa = II;
      if (cs_glob_rank_id<=0) {
        ESHV(axis);
        ESHV(II);
        ESHV(JJ);
        SHV(mass);
      }
      MYASSERT(JJ.minCoeff()>0);
    
      // FIXME:= can't use initial rotations so far
      quat_t q(1,0,0,0);
      evd_t xcc;
      if (embcase=="equilibrist") {
         mass = opts["rigid_bodies"][0]["mass"].asDouble();
        json_getv((*eqdatap)["xcg"],xcc);
        xcc(2) += 0.005;
        SHV(mass);
        ESHV(xcc);
      } else if (embcase=="buoy") {
        xcc = 0.5*Lvec;
        // xcc(2) = 0.5*axis(2)+0.01;
        xcc(2) = Lchord;
      } else if (embcase=="slab") {
        xcc = 0.5*Lvec;
      } else MYASSERT(0,"unknown case %s",embcase.c_str());
      eb->init(xp,mp,xcc,q,axis,mass,II);
      if (cs_glob_rank_id<=0) {
        printf("masses and particle coords\n");
        ESHV(mp);
        ESHV(xp);
      }
      
      // Load the particle positions for this RB in the global system
      for (int j=0; j<nrbp; j++) {
        int kp = e->indices[j];
        x.segment(kp*ndim,ndim) = xp.row(j).transpose();
        masses(kp) = mp(j);
      }

      // Make the links
      // (This should be done in the object...)
      for (int l1=0; l1<nrbp-1; l1++) {
        for (int l2=l1+1; l2<nrbp; l2++) {
          link_t *lp = new link_t;
          unique_ptr<mechsys_t> w(lp);
          // The two particles in this bar
          int 
            kp1=e->indices[l1],
            kp2=e->indices[l2];
          lp->ndim = ndim;
          lp->prtcls[0] = kp1;
          lp->prtcls[1] = kp2;
          lp->zindx[0] = nz++;
          evd_t 
            xp1=x.segment(kp1*ndim,ndim),
            xp2=x.segment(kp2*ndim,ndim);
          lp->length = (xp2-xp1).norm();

          mechsys2_wrapper_t *q=new mechsys2_wrapper_t;
          // psys2.systems.emplace_back(ms2p_t(q));
          psys2.systems.push_back(ms2p_t(q));
          q->init(ndim,w);
        }
      }
    }
    jsapp(opts["IIanly"],IIa);
    jsave(opts,"data.json");

    if (1) { 
      // Chord
      link1_t *l1p = new link1_t;
      unique_ptr<mechsys_t> w(l1p);
      l1p->ndim = ndim;
      l1p->x0 = xca;
      // FIXME:= Right now we are using the
      // ellipsoid.init() function in order to build the
      // prtcl array, and that one uses a regular
      // tetra. So that we are fixing plainly
      // one vertex of the tetra. 
      // l1p->length = Lchord-R;
      l1p->length = (x.segment(0,3)-xca).norm();
      l1p->prtcls[0] = 0;
      l1p->zindx[0] = nz++;
        
      mechsys2_wrapper_t *q = new mechsys2_wrapper_t;
      psys2.systems.push_back(ms2p_t(q));
      q->init(ndim,w);
    }

    if (0 && !equil_case) {
      MYASSERT(nrb==1);
      Value &rb = rbs[0];
      string typ = rb["type"].asString();
      MYASSERT(typ=="box_t");
      rigid_body_t *rbp = psys2.rigid_bodies[0].get();
      ellipsoid_base_t *b = dynamic_cast<box_t*>(rbp);
      // Coords of RB control points
      xb.resize(8,ndim);
      xb << 0,0,0, 1,0,0, 1,1,0, 0,1,0,
        0,0,1, 1,0,1, 1,1,1, 0,1,1;
      xb.array() -= 0.5;
      for (int l=0; l<ndim; l++)
        xb.col(l) *= b->axis(l);
    }

    GETID(restrict_rotations);
    if (restrict_rotations) {
      // Include restriction so that to avoid rotations of the buoy
      linres_t *resp = new linres_t;
      unique_ptr<mechsys_t> w(resp);
      resp->init(ndim,2,1);
      resp->ndim = ndim;
      resp->prtcls[0] = 2;
      resp->prtcls[1] = 3;
      resp->zindx[0] = nz++;
      // We impose x2 = x3
      resp->W << 1,0,0,  -1,0,0;
      resp->b << 0.0;
      mechsys2_wrapper_t *q = new mechsys2_wrapper_t;
      psys2.systems.push_back(ms2p_t(q));
      q->init(ndim,w);
    }

#if 0
    // Check correct moment of inertia
    ESHV(masses);
    ESHV(x);
    for (int jrb=0; jrb<nrb; jrb++) {
      vector<int> &indices = psys2.rigid_bodies[jrb];
      // Check that total mass,
      // XCG and inertia are OK
      evd_t xcg(ndim);
      emd_t II(ndim,ndim);
      double massc=0;
      II.fill(0.0);
      xcg.fill(0.0);
      for (int k=0; k<nrbp; k++) {
        int kp=indices[k];
        massc += masses(kp);
        xcg += masses(kp)*x.segment(kp*ndim,ndim);
      }
      xcg /= massc;
      printf("JRB %d ---\n",jrb);
      ESHV(xcg);
      SHV(rbmass(jrb));
      ESHV(xc.segment(jrb*ndim,ndim));
      emd_t Id;
      Id.setIdentity(ndim,ndim);
      for (int k=0; k<nrbp; k++) {
        int kp=indices[k];
        evd_t rp(ndim);
        rp = x.segment(kp*ndim,ndim)-xcg;
        II += masses(kp)*(rp.dot(rp)*Id-rp*rp.transpose());
      }
      ESHV(II);
      double tol=1e-10;
      MYASSERT(fabs(massc-rbmass(jrb))<tol,"mascc %g rbmass %g",
               massc,rbmass(jrb));
      for (int j=0; j<ndim; j++) {
        for (int l=0; l<ndim; l++) {
          if (j!=l) {
            MYASSERT(fabs(II(j,l))<tol,"II(j,l)",II(j,l));
          } else {
            MYASSERT(fabs(II(j,l)-Ixxanly)<tol,
                     "II(j,l) %g, IIanly %g",II(j,l),Ixxanly);
          }
        }
      }
    }
#endif
      
    // Initialize restrictions
    PPRINTF("total restrictions %d\n",nz);
    z.resize(nz);
    z.fill(0.0);
    fres.fill(0.0);

#if 0
    if (!equil_case) {
      // Build the six planes
      pfv.resize(2*ndim);
      int lpf=0;
      for (int j=0; j<ndim; j++) {
        plane_force_t *pf = &pfv[lpf++];
        pf->init(opts);
        pf->normal.resize(ndim);
        pf->x0.resize(ndim);
        pf->normal.fill(0.0);
        pf->normal(j) = -1.0;
        pf->x0.fill(0.0);

        pf = &pfv[lpf++];
        pf->init(opts);
        pf->normal.resize(ndim);
        pf->x0.resize(ndim);
        pf->normal.fill(0.0);
        pf->normal(j) = 1.0;
        pf->x0 = Lvec;
      }
    } else {
      pfv.resize(1);
      plane_force_t *pf = &pfv[0];
      pf->init(opts);
      pf->normal.resize(ndim);
      pf->x0.resize(ndim);
      pf->normal.fill(0.0);
      pf->normal << 0,0,-1;
      json_getm(opts["eqdata"]["xbref"],xbref);
      json_getm(opts["eqdata"]["xb"],xb);
    }
#endif
    
    // Set the ref positions for the orientation of the RBs
    psys2.x0 = x;

    if (cs_glob_rank_id<=0) {
      ESHV(psys2.x0);
      ESHV(xbref);
      ESHV(xb);
      printf("PSYS options:\n");
      cout << psys2.opts << endl;
    }
    psys2.init(nprtcl,ndim,nz,masses,opts);

    // FIXME:= discard GZ
    psys2.gravity << 0,0,-gz;
    // psys2.gravity << 0,0,0;

    // Simulate artificially the system and stop
    GETID(nsubstep);
    GETID(nfreq);
    USF_DEBUG.gscale = mass/sqr(Dt/nsubstep);
    PPRINTF("gscale %g\n",USF_DEBUG.gscale);

    // "Fake loop" means that we run the mechanical system
    // of particles without interacting with the fluid. Just
    // to see how the mechanical system behaves and much
    // more cheaply
    if (cs_glob_rank_id<=0 && do_fake_loop) {
      chrono_t chrono;
      chrono.start();
      USF_DEBUG.linsolv.reset();
      USF_DEBUG.rbforce.reset();
      USF_DEBUG.nwsolve.reset();
      USF_DEBUG.nwpart.reset();
      double time=0.0;
      for (int step=0; step<nstep; step++) {
        USF_DEBUG.step=step;
        emd_t xpost;
        // Load the position and angular momentum
        // Compute position, linear and angular velocity
        for (int jrb=0; jrb<nrb; jrb++) {
          rgb_t &rbp = psys2.rigid_bodies[jrb];
          evd_t xcb(ndim),ucb,wvecb;
          quat_t q;
          xcb.fill(0.0);
          ucb=xcb;
          wvecb=xcb;
          psys2.get_rbposition(jrb,time,x,v,xcb,ucb,q,wvecb);
          rbp->xc = xcb;
          rbp->uc = ucb;
          rbp->wvec = wvecb;
          rbp->q = q;
          rbp->qinv = q.inverse();
          // QSHV(rbp->q);
          // QSHV(rbp->qinv);
          xc.segment(jrb*ndim,ndim) = xcb;
          uc.segment(jrb*ndim,ndim) = ucb;
          qv.segment(jrb*nrbq,nrbq) = q2evd(q);
          wvec.segment(jrb*ndim,ndim) = wvecb;
          if (rbp->xpostb.size()>0) {
            emd_t xposte;
            rbp->bdy2earth(xposte,rbp->xpostb);
            econcat(xpost,xposte);
          }
        }
        Saveh5.append(time,x,v,z,xc,uc,qv,wvec,xpost,force,torque);
        if (nfreq>0 && step%nfreq==0) {
          printf("step_pre step %d, time %f\n",step,time);
          Saveh5.save();
        }
        psys2.advance(time,Dt,x,v,z,fres,nsubstep);
        time +=Dt;
      }
      printf("nrb %d, nstep %d, nsubstep %d, elaps %f, "
             "linsolv %f, rbforce %f, nwsolve %f, "
             "nwpart %f\n",
             nrb,nstep,nsubstep,chrono.elaps(),
             USF_DEBUG.linsolv.elaps(),
             USF_DEBUG.rbforce.elaps(),
             USF_DEBUG.nwsolve.elaps(),
             USF_DEBUG.nwpart.elaps());
      Saveh5.save();
      const char *f="ncolls.h5";
      if (access(f,F_OK)==0) unlink(f);
      vector_h5write(f,"ncolls",USF_DEBUG.collisions);
    } // do_fake_loop 

    if (do_fake_loop) cs_exit(0);
    // Call step_pre in order to compute the positions of the
    // RBs and initialize other stuff
    step_pre(0,0.0);
  } // ! opts
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_buoy_t::step_pre(int step,double time) {
  if (cs_glob_rank_id<=0) {
    GETDD(Dt);
    GETID(nfreq);
    GETID(nsubstep);
    // Load the position and angular momentum in
    // xc,uc,qv,wvec in master
    emd_t xpost;
    for (int jrb=0; jrb<nrb; jrb++) {
      rgb_t &rbp = psys2.rigid_bodies[jrb];
      evd_t xcb(ndim),ucb,wvecb;
      quat_t q;
      xcb.fill(0.0);
      ucb=xcb;
      wvecb=xcb;
      psys2.get_rbposition(jrb,time,x,v,xcb,ucb,q,wvecb);
      xc.segment(jrb*ndim,ndim) = xcb;
      uc.segment(jrb*ndim,ndim) = ucb;
      qv.segment(jrb*nrbq,nrbq) = q2evd(q);
      wvec.segment(jrb*ndim,ndim) = wvecb;
      if (rbp->xpostb.size()>0) {
        emd_t xposte;
        rbp->bdy2earth(xposte,rbp->xpostb);
        econcat(xpost,xposte);
      }
    }
    Saveh5.append(time,x,v,z,xc,uc,qv,wvec,xpost,force,torque);
    if (nfreq>0 && step%nfreq==0) {
      printf("step_pre step %d, time %f\n",step,time);
      Saveh5.save();
    }
    psys2.advance(time,Dt,x,v,z,fres,nsubstep);
  }

  // Bcast the states to all the variables
  cs_parall_bcast(0,ndim*nrb,CS_DOUBLE,xc.data());
  cs_parall_bcast(0,ndim*nrb,CS_DOUBLE,uc.data());
  cs_parall_bcast(0,nrbq*nrb,CS_DOUBLE,qv.data());
  cs_parall_bcast(0,ndim*nrb,CS_DOUBLE,wvec.data());

  // Load the position and angular momentum in
  // xc,uc,q,wvec in workers
  evd_t qvj;
  for (int jrb=0; jrb<nrb; jrb++) {
    rgb_t &rbp = psys2.rigid_bodies[jrb];
    rbp->xc = xc.segment(jrb*ndim,ndim);
    rbp->uc = uc.segment(jrb*ndim,ndim);
    qvj = qv.segment(jrb*nrbq,nrbq);
    // FIXME := uncomment
    rbp->q = evd2q(qvj);
    rbp->qinv = rbp->q.inverse();
    // QSHV(rbp->q);
    // QSHV(rbp->qinv);
    rbp->wvec = wvec.segment(jrb*ndim,ndim);
  }
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// Returns the total frc and trq on the RB. The CS computed
// value is added here
void ud_buoy_t::rb_force(double time,
                         emd_t &xp,emd_t &u,vector<quat_t> &,emd_t &w,
                         emd_t &forces,emd_t &torques) {
  MYASSERT(nrb==1);
  int jrb=0;
  forces.fill(0.0);
  torques.fill(0.0);
#if 1
  // Falling sphere test
  // Add the standard forces (wall and collisions)
  // psys2.std_rb_force(time,x,u,w,forces,torques);
  // int nrb = psys2.rigid_bodies.size();

  MYASSERT(embcase=="buoy");
  double aboxt = (xboxfun(time+tepsln)
                  -2*xboxfun(time)
                  +xboxfun(time-tepsln))/sqr(tepsln);
  evd_t gb(ndim);
  gb << -aboxt,0,-gz;
  for (int jrb=0; jrb<nrb; jrb++) {
    double massj = psys2.rigid_bodies[jrb]->mass();
    forces.row(jrb) += gb*(massj-mdisp);
    // FIXME := I don't know if some torque should be added here
    // (I think no).
  }

  // Add the CS computed forces and torques. 
  // We add a "coupling" factor so as to have a smaller
  // effect on the fluid
  GETDD(rhofr);
  GETDD(fluid_coupling);
  for (int jrb=0; jrb<nrb; jrb++) {
    forces.row(jrb) += fluid_coupling*rhofr*force.segment(jrb*ndim,ndim);
    torques.row(jrb) += fluid_coupling*rhofr*torque.segment(jrb*ndim,ndim);
  }
#endif
  // forces(jrb,1) = 0.1*regdelta(time,0.05);
  if (embcase=="equilibrist") {
    forces(jrb,0) = 0.3*regdelta(time,0.01);
    torques(jrb,2) = 0.018*regdelta(time,0.01,0.05);
  } else if (embcase=="slab") {
    forces(jrb,2) = 0.01*regdelta(time,0.1);
  }
  rigid_body_t *rbp = psys2.rigid_bodies[jrb].get();
  evd_t frcj(ndim),trqj(ndim);
  // do_trace = 1;
  int npf = pfv.size();
  for (int k=0; k<npf; k++) {
    rbp->wall_forces(pfv[k],xb,frcj,trqj);
    forces.row(0) += frcj;
    torques.row(0) += trqj;
  }
  GETD(Aslab);
  double
    Cslab = 1000,
    xslab = xslabfun(time),
    epsln = 1e-5,
    vslab = (xslabfun(time+epsln)-xslabfun(time-epsln))/(2*epsln);
  // SHV(xslab);
  // SHV(vslab);
  // SHV(xp(0,0));
  double tauslab = 0.1;
  // Include a spring and damp control of the slab position w.r.t. the target
  // given by xslabfun
  forces(0,0) +=
    -Cslab*(xp(0,0)-xslab)
    -Cslab*tauslab*(u(0,0)-vslab);
#if 0
  double 
    Ty = 0.05*regdelta(time,0.1),
    Tz = 0.0001*regdelta(time,0.1,0.11);
  torques.row(0) << 0,Ty,Tz;
#endif
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
ud_buoy_t::ud_buoy_t() {}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
double ud_buoy_t::xboxfun(double time) {
  // return Abox*regheavis(time,Tboxrelax)*sin(wbox*time);
  // double tfac2 = regheavis(time,3.0,3.5,1.0,0.0);
  return Abox*regheavis(time,Tboxrelax)*sin(wbox*time);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
double ud_buoy_t::xslabfun(double time) {
  return 0.5*Lvec(0)+Aslab*regheavis(time,Tboxrelax)*sin(wbox*time);
}


//---:----<*>---:---<*>---:---<*>---:---<*>---:---<*>
ud_buoy_t::~ud_buoy_t() {
  if (cs_glob_rank_id<=0) {
    Saveh5.save();
  }
}
