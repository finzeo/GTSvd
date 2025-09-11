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

//double sqwave(double t,double a,double b=NAN) {
//  if (ISNAN(b)) b=a;
//  double T = a+b;
//  return fmod(t,T)<a;
//}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_vehicle_t::inituser() {
  // DATA initially is null so this can be checked as
  // a flag of whether the problem was initialized or not.
  if (!opts) {
    init();
    psys2.opts = opts;
    psys2.udp = this;
    nrb = 1;
    GETID(nstep);
    GETDD(Dt);
    GETSNR(embcase);

    json_getv(opts,"Lvec",Lvec);

    ndim = 3;
    GETI(nrbp);
    nrbq = 4;
    nprtcl = nrbp*nrb;
    ndof = nprtcl*ndim;
    int nq = nrb*nrbq;
    nz = 0;

    GETDD(rhos);
    GETDD(deltas);
    GETDD(deltaf);
    double delta = 0.5*(deltas+deltaf);

    // Arrays containing the CG,velocity,rotation, and angular
    // velocity of all the RBs
    xc.resize(nrb*ndim);
    uc.resize(nrb*ndim);
    uc(0) = -25.0; // TEST
    wvec.resize(nrb*ndim);
    qv.resize(nq);
    xc.fill(0.0);
    uc.fill(0.0);
    wvec.fill(0.0);
    x.resize(ndof);
    v.resize(ndof);
    x.fill(0.0);
    v.fill(0.0);
    for(int i=0;i<ndof;i+=ndim) v(i)= -25.0; // TEST
    fres.resize(ndof);
    force.resize(nrb*ndim);
    force.fill(0.0);
    torque.resize(nrb*ndim);
    torque.fill(0.0);

    // Current roll and yaw angles
    phi = 0;
    psi = 0;
    psiold = psi;
    phiold = phi;
    psidot = 0;
    phidot = 0;
    ulat = 0;

    // If we have moving frame we have to compute the
    // movement of the displacement of the frame
    GETD(Dt);
    GETD(gz);
    GETD(mass);
    GETD(Cy12);
    GETD(Cy34);
    GETD(f);
    GETD(b);
    GETD(uaxmin);
    GETD(uaxtarget);
    GETD(Cax);
    double Dt2=sqr(Dt);

    // All the spheres have the same mass and this mass is
    // divide equally among the 4 prtcls
    masses.resize(nprtcl);
    GETDD(rhofr);

    GETID(do_fake_loop);
    
    typedef unique_ptr<mechsys2_t> ms2p_t;
    typedef unique_ptr<mechsys_t> msp_t;

    MYASSERT(nrb==1);
    int jrb=0;
    // These will be all instantiated with 4 prtcls for each RB
    rigid_body_t *e = new box_t;
    // Initialize the RB
    psys2.rigid_bodies.emplace_back(e);
    
    // Fill the indices. Right now we assume that
    // we have all RBs consecutive
    for (int l=0; l<nrbp; l++) {
      // Particle index of local prtcl L of RB indx JRB
      int lp=jrb*nrbp+l;
      e->indices.push_back(lp);
    }
    emd_t xbref;
    json_getm(opts["xbref"],xbref);
    json_getm(opts["xb"],xb);
    e->xpostb = xb;
    
    // FIXME:= can't use initial rotations so far
    evd_t xcg;
    GETDD(L);
    GETDD(w);
    GETDD(h);
    GETDD(zcg);
    GETD(Kphi);
    GETD(Cphi);
    json_getv(opts["xcg"],xcg);

    // Forces and torques data
    fy_intpl.resize(nstep+1);
    mz_intpl.resize(nstep+1);
    mx_intpl.resize(nstep+1);
    json_getv(opts["fl_intpl"],fy_intpl);
    json_getv(opts["mz_intpl"],mz_intpl);
    json_getv(opts["mx_intpl"],mx_intpl);
    //nsteps_v=nstep; // For rb_force arguments

    // Coordsof prtcls in octahedron
    emd_t xp(nrbp,ndim);
    evd_t II(ndim),JJ(ndim),mp(nrbp);
    axis.resize(ndim);
    GETDD(Ixx);
    GETDD(Izz);
    // Iyy (pitching) is irrelevant. We use the same as yaw (Izz)
    II << Ixx,Izz,Izz;
    // JJ is the aux tensor Sum(mj*xj*xj)
    JJ = -II;
    JJ.array() += 0.5*II.sum();
    // ESHV(II);
    // ESHV(JJ);
    // The width of the axis that we will use to simulate
    // the vehicle i.e. the particles on axis j will be at
    // +/-0.5*axis(j).
    xp.fill(0.0);
    for (int l=0; l<ndim; l++) {
      axis(l) = 2*sqrt(3*JJ(l)/mass);
      mp(2*l) = mass/6.0;
      mp(2*l+1) = mass/6.0;
      xp(2*l,l)  = -0.5*axis(l);
      xp.row(2*l) += xcg;
      xp(2*l+1,l)  = 0.5*axis(l);
      xp.row(2*l+1) += xcg;
    }
    ESHV(axis);
    ESHV(mp);
    ESHV(xp);
    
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

    // Forward tire
    xtires.resize(4,ndim);
    // Left and right front tires. Vehicle is oriented towards -X
    xtires <<
      -f,-0.5*w,-zcg, // Forward Left
      -f,+0.5*w,-zcg, // Forward Right
      +b,-0.5*w,-zcg, // Rear Left
      +b,+0.5*w,-zcg; // Rear Right
    ESHV(xtires);
    
    // Make the links
    // (This should be done in the object...)
    for (int l1=0; l1<nrbp-1; l1++) {
      for (int l2=l1+1; l2<nrbp; l2++) {
        if (l1/2!=l2/2) {
          // printf("doing restriction %d %d\n",l1,l2);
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
    jsave(opts,"data.json");

    {
      // Include restriction z0=z1 so that to avoid pitching 
      linres_t *resp = new linres_t;
      unique_ptr<mechsys_t> w(resp);
      resp->init(ndim,2,1);
      resp->ndim = ndim;
      resp->prtcls[0] = 0;
      resp->prtcls[1] = 1;
      resp->zindx[0] = nz++;
      // We impose x2 = x3
      resp->W << 0,0,1,  0,0,-1;
      resp->b << 0.0;
      mechsys2_wrapper_t *q = new mechsys2_wrapper_t;
      psys2.systems.push_back(ms2p_t(q));
      q->init(ndim,w);
    }

    if (0) {
      // Restrict both the Y and Z of the roll center
      // Include restriction
      // alpha*y4+(1-alpha)*y5=cnst
      // alpha*z4+(1-alpha)*z5=cnst
      // to let the body roll about roll axis y=0,z=zcr
      GETDD(zcr);
      double alpha = (zcr-xp(5,2))/(xp(4,2)-xp(5,2));
      linres_t *resp = new linres_t;
      unique_ptr<mechsys_t> w(resp);
      resp->init(ndim,2,2);
      resp->ndim = ndim;
      resp->prtcls[0] = 4;
      resp->prtcls[1] = 5;
      resp->zindx[0] = nz++;
      resp->zindx[1] = nz++;
      // We impose x2 = x3
      resp->W << 0,alpha,0,  0,(1-alpha),0,
        0,0,alpha,  0,0,(1-alpha);
      resp->b << 0,zcr;
      mechsys2_wrapper_t *q = new mechsys2_wrapper_t;
      psys2.systems.push_back(ms2p_t(q));
      q->init(ndim,w);
    } else if (1) {
      // Restrict just the Z coord of the roll center
      // Include restriction
      // alpha*z4+(1-alpha)*z5=cnst
      // to let the body roll about roll axis z=zcr
      GETDD(zcr);
      double alpha = (zcr-xp(5,2))/(xp(4,2)-xp(5,2));
      //cout << "alturas: " << xp(5,2) << ", " << xp(4,2) << endl;
      linres_t *resp = new linres_t;
      unique_ptr<mechsys_t> w(resp);
      resp->init(ndim,2,1);
      resp->ndim = ndim;
      resp->prtcls[0] = 4;
      resp->prtcls[1] = 5;
      resp->zindx[0] = nz++;
      // We impose x2 = x3
      resp->W << 0,0,alpha,  0,0,(1-alpha);
      resp->b << zcr;
      mechsys2_wrapper_t *q = new mechsys2_wrapper_t;
      psys2.systems.push_back(ms2p_t(q));
      q->init(ndim,w);
    }

    // Initialize restrictions
    PPRINTF("total restrictions %d\n",nz);
    z.resize(nz);
    z.fill(0.0);
    fres.fill(0.0);

    // Set the ref positions for the orientation of the RBs
    psys2.x0 = x;

    ESHV(psys2.x0);
    ESHV(xbref);
    ESHV(xb);

    if (cs_glob_rank_id<=0) {
      printf("PSYS options:\n");
      cout << psys2.opts << endl;
    }
    psys2.init(nprtcl,ndim,nz,masses,opts);

    // FIXME:= discard GZ
    psys2.gravity << 0,0,-gz;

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
	  //if (time>4.5 && time<4.65) cout << "Time: " << time << endl << "ucb: " << ucb << endl << "---" << endl; 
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
          // Get phi, psi, phidot and psidot
	        get_angles(phi,psi,phiold,psiold,phidot,psidot,time,Dt,x,v);
          // Get lateral velocity //
          // Actual position of the tires
          emd_t xt1 = xtires;
          rbp->bdy2earth(xt1,xtires);
          // Lateral unit vector perpendicular to vehicle axis but parallel to xy plane)
          evd_t etlat;
          // et points to right (positive y-direction)
          etlat  = (xt1.row(1)-xt1.row(0)+xt1.row(3)-xt1.row(2));
          //etlat = xt1.row(3)-xt1.row(2);
          //etlat(2) = 0.0;
          etlat.array() /= etlat.norm();
          //ulat = (uc.dot(etlat))*cos(phi);
          ulat = uc.dot(etlat)+1.0*phidot*cos(phi); //Se necesita la velocidad lateral de la parte inferior del vehículo, NO la del CG
          ulat = ulat/cos(psi); // Creo que porque Tunay muestra el valor de velocidad lateral "desproyectado" sobre el eje y tierra
          //ulat = uc.dot(etlat)+1.0*phidot+0.75*psidot;
        }
        Saveh5.append(time,x,v,z,xc,uc,qv,wvec,xpost,force,torque,phi,psi,phidot,psidot,ulat);
        if (nfreq>0 && step%nfreq==0) {
          printf("step_pre step %d, time %f\n",step,time);
          Saveh5.save();
        }
        psys2.advance(time,Dt,x,v,z,fres,nsubstep);
        time +=Dt;
        psiold = psi;
        phiold = phi;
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
      const char *ff="ncolls.h5";
      if (access(ff,F_OK)==0) unlink(ff);
      vector_h5write(ff,"ncolls",USF_DEBUG.collisions);
    } // do_fake_loop 

    if (do_fake_loop) cs_exit(0);
    // Call step_pre in order to compute the positions of the
    // RBs and initialize other stuff
    step_pre(0,0.0);
  } // ! opts
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_vehicle_t::step_pre(int step,double time) {
#if 0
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
#endif
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// Returns the total frc and trq on the RB. The CS computed
// value is added here
void ud_vehicle_t::rb_force(double time,
                            emd_t &xp,emd_t &u,vector<quat_t> &,emd_t &w,
                            emd_t &forces,emd_t &torques) {
  forces.fill(0.0);
  torques.fill(0.0);
  MYASSERT(nrb==1);
  // The rigid body representing the vehicle
  rgb_t &rbp = psys2.rigid_bodies[0];
  // Actual position of the tires
  emd_t xt1 = xtires;
  rbp->bdy2earth(xt1,xtires);
  // Lateral and axial unit vectors (parallel and perpendicular to vehicle axis)
  evd_t et,eax,ezb;
  // et points to right (positive y-direction)
  et  = (xt1.row(1)-xt1.row(0)+xt1.row(3)-xt1.row(2));
  //... but parallel to xy plane
  //et(2) = 0.0;
  
  // Coordsof prtcls in octahedron
    emd_t xptl(nrbp,ndim);
    evd_t II(ndim),JJ(ndim),mp(nrbp);
    axis.resize(ndim);
    GETDD(Ixx);
    GETDD(Izz);
    GETD(mass);
    // Iyy (pitching) is irrelevant. We use the same as yaw (Izz)
    II << Ixx,Izz,Izz;
    // JJ is the aux tensor Sum(mj*xj*xj)
    JJ = -II;
    JJ.array() += 0.5*II.sum();
    // ESHV(II);
    // ESHV(JJ);
    // The width of the axis that we will use to simulate
    // the vehicle i.e. the particles on axis j will be at
    // +/-0.5*axis(j).
    evd_t xcg;
    json_getv(opts["xcg"],xcg);
    xptl.fill(0.0);
    for (int l=0; l<ndim; l++) {
      axis(l) = 2*sqrt(3*JJ(l)/mass);
      xptl(2*l,l)  = -0.5*axis(l);
      xptl.row(2*l) += xcg;
      xptl(2*l+1,l)  = 0.5*axis(l);
      xptl.row(2*l+1) += xcg;
    }
  emd_t xpnow = xptl;
  rbp->bdy2earth(xpnow,xptl);
  et = xpnow.row(3)-xpnow.row(2);
  //et = xp1.row(3)-xp1.row(2);
  et(2) = 0;
  et.array() /= et.norm();
  // eax points forward (negative x-direction)
  eax  = (xt1.row(0)+xt1.row(1)-xt1.row(2)-xt1.row(3));
  eax  = xpnow.row(0)-xpnow.row(1);
  eax(2) = 0;
  eax.array() /= eax.norm();
  // phi = asin(et(2));
  ezb = cross(et,eax);
  // Unit vector parallel to y-direction (earth)
  evd_t ey_earth(3); ey_earth << 0,1,0;

  // Actual step
  GETDD(Dt);
  int istep_l=floor(time/Dt);
  int istep_s=ceil(time/Dt);
  //cout << "time: " << time << "istep: " << istep << endl;
  //if (time <= 1.1 && time >= 1.0) cout << "time: " << time << ", istep_l: " << istep_l << ", istep_s: " << istep_s << endl;

  //---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
  // EXPLICIT FORCES FOR A CASE
  // torques(0,0) = 1e5*regdelta(time,0.2);
  //torques(0,2) = 1e5*regheavis(time,0.,0.1);
  // Y force (earth axis)
  // forces(0,1) += 1e6*regdelta(time,0.5,1.0);
  // Y force (body axes)
  // torques.row(0) += -1e4*regheavis(time,0.5,1.0)*eax;
  double
    // The amplitude of the force, with a regularized delta
    ampli = 0*regheavis(time,0.1,0.5),
    // Alternating the direction with period 2*T
    T = 4,
    sign = 2.0*sqwave(time,T)-1.0,
    // Amplitude of angle [degree] of the front tires
    dtire = 20*M_PI/180.0*sign;
  forces.row(0) += ampli*sign*et;
  // forces.row(0) += -8e4*regheavis(time,1.5,2.0)*ezb;
  // forces.row(0) += 3e5*regdelta(time,3.0,3.5)*et;
  // MODIFICAR
  //forces.row(0) += 3e5*regdelta(time,3.0,3.5)*ey_earth;
  //forces.row(0) += 2.5e4*regheavis(time,2.0,3.0)*et; // Se pasa el tiempo de inicio propiamente dicho, con un período transiente, y el tiempo en que termina dicho transiente para llegar a la unidad
  double fy_act = fy_intpl(istep_l) + ((time - istep_l*Dt)/(istep_s*Dt-istep_l*Dt))*(fy_intpl(istep_s)-fy_intpl(istep_l)); // Intp lineal
  //forces.row(0) += 1.8*fy_act*et; // DA BIEN ASÍ SI TOMO TAL CUAL LAS FUERZAS DE TUNAY
  //forces.row(0) += fy_act*et;
  forces.row(0) += fy_intpl(istep_l)*et;
  //forces.row(0) += mass*psidot*ulat*et;
  // Fuerza lateral relativamente baja (ángulos pequeños)
  //forces.row(0) += 5e4*regheavis(time,3.5,4.0)*et;
  // Torque (rolido)
  //torques.row(0) += -1e4*regheavis(time,3.5,4.0)*(-eax); // eax POINTS FORWARD!
  double mx_act = mx_intpl(istep_l) + ((time - istep_l*Dt)/(istep_s*Dt-istep_l*Dt))*(mx_intpl(istep_s)-mx_intpl(istep_l)); // Intp lineal
  //torques.row(0) += -mx_act*(-eax);
  torques.row(0) += mx_intpl(istep_l)*(-eax);
  // Torque (guiñada)
  //torques.row(0)+= 4e2*regheavis(time,3.5,4.0)*ezb;
  double mz_act = mz_intpl(istep_l) + ((time - istep_l*Dt)/(istep_s*Dt-istep_l*Dt))*(mz_intpl(istep_s)-mz_intpl(istep_l)); // Intp lineal
  //torques.row(0) += -mz_act*ezb;
  torques.row(0) += -mz_intpl(istep_l)*ezb;
  // Spring
  torques.row(0) += (-Kphi*phi-Cphi*phidot)*(-eax);

  //---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
  // Control force to reach the target axial velocity
  //cout << "uc: " << uc << endl;
  double uax = uc.dot(eax);
  double fax = -Cax*(uax-uaxtarget);
  // fax = 2e5; // FIXME := just use a constant force
  forces.row(0) += fax*eax;
  // Force and torque on the tires
  evd_t dx,uk,ut,fk;
  // Minimum velocity
  for (int k=0; k<4; k++) {
    // DX is earth coords from CG
    dx = xt1.row(k).transpose()-rbp->xc;
    // UK is velocity of kth-tire
    uk = cross(rbp->wvec,dx) + rbp->uc;
    // U:= Lateral component of velocity
    ut = uk.dot(et)*et;
    //if (time>26.0 && time<26.1) {cout << "Vlat1: " << cross(rbp->wvec,dx) << endl << "Vlat2: " << rbp->uc << endl << "comp final1: " << uk.dot(et) << endl << "comp final final: " << uk.dot(et)*et << endl << endl;}

    double uaxk = max(abs(uk.dot(eax)),uaxmin);
    MYASSERT(uaxk>-0.01);
    fk = -0.5*(k<2? Cy12 : Cy34)*ut/uaxk;
    //if (time>26.0 && time<26.1) cout << "Fuerza sobre ruedas: " << fk << endl;
    //if (time>26.0 && time<26.1) cout << "vlat CG: " << rbp->uc << endl;
    //if (k<2) fk += 0.5*Cy12*dtire*et;
    forces.row(0) += fk;
    //if (time>26.0 && time<26.1) cout << "Fuerza neta parcial: " << forces.row(0) << endl;
    //cout << "torque: " << cross(dx,fk) << endl;
    torques.row(0) += cross(dx,fk);
#if 0
    ESHV(dx);
    ESHV(uk);
    ESHV(ut);
    ESHV(uax);
    ESHV(fk);
    cs_exit(0);
#endif
  }
  // cout << "ulat: " << et.dot(rbp->uc) << endl;
  //if(time>4 && time<8) cout << "forces: " << forces.row(0) << endl;
  // Coriolis force
  //forces.row(0) += -abs((rbp->uc).dot(eax))*psidot*(M_PI/180)*et;

  // ESHV(forces);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
  // Returns the instantaneous yaw and roll angles of a RB
  void ud_vehicle_t::get_angles(double& phia,double& psia, double& phiold, double& psiold, double& phidot, double& psidot, double& time, double& Dt, evd_t &xa, evd_t &va){
  MYASSERT(nrb==1);
  phia = asin((xa(3*ndim+2)-xa(2*ndim+2))/axis(1));
  phidot = (phia-phiold)/Dt;
  psia = asin(-(xa(0*ndim+1)-xa(1*ndim+1))/axis(0));
  psidot = (psia-psiold)/Dt;

  // The rigid body representing the vehicle
  //rgb_t &rbp = psys2.rigid_bodies[0];
  // Actual position of the tires
  //emd_t xt1 = xtires;
  //rbp->bdy2earth(xt1,xtires);
  // Lateral and axial unit vectors (parallel and perpendicular to vehicle axis)
  //evd_t et,eax,ezb;
  // et points to right (positive y-direction)
  //et  = (xt1.row(1)-xt1.row(0)+xt1.row(3)-xt1.row(2));
  //et.array() /= et.norm();
  // eax points forward (negative x-direction)
  //eax  = (xt1.row(0)+xt1.row(1)-xt1.row(2)-xt1.row(3));
  //eax.array() /= eax.norm();
  // Instantaneous roll angle (phia)
  //phia = asin(et(2))*180/M_PI;
  //phia = asin(et(2));
  // Instantaneous yaw angle
  //psia = atan2(eax(1),eax(0))*180/M_PI;
  //psia = asin(-et(0)/cos(phia))
  // Normalize psia (avoid steps)
  //if (abs(psia+360-psiold)<abs(psia-psiold)) psia+=360;
  //if (abs(psia-360-psiold)<abs(psia-psiold)) psia-=360;
  // Instantaneous yaw rate
  //psidot = (psia-psiold)/Dt;
  // cout << "psidot at time " << time << ": " << psidot << endl;
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// An explicit external force on prtcl j (treated explicitly)
void ud_vehicle_t
::prtcl_force_pre(double ta,evd_t &xa,evd_t &va) {
  //GETDD(Dt);
  // Compute the roll angle and roll rate
  //phi = ((xa(3*ndim+2)-xa(2*ndim+2))/axis(1));
  //phidot = (va(3*ndim+2)-va(2*ndim+2))/axis(1);
  //phidot = (phi-phiold)/Dt;
  // printf("ta %f, phi %f, phidot %f\n",ta,phi,phidot);
  //fz = (Kphi*phi*(1.0+5.0*sqr(phi))+Cphi*phidot)/axis(1); // Mayor rigidez
  //fz = (Kphi*phi+Cphi*phidot)/axis(1);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_vehicle_t
::prtcl_force(int j,double time,
                 evd_t &x,evd_t &v,evd_t &force) {
  // We have to apply a moment Kphi*phi = 2*fj*0.5*axis(1)
  // => fj = Kphi*phi/axis(1)
  //if (j==2) force(2) += fz;
  //if (j==3) force(2) -= fz;
}

//---:---<*>---:---<*>/---:---<*>---:---<*>---:---<*>
ud_vehicle_t::ud_vehicle_t()
  :  phi(NAN),phidot(NAN) { }

//---:----<*>---:---<*>---:---<*>---:---<*>---:---<*>
ud_vehicle_t::~ud_vehicle_t() {
  if (cs_glob_rank_id<=0) {
    Saveh5.save();
  }
}
