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
#include <ANN/ANN.h>

using namespace std;
using namespace cs_user_funs;

unique_ptr<ud_t> user_datap;
usf_debug_t USF_DEBUG;

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_t::saveh5() {
  const char *f="xprtcl.h5";
  if (access(f,F_OK)==0) unlink(f);
  vector_h5write(f,"xprtcl",wx);
  vector_h5write(f,"vprtcl",wv);
  vector_h5write(f,"zprtcl",wz);
  vector_h5write(f,"xvw",xvw);
  vector_h5write(f,"csforce",csforce);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_t::inituser() {
#if 0
  // DATA initially is null so this can be checked as
  // a flag of whether the problem was initialized or not. 
  if (!opts) {
    init();
    ndim = 3;
    GETD(L);
    GETD(Lz);
    GETD(h);
    GETD(T);
    GETD(ax);
    GETD(az);
    // Z Amplitud of movement 
    GETD(Ab);
    // Maximum angle of rotation
    GETD(thmax);
    GETI(dim);
    GETSNR(embcase);
    // UB is the characteristic peripheral velocity of the body
    GETD(Lsol);
    GETD(xxc);
    // AB is the horizontal displacement of the body
    // So far we have just movement in one direction or the other
    MYASSERT(Ab==0 || thmax==0.0);
    xc.resize(ndim);
    xc << 0.5*L,0.5*L,0.5*Lz;
    if(dim==2) xc(2)=0.5*h;
    uc.resize(ndim);
    uc.fill(0.0);
    wvec.resize(ndim);
    wvec.fill(0.0);
    force.resize(ndim);
    force.fill(0.0);
    torque.resize(ndim);
    torque.fill(0.0);
    pos.resize(3);
    dpdt.resize(3);
    d2pdt2.resize(3);
    GETI(use_anly_frcs);
    if (cs_glob_rank_id<=0) {
      psys.opts = opts;
      psys.udp = this;
      rhof=998;                 // Fluid density
      // Density of solid
      // rhos=367;                 // For a buoy
      rhos=15000;                     // For a pendulum
      D=0.1;                         // Diameter of sphere
      vol=(1.0/6.0)*M_PI*pow(D,3.0); // Vol of buoy
      mass=vol*rhos;                 // Mass of buoy
      mdisp=vol*rhof;                // Displaced mass
      // Paper values
      if (0) {
        // This are the best fit for 1prtcl
        Cd=0.25;                       // Non-dim drag coef 
        Cmadd=0.54;                    // Added mass coef
      } else if (0) {
        // This are the best fit for 1prtcl
        Cd=0.25;                       // Non-dim drag coef 
        Cmadd=0.50;                    // Added mass coef
      } else {
        // Just try
        Cd=0.05;                       // Non-dim drag coef 
        Cmadd=0.50;                    // Added mass coef
      }
      madd=Cmadd*mdisp;              // Added mass
      gz=9.8;                         //Gravity
      GETD(Lchord); // Distance from anchor to center of sphere
      mrat=(mdisp-mass)/(mass+madd); // Buoyancy mass vs total mass ratio
      w=sqrt(fabs(mrat)*gz/Lchord);   // Natural frequency 
      printf("Natural frequency %f\n",w/(2*M_PI));
      Area=0.25*M_PI*sqr(D);         // Frontal area

      GETD(Abox);
      GETD(fext);
      printf("fext %g, Abox %g\n",fext,Abox);
      typedef unique_ptr<mechsys_t> msp_t;

      // Initialize the structure. Fully submerged buoy
      GETID(use_buoy3d);
      if (!use_buoy3d) {
        // Buoy as just one point
        // This is modeled with a one sided fixed bar (link1_t)
        nprtcl=1,ndim=3,nz=0;
        ndof=nprtcl*ndim;
        x.resize(ndof);
        v.resize(ndof);
        x.fill(0.0);
        v.fill(0.0);
        fres.resize(ndof);
        masses.resize(nprtcl);
      
        masses.fill(mass+use_anly_frcs*madd);
        if (use_anly_frcs) 
          PPRINTF("Using madd %g\n",madd);

        // Link between anchor and first prtcl
        link1_t *l1p = new link1_t;
        psys.systems.push_back(msp_t(l1p));
        l1p->ndim = ndim;
        l1p->x0.resize(ndim);
        l1p->x0 << 0.5*L,0.5*L,0.0;
  
        l1p->length=Lchord;
        l1p->prtcls[0]=0;
        l1p->zindx[0] = nz++;

        // Initializes the particles, velocities and multipliers
        // for the system
        x << 0.5*L,0.5*L,Lchord;
        z.resize(nz);
        z.fill(0.0);
        fres.fill(0.0);
      } else {
#if 0        
        // BUOY 3D. 6 PARTICLES WITH BARS VERSION
        nprtcl=6,ndim=3,nz=0;
        ndof=nprtcl*ndim;
        x.resize(ndof);
        v.resize(ndof);
        x.fill(0.0);
        v.fill(0.0);
        fres.resize(ndof);
        masses.resize(nprtcl);
        masses.fill((mass+use_anly_frcs*madd)/nprtcl);

        emd_t xx(nprtcl,ndim);

        double R=0.5*D;
        // Center of buoy
        evd_t xc(ndim),x0(ndim);
        x0 << 0.5*L,0.5*L,0.0;
        xc << 0.5*L,0.5*L,Lchord;
        // First load the coords relative to the center of
        // the sphere. Putting the 6 particles at a distance
        // of a=sqrt(0.775*R the intertia moments are the
        // same as for the sphere
        aprtcl=0.775*R;
        xx.row(0) << 0,0,-aprtcl;
        xx.row(1) << 0,0,+aprtcl;
        xx.row(2) << -aprtcl,0,0;
        xx.row(3) << +aprtcl,0,0;
        xx.row(4) << 0,-aprtcl,0;
        xx.row(5) << 0,+aprtcl,0;
        for (int k=0; k<nprtcl; k++) xx.row(k) += xc;
        // Link between anchor and first prtcl
        link1_t *l1p = new link1_t;
        psys.systems.push_back(msp_t(l1p));
        l1p->ndim = ndim;
        l1p->x0 = x0;
  
        l1p->length=Lchord-aprtcl;
        l1p->prtcls[0]=0;
        l1p->zindx[0] = nz++;
#else
        // BUOY 3D. 4 PARTICLES WITH BARS VERSION
        // If rhos>rhof assume it is a pendulum
        bool is_pendulum=(rhos>rhof);

        nprtcl=4,ndim=3,nz=0;
        ndof=nprtcl*ndim;
        x.resize(ndof);
        v.resize(ndof);
        x.fill(0.0);
        v.fill(0.0);
        fres.resize(ndof);
        masses.resize(nprtcl);
        weights.resize(nprtcl);
        weights.fill(5.0/18.0);
        weights(0) = (3.0/18.0);
        double masseff=(mass+use_anly_frcs*madd);
        double R=0.5*D;
        // Masses on the base are 3/10, mass on the top is 1/10
        masses = masseff*weights;
        vector<int> indices = {0,1,2,3};
        psys.rigid_bodies.push_back(indices);

        emd_t xx(nprtcl,ndim);
        evd_t xc(ndim),x0(ndim);
        // Anchor
        x0 << 0.5*L,0.5*L,(is_pendulum? Lz : 0.0);
        // Center of buoy
        // Initial position
        xc << 0.07,0.07,0.07;
        // xc << 0.19,0.19,0.33;
        // First load the coords relative to the center of
        // the sphere.
        // If it is a 
        double a=R/5.0,b=0.6928203230297*R;
        // If it is a pendulum invert Z
        double sz = (is_pendulum? -1.0 : 1.0);
        xx.row(0) << 0,0,-sz*R;
        for (int k=0; k<3; k++) {
          double phi=k*2.0*M_PI/3.0;
          xx.row(1+k) << b*cos(phi),b*sin(phi),sz*a;
        }
        {
          // Check that total mass,
          // XCG and inertia are OK
          evd_t xcg(ndim),II(ndim);
          double massc=0;
          II.fill(0.0);
          xcg.fill(0.0);
          for (int k=0; k<nprtcl; k++) {
            massc += masses(k);
            xcg += masses(k)*xx.row(k);
            for (int l=0; l<ndim; l++)
              II(l) += masses(k)*sqr(xx(k,l));
          }
          double tol=1e-10;
          printf("masseff %g, sum(masses) %g\n",massc,masseff);
          xcg /= massc;
          printf("xcg %g %g %g\n",xcg(0),xcg(1),xcg(2));
          double Isum = II.sum();
          II = -II;
          II.array() += Isum;
          double Ianly=0.4*masseff*sqr(R);
          printf("I %g %g %g, I(anly) %g\n",
                 II(0),II(1),II(2),Ianly);

          MYASSERT(fabs(massc-masseff)<tol);
          MYASSERT(xcg.norm()<tol);
          for (int k=0; k<ndim; k++)
            MYASSERT(fabs(II(k)-Ianly)<tol);
        }
        for (int k=0; k<nprtcl; k++) xx.row(k) += xc;
        // Link between anchor and first prtcl
        GETID(use_pendulum);
        if (!use_pendulum) {
          link1_t *l1p = new link1_t;
          psys.systems.push_back(msp_t(l1p));
          l1p->ndim = ndim;
          l1p->x0 = x0;
  
          l1p->length=Lchord-R;
          l1p->prtcls[0]=0;
          l1p->zindx[0] = nz++;
        }
#endif

        // Initializes the particles, velocities and multipliers
        // for the system
        emd_t xxx=xx;
        xxx.transposeInPlace();
        xxx.resize(ndof,1);
        x = xxx.col(0);
        for (int k=0; k<nprtcl-1; k++) {
          for (int l=k+1; l<nprtcl; l++) {
            link_t *lp = new link_t;
            lp->ndim = ndim;
            lp->prtcls[0] = k;
            lp->prtcls[1] = l;
            lp->zindx[0] = nz++;
            lp->length = (xx.row(k)-xx.row(l)).norm();
            psys.systems.push_back(move(msp_t(lp)));
          }
        }
#if 0
        // Add a restriction that the top particle is
        // aligned with the bottom one. This should be ndim-1
        // restrictions xp1(j).
        // We add just one restriction for the X direction
        // and linearize
        linres_t *resp = new linres_t;
        // Ref Z coords of the prtcls
        double 
          z0=Lchord-aprtcl,
          z1=Lchord+aprtcl;
        // 2 prtcls, 1 restriction
        resp->init(ndim,2,1);
        resp->ndim = ndim;
        // Apply to prtcls (bot) and 1 (top)
        resp->prtcls[0] = 0;
        resp->prtcls[1] = 1;
        // Just one restriction
        resp->zindx[0] = nz++;
        // Linearized version. X displacement
        // must be prop to the vertical coords
        resp->W << z1,0,0, -z0,0,0;
        // RHS due to the fact that the X coord is not centered
        resp->b << (z1-z0)*0.5*L;
        // Add the resitriction
        psys.systems.push_back(msp_t(resp));
#endif

        printf("total restrictions %d\n",nz);
        z.resize(nz);
        z.fill(0.0);
        fres.fill(0.0);
      }

      // Add a gravity
      ESHV(masses);
      cout << psys.opts << endl;
      psys.init(nprtcl,ndim,nz,masses);
    }
  }
#else
  MYASSERT(0,"OBSOLETE!!");
#endif

}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_t::step_pre(int step,double time) {
#if 0
  // Ang vel for oscillation
  GETDD(Dt);
  if (0) {
    // Movement imposed
    w = 2*M_PI/T;
    double ep = 1e-4*Dt;
    VectorXd posm(ndim),posp(ndim);
    position(time,pos);
    position(time-ep,posm);
    position(time+ep,posp);
    dpdt = (posp-posm)/(2*ep);
    d2pdt2 = (posp-2*pos+posm)/sqr(ep);
    // Position of cylinder
    xc << pos(0),0.5*h,pos(1);
    if (dim==3) xc(1)=0.5*Lz;
    uc << dpdt(0),0.0,dpdt(1);
    wvec << 0.0,dpdt(2),0.0;
    // Angular position 
    thetat = pos(2);
    cost = cos(thetat);
    sint = sin(thetat);
  } else {
    GETID(do_fake_loop);
    // Use prtclsys_t class for rigid body movement
    if (cs_glob_rank_id<=0) {
      // Advance the mechanical system
      auto &p = psys;
      // Do a fake temporal loop
      GETID(nsubstep);
      double Dts=Dt/nsubstep;
      if (do_fake_loop) {
        // Simulate artificially the system and stop
        GETID(nstep);
        // Append the prtcl positions to a vector and then
        // dump to a HDF5 file
        vecappend(wx,x);
        vecappend(wv,v);
        vecappend(wz,z);
        int tref=1;
        Dt /= tref;
        nstep *=tref;
        for (int j=0; j<nstep; j++) {
          p.advance(time,Dt,x,v,z,fres,nsubstep);
          vecappend(wx,x);
          vecappend(wv,v);
          vecappend(wz,z);
          time +=Dt;
          if (j%1000==0) printf("step %d, time %g\n",j,time);
          // Load the position and angular momentum
          // Compute position, linear and angular velocity
          p.get_rbposition(0,time,x,v,xc,uc,wvec);
          vecappend(xvw,xc);
          vecappend(xvw,uc);
          vecappend(xvw,wvec);
        }
        saveh5();
      }
      vecappend(wx,x);
      vecappend(wv,v);
      vecappend(wz,z);
      if (step%100==0) saveh5();
      p.advance(time,Dt,x,v,z,fres,nsubstep);
      // Load the position and angular momentum in
      // xc,uc,wvec in master
      p.get_rbposition(0,time,x,v,xc,uc,wvec);
      vecappend(xvw,xc);
      vecappend(xvw,uc);
      vecappend(xvw,wvec);
      vecappend(csforce,force);
      vecappend(csforce,torque);
    }
    if (do_fake_loop) cs_exit(0);
    // Do bcast the variables
    cs_parall_bcast(0,ndim,CS_DOUBLE,xc.data());
    cs_parall_bcast(0,ndim,CS_DOUBLE,uc.data());
    cs_parall_bcast(0,ndim,CS_DOUBLE,wvec.data());
    thetat = 0.0;
    cost = 1.0;
    sint = 0.0;
  }
#else
  MYASSERT(0,"OBSOLETE!!");
#endif

}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// Returns the total frc and trq on the RB. The CS computed
// value is added here
void ud_t::rb_force(int jrb,double time,
                    evd_t &frc,evd_t &trq) {
#if 0
  // Here frc is the total force on the particle that is a
  // the restitution force plus the other force of the
  // fluids that are computed by CS or either they come from the 
  GETID(nstep);
  GETDD(Dt);
  double
    // Sweep for frequency between f0 to f1
    // f0=0.6, f1=1.2,
    // End time
    T1=nstep*Dt,
    // Frequency interpolated at this time
    // ff=f0+(f1-f0)*(time/T1),
    // Use this frequency beacuse of the freq shift effect
    // fext=0.5*(f0+ff),
    // Angular velocity
    wext = 2*M_PI*fext,
    Text=1.0/fext,
    fbox = (mdisp-mass)*Abox*sqr(wext);
  // Do an initial angular impulse and then to the movement of the box
  int do_angular_impulse=1;

#if 0  
  // Inertial force due to the movement of the box
  double
    trel=time-tang,
    fstop=0.0,
    Fxext = fstop*fbox*regheavis(trel,0.5)*sin(wext*trel),
    Fyext = fstop*fbox*regheavis(trel,0.5)*sin(2*wext*trel);
  // double Fxext = 0.1*regdelta(time,0.5);
#endif

  // Total force and trq on the sphere
  frc.fill(0.0);
  trq.fill(0.0);
  // Add an horizontal initial force
  // double gx=(time<0.07)*3*g;
  // double gx=0.0;
  // Add buoyancy and external (inertial) force 
  GETDD(TZ_amp);
  GETDD(TZ_time);
  double meff = mass-mdisp;
  
  // Apply torque [0,t0]
  // Apply kick [t0,t1]
  // Turn on gravity [t1,t2]
  double t0=0.2,t1=0.4,t2=0.5;
  // printf("time %f, gt %f, frc(0) %f\n",time,gt,frc(0));
  // Gravity acceleration. Turn this after the other applied
  // forces (torque and kick)
  frc(2) -= meff*gz*regheavis(time,t1,t2);

  // Add an initial kick
  frc(0) += 2*meff*regdelta(time,t0,t1);
  frc(1) += 1*meff*regdelta(time,t0,t1);
  frc(2) += 2*meff*regdelta(time,t0,t1);

  // Add an external torque
  trq(1) += 0.5*regdelta(time,0.2);

  evd_t xc(ndim),uc(ndim),wvec(ndim);
  xc.fill(0.0);
  uc.fill(0.0);
  wvec.fill(0.0);
  psys.get_rbposition(jrb,time,x,v,xc,uc,wvec);

  // Add drag (computed analytic)
  evd_t fdrag;
  fdrag = use_anly_frcs*(-0.5*rhof*Cd*Area*uc.norm()*uc);
  frc += fdrag;
  
  // Add the CS computed force
  // FIXME := we add a "coupling" factor so as to have a
  // smaller effect on the fluid
  double fluid_coupling=1.0;
  frc += fluid_coupling*rhof*force;
  trq += fluid_coupling*rhof*torque;

  // Wall restitution and damping forces
  double delta=0.02,Fwall=3000.0,Kdwall=0.01;

  // Wall forces
  double R=0.5*D;
  // Wall damping force
  double Kwall0 = Kdwall*sqrt(mass*Fwall/delta);
  // We check the walls on all 3 spatial directions
  for (int k=0; k<ndim; k++) {
    // Length of the box in this direction
    double LL = (k<2? L : Lz);
    // Fake loop, l=0 is left wall, l=1 right wall
    for (int l=0; l<2; l++) {
      // Sign of the interior normal
      double s=2*l-1;
      // Intensity of wall force in [0,1]
      double fac = (l==0? regheavis(R+delta-xc(k),delta)
                    : regheavis(xc(k)-LL+(R+delta),delta));
      // Elastic force
      frc(k) -= s*fac*Fwall;
      // Damping force propto velocity
      frc(k) -= fac*Kwall0*uc(k);
    }
  }
  // printf("rb_force: time %f, frc %f %f %f, trq %f\n",
  //        time,frc(0),frc(1),frc(2),trq(2));
#else
  MYASSERT(0,"OBSOLETE!!");
#endif
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void ud_t::rb_force(double time,emd_t &xa,emd_t &va,vector<quat_t> &qv,
                    emd_t &wa,emd_t &frcs,emd_t &trqs) { }

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
ud_t::ud_t() { }

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
ud_t::~ud_t() {
  if (cs_glob_rank_id<=0) {
    annClose();
  }
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void saveh5_t::append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
                      evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost,
                      evd_t &force,evd_t &torque) {
  wtime.push_back(time);
  vecappend(wx,x);
  vecappend(wv,v);
  vecappend(wz,z);
  vecappend(wxc,xc);
  vecappend(wuc,uc);
  vecappend(wq,qv);
  vecappend(wwvec,wvec);
  vecappend(wxpost,xpost);
  vecappend(wforce,force);
  vecappend(wtorque,torque);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void saveh5_t::append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
                      evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost) {
  evd_t force,torque;
  append(time,x,v,z,xc,uc,qv,wvec,xpost,force,torque);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void saveh5_t::append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
                      evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost,
                      evd_t &force,evd_t &torque,double &phi, 
	              double &psi) {
  wtime.push_back(time);
  vecappend(wx,x);
  vecappend(wv,v);
  vecappend(wz,z);
  vecappend(wxc,xc);
  vecappend(wuc,uc);
  vecappend(wq,qv);
  vecappend(wwvec,wvec);
  vecappend(wxpost,xpost);
  vecappend(wforce,force);
  vecappend(wtorque,torque);
  wphi.push_back(phi);
  wpsi.push_back(psi);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void saveh5_t::append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
              evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost,
              evd_t &force,evd_t &torque,double &phi, 
              double &psi, double &phidot, double &psidot,
              double &ulat) {
  wtime.push_back(time);
  vecappend(wx,x);
  vecappend(wv,v);
  vecappend(wz,z);
  vecappend(wxc,xc);
  vecappend(wuc,uc);
  vecappend(wq,qv);
  vecappend(wwvec,wvec);
  vecappend(wxpost,xpost);
  vecappend(wforce,force);
  vecappend(wtorque,torque);
  wphi.push_back(phi);
  wpsi.push_back(psi);
  wphidot.push_back(phidot);
  wpsidot.push_back(psidot);
  wulat.push_back(ulat);
}

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
void saveh5_t::save() {
  const char *f="xprtcl.h5";
  if (access(f,F_OK)==0) unlink(f);
  vector_h5write(f,"time",wtime);
  vector_h5write(f,"x",wx);
  vector_h5write(f,"v",wv);
  vector_h5write(f,"z",wz);
  vector_h5write(f,"xc",wxc);
  vector_h5write(f,"uc",wuc);
  // Make the quats "continuum"
  qmkcont(wq);
  vector_h5write(f,"q",wq);
  vector_h5write(f,"wvec",wwvec);
  vector_h5write(f,"xpost",wxpost);
  vector_h5write(f,"force",wforce);
  vector_h5write(f,"torque",wtorque);
  vector_h5write(f,"phi",wphi);
  vector_h5write(f,"psi",wpsi);
  vector_h5write(f,"phidot",wphidot);
  vector_h5write(f,"psidot",wpsidot);
  vector_h5write(f,"ulat",wulat);
}
