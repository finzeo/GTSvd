#ifndef CS_USERDATA_HPP
#define CS_USERDATA_HPP

#include "csuserfuns_config.hpp"
#include "csuserfuns.hpp"
#include <Eigen/Dense>
#include <memory>
void try_getcellid(void);
#define E3(x) x(0),x(1),x(2)
#define F3 "%.10g %.10g %.10g"

using namespace std;
using namespace cs_user_funs;
using Eigen::MatrixXd;
using Eigen::VectorXd;

class solid_t {
public:
  virtual void init(Json::Value &opts) {}
  virtual int inside(cs_real_t *x)=0;
  virtual double sd(VectorXd &x);
  // Signed distance to surface (kind of level set function)
  virtual void sd_grad(VectorXd &x0,VectorXd &gsd);
  static void factory(string &vgtype,unique_ptr<solid_t> &solidp);
}; 

class ud_t;

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// Wrapper for passing arguments to ud_t
class psys_t : public prtclsys_t {
public:
  ud_t *udp;
  psys_t() : udp(NULL) {}
  void prtcl_force(int j,double time,
                   evd_t &x,evd_t &v,evd_t &force);
  void rb_force(int jrb,double time,
                evd_t &forces,evd_t &torques);
  void rb_force(double time,
                emd_t &forces,emd_t &torques);
};

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// Forward declaration for ud2_t
class ud2_t;

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
// Wrapper for passing arguments to ud_t
class psys2_t : public prtclsys2_t {
public:
  ud_t *udp;
  psys2_t() : udp(NULL) {}
  void rb_force(double time,emd_t &xa,emd_t &va,
                std::vector<quat_t> &q,emd_t &wa,
                emd_t &forces,emd_t &torques);
  // An explicit external force on prtcl j (treated explicitly)
  void prtcl_force_pre(double ta,evd_t &xa,evd_t &va);
  void prtcl_force(int j,double time,
                   evd_t &x,evd_t &v,evd_t &force);
};

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
class ud_t : public user_data_t {
public:
  //---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
  // PARTICLE SYSTEM THAT REPRESENTES THE SOLID
  // Data for the particle system
  // NPRTCL nbr of particles (must be >=4*NRB)
  // NZ nbr of Lagrange multipliers (restrictions)
  // NRB number of rigid bodies 
  int nprtcl,nz,nrb,nrbp,nrbq;
  // Must be nprtcl*2*ndof
  int ndof;
  // Lengths of the box
  evd_t Lvec;
  // Coords velocitis and Lag multipliers
  // weights are the weights of the masses of the particles.
  // They may be located so as to create the appropriate mass
  // and inertia moment
  VectorXd x,v,z,masses,fres,weights,rbmass,rbrad;
  int use_anly_frcs;
  // psys_t psys;
  psys2_t psys2;
  // The force and torque of the fluid on the rigid bodies
  // matrices of (nrb,ndim)
  evd_t force,torque;
  // Plain vectors, with coordinates and velocities of
  // individual particles to store in HDF5
  // wx,wv=coords and velos of particles
  // wz=Lagrange multipliers
  // xvw=coord,vel, and angvel of rigid body
  vector<double> wx,wv,wz,xvw,csforce;
  // Position of center, derivatives of position
  VectorXd xc,uc,qv,wvec;
  ud_t();
  // Returns the RB index JRB when the cell center X is
  // inside the solid JRB, otherwise return -1
  int issolid2(double *x);
  // Returns where the body is [xc(0),xc(1),theta] in
  // 2D and should be something similar in 3D. 
  void position(double time,VectorXd &position);
  int ndim,dim;
  // Save the state of the results in HDF5 files
  void saveh5();
  // Initialize the problem
  virtual void inituser();
  // Here the user can add an explicit force on the RBs
  virtual void rb_force(int jrb,double time,evd_t &force,
                        evd_t &torque);
  // All forces at once
  virtual void rb_force(double time,emd_t &xa,emd_t &va,
                        std::vector<quat_t> &qa,emd_t &wa,
                        emd_t &forces,emd_t &torques);
  // This is run before each time step
  virtual void step_pre(int step,double time);
  // psys2_t calls this
  virtual void prtcl_force_pre(double ta,evd_t &xa,evd_t &va) {}
  virtual void prtcl_force(int j,double time_,
                           evd_t &x_,evd_t &v_,evd_t &force_) {}
  //---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
  // This stuff is specific for a certain example, shouldn't be here
  double rhof,D,rhos,vol,mass,mdisp,Cmadd,madd,
    gz,Lchord,mrat,Cd,Area,Abox,Tmax;
  double abuoy,fext;
  cs_real_t ubt,wb,L,Lz,wt,xxc,h;
  string embcase;
  // For the solid slab case
  double Lsol;
  // Period, max angle, ang speed, current angle, max Ampl
  double T,thmax,w,thetat,Ab,Abt,Lx;
  // X,Z axis of ellipse
  double ax,az;
  // Distance from the center of the sphere to the 6
  // particles. APRTCL=0.775*R gives an inertia moment which is 
  double aprtcl;
  double cost,sint;
  // Position of center, derivatives of position
  VectorXd pos,dpdt,d2pdt2;
  // Wall restitution and damping forces
  // The force acts DELTAF inside the fluid and DELTAW inside
  // the solid. i.e., if the solid occupies (-inf,0) then the
  // force acts in (-deltas,deltaf), delta is the average
  double deltas,deltaf,delta,Fwall,Kdwall;
  // The force of the iterative penalization method in the
  // last (FRC) and previous to last (FRC1) steps
  vector<double> frc,frc1;
  // FIXME:= I remove VIRTUAL 
  // virtual ~ud_t();
  ~ud_t();
};

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
struct saveh5_t {
  vector<double> wtime,wx,wv,wz,wxc,wuc,wq,wwvec,
    wforce,wtorque,wxpost,wphi,wpsi,wphidot,wpsidot,wulat;
  void append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
              evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost);
  void append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
              evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost,
              evd_t &force,evd_t &torque);
  void append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
              evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost,
              evd_t &force,evd_t &torque,double &phi, 
	      double &psi);
  void append(double time,evd_t &x,evd_t &v,evd_t &z,evd_t &xc,
              evd_t &uc,evd_t &qv,evd_t &wvec,emd_t &xpost,
              evd_t &force,evd_t &torque,double &phi, 
              double &psi, double &phidot, double &psidot,
              double &ulat);
  void save();
};

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
class ud_buoy_t : public ud_t {
public:
  saveh5_t Saveh5;
  // Box movement stuff
  int mvbox;
  double gx0,Tbox,wbox,Abox,Tboxrelax,tepsln,Lslab,Aslab;
  vector<double> xbox,abox;
  // Initialize the problem
  void inituser();
  // This is run before each time step
  void step_pre(int step,double time);
  // Here the user can add an explicit force on the RBs
  void rb_force(double time,emd_t &xa,emd_t &va,
                std::vector<quat_t> &qa,emd_t &wa,
                emd_t &forces,emd_t &torques);
  // Not used
  void rb_force(int jrb,double time,evd_t &force_,
                evd_t &torque_) { }
  // Position of the box
  double xboxfun(double time);
  // Position of the slab
  double xslabfun(double time);
  // A field force representing a plane wall
  vector<plane_force_t> pfv;
  // The corner particles
  emd_t xb;
  ud_buoy_t();
  ~ud_buoy_t();
};

//---:---<*>---:---<*>---:---<*>---:---<*>---:---<*>
class ud_vehicle_t : public ud_t {
public:
  saveh5_t Saveh5;
  // Initialize the problem
  void inituser();
  // This is run before each time step
  void step_pre(int step,double time);
  // Here the user can add an explicit force on the RBs
  void rb_force(double time,emd_t &xa,emd_t &va,
                std::vector<quat_t> &qa,emd_t &wa,
                emd_t &forces,emd_t &torques);
  // Not used
  void rb_force(int jrb,double time,evd_t &force_,
                evd_t &torque_) { }
  double xboxfun(double time);
  // An explicit external force on prtcl j (treated explicitly)
  void prtcl_force_pre(double ta,evd_t &xa,evd_t &va);
  void prtcl_force(int j,double time,
                   evd_t &x,evd_t &v,evd_t &force);
  // Get current roll and yaw angles
  void get_angles(double& phia,double& psia, double& phiold, double& psiold, double& phidot, double& psidot, double& time, double& Dt, evd_t &xa, evd_t &va);
  // A field force representing a plane wall
  vector<plane_force_t> pfv;
  // The corner particles
  emd_t xb;
  // Axis of the octahedron (not the same as the dimensions
  // of the vehicle)
  evd_t axis;
  // Physical params
  // KPHI,CPHI := spring and damper for roll
  // CY12,CY34 := friction coefs for forward and rear tires
  // TAU,SIGMA,LAMBDA := derived coefs related to tire friction
  // F,B := axial distance from CG to front and rear axes
  // UAXMIN := minimun axial velocity for cornering forces
  // UAXTARGET := target axial velocity
  // CAX := control axial velocity constant
  double Kphi,Cphi,Cy12,Cy34,tau,sigma,
    lambda,f,b,uaxmin,uaxtarget,Cax;
  // Cached values
  double fz;
  // Position of tires in body coords, i.e. respect tot he CG
  emd_t xtires;
  // Current roll angle
  double phi,phiold,phidot;
  // Current yaw angle
  double psi,psiold,psidot;
  // Lateral velocity (y-body velocity component, same as analytical model)
  double ulat;
  // Force and torque data from text files
  evd_t fy_intpl;
  evd_t mz_intpl;
  evd_t mx_intpl;
  //  Force and torque constant values
  double Fya_const, Mza_const, Mxa_const;
  // Number of steps
  //double nsteps_v;
  ud_vehicle_t();
  ~ud_vehicle_t();
  
};

extern unique_ptr<ud_t> user_datap;

#endif // CS_USERDATA_HPP
