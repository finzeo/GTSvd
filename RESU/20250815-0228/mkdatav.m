## Load aux functions
funcs;

d.embcase = "vehicle";

## Darcy penalization factor
d.K0 = 1000;
d.use_pendulum=0;

## Number of spheres
d.nrb=1;
d.nrbp=6;
d.nprtcl = d.nrb*d.nrbp;
d.mvbox = 1;

## Most of this data taken from Tunay 2020
## https://doi.org/10.1016/j.jweia.2020.104194 Size of vehicle. Length
d.L = 12.2;
# height
d.h = 3.6;
d.w = 2.6;
d.T = 2.25;
d.Lwb = 5.9;
d.f = 3.7;
d.b = 2.2;
d.mass = 13650;
d.Cy12 = 250e3;
d.Cy34 = 450e3;
d.Cphi = 1e5;
d.Kphi = 1e6;
d.uaxmin = 1;
d.uaxtarget = 90/3.6;
## Axial velocity control param
## Normally chosen as mass/Tchar
 d.Cax = d.mass/0.1;

if 0
  ## FIXME := debug
  d.Cphi = 0;
  d.Cax = 0;
  d.Cy34 = d.Cy12;
  d.b = d.f;
endif

## FIXME:= Do not set any control, just for see the body rotating
## d.Cax = 0;

d.Izz = 2e5;
d.Ixx = 3e4;
## 1.4;
d.zcg = 1.0; 
## Z location of roll center
d.zcr = 0.0;
## This one comes from Lee(2013)
d.xbref = [0,0,0;
           1,0,0;
           0,1,0;
           1,1,0;
           0,0,1;
           1,0,1;
           0,1,1;
           1,1,1];
## Axis lengths of the vehicle (WARNING: the CG in the vertical axis
## is not at half the Z side (h))
ax = [d.L,d.w,d.h];
d.xbref *= diag(ax);
d.xbref -= mean(d.xbref);
d.xcg = [-0.5*d.L,0,d.zcg];
d.xb = d.xbref;
d.xb(:,3) -= d.xcg(3)-0.5*ax(3);

rb = struct;
rb.type = "vehicle_t";
rb.xpostb = d.xb;
d.nxpost =  rows(rb.xpostb);
rb.icone = [0,1;
            1,3;
            3,2;
            2,0;
            4,5;
            5,7;
            7,6;
            6,4;
            0,4;
            1,5;
            2,6;
            3,7];
d.rigid_bodies = {rb};

## Use or not Z periodicity
d.peri = 0;

## Anything right now
## d.Lvec = [50,20,20];
d.Lvec = 2*ax;
d.Lz = d.Lvec(3);
## d.L = d.Lvec(1);
d.Lchord = 0.21;
## Visualization box
## d.Xbox = [d.xcg-0.5*d.Lvec;
##           d.xcg+0.5*d.Lvec];
## d.Xbox(:,3) -= min(d.Xbox(:,3));

## This is a cuadricle with NxN squares of side A
a = 0.1*d.L;
N = 20;
d.Xbox = [];
## Center of the grid
ZZ = N/2*a;
for k=0:N
  zz = (k-N/2)*a;
  d.Xbox = [d.Xbox;
            zz,-ZZ,0;
            zz,+ZZ,0;
            NaN,NaN,NaN;
            -ZZ,zz,0;
            +ZZ,zz,0;
            NaN,NaN,NaN];
  d.axbox = a;
endfor

## d.xca = [0.5*d.Lvec(1),0.75*d.D,0];

## Nbr of elems per side
d.N = 50;
## Refinement in Z direction
d.refz = 1;
d.dim = 3;
## For N>100 we saturate de Kdarcy
if d.N>100;
  d.K0 *= (100/d.N)^2;
endif

dire = "../MESH/meshes/tmp";
savejson("",d,[dire,"/meshdata.json"]);

x = onedstr3([0,d.Lvec(1)],[1,1],d.N);
d.h = d.Lvec(1)/d.N;
if d.dim==2
  y = [0,d.h]';
  [xnod,icone] = pfmkmesh(x,y,x);
else
  ## We refine 3:1 near the walls and near the "central corridor"
  ## y,z=0.5*L
  x = onedstr3([0,0.5,1]*d.Lvec(1),[1,3,1],d.N);
  hx=d.Lvec(1)/d.N;
  d.Ny = round(d.Lvec(2)/hx);
  y = onedstr3([0,0.25,0.5,0.75,1]*d.Lvec(2),[1,3,1,3,1],d.Ny);
  d.Nz = max(round(d.refz*d.Lvec(3)/hx),4);
  z = onedstr3([0,0.25,0.5,0.75,1]*d.Lvec(3),[1,3,1,3,1],d.Ny);
  [xnod,icone] = pfmkmesh(x,y,z);
endif

## Do just a fast check
icone = fixmesh(xnod,icone,2);
printf("Mesh cells %d\n",rows(icone));
## xdmfsave("cube",xnod,icone);
cgns = [dire,"/mesh.cgns"];
writecgns(cgns,xnod,icone);
cmd = sprintf("h2afix %s",cgns);
system(cmd);

d.mesh="tmp";
[~,d.cases_version] = system("git describe");
d.do_fsi=0;

host = getclustername;
printf("processing in host %s\n",host);

## "Real" fluid density [kg/m3]
d.rhofr = 998;

## Density of solid
## Buoy density
d.rhos = 367;
d.deltafac = 0.01;
## Params for collisions with walls and other objects
d.deltaf = 0.001;
d.deltas = 0.005;
d.Fwall = 3000.0;

d.Kdwall=2;
d.mus=5;
d.vslip=0.01;

## Density used for CS run
d.rhof = 1.0;
## Viscosity d.visco = 5e-5; ## beta=180
d.visco = 1e-6; ## beta=9000 Time step
d.Dt = 0.01;
## Mesh step
d.h = d.Lvec(1)/d.N;
nu=d.visco/d.rhof;
d.Kdarcy = d.K0*nu/d.h^2;
## Angle amplitu deg
d.thmax = 0.0;
d.Tend = 6;
d.nstep = ceil(d.Tend/d.Dt);
## Frequency of saving for postprocessing
d.npost = 5;
## Freq for reporting step computation
d.nfreq = 100;

## Dont run CS at all (just one step), then switch to a loop that
## calls the fake sym
d.do_fake_loop = 1;
d.include_rb_collisions = 0;
d.restrict_rotations = 0;
d.inertia_case = " spherical_shell";

d.CALL_STEP_PRE_IN_EXTRA=1;
d.use_buoy3d=1;

d.alpha0 = 0.51;
d.nsubstep = 5;
d.asteps = 20;
d.gz = 9.81;
##d.gravity = [0,0,-(d.gz)];
d.gravity = [0,0,0];
d.icone = [1,3;
           3,4;
           4,2;
           5,7;
           7,9;
           6,8;
           8,9;
           9,10;
           10,13;
           10,11;
           10,12];

nwopts=struct;
nwopts.vrbs = 0;
nwopts.NitNR = 10;
## WARNING:= I relax somewhat the tolerances because for the vehicle
## the mases and moments are high
nwopts.rtolNWT = 1e-5;
nwopts.atolNWT = 1e-2;
nwopts.stop = 0;
nwopts.condcheck = 0;

nwopts.LSvrbs = 0;
nwopts.doLS = 1;
nwopts.LSatol = 0;
nwopts.LSrtol = 0.01;
nwopts.LSmaxits = 10;
nwopts.LSwrelax = 0.01;
nwopts.project_dir = 1;

d.nwopts = nwopts;
d.paral = 0;
d.do_checkjac = 0;
d.do_NR_checkjac = 0;
## Solution of mechanical system w/restrictions via
## iterative penalization method
## Verbosity level
d.linsol_pen_vrbs = 0;
## Absolute tolerance
## d.linsol_pen_atol = 1e-8;
## Number of iterations
## d.linsol_pen_nitmax = 20;
d.linsolv = "pen";
d.linsol_pen_vrbs = 0;
d.linsol_pen_atol = 1e-08;
d.linsol_pen_rtol = 1e-08;
d.linsol_pen_nitmax = 50;

% Datos de fuerzas y torque relevados de paper de Tunay
% Uso de https://plotdigitizer.com/app
fl_raw=csvread("lateralforce.csv");
mz_raw=csvread("yawmoment.csv");
mx_raw=csvread("rollmoment.csv");
% Interpolación lineal para los instantes de tiempo 
d.fl_intpl=interp1(fl_raw(:,1),fl_raw(:,2),[0:d.Dt:d.nstep*d.Dt]);
d.mz_intpl=interp1(mz_raw(:,1),mz_raw(:,2),[0:d.Dt:d.nstep*d.Dt]);
d.mx_intpl=interp1(mx_raw(:,1),mx_raw(:,2),[0:d.Dt:d.nstep*d.Dt]);
% Tunay, en Fl, en realidad está tomando Fl(real) - term_Mx = Valores_Tunay
% O sea, Tunay usa en su RHS de la ec de Fuerza Lateral a (Fl(real) - term_Mx)=Fl(grafico), como debe ser de acuerdo a la deduccion de las ecuaciones de movimiento
% Pero yo en el codigo de embedrot tengo que usar la fuerza lateral real
% Por lo tanto, yo tengo que tomar Valores_Tunay + term_MX = Fl
d.fl_intpl=(d.fl_intpl+d.mx_intpl*(d.zcg-d.zcr)*d.mass/d.Ixx)*(1./(d.mass*(d.zcg-d.zcr)*(d.zcg-d.zcr)/d.Ixx));
%d.mx_intpl=d.mx_intpl+d.fl_intpl*(0.7-d.zcr);
## Save params to JSON file to be loaded in CS
savejson("",d,"./data.json");
