###key mkdata0.m

## This is the original case
## probably OBSOLETE
d.embcase = "manysph";
## d.embcase = "bball";
## d.embcase = "bball45";
ecase = d.embcase;

## Darcy penalization factor
d.K0 = 1e3;
d.use_pendulum=1;

## Number of spheres
if strcmp(ecase,"bball") || strcmp(ecase,"bball45");
  d.nrb=1;
elseif strcmp(ecase,"manysph");
  d.mvbox = 1;
  d.Tbox = 1.;
  d.Tboxrelax = 0.1;
  d.gx0 = 10.0;
  d.nrb = 20;
  if !strcmp(gethostname,"cluster62");
    ## In Pirayu Octave geometry module is not fully functional 
    d.xc = mkrandxc(d.nrb);
  else
    z = loadjson("xc.json");
    d.xc = z.xc;
    assert(length(d.xc)==2*d.nrb);
    clear z
  endif
else
  error("Bad embcase %s",d,embcase);
endif

## Diameter of spheres
d.D = 0.1;
## Size of gap to detect collisions
d.delta = 0.02;
## length of sides
if strcmp(ecase,"bball");
  d.Lvec = [1,2*d.D,1.5*d.D];
elseif strcmp(ecase,"bball45");
  d.Lvec = [1,1,1.5*d.D];
elseif strcmp(ecase,"manysph");
  d.Lvec = [1,1,0.5];
else
  error("unknown case %s",ecase);
endif
d.Lz = d.Lvec(3);
d.L = d.Lvec(1);
assert(d.Lz>d.D+2*d.delta);
d.Lchord = 0.21;
## Nbr of elems per side
d.N = 120;
## Refinement in Z direction
d.refz = 1.5;
d.dim = 3;
## For N>100 we saturate de Kdarcy
if d.N>100;
  d.K0 *= (100/d.N)^2;
endif

dire = "../MESH/meshes/tmp";
savejson("",d,[dire,"/meshdata.json"]);

x = onedstr3([0,d.L],[1,1],d.N);
d.h = d.L/d.N;
if d.dim==2
  y = [0,d.h]';
  [xnod,icone] = pfmkmesh(x,y,x);
else
  x = onedstr3([0,0.5,1]*d.Lvec(1),[1,3,1],d.N);
  hx=d.Lvec(1)/d.N;
  d.Ny = round(d.Lvec(2)/hx);
  y = onedstr3([0,0.5,1]*d.Lvec(2),[1,1,1],d.Ny);
  d.Nz = max(round(d.refz*d.Lvec(3)/hx),4);
  z = onedstr3([0,0.5,1]*d.Lvec(3),[1,3,1],d.Nz);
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
## For a buoy
## rhos=367;
## For a pendulum
## Granite is 2400
d.rhos = 2400;
## Density of positive buoyant spheres
## 700 is wood approx
d.rhos2 = d.rhos;
## Parameter determining the penalization factor for
## the iterative penalization method. 
## Normally I used deltafac=1e-2
d.deltafac = 0.01;
## Params for collisions with walls and other objects
d.deltaf = 0.001;
d.deltas = 0.005;
d.Fwall = 3000.0;

if strcmp(ecase,"bball") || strcmp(ecase,"bball45");
  ## We reduce a lot the damping for this example so as
  ## to have a longer trajectory
  d.Kdwall=0.0;
  d.mus=0.05;
  d.vslip=0.01;
elseif strcmp(ecase,"manysph");
  d.Kdwall=0.5;
  d.mus=0.5;
  d.vslip=0.01;
endif

## Density used for CS run
d.rhof = 1.0;
## Viscosity d.visco = 5e-5; ## beta=180
d.visco = 1e-6; ## beta=9000 Time step
d.Dt = 1e-3;
## Mesh step
d.h = d.L/d.N;
nu=d.visco/d.rhof;
d.Kdarcy = d.K0*nu/d.h^2;
## Angle amplitu deg
d.thmax = 0.0;
## Amplitude of movement of the cylinder The maximum value is 0.14
d.Ab = 0.135;
## Movement of box. Amplitude
d.Abox=0.04;
## Total external torque applied at the start and duration
## d.TZ_amp=0.2;
d.TZ_amp=0.0;
d.TZ_time=0.2;
## Period
d.T = 1;
d.Tend = 0.2;
d.nstep = ceil(d.Tend/d.Dt);
## Use or not Z periodicity
d.peri = 0;
## Frequency of saving for postprocessing
d.npost = 10;
## Freq for reporting step computation
d.nfreq = 100;
## Axis of cylinders
d.ax = 0.05;
d.az = 0.05;
## Radius of deep region (we compute the embedded solid velocity from
## here)
d.Rdeep = 0.15;

## Use analytic forces for added mass and drag instead the forces from
## CS
d.use_anly_frcs=0;
## Dont run CS at all (just one step), then switch to a loop that
## calls the fake sym
d.do_fake_loop = 1;
d.include_rb_collisions = 1;

## Strip case
## Length of the strip
d.Lsol = 0.6;
## Length of the deep part
d.Ldeep = 0.4;
## The vertical position for the center of the cyilinder
d.xxc = 0.21;
d.CALL_STEP_PRE_IN_EXTRA=1;
d.use_buoy3d=1;

## Strip case
if strcmp(ecase,"strip");
  ## Period of oscillation of body
  d.T = 0.5;
  d.Dt = 2e-3;
  d.nstep = ceil(10*d.T/d.Dt);
  d.peri = 1;
endif

d.alpha0 = 0.55;
d.nsubstep = 40;
d.asteps = 20;
d.gravity = [0,0,0];
d.gz = 9.8;

nwopts=struct;
nwopts.vrbs = 1;
nwopts.NitNR = 10;
nwopts.rtolNWT = 1e-7;
nwopts.atolNWT = 1e-7;
nwopts.condcheck = 0;

nwopts.LSvrbs = 0;
nwopts.doLS = 1;
nwopts.LSatol = 0;
nwopts.LSrtol = 0.01;
nwopts.LSmaxits = 5;
nwopts.LSwrelax = 0.01;
nwopts.project_dir = 1;

d.nwopts = nwopts;
d.do_checkjac = 0;
d.do_NR_checkjac = 0;
d.linsol_pen_vrbs = 0;
