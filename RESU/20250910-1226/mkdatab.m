## Load aux functions
funcs;

## Darcy penalization factor
d.K00 = 100;
d.use_pendulum=0;

## Number of spheres
d.nrb=1;
d.nprtcl = d.nrb*4;
d.mvbox = 1;
d.freq = 0.9;
d.Tbox = 1.0/d.freq;
d.Tboxrelax = 0.25*d.Tbox;
d.Abox = 0.0;
w = 2*pi*d.freq;
d.gx0 = d.Abox*w^2;

## Use or not Z periodicity
d.peri = 0;
d.perix = 1;
d.Lslab = 0.2;
d.Aslab = 0.0;

## Diameter of spheres
d.D = 0.1;
## Size of gap to detect collisions
d.delta = 0.02;
## length of sides
d.Lvec = [0.38,0.38,0.4];
d.Lz = d.Lvec(3);
d.L = d.Lvec(1);
d.Lchord = 0.21;
## d.xca = [0.5*d.Lvec(1),0.75*d.D,0];
d.xca = [0.5*d.Lvec(1),0.5*d.Lvec(2),0];
if strcmp(d.embcase,"slab");
  d.xca = 0.5*d.Lvec;
endif

## Nbr of elems per side
d.N = 120;
d.Nyz = round(d.N/16);
## Refinement in Z direction
d.dim = 3;
## For N>100 we saturate de Kdarcy
if d.N>100;
  d.K0 = d.K00*(100/d.N)^2;
endif

dire = "../MESH/meshes/tmp";
savejson("",d,[dire,"/meshdata.json"]);

x = onedstr3([0,d.L],[1,1],d.N);
d.h = d.L/d.N;
if d.dim==2
  y = [0,d.h]';
  [xnod,icone] = pfmkmesh(x,y,x);
else
  ## We refine 3:1 near the walls and near the "central corridor"
  ## y,z=0.5*L
  x = onedstr3([0,1]*d.Lvec(1),[1,1],d.N);
  hx=d.Lvec(1)/d.N;
  y = onedstr3([0,1]*d.Lvec(2),[1,1],d.Nyz);
  z = onedstr3([0,1]*d.Lvec(3),[1,1],d.Nyz);
  [xnod,icone] = pfmkmesh(x,y,z);
endif

## Do just a fast check
icone = fixmesh(xnod,icone,2);
printf("Mesh cells %d\n",rows(icone));
## xdmfsave("mesh",xnod,icone);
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
d.fluid_coupling = 0;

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
d.Dt = 1e-3;
## Mesh step
d.h = d.L/d.N;
nu=d.visco/d.rhof;
d.Kdarcy = d.K0*nu/d.h^2;
## Angle amplitu deg
d.thmax = 0.0;
d.Tend = 1;
d.nstep = ceil(d.Tend/d.Dt);
## Frequency of saving for postprocessing
d.npost = 5;
## Freq for reporting step computation
d.nfreq = 100;

## Dont run CS at all (just one step), then switch to a loop that
## calls the fake sym
d.do_fake_loop = 0;
d.include_rb_collisions = 0;
d.restrict_rotations = 1;
## d.inertia_case = " spherical_shell";

d.CALL_STEP_PRE_IN_EXTRA=1;
d.use_buoy3d=1;

d.alpha0 = 0.51;
d.nsubstep = 5;
d.asteps = 20;
d.gravity = [0,0,0];
d.gz = 9.8;

## Rigid bodies
rb = struct;
rb.type = "ellipsoid_t";
if strcmp(d.embcase,"slab");
  rb.type = "box_t";
endif

if strcmp(d.embcase,"buoy");
  rb.axis = [0.1,0.1,0.1];
  ## rb.axis = [0.1,0.1,0.05];
  rb.mass = sum(pi/6*prod(rb.axis))*d.rhos;
  ## FIXME:= I remove the 0.5 factor just to check
  ## JJ = 0.2*rb.mass*(rb.axis/2).^2; ## CORRECT
  JJ = 0.2*rb.mass*rb.axis.^2; ## INCORRECT
  rb.II = sum(JJ)-JJ;
  rb.type = "ellipsoid_t";
elseif strcmp(d.embcase,"equilibrist");
  ## Load data for the equilibrist case
  equildata;
  d.eqdata = eqdata;
  ## This is the connectivity for the bars (base 0) for the
  ## visualization script
  d.icone = eqdata.icone-1;
  clear eqdata;
  rb.axis = d.eqdata.axis;
  rb.mass = d.eqdata.mrb;
  ## FIXME:= I remove the 0.5 factor just to check
  ## JJ = 0.2*rb.mass*(rb.axis/2).^2; ## CORRECT
  rb.II = d.eqdata.II;
  rb.xpostb = d.eqdata.xnod;
  d.nxpost =  rows(rb.xpostb);
elseif strcmp(d.embcase,"slab");
  rb.axis = [d.Lvec(1),d.Lvec(2),0.5*d.Lvec(3)];
  rb.mass = 1;
  JJ = [1,1,1];
  rb.II = sum(JJ)-JJ;
endif

d.rigid_bodies = {rb};

nwopts=struct;
nwopts.vrbs = 0;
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
## Solution of mechanical system w/restrictions via
## iterative penalization method
## Verbosity level
d.linsol_pen_vrbs = 0;
## Absolute tolerance
## d.linsol_pen_atol = 1e-8;
## Number of iterations
## d.linsol_pen_nitmax = 20;
d.equil_case = 0;

## Save params to JSON file to be loaded in CS
savejson("",d,"./data.json");
