###key proc42.m
### $Id: $

dire = csresu;
load("-f",[dire,"/xprtcl.h5"]);
xc = reshape(xc,3,[])';
uc = reshape(uc,3,[])';
d = loadjson([dire,"/data.json"]);
ndim=3;
x = reshape(x,d.nprtcl*ndim,[])';
force = reshape(force,3,[])';
time = time';

opts = struct;
## opts.rcase = csresu("-r /home/mstorti/pyresu","postprocessing/RESULTS.case");
## opts.rcase = csresu;
opts.rcase = "../RESU";
## opts.step = 100;
opts.ttarget = [0,1e8];
## opts.ttarget = NaN;
opts.fields = {{"Velocity","cell","vector"},{"Pressure","cell","scalar"}};
if !exist("rslt");
  rslt = egread(opts);
else
  printf("using cached rslt\n");
endif
## size(u.Velocity);
## u = rslt.Velocity';
Nx = d.N;
nstep = columns(rslt.Pressure);
p = rslt.Pressure(1:Nx,:);
pmax=max(p)';
pmin=min(p)';
nstep = columns(p);
x = ((1:Nx)'-0.5)*d.h;
kinc = 5;
k = 1;
ppmax = max(pmax);
if 0
  while k<nstep
    plot(x,p(:,k));
    axis([0,d.Lvec(1),-ppmax,ppmax]);
    pause(0.1);
    k += kinc;
  endwhile
endif

u = squeeze(rslt.Velocity(1,1:Nx,:));
nframe = columns(u);
t = (1:nframe)'*(d.npost*d.Dt);
