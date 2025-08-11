load -f data180.h5
if 0
  q = aloadg("./nohup.log","fnum");
  N = 150;
  L = 0.38;
  h= L/N;
  rho = 1000;
  d = struct("time",q(:,2),"fxz",rho*q(:,[3,5])/h);
  data.k0e1 = d;
endif

## Number of steps in a period
nstep = length(data.k0e3.time);
## Range for the last period
## rng = nstep+(-1500:0)';
## All time vectors are equal
t = data.k0e1.time;
kfig=2;
if kfig==1;
  ## Choose a detail at the peak
  rng = find(abs(t-10.3)<0.2);
  svgn="cylb180x1";
elseif kfig==2;
  ## Choose last period
  rng = find(t>max(t)-1.5);
  svgn="cylb180x2";
endif
c1 = struct("x",t(rng),"y",...
           data.k0e1.fxz(rng,2),"label","K0=10");
c2 = struct("x",t(rng),"y",...
           data.k0e2.fxz(rng,2),"label","K0=100");
c3 = struct("x",t(rng),"y",...
           data.k0e3.fxz(rng,2),"label","K0=1000");
curves = {c1,c2,c3};
nplot(curves);

xlabel("time[s]");
ylabel("Force[N]");
title("Force on cylinder beta=180");
grid on;
svg(svgn);
## save -f data180.h5 data
