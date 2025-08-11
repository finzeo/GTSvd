load -f data9e3.h5
if 0
  q = aloadg("./nohup.log","fnum");
  N = 150;
  L = 0.38;
  h= L/N;
  rho = 1000;
  d = struct("time",q(:,2),"fxz",rho*q(:,[3,5])/h);
  data.k0e1 = d;
endif

for kfig=1:2
  ## Number of steps in a period
  nstep = length(data.k0e3.time);
  ## All time vectors are equal
  t = data.k0e2.time;
  if kfig==1;
    ## Choose a detail at the peak
    rng = find(abs(t-10.3)<0.2);
    svgn="cylb9e3x1";
  elseif kfig==2;
    ## Choose last period
    rng = find(t>max(t)-1.5);
    svgn="cylb9e3x2";
  endif
  c1 = struct("x",t(rng),"y",...
              data.k0e2.fxz(rng,2),"label","K0=100");
  c2 = struct("x",t(rng),"y",...
              data.k0e3.fxz(rng,2),"label","K0=1000");
  c3 = struct("x",t(rng),"y",...
              data.k0e4.fxz(rng,2),"label","K0=10000");
  curves = {c1,c2,c3};
  nplot(curves);

  xlabel("time[s]");
  ylabel("Force[N]");
  title("Force on cylinder beta=9e3");
  grid on;
  svg(svgn);
endfor
