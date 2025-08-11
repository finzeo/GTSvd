###key proc10.m

if 1
  dire=csresu;
  h5file=sprintf("%s/xprtcl.h5",dire)
  load("-hdf5","-f",h5file);
  ## h5file=sprintf("%s/vprtcl.h5",dire)
  ## load("-hdf5","-f",h5file);
  ## d = xjson("../DATA/nohup.log");
  d = loadjson(sprintf("%s/data.json",dire));
elseif 0
  system("make get3");
  load -f xprtcl.h5
  d = xjson("./nohup.log");
elseif 0
  load -f xprtcl.h5
  d = loadjson("./data.json");
endif

## Visualize results obtained with the prtclsys library
## Dimension of the problem and indices to be plotted
if 0
  ndim = 2;
  qindx = [1,2];  
else
  ndim = 3;
  qindx = [1,2];  
endif

if d.use_buoy3d==1; nprtcl=4;
else nprtcl=1; endif
ndof = nprtcl*ndim;
nstep=length(xprtcl);
assert(rem(nstep,ndof)==0);
nstep /= ndof;
xprtcl=reshape(xprtcl,ndof,nstep)';
vprtcl=reshape(vprtcl,ndof,nstep)';
## Weights
w=[3,5,5,5];
w /= sum(w);
xc = zeros(nstep,ndim);
for k=1:nprtcl
    xc += w(k)*xprtcl(:,(k-1)*ndim+(1:ndim));
endfor
time = (1:nstep)'*d.Dt;
plot(l2(vprtcl));
return
## plot(xprtcl(:,4))

if 0
  kkinc=200;
  k1=200;
  while 1
    k2 = k1+800;
    if k2>nstep; break; endif
    Y=xprtcl(k1:k2,4)-0.19;
    [w,coefs,Yfit] = fitwave4(NaN,d.Dt,Y);
    printf("t %f f %f\n",k1*d.Dt,w/(2*pi));
    k1 += 200;
  ## plot([Y,Yfit]);
  ## pause;
  endwhile
endif

if 0
  uc = diff(xc)/d.Dt;
  rhos=1e4;
  rhof=997;
  D=0.1;
  g=9.8;
  R=D/2;
  vol = (4/3)*pi*R^3;
  mass=vol*rhos;
  massf=vol*rhof;
  K = 0.5*mass*l2(uc).^2;
  Kz = 0.5*mass*uc(:,3).^2;
  zc = xcent(xc(:,3));
  Epot = (mass-massf)*g*zc;
  opts=struct("do_scale",0);
  scplot([],[K,Epot,K+Epot],{"K","Epot","[K+Epot]"},opts);
##  myaxis([6000,6500,NaN,NaN])
  myaxis([1,1000,NaN,NaN])
  return
endif

q1 = qindx(1);
q2 = qindx(2);
xmin = zeros(ndim,1);
xmax = zeros(ndim,1);
for k=1:ndim
  xmin(k) = min(min(xprtcl(:,k:ndim:end)));
  xmax(k) = max(max(xprtcl(:,k:ndim:end)));
endfor
if 1
  L = 1.1*max(xmax-xmin);
  xc = 0.5*(xmin+xmax);
  xxmin = xc-L/2;
  xxmax = xc+L/2;
  ax = [xxmin(q1) xxmax(q1) xxmin(q2) xxmax(q2)];
  ## ax = [0,d.L,0,d.L];
else
  L = max(abs([xmin;xmax]));
  ax = L*[-1,1,-1,1];
endif

nstep = rows(xprtcl);
## Size of trail
m = 10;
kstart=1440; 
kend=1600;
kinc=1; 

ndof=columns(xprtcl);
nprtcl=length(q1:ndim:ndof);
if 0
  if d.use_buoy3d; 
    indx=[1,4]; 
    plot(xprtcl(1:50:end,indx)-0.19);
  else
    plot(xprtcl(1:50:end,1)-0.19);
  endif

  ## Coords of buoy center
  xc=mean(xprtcl(:,1:3:end),2)-0.19;

  n1=round(0.4*nstep);
  [w,coefs,x1fit] = fitwave4(NaN,d.Dt,xc(n1:end));
  Abuoy=l2(coefs(2:3)');
  printf("fext=%fHz, Abuoy=%g\n",w/(2*pi),Abuoy);
  ## extrema(xc(400:end))
endif

if 0
  ## Divide the steps in nfreq intervals
  nfreq = 400;
  ## Number of steps in each interval
  dnfreq = nstep/nfreq;
  wv=[];
  coefs=[];
  for k=1:nfreq
    n1=round((k-1)*dnfreq+1);
    n2=min([n1+dnfreq-1,nstep]);
    xc1=xc(n1:n2);
    [w,c,xc1fit] = fitwave4(NaN,d.Dt,xc1);
    ## plot(xc1,"-r;orig;",xc1fit,"-b;fit;");
    printf("freq %f[Hz]",w/(2*pi));
    ## pause;
    wv=[wv;w];
    coefs=[coefs;c(2),c(3)];
  endfor
  Abuoy = l2(coefs);
  load -f anly.octave
  plot(qanly(:,1),qanly(:,2),"-og",wv/(2*pi),Abuoy,"-or");
endif

if 0
  n1=round(nstep/2);
  x1=xprtcl(n1:nstep,1)-0.19;
  [w,coefs,x1fit] = fitwave4(NaN,d.Dt,x1);
  plot([x1,x1fit]);
endif

## Pair of prtcls
kp1=[];
kp2=[];
for k=1:nprtcl-1
  for l=k+1:nprtcl
      kp1=[kp1;k];
      kp2=[kp2;l];
  endfor
endfor

kend
ns=length(kp1);
k2=kstart;
while k2<=min([nstep,kend]);
  k1 = max([k2-m+1,1]);
  xp1=xprtcl(k2,q1+(kp1-1)*ndim)';
  yp1=xprtcl(k2,q2+(kp1-1)*ndim)';
  xp2=xprtcl(k2,q1+(kp2-1)*ndim)';
  yp2=xprtcl(k2,q2+(kp2-1)*ndim)';
  xp=[xp1,yp1,xp2,yp2,NaN*ones(ns,2)];
  xp=reshape(xp',2,[])';
  if nprtcl>1
    plot(xprtcl(k1:k2,q1:ndim:end),xprtcl(k1:k2,q2:ndim:end),"-b",...
         xprtcl(k2,q1:ndim:end),xprtcl(k2,q2:ndim:end),"o",...
         ##xprtcl(kp1,q1:ndim:end)',xprtcl(k2,q2:ndim:end)',"-k",
         xp(:,1),xp(:,2),"-k");
  else
    plot(xprtcl(k1:k2,q1:ndim:end),xprtcl(k1:k2,q2:ndim:end),"-ob",...
         xprtcl(k2,q1:ndim:end),xprtcl(k2,q2:ndim:end),"or");
  endif
  axis equal;
  axis(ax);
  pause(0.05);
  ## pause;
  k2 += kinc;
endwhile
