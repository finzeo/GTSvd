###key proc10.m

if 0
  ## dire=csresu("-r /home/mstorti/RESU");
  dire=csresu;
  ## dire = "/home/mstorti/RESU/20211218-1307";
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
else
  load -f ./xprtcl.h5
  nrb=1;
  xprtcl=x;
  vprtcl=v;
  clear x v
  d=struct;
  d.Dt=1e-3;
endif

## Visualize results obtained with the prtclsys library
## Dimension of the problem and indices to be plotted
if 0
  ndim = 2;
  qindx = [1,2];  
else
  ndim = 3;
  qindx = [1,3];
endif

## Make sphere mesh on the unit sphere
M=4;
[xsph,ico] = spheremsh(M);
## Build a wire mesh on the sphere
## 
nmax =max(max(ico));
edges = [];
nel=4;
ico -= 1;
for k=1:nel
  k1=k;
  k2=rem(k1,nel)+1;
  edges=[edges;
         ico(:,k1),ico(:,k2)];
endfor
edges=sort(edges,2);
edges = edges(:,1)*nmax+edges(:,2);
edges=unique(edges);
nedges=length(edges);
ico = zeros(nedges,2);
ico(:,2) = rem(edges,nmax);
ico(:,1) = (edges-ico(:,2))/nmax;
ico += 1;
xedges=zeros(nedges,9);
xedges(:,1:3) = xsph(ico(:,1),:);
xedges(:,4:6) = xsph(ico(:,2),:);
xedges(:,7:9) = NaN;
xedges=reshape(xedges',3,[])';
## plot(xedges(:,1),xedges(:,2));

nrbp=4;
ndof = nrbp*ndim*nrb;
nstep=length(xprtcl);
assert(rem(nstep,ndof)==0);
nstep /= ndof;
xprtcl=reshape(xprtcl,ndof,nstep)';
vprtcl=reshape(vprtcl,ndof,nstep)';
time = (1:nstep)'*d.Dt;
## plot(xc(:,3));

q1 = qindx(1);
q2 = qindx(2);
xmin = zeros(ndim,1);
xmax = zeros(ndim,1);
for k=1:ndim
  xmin(k) = min(min(xprtcl(:,k:ndim:end)));
  xmax(k) = max(max(xprtcl(:,k:ndim:end)));
endfor
if 0
  L = 1.1*max(xmax-xmin);
  xc = 0.5*(xmin+xmax);
  xxmin = xc-L/2;
  xxmax = xc+L/2;
  ax = [xxmin(q1) xxmax(q1) xxmin(q2) xxmax(q2)];
  ## ax = [0,d.L,0,d.L];
else
  L = max(abs([xmin;xmax]));
  ax = [0,L,0,L];
endif

nstep = rows(xprtcl);
## Size of trail
m = 10;
kstart=1; 
kend=Inf;
kinc=20; 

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
  plot(xprtcl(k1:k2,q1:ndim:end),xprtcl(k1:k2,q2:ndim:end),"-b",...
       xprtcl(k2,q1:ndim:end),xprtcl(k2,q2:ndim:end),"o",...
       ##xprtcl(kp1,q1:ndim:end)',xprtcl(k2,q2:ndim:end)',"-k",
       xp(:,1),xp(:,2),"-k");
  axis equal;
  axis(ax);
  pause(0.05);
  ## pause;
  k2 += kinc;
endwhile
