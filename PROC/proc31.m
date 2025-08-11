###key proc10.m

if 1
  ## dire=csresu("-r /home/mstorti/RESU");
  ## dire=csresu;
  ## dire = "/home/mstorti/RESU/20211218-1307";
  ## dire = csresu("-r ../RESU");
  ## dire = csresu("-r /home/mstorti/uruburesu");
  dire = "/home/finzeo/Programas/petscfem-cases/code-saturne/fsi/embedrot/RESU/20220603-1400";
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
  qindx = [1,3];
endif

xprtcl = x;
vprtcl = v;
clear x v

## Make sphere wireframe mesh on the unit sphere.
## The mesh is composed of 6*M^2 quad patches
M = 5;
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
## size(edges)
edges=unique(edges);
## size(edges)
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

nrb = d.nrb;
nrbp = 4;
ndof = nrbp*ndim*nrb;
nstep = length(xprtcl);
assert(rem(nstep,ndof)==0);
nstep /= ndof;
xprtcl = reshape(xprtcl,ndof,nstep)';
vprtcl = reshape(vprtcl,ndof,nstep)';
time = (1:nstep)'*d.Dt;

ndofrb = ndim*nrb;
xc = reshape(xc,ndofrb,[])';
uc = reshape(uc,ndofrb,[])';
wvec = reshape(wvec,ndofrb,[])';
return

## nz = 6*nrb;
## z=reshape(zprtcl,nz,[])';
## clear zprtcl

if exist("csforce");
  csforce = reshape(csforce,2*ndofrb,[])';
  csfrc = csforce(:,1:ndofrb);
  cstrq = csforce(:,ndofrb+(1:1:ndofrb));
  clear csforce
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
  xc1 = 0.5*(xmin+xmax);
  xxmin = xc1-L/2;
  xxmax = xc1+L/2;
  ax = [xxmin(q1) xxmax(q1) xxmin(q2) xxmax(q2)];
  ## ax = [0,d.L,0,d.L];
else
  L = max(abs([xmin;xmax]));
  ax = [0,L,0,L];
endif

nstep = rows(xprtcl);
## Size of trail
m = 10;
kstart = 1; 
kend = Inf;
kinc = 20; 

k2=kstart;
## Total dofs per RB
ndof=nrbp*ndim;
R = 0.5*d.D;
xc0=[];
while k2<=min([nstep,kend]);
  Xedges=[];
  ## Load the edges for each RB
  for krb=1:nrb
    ## Prtcls for this RB
    xp1 = xprtcl(k2,(krb-1)*ndof+(1:ndof));
    xp1 = reshape(xp1,ndim,[])';
    xc1 = mean(xp1);
    xp1 -= xc1;
    xp1(:,4) = 1;
    if isempty(xc0);
       xp0 = xp1;
       xc0 = xc1;
    endif
    A = xp0\xp1;
    O = A(1:ndim,1:ndim);
    Xedges = [Xedges;
              xc1+R*xedges*O];
  endfor
  plot(Xedges(:,q1),Xedges(:,q2),"-k");
  axis equal;
  axis(ax);
  grid on;
  pause(0.05);
  ## pause;
  k2 += kinc;
endwhile
