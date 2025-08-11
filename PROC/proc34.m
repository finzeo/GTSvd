##key proc10.m
pkg load quaternion;
qfuncs;

if 1
  dire = csresu;
  ## dire = csresu("-r /home/mstorti/uruburesu");
  ## dire = "../../prtclex";
  dire = csresu("-r /home/finzeo/Programas/petscfem-cases/code-saturne/fsi/embedrot/RESU");
  ##dire = "/home/finzeo/Programas/petscfem-cases/code-saturne/fsi/embedrot/RESU/20220608-1339";
  h5f = [dire,"/xprtcl.h5"]; 
  load("-hdf5","-f",h5f);
  d = loadjson(sprintf("%s/data.json",dire));
  nrb=d.nrb;
  xprtcl=x;
  vprtcl=v;
  clear x v
elseif 0
  system("make get3");
  load -f xprtcl.h5
  d = xjson("./nohup.log");
elseif 0
  load -f xprtcl.h5
  d = loadjson("./data.json");
else
  load -f ./xprtcl.h5
  d = loadjson("./data.json");
  nrb=d.nrb;
  xprtcl=x;
  vprtcl=v;
  clear x v
endif

if length(getenv("SLURM_PROCID"))>0;
  rankp = str2num(getenv("SLURM_PROCID"));
  sizep = str2num(getenv("SLURM_NTASKS"));
elseif length(getenv("PMI_RANK"))>0;
  rankp = str2num(getenv("PMI_RANK"));
  sizep = str2num(getenv("PMI_SIZE"));
else 
  rankp=0;
  sizep=1;
endif

if rankp==0;
  printf("Using ntasks %d\n",sizep);
endif

## Visualize results obtained with the prtclsys library
## Dimension of the problem and indices to be plotted
if 0
  ndim = 2;
  qindx = [1,2];  
elseif 0
  ndim = 3;
  qindx = [2,3];
else
  ## UP view
  ndim = 3;
  qindx = [2,1];
endif

## Prepare the edge (wire) meshes prepared for PLOT, i.e.
## with segments and NANs for cutting the segments
function xedges = mkedges(mesh);
  xnod = mesh.xnod;
  icone = mesh.icone;
  nedges = rows(icone);
  xedges = zeros(nedges,9);
  xedges(:,1:3) = xnod(icone(:,1),:);
  xedges(:,4:6) = xnod(icone(:,2),:);
  xedges(:,7:9) = NaN;
  xedges=reshape(xedges',3,[])';
  ## plot(xedges(:,1),xedges(:,2));
endfunction

## Make sphere wireframe mesh on the unit sphere.
## The mesh is composed of 6*M^2 quad patches
M = 4;
## Camera aperture [degrees]
apcam = 50;
## Meshes of objects in body axes (not scaled, e.g. R=1)
## Mesh of a SPHERE
sphmesh = struct;
[sphmesh.xnod,ico] = spheremsh(M);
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
sphmesh.icone = ico;
clear ico
sphmesh.xedges = mkedges(sphmesh);

## Meshes for a box
boxmesh = struct;
boxmesh.xnod = [0,0,0,
                1,0,0,
                1,1,0,
                0,1,0,
                0,0,1,
                1,0,1,
                1,1,1,
                0,1,1];
boxmesh.xnod -= 0.5;
boxmesh.icone = [1,2; 2,3; 3,4; 4,1;
                 1,5; 2,6; 3,7; 4,8;
                 5,6; 6,7; 7,8; 8,5];
boxmesh.xedges = mkedges(boxmesh);

## Equilibrist bars
if isfield(d,"embcase") && strcmp(d.embcase,"");
  eqmesh.xnod = d.eqdata.xnod;
  eqmesh.icone = d.eqdata.icone;
  eqmesh.xedges = mkedges(eqmesh);
endif

## Use a moving frame to simulate
## the movement of the box
## mvbox = d.mvbox;
mvbox = 0;
if mvbox
  h5f = sprintf("%s/xbox.h5",dire);
  load("-hdf5","-f",h5f);
endif

nrbp = d.nrbp;
ndof = nrbp*ndim*nrb;
nstep = length(xprtcl);
assert(rem(nstep,ndof)==0);
nstep /= ndof;
xprtcl = reshape(xprtcl,ndof,nstep)';
vprtcl = reshape(vprtcl,ndof,nstep)';
xc = reshape(xc,nrb*ndim,[])';
uc = reshape(uc,nrb*ndim,[])';
wc = reshape(wvec,nrb*ndim,[])';
q = reshape(q,nrb*4,[])';
## q = qmkcont(reshape(q,nrb*4,[])');
## Postprocessing particles
xpost = reshape(xpost,[],nstep)';
## Number of postprocessing particles
assert(rem(columns(xpost),ndim)==0);
npostz = columns(xpost)/ndim;
clear wvec
time=time';
return

## Get some quantities like roll angle etc...
## Y axis (lateral) in body axis
eyb = v2q([0,0,1,0]);
qq = v2q(q(:,[4,1,2,3]));
iqq = conj(qq);
## Y body axis unit vector (lateral) in earth axis
eyea = q2v(qq.*eyb.*iqq);
eyea = eyea(:,2:4);
## Angle between vehicle axis and initial direction axis (-X)
psi = atan2(eyea(:,1),eyea(:,2));
## Lateral axis (Y-body) projected on XY plane
et = eyea;
et(:,3) = 0;
et ./= l2(et);
## Lateral velocity
vt = dot(uc,et,2);
## Vehicle axis unit vector
eax = zeros(nstep,3);
eax(:,1:2) = [-et(:,2),et(:,1)];
vax = dot(uc,eax,2);
phi=asin(eyea(:,3));
printf(["PSYS2: Steady state vtang %g[m/s], yaw rate %g[deg/sec], ",...
       "roll angle %g[deg]\n"],...
       vt(end),wc(end,3)*180/pi,phi(end)*180/pi);
return

if 0
  awc=zeros(nstep,nrb);
  for k=1:nrb
    awc(:,k) = l2(wc(:,(k-1)*ndim+(1:ndim)));
  endfor
  rng=(1:50:nstep);
  plot(awc(rng,:),"k",awc(rng,6),"or");
endif

if 0
  Ek = 0.5*d.mass*sum(uc.^2,2);
  Epot = d.gz*d.mass*xc(:,3);
  ## Inertia moment (assumes sphere)
  II = (2/5)*d.mass*R^2;
  Erot = 0.5*II*sum(wc.^2,2);
  EE = [Ek,Epot,Erot,Ek+Epot+Erot];
  rng = find(time<Inf);
  opts=struct("do_scale",0,"style","-");
  scplot(time(rng),EE(rng,:),...
         {"K","Pot","Rot","Tot"},opts);
  return;
endif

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
  xc1 = 0.5*(xmin+xmax);
  xxmin = xc1-L/2;
  xxmax = xc1+L/2;
  ax = [xxmin(q1) xxmax(q1) xxmin(q2) xxmax(q2)];
  ## ax = [0,d.L,0,d.L];
elseif 0
  Lx = d.Lvec(1);
  Lz = d.Lvec(3);
  dd = d.deltaf;
  ## ax = 1.5*tand(apcam/2)*[-1,1,-0.5,0.5];
  ax = 1.5*tand(apcam/2)*[-1,1,-1,1];
else
  ax = 4*tand(apcam/2)*[-1,1,-1,1];
endif

nstep = rows(xprtcl);

## Size of trail
m = 1;
kstart = 1; 
kend = Inf;
kinc = 20; 

k2=kstart+rankp*kinc;
## Total dofs per RB
ndof=nrbp*ndim;
xc0=[];

## Frame of the box
## Unit box
Xbox = [0,0,0;
        1,0,0;
        1,1,0;
        0,1,0;
        0,0,0;
        NaN,NaN,NaN;
        0,0,1;
        1,0,1;
        1,1,1;
        0,1,1;
        0,0,1;
        NaN,NaN,NaN;
        0,0,0;
        0,0,1;
        NaN,NaN,NaN;
        1,0,0;
        1,0,1;
        NaN,NaN,NaN;
        1,1,0;
        1,1,1;
        NaN,NaN,NaN;
        0,1,0;
        0,1,1;
        NaN,NaN,NaN];
if !isfield(d,"Xbox");
  Xbox *= diag(d.Lvec);
elseif 0
  ## Limits of the box
  Xboxlim = d.Xbox;
  d.Lvec = d.Xbox(2,:)-d.Xbox(1,:);
  ## Center of the box
  Xbox = (Xbox-0.5)*diag(d.Lvec);
  Xbox += mean(d.Xbox);
endif
## Scale the grid
xbox_scale = 20;
Xbox = d.Xbox*xbox_scale;

if 0 && exist("./frames");
  rmdir("./frames","s");
endif
mkdir("./frames");

frame=rankp;

if !exist("mkvideo","var");
  mkvideo = 0;
endif
if mkvideo
  xyrat=2;
  freso=1000;
  xreso=2000;
  yreso=round(xreso/xyrat);
  reso=sprintf("-S%d,%d",xreso,yreso);
  graphics_toolkit gnuplot;
  f=figure('Visible','off');
else
  if !strcmp(graphics_toolkit,"fltk");
    graphics_toolkit fltk;
    f=figure('Visible','on');
  endif
endif
jinfo=[];

## Prepare the edges of the bodies
rbxedges = cell(1,nrb);
for krb=1:nrb
  typ = d.rigid_bodies{krb}.type;
  if strcmp(typ,"ellipsoid_t");
    rbxedges{krb} = sphmesh.xedges;
  elseif strcmp(typ,"box_t");
    axx = cell2mat(d.rigid_bodies{krb}.axis);
    rbxedges{krb} = boxmesh.xedges*diag(axx);
  elseif strcmp(typ,"equil_t");
    rbxedges{krb} = eqmesh.xedges;
  elseif strcmp(typ,"vehicle_t");
    m = struct;
    m.xnod = d.rigid_bodies{krb}.xpostb;
    m.icone = [1,2;2,4;4,3;3,1;
               5,6;6,8;8,7;7,5;
               1,5;2,6;3,7;4,8];
    rbxedges{krb} = mkedges(m);
  else
    error("unknown RB type %s",typ);
  endif
  ## Q = diag(cell2mat(d.rigid_bodies{krb}.axis));
  ## rbxedges{krb} = rbxedges{krb}*Q;
endfor

clf;
npost=1;
while k2<=min([nstep,kend]);
  ktime = k2*npost*d.Dt;
  ## printf("ktime %f k2 %d\n",ktime,k2);
  ## Max span of coords
  ## Lmax = max(max(xc)-min(xc));
  ## Lmax = max(d.Lvec);
  Lmax = 10;
  dcam = 0.8*Lmax/(2*tand(apcam/2));
  if mvbox; dcam *= 1.5; endif
  xup = [0,0,1];
  if strcmp(d.embcase,"vehicle");
    ## xto = d.xcg;
    xto = xc(k2,:);
    ## xfrom = xto + dcam*normalize([-1,0.1,0.2]);
    if 0
      ## Front view
      xfrom = xto + dcam*normalize([-1,0,0.5]);
      xup = [0,0,1];
    elseif 0
      ## Up view
      xfrom = xto + dcam*normalize([0,0,1]);
      xup = [0,1,0];
    elseif 1
      ## Iso view
      xfrom = xto + 5*dcam*normalize([-1,1,1]);
      xup = [0,0,1];
    endif
  elseif 1
    ## LATERAL view
    ## xto = xc(k2,:);
    xto = [0,0,0];
    xfrom = xto + dcam*normalize([0,-1,0]);
    ## xfrom = xto + dcam*normalize([1,-0.3,0]);
    xup = [0,0,1];
  elseif 0
    ## LATERAL view
    ## xto = xc(k2,:);
    xto = 0.5*(min(xc)+max(xc));
    xfrom = xto + dcam*normalize([0,-1,0]);
    xup = [0,0,1];
  elseif 0
    ## UP view
    xto = 0.5*d.Lvec;
    xup = [0,1,0];
    xfrom = xto+0.9*dcam*normalize([0,0,1]);
  else
    xto = 0.5*d.Lvec;
    Tcam = 10;
    phi0 = 30;
    phi = phi0+360*(ktime/Tcam);
    xfrom = xto+dcam*normalize([cosd(phi),sind(phi),0.1]);
  endif
  if mvbox;
    ## ## Angular velo from period of box
    ## w = 2*pi/d.T;
    ## ## Amplitude of movement of box
    ## Abox = d.gx0/w^2;
    ## ## Instantaneous displacement of box
    ## At = -Abox*sin(w*ktime);
    At = xbox(k2);
    xto(1) -= At;
    xfrom(1) -= At;
  endif
  e3=normalize(xto-xfrom);
  e1=normalize(cross(xup,e3));
  e2=cross(e3,e1);
  Acam=zeros(4);
  Acam(1:3,:) = [e1',e2',e3',xfrom'];
  Acam(4,4)=1;
  
  if rem(frame,10)==0; 
    printf("Doing frame %d, step %d\n",frame,k2);
  endif
  ## printf("[%d] processing step %d, frame %d\n",...
  ##        rankp,k2,frame);
  jinfo=[jinfo;rankp,k2,frame];
  if 1
    ## Xedges = [];
    Xedges = Xbox;
    if 1
      ## Apply a shift to the box so as to go with the body
      aa = d.axbox*xbox_scale;
      xshift = floor(xc(k2,:)/aa)*aa;
      Xedges += xshift;
    endif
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
                xc1+rbxedges{krb}*O];
      ## xch=[xch;xc1];
    endfor
    if 0 && strcmp(d.embcase,"buoy");
      ## xca=0.5*d.Lvec; xca(3)=0;
      Xedges=[Xedges;NaN,NaN,NaN; d.xca; xprtcl(k2,1:3)];
    endif
    ## maxch = max(xch);
    ## minch = min(xch);
    ## assert(all(minch>-R));
    ## assert(all(maxch>d.Lvec+R));
    ## printf("min xch %f %f %f, max %f %f %f,\n",
    ##        minch(1),minch(2),minch(3),
    ##        maxch(1),maxch(2),maxch(3));

    ## Trajectory
    if 0
      assert(nrb==1);
      Xedges = [Xedges;
                NaN NaN NaN;
                xc(1:k2,:)];
    endif
    nedg = rows(Xedges);
    Xedges = [Xedges,ones(nedg,1)];
    Yedges = Xedges/Acam';
    Y2 = zeros(nedg,2);
    Z = Yedges(:,3).*Yedges(:,4);
    Z = max(Z,1e-3);
    Y2(:,1) = Yedges(:,1)./Z;
    Y2(:,2) = Yedges(:,2)./Z;
    plot(Y2(:,1),Y2(:,2),"-k");
    ## axis equal;
    daspect([1 1]);
    axis(ax);
    if mkvideo
      jpgf = sprintf("./frames/frame.%04d.jpg",frame);
      print("-djpg",reso,jpgf);
    else
      pause(0.1);
    endif
  endif
  k2 += kinc*sizep;
  frame += sizep;
  if 0 && frame>200; break; endif
  cla;
endwhile
## savejson("",jinfo,sprintf("jinfo%d.json",rankp));
