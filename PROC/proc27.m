###key proc10.m

## Study the evolution of the lambdas and restrictions
nz=6; nprtcl=4; ndim=3;

dire=csresu("-r /home/mstorti");
## dire = "/home/mstorti/pyresu/20211214-2053";

d = loadjson(sprintf("%s/data.json",dire));

h5file=sprintf("%s/xprtcl.h5",dire);
load("-hdf5","-f",h5file);
nstep=length(zprtcl);
assert(rem(nstep,nz)==0);
nstep /= nz;
z=reshape(zprtcl,nz,[])';

assert(length(xprtcl)==nstep*ndim*nprtcl);
x=reshape(xprtcl,ndim*nprtcl,[])';
clear xprtcl

## h5file=sprintf("%s/vprtcl.h5",dire);
## load("-hdf5","-f",h5file);
assert(length(vprtcl)==nstep*ndim*nprtcl);
v=reshape(vprtcl,ndim*nprtcl,[])';
clear vprtcl

barlen = zeros(nstep,6);
kk=1;
for k=1:3
  for l=k+1:4
    kp1=k; kp2=l;
    x1 = x(:,(kp1-1)*ndim+(1:ndim));
    x2 = x(:,(kp2-1)*ndim+(1:ndim));
    barlen(:,kk++) = l2(x2-x1);
  endfor
endfor

m = length(xvw);
assert(rem(m,9)==0);
xvw=reshape(xvw,9,[])';
xc=xvw(:,1:3);
uc=xvw(:,4:6);
wvec=xvw(:,7:9);
