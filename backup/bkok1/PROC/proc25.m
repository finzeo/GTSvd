###key proc25.m

## Try to determine id the system from DAESOLVE may be solved by
## blocks with more precision and stability

dire=csresu;
d=loadjson(sprintf("%s/daesys.json",dire));
nde=d.nde;
nz=d.nz;
res=d.res';
dx=d.dx';
Jac=d.Jac;
neq=nz+nde;
tol=1e-10;

assert(length(res)==neq);
assert(length(dx)==neq);
assert(length(Jac)==neq^2);
Jac=reshape(Jac,neq,neq)';
dx2=(Jac\res);
assert(merr(dx-dx2)<tol);

assert(rem(nde,2)==0);
ndof=nde/2;
IX1=(1:ndof);
IX2=ndof+(1:ndof);
IX3=2*ndof+(1:nz);

J11=Jac(IX1,IX1);
J12=Jac(IX1,IX2);
J13=Jac(IX1,IX3);

J21=Jac(IX2,IX1);
J22=Jac(IX2,IX2);
J23=Jac(IX2,IX3);

J31=Jac(IX3,IX1);
J32=Jac(IX3,IX2);
J33=Jac(IX3,IX3);

assert(merr(J23)==0);
a21=J21(1,1);
assert(merr(J21-a21*eye(ndof))<tol);
a22=J22(1,1);
assert(merr(J22-a22*eye(ndof))<tol);

## Solving system on [x,z] (condensed on v)
JJac = zeros(ndof+nz);
JJac(1:ndof,1:ndof) = J11-(a21/a22)*J12;
JJac(ndof+(1:nz),1:ndof) = J31-(a21/a22)*J32;
JJac(1:ndof,ndof+(1:nz)) = J13;
rres=zeros(ndof+nz,1);

r1=res(IX1);
r2=res(IX2);
r3=res(IX3);

rres(1:ndof)=r1-J12*r2/a22;
rres(ndof+(1:nz))=r3-J32*r2/a22;
tmp = JJac\rres;
ddx=zeros(ndof+nz,1);
ddx(IX1) = tmp(1:ndof);
ddx(IX2) = (r2-a21*ddx(IX1))/a22;
ddx(IX3) = tmp(ndof+(1:nz));
merr(dx-ddx)

## Now solve condensed on X, i.e. only on Z
rr1=r1-J12*r2/a22;
rr2=r3-J32*r2/a22;
JJ11 = J11-(a21/a22)*J12;
JJ12 = J13;
JJ21 = J31-(a21/a22)*J32;
H = (JJ21*(JJ11\JJ12));
z = H\(JJ21*(JJ11\rr1)-rr2);
x = JJ11\(rr1-JJ12*z);
y = (r2-a21*x)/a22;
dddx=[x;y;z];
merr(dx-dddx)
