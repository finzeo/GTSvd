###key proc32.m

## Load the Jacobians from several steps of the linear solver
## and check the Jacobian
jacs = loadjson(csresu("","jacs.json"));
d = loadjson(csresu("","data.json"));

nrb = d.nrb;
nrbp = 4;
ndim = 3;
ndof = nrb*nrbp*ndim;
## nz = 6*nrb;
nz = 7;
neq = ndof+nz;
A = json2sparse(jacs.Jac);
## Ap = json2sparse(jacs.Ap);

A=full(A);
assert(rows(A)==neq);
I1=(1:ndof);
I2=ndof+(1:nz);
A11=A(I1,I1);
A12=A(I1,I2);
A21=A(I2,I1);
A22=A(I2,I2);
assert(merr(A22)==0.0);
printf("cond(A) %g\n",cond(A));
printf("cond(A11) %g\n",cond(A11));
H = A21*(A11\A12);
printf("cond(H) %g\n",cond(H));
b = jacs.b.vals';
merr(b)

a11=merr(A11);
a12=merr(A12);
a21=merr(A21);

if 0
  a1=sqrt(a11);
  b1=a1;
  b2=a12/a1;
  a2=a21/b1;
else
  ## a1=sqrt(a11);
  a1 = 1;
  b1=b2=a2=a1;
endif

delta=0.01*a11;

AA0=[A11/(a1*b1),A12/(a1*b2);
     A21/(a2*b1),zeros(nz)];
## cond(AA0);
## A(I1,:) /= a1;
## A(I2,:) /= a2;
## A(:,I1) /= b1;
## A(:,I2) /= b2;
## merr(AA0-A)
## cond(AA0)
## cond(A)

AA=AA0;
AA(I2,I2) = -delta*eye(nz);
bb=[b(I1)/a1;b(I2)/a2];

## xx=AA\bb;

nitmax = 10;
xx = zeros(neq,1);
x= xxold = xold = xx;
for k=1:nitmax
  bbb = bb;
  bbb(I2) -= delta*xx(I2);
  xx = AA\bbb;
  x = [xx(I1)/b1;xx(I2)/b2];
  printf("|res(xx)| %g, |Dxx| %g, |res(x)| %g, |Dx| %g\n",...
         merr(AA0*xx-bb),merr(xx-xxold),merr(A*x-b),merr(x-xold));
  xxold = xx;
  xold = x;
endfor
