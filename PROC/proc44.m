## Determine if a large shift produces error while determining the
## rotation of an array of particles
pkg load quaternion;
qfuncs;

ndim=3;
nprtcl=4;

## The scale of the array
w = 1e-2;
## The shift from the origin
DX =10000*rand(1,ndim);

## Reference points
x0 = w*2*rand(nprtcl,ndim)-1;
x0 -= mean(x0);

## Array of particles
q = 2*rand(1,4)-1;
q /= l2(q);
q = v2q(q);
O = q2rotm(q);

x = 0*x0;
## Apply the shift
for k=1:nprtcl
  x(k,:) = (x0(k,:)*O' + DX);
endfor

xcg = mean(x);
xcg0 = 0*mean(x0);
DX0 = xcg-xcg0;
x -= xcg;
x0 -= xcg0;

h = merr(x0);
## h = 1;

Y = zeros(4,nprtcl);
X = Y;
Y(1:ndim,:) = x';
Y(4,:) = h;
X(1:ndim,:) = x0';
X(4,:) = h;

## Solve the system
R = Y/X;
## Recover the orthogonal matrix
O2 = R(1:3,1:3);
merr(O-O2)
DX2 = DX0 + R(1:3,4)';
merr(DX-DX2)
