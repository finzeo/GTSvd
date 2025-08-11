###key proc38.m

## Check particular distribution of masses so as to reproduce
## a sphere (all inertia moments equal) and a prtcl located at (0,0,-R).

R = 0.05;
tol = 1e-12;
mass = 10;
massj = [3,5,5,5]';
massj = massj*mass/sum(massj);
x = zeros(4,3);
x(1,:) = [0,0,-R];
b = 0.6928203230297*R;
for k=1:3
  phi = 2*pi*(k-1)/3;
  x(k+1,:) = [b*cos(phi),b*sin(phi),0.2*R];
endfor

## Check sum of masses is OK
assert(abs(sum(massj)-mass)<tol);

## Check CG is OK
xcg = sum(leftscal(massj,x));
assert(merr(xcg)<tol);

## Check inertia
II = sum(leftscal(massj,x.^2));
II = sum(II)-II;
IIanly = (2/5)*mass*R^2;
assert(merr(II-IIanly*ones(1,3))<tol);
