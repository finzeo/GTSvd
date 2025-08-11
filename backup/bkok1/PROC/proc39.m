###key proc39.m
## Check some inertia computations for the regular tetrahedron
## geometry

## Consider a homogeneous sphere of R=1
R = 1;

## These are the shifts in each direction
## w.r.t to the origin
a = sqrt(2/15);
b = sqrt(2/5);
c = 1/sqrt(15);

## Position of the particles
x = [0,0,3*c;
     2*a,0,-c;
     -a,b,-c;
     -a,-b,-c]*R;

## Check distances. This is a regular tetra so that
## all the distances should be equal
for k=1:3
  for l=k+1:4
    printf("%f\n",norm(x(k,:)-x(l,:)));
  endfor
endfor

## Compute the inertia moment.
## For a sphere each inertia moment should be 0.4*m*R^2
Isum = 0.25*sum(x.^2);
II = sum(Isum)-Isum;
