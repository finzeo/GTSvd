###key equil.m

## Data for th equilibrist problem

z = struct;
## The equilibrist problem Distance betwenn the low masses
z.LAB = 0.2;
## Distance betwenen the contact points
z.LDE = 0.04;
## vertical distance between low masses and contact point
z.dzAD = 0.1;
## Vertical distance between contact points and high mass
z.dzCD = 0.04;
## Low and higher masses
z.m1 = 0.1;
z.m2 = 0.01;
## Coords of masses, axes origin at the contact points w.r.t. ref
## coords Ref coords have the origin at the center of the RB and Z=0
## at the  contact plane
z.xp = [-0.5*z.LAB,0,-z.dzAD;
        +0.5*z.LAB,0,-z.dzAD;
        0,0,z.dzCD];
## Control points in ref coords
z.xbref = [-0.5*z.LDE,0,0;
           +0.5*z.LDE,0,0];

## The mesh for visualization
## z.xposta = [z.xp;
##            z.xbref];
z.xposta = [-0.1,0,-0.1;
           +0.1,0,-0.1;
           -0.07,0,0.03;
           +0.07,0,0.03;
           -0.02,0,0;
           +0.02,0,0;
           -0.02,0,0.02;
           +0.02,0,0.02;
           0,-0.02,0.03;
           0,-0.02,0.05;
           -0.02,0,0.03;
           +0.02,0,0.03;
           0,-0.02,0.07];
## z.icone = [1,3; 2,3; 4,3; 5,3];
z.icone = [1,3;
           3,4;
           4,2;
           5,7;
           7,9;
           6,8;
           8,9;
           9,10;
           10,13;
           10,11;
           10,12];

z.mp = [z.m1,z.m1,z.m2];
## Total mass
z.mrb = sum(z.mp);
## Center of mass in ref coords
z.xcg = sum(leftscal(z.mp,z.xp))/z.mrb;

## Coords of masses relative to CG
z.xprel = z.xp-z.xcg;
## Coords of control points in CG coords
z.xb = z.xbref - z.xcg;
## Inertia moment
JJ = sum(z.xp.^2.*z.mp);

## Fix the JJ so that it ahss not a 0 component
JJmin = 0.1*mean(JJ);
JJ = max(JJ,0*JJ+JJmin);
z.II = sum(JJ)-JJ;

## Axis of the ellipsoid
z.axis = sqrt(3*JJ/z.mrb);

## make the viz mesh coords relative to CG
z.xnod = z.xposta - z.xcg;

eqdata = z;
clear z;
