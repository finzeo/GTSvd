###key proc21.m

## Do some analytic computations to compute the natural frequency of
## the system 

## Analytic frequency
rhof=998;                      ## Fluid density
rhos=367;                      ## Density of buoy
D=0.1;                         ## Diameter of sphere
vol=(1.0/6.0)*pi*D^3; ## Vol of buoy
mass=vol*rhos;                 ## Mass of buoy
mdisp=vol*rhof;                ## Displaced mass
Cd=0.25;                       ## Non-dim drag coef 
Cmadd=0.54;                    ## Added mass coef
## Cmadd=0.73;                    ## Added mass coef
madd=Cmadd*mdisp;              ## Added mass
g=9.8;                         ## Gravity
Lchord=0.21;   ## Distance from anchor to center of sphere
mrat=(mdisp-mass)/(mass+madd); ## Buoyancy mass vs total mass ratio
wanly=sqrt(mrat*g/Lchord);         ## Natural frequency 
wanly/(2*pi)
return

## Inertia moment with the mass concentrated in the center
I1 = mass*Lchord^2;
R = 0.5*D;
Iintri = (2/5)*mass*R^2;
Iintri/I1
