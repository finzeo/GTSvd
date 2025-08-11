###key proc23.m

## Check that we can represent a sphere by 7 prtcls
## with one in the center with mass 2/5*m and 6 at xc+(+-R,+-R,+-R)
## with mass m/10. 

R=2;
m=5;

xp=[0,0,0;
    R,0,0;
    -R,0,0;
    0,R,0;
    0,-R,0;
    0,0,R;
    0,0,-R];
mp = [2/5;(1/10)*ones(6,1)]*m;
    
Ixx=sum(mp.*(xp(:,2).^2+xp(:,3).^2))
Iyy=sum(mp.*(xp(:,3).^2+xp(:,1).^2))
Izz=sum(mp.*(xp(:,1).^2+xp(:,2).^2))
Izza=(2/5)*m*R^2

## 1D problem
function res = resfun(x);
  m=1;
  R=1;
  m1=x(1);
  a=x(2);
  m2=m-m1;
  res=zeros(2,1);
  res(1)=m1*R-m2*a;
  res(2)=m1*R^2+m2*a^2-(2/5)*m*R^2;
endfunction
x=[1/7; 1/5];
x=nwsolve(@resfun,x);

function [res,mp,xp] = resfun3d(x,vrbs);
  ## X is [m1,a,b]
  m=1;
  R=1;
  m1=x(1);
  a=x(2);
  b=x(3);
  ## The mass of the opposite 3 prtcls in the base
  m2=(m-m1);
  ## Masses of prtcls
  mp=zeros(4,1);
  mp(1)=m1;
  mp(2:4)=m2/3;
  ## Coords of prtcls
  xp = zeros(4,3);
  xp(1,3)=1*R;
  for k=0:2
      theta=(k/3)*2*pi;
      xp(k+2,3)=-a;
      xp(k+2,1)=b*cos(theta);
      xp(k+2,2)=b*sin(theta);
  endfor
  ## Equations
  res=zeros(3,1);
  ## Z center of mass
  res(1)=sum(xp(:,3).*mp);
  ## X Moment of inertia (Y is the same) 
  res(2)=sum(mp.*(xp(:,2).^2+xp(:,3).^2))-(2/5)*m*R^2;
  ## Z Moment of inertia (Y is the same) 
  res(3)=sum(mp.*(xp(:,1).^2+xp(:,2).^2))-(2/5)*m*R^2;
  if vrbs; [mp,xp], endif
endfunction

x=[2/7; 2/5; 2/5];
x=nwsolve(@resfun3d,x)
[~,mp,xp] = resfun3d(x,1);
printf("sum(mp) %g\n",sum(mp));
xcg = sum(mp.*xp)/sum(mp);
printf("xcg %g %g %g\n",xcg);
II = zeros(3,1);
for k=1:3
  II(k) = sum(mp.*xp(:,k).^2);
endfor
II = sum(II)-II;
printf("II %g %g %g\n",II);
