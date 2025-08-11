###key proc35.m

## Compute the displacement of the XBOX from the accels
## ABOX

Dt=1e-3;
gx0=10.0;
Tbox=1.0;
Tboxrel=0.1;
Tend=10;

nstep=round(Tend/Dt);
w=2*pi/Tbox;
Abox=gx0/w^2;

abox=zeros(nstep,1);
xbox=zeros(nstep,1);

xbox(1)=0;
abox(1)=0;
for k=2:nstep
  time=(k*Dt);
  abox(k)=gx0*regheavis(time,Tboxrel)*sin(w*time);
  if k<nstep
    xbox(k+1) = (2*xbox(k)-xbox(k-1))+abox(k)*Dt^2;
  endif
endfor

## Subtract the final mean velocity
k2=length(xbox);
m=8;
k1=k2-round(m*Tbox/Dt);
vmean = (xbox(k2)-xbox(k1))/(m*Tbox);
time = (1:nstep)'*Dt;
xbox -= vmean*time;
xbox = xbox';
abox = abox';
## plot(time,[xbox,-Abox*sin(w*time)]);
save -hdf5 xbox.h5 abox xbox
