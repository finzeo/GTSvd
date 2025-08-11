###key proc2.m

load -f forces.h5

rho = 1;
visco = 1e-4;
Ab=0.2;
Lsol=0.6;
L=1;
Dt = 2e-3;
T = 0.5;
w = 2*pi/T;
N = 50;
h = L/N;
mfl = (L-Lsol)*L*h;
nstep = rows(q2);
t = (1:nstep)'*Dt;
fanly = -mfl*Ab*w^2*sin(w*t);
k=50;
plot([q2(50:end,2),
      q4(50:end,2),q5(50:end,2),fanly(k:end)]);
