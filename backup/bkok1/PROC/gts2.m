%% Resolución de dinámica vehicular del modelo GTS
%% Datos
m = 13650;
%u = 90/3.6;
u = 91.6;
g = 9.8;
Cy12 = 250000;
Cy34 = 450000;
## Cy12 = 0;
## Cy34 = 0;
Cphi = 100000;
Kphi = 1000000;
b = 2.2;
f = 3.7;
%h = 1.4; %% VERIFICAR
h = 1.0;
Ixx = 30000;
Izz = 200000;
l = Cy12 + Cy34;
tau = Cy34*b-Cy12*f;
sigma = Cy12*f*f+Cy34*b*b;
Ixeq = Ixx + m*h*h;
%% Fuerzas/momentos externos
% Definirlos en cuanto a signo de acuerdo al sistema de referencia de Tunay
Fya = 1e4;
##Fya = 0;
Mza = 0;
## Mxa = 1e4;
Mxa = 0;
A = [-l*Ixeq/m/u/Ixx, (tau*Ixeq/m/u/Ixx - u), (-h*Cphi/Ixx), ...
     h*(m*g*h-Kphi)/Ixx;
     (tau/u/Izz), -sigma/u/Izz,0,0;
     -l*h/u/Ixx, tau*h/u/Ixx, -Cphi/Ixx, (m*g*h-Kphi)/Ixx;
     0,0,1,0];
b = [-Fya/m-h*Mxa/Ixx;
     -Mza/Izz;
     -Mxa/Ixx;
     0];
xsol = A\b;
printf("GTS2: Steady state vtang %g[m/s], yaw rate %g[deg/sec], roll angle %g[deg]\n",...
       xsol(1),xsol(2)*180/pi,xsol(4)*180/pi);
