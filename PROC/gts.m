%% Resolución de dinámica vehicular del modelo GTS
1; 

%% RHS del sistema de ODEs
function dyn_gts = f(x,t)
  %% Datos
  m = 13650;
  u = 91.6;
  g = 9.81;
  Cy12 = 250000;
  Cy34 = 450000;
  ## Cy12 = 0;
  ## Cy34 = 0;
  Cphi = 100000;
  Kphi = 1000000;
  b = 2.2;
  f = 3.7;
  h = 1.4; %% VERIFICAR
  Ixx = 30000;
  Izz = 200000;
  l = Cy12 + Cy34;
  tau = Cy34*b-Cy12*f;
  sigma = Cy12*f*f+Cy34*b*b;
  Ixeq = Ixx + m*h*h;
  %% Fuerzas/momentos externos
  Fya = 10000*(t>3);
  %Fya = Fya*(t<8);
  Mza = 0;
  % Mza = 10000*(t<1);
  ## Mxa = 40000*(t<3); %% Modificar a elección
  Mxa = 0;
  
  %% Definición
  dyn_gts = zeros(4,1);
  dyn_gts(1) = -l*Ixeq*x(1)/m/u/Ixx + (tau*Ixeq/m/u/Ixx - u)*x(2) + ...
               (-h*Cphi/Ixx)*x(3) + h*(m*g*h-Kphi)*x(4)/Ixx + Fya/m + h*Mxa/Ixx;
  dyn_gts(2) = (tau/u/Izz)*x(1) - sigma*x(2)/u/Izz + Mza/Izz;
  dyn_gts(3) = -l*h*x(1)/u/Ixx + tau*h*x(2)/u/Ixx - Cphi*x(3)/Ixx + ...
               (m*g*h-Kphi)*x(4)/Ixx + Mxa/Ixx;
  dyn_gts(4) = x(3);
endfunction

## Condición inicial
x0 = [0;0;0;0];
%% Dominio temporal
Dt = 1e-2;
Tend = 100;
nstep = round(Tend/Dt);
t = (0:nstep)'*Dt;

%% Resolución
xsol = lsode("f",x0,t);
## scplot(t,xsol(:,[1,4]),{"vy","phi"},struct("do_scale",0));
