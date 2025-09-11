% Resolución de dinámica vehicular del modelo GTS
% Con regla trapezoidal

% Funciones
1; % Se coloca esto para que, al ejecutar este script, Octave no interprete que
   % la primera función escrita se corresponda con la función principal del script
% Regdelta de userfuns (t_start=0)
function [value] = regdelta(time,t_end)
  if(time<0.0 || time>t_end)
    value = 0;
    %fprintf('Valor: %d at time %d \n',[value time])
  else
    value = (1-cos(2*pi*time/t_end))/2.0; % Antes dividia por t_end, no me parece logico 
  endif
  
endfunction

function [value2] = regdelta2(time2,t_start2,t_end2)
  value2 = regdelta(time2-t_start2,t_end2-t_start2);
endfunction

function [value3] = escalon(time3,t_start3,t_end3,t_trans3)
  if(time3<t_start3 || time3>t_end3)
    value3 = 0;
    %fprintf('Valor: %d at time %d \n',[value time])
  elseif (time3>=t_start3 && time3<=t_start3+t_trans3)
    value3 = 0.5*(1-cos(pi*(time3-t_start3)/t_trans3));
  elseif (time3>t_start3+t_trans3 && time3<t_end3-t_trans3)
    value3 = 1;
  elseif (time3>=t_end3-t_trans3 && time3<=t_end3)
    value3 = 0.5*(1-cos(pi*(time3-t_end3)/t_trans3));
  endif
  
endfunction

% Datos
global m = 13650;
u = 25;
g = 9.81;
L = 12.2;
Cy12 = 250000;
Cy34 = 450000;
Cphi = 100000;
Kphi = 1000000;
b = 2.2;
f = 3.7;
global h = 1.0; % VERIFICAR % Tunay toma CR sobre el piso, lo cual implica no considerar fuerzas sobre ruedas al calcular momentos
global Ixx = 30000;
global Izz = 200000;
l = Cy12 + Cy34;
tau = Cy34*b-Cy12*f;
sigma = Cy12*f*f+Cy34*b*b;
Ixeq = Ixx + m*h*h;
% Fuerzas/momentos externos
global Fya = 8000;
global Mza = 22500;
global Mxa = -16500; % Modificar a elección
% Condición inicial
x0 = [0;0;0;0];
% Dominio temporal
% t = linspace(0,5,1000);
% Parámetro para discretización temporal
alpha = 0.51;
% Paso temporal
dt = 0.001;
Nt = 15001;
% Angulo de guiñada actual
yaw_act = 0;
% Para gráfico de desplazamiento en y
global y_displacement = []; y_displacement = [y_displacement; 0];

% M*x^(n+1) = B1*x^n + B2^(n+alpha)

A = [-l*Ixeq/m/u/Ixx (tau*Ixeq/m/u/Ixx)-u -h*Cphi/Ixx h*(m*g*h-Kphi)/Ixx; ...
     tau/u/Izz -sigma/u/Izz 0 0; ...
     -l*h/u/Ixx tau*h/u/Ixx -Cphi/Ixx (m*g*h-Kphi)/Ixx; ...
     0 0 1 0];
     
function [B2] = B2func(t,yaw_act)
  global Fya; global Mza; global Mxa;
  global m; global h; global Izz; global Ixx;
  % Tiempos extraídos Tunay: 2.304s inicio del perfil
                     %2.67s  inicio de meseta
                     %5.11s  final de meseta
                     %5.476s final de perfil
  % Tener en cuenta que son los tiempos del perfil de velocidad, NO necesariamente los de los perfiles de las fuerzas y momentos
  B2 = [Fya*escalon(t,2.5,5.61,0.65)*cos(yaw_act)/m - 0*h*Mxa*escalon(t,2.5,5.61,0.8)/Ixx; Mza*escalon(t,2.5,5.61,0.4)/Izz; Mxa*escalon(t,2.5,5.61,0.8)/Ixx; 0];
endfunction

% LHS
M = (eye(4)./dt)-A.*alpha;
B1 = (eye(4)./dt)+A.*(1-alpha);
xsol2 = zeros(Nt,4);
xsol2(1,:) = x0';

for i=2:1:Nt
  B = B1*xsol2(i-1,:)' + B2func(dt*(i-1)+alpha*dt,yaw_act);
  xsol2(i,:) = M\B;
  yaw_act = yaw_act + xsol2(i,2)*dt;
  y_act = y_displacement(end);
  u_lat_act = xsol2(i,1);
  y_displacement = [y_displacement; y_act+(u*yaw_act+u_lat_act*cos(yaw_act))*dt];
endfor

save('xsol2.txt','xsol2')