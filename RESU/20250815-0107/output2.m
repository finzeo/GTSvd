load("xprtcl.h5");
dt=(time(end)-time(1))/(size(time,2)-1);
Nt=size(phi,2);

figure(1) % Debajo, lo que va para una figura dada
plot(time,ulat);
%plot(dominio_x,Y(end,:)') %% se usa end para tomar última fila/columna
%hold % Mantener gráfico anterior al graficar otro; solo una vez
%plot(dominio_x,Y(round(end/2),:)') % Solución a tiempo medio
%plot(dominio_x,Y(1,:)') % Solución a tiempo inicial
title('Velocidad lateral')
ylabel ('u_{lat}');
xlabel ('t');
%legend('tiempo final','tiempo medio','tiempo inicial')
grid

figure(2) % Debajo, lo que va para una figura dada
plot(time,psidot*180/pi);
%plot(dominio_x,Y(end,:)') %% se usa end para tomar última fila/columna
%hold % Mantener gráfico anterior al graficar otro; solo una vez
%plot(dominio_x,Y(round(end/2),:)') % Solución a tiempo medio
%plot(dominio_x,Y(1,:)') % Solución a tiempo inicial
title('Yaw rate')
ylabel ('psidot');
xlabel ('t');
%legend('tiempo final','tiempo medio','tiempo inicial')
grid

figure(3) % Debajo, lo que va para una figura dada
plot(time,phidot*180/pi);
%plot(dominio_x,Y(end,:)') %% se usa end para tomar última fila/columna
%hold % Mantener gráfico anterior al graficar otro; solo una vez
%plot(dominio_x,Y(round(end/2),:)') % Solución a tiempo medio
%plot(dominio_x,Y(1,:)') % Solución a tiempo inicial
title('Roll rate')
ylabel ('phidot');
xlabel ('t');
%legend('tiempo final','tiempo medio','tiempo inicial')
grid

figure(4) % Debajo, lo que va para una figura dada
plot(time,phi*180/pi);
%plot(dominio_x,Y(end,:)') %% se usa end para tomar última fila/columna
%hold % Mantener gráfico anterior al graficar otro; solo una vez
%plot(dominio_x,Y(round(end/2),:)') % Solución a tiempo medio
%plot(dominio_x,Y(1,:)') % Solución a tiempo inicial
title('Roll angle')
ylabel ('phi');
xlabel ('t');
%legend('tiempo final','tiempo medio','tiempo inicial')
grid