clear;
load("xprtcl.h5");
dt=(time(end)-time(1))/(size(time,2)-1); % CAMBIAR SI CORRESPONDE
vlat=-uc(end-2)*sin((psi(end)-180)*pi/180)+uc(end-1)*cos((psi(end)-180)*pi/180);
psidot=(psi(end)-psi(end-1))/dt
phiv=phi(end);
phidot=(phi(end)-phi(end-1))/dt
printf("Final values: \n v = %g m/s, \n psidot = %g deg/sec, \n phidot = %g deg/sec, \n phi = %g deg \n",...
        vlat,psidot,phidot,phiv);
