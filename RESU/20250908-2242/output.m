clear;
load("xprtcl.h5");
dt=(time(end)-time(1))/(size(time,2)-1);
vlat=-uc(end-2)*sin((psi(end)-180)*pi/180)+uc(end-1)*cos((psi(end)-180)*pi/180);