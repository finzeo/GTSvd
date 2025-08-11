###key proc30.m

## Check the geometry of a tetra
x=zeros(4,3);
b=2*sqrt(2)/3;
x=zeros(4,3);
x(1,3)=1;
x(2:4,3)=-1/3;
for k=1:3
  phi=(k-1)*2*pi/3;
  x(k+1,1)=b*cos(phi);
  x(k+1,2)=b*sin(phi);
endfor
x *= sqrt(3/5);

l2(x);
for k=1:3
  for l=k+1:4
    printf("%f\n",l2(x(k,:)-x(l,:)));
  endfor
endfor

Izz = 0.25*sum(l2(x(:,1:2)).^2);
