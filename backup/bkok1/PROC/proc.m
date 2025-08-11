###key proc.m

dire = csresu;
load("-f",[dire,"/data.h5"]);
data = data';
x = data(:,1:2);
u = data(:,3:4);

if 0
  w = -22.21441469;
  xx = x-0.5;
  uerr = sqrt((u(:,1)+w*xx(:,2)).^2+(u(:,2)-w*xx(:,1)).^2);
  uerr = reshape(uerr,100,100);
  mesh(uerr);
endif

## indx=find(abs(x(:,2)-0.5+0.5*h)<0.5*h & abs(x(:,1)-0.5)<0.1);
N = rows(x);
n = round(sqrt(N));
assert(N*n*n);
k = round(n/2);

indx = n*(k-1)+(1:n)';
##indx=find(abs(x(indx,1)-0.5+0.5*h)<0.5*h);
plot(x(indx,1),u(indx,:),"-o");
grid;
pause;

indx = k+(0:n-1)'*n;
plot(x(indx,2),u(indx,:),"-o");
grid;
