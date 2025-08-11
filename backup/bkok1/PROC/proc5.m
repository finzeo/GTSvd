###key proc4.m

1;

function m = iroot(n,p);
  if nargin<2; p=2; endif
  assert(p==round(p));
  m = round(n^(1/p));
  assert(n==m^p);
endfunction

data = struct;
data.rcase = [csresu,"/postprocessing/RESULTS.case"];
u = {};
data.step = 3;
data.fields = {{"Velocity","cell","vector"},{"Pressure","cell","scalar"}};
q = egread(data);
u = [];
m = iroot(columns(q.Velocity));
tol = 1e-5;
for k=1:3
  w = reshape(q.Velocity(k,:),m,m);
  assert(merr(diff(w))<tol);
  printf("merr(diff(u{k})) %g\n",merr(diff(w)));
  u = [u,w(1,:)'];
endfor

w = reshape(q.Pressure,m,m);
assert(merr(diff(w))<tol);
printf("merr(diff(p)) %g\n",merr(diff(w)));
p=w(1,:)';
clear w
