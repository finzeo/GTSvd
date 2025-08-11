## Compute the forces for the cylinder case.
global dostop
dostop=0;

proc12;

## logf="./nohup.log";
logf="../DATA/nohup.log";
## Computes forces using the Power method described in CGC+15 paper
## (Costarelli)
res=compute_coefs(logf);
t=res(:,1);
z=res(:,2);
uz=res(:,3);
fz=res(:,4);
pow=res(:,5);
scplot(t,[uz,fz],{"uz","fz"});
k2=length(t);
[~,k1]=max(find(t<max(t)-d.T*1.05))
rng=k1:k2;
opts=struct("scale_mode","logfix2");
scplot(t(rng),[uz(rng),fz(rng),pow(rng)],{"uz","fz","pow"},opts);
return;

## Visualize the forces
d = xjson(logf);
q=aloadg(logf,"torque");
t = q(:,2);
fz = 1000*q(:,5);
nfilt=16;
fzf = gfilt(fz,nfilt);
if d.dim==2; fzf /= d.h; endif
assert(rows(q)==rows(q2));
xx = q2(:,7)-0.5*d.L;
xx *= abs(min(fzf))/max(abs(xx));
plot(t,fzf);
