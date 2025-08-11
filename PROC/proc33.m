###key proc33.m
## Check the sparse structure of the Jacobians of the
## prtcl system

## dire=csresu("-r /home/mstorti/RESU");
dire=csresu;
## d = loadjson(sprintf("%s/data.json",dire));
z = loadjson(sprintf("%s/psysinfo.json",dire));
neq=z.neq;
ndof=z.ndof;
nz=z.nz;
nde=z.nde;
nrb=z.nrb;
dFdx = reshape(z.dFdx,ndof,ndof);
return

Jacy=reshape(z.Jacy,neq,nde);
Jacydot=reshape(z.Jacydot,neq,nde);
Jacz=reshape(z.Jacz,neq,nz);

nprb=4;
ndim=3;
## Sizes for each RB
ndof1=nprb*ndim;
nde1=2*ndof1;
I1 = 1:ndof1;
Jkl = zeros(ndof1);
for k=0:nrb-1
  for l=0:nrb-1
      for p=0:1
        for q=0:1
          Ip=(1:ndim)+p*ndim;
          Iq=(1:ndim)+q*ndim;
          IIk=k*ndim+(1:ndim)+p*ndof;
          IIl=l*ndim+(1:ndim)+q*ndof;
          Jkl(Ip,Iq) = Jacy(IIk,IIl);
        endfor
      endfor
      printf("|Jkl| %g\n",merr(Jkl));
  endfor
endfor
