## Load the XPRTCL results and compute the period

dire = csresu("-r ../RESU -f");
h5f = [dire,"/xprtcl.h5"]; 
d = loadjson(sprintf("%s/data.json",dire));
nrb=d.nrb;

load("-f",h5f);
ndim = 3;
nrbp = 4;
nprtcl = nrbp*nrb;
ndof = nprtcl*ndim;

xc = reshape(xc,nrb*ndim,[])';
wvec = reshape(wvec,nrb*ndim,[])';
return

xc = reshape(xc,3,[])';
[~,T] = extrema(xc(:,1)-xc(1,1));
T = 2*diff(T)*d.Dt;
return
force = reshape(force,3,[])';
nstep = rows(xc);
printf("Loaded xprtcl %d steps\n",nstep);
ndim = 3;
nrbp = 4;
x = reshape(x,d.nrb*nrbp*ndim,[])';
