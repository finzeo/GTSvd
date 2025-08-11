## Compute the amplitude of the buoy
## Plot Abuoy vs t

if 0
  q=aloadg("../DATA/nohup.log","^time.*x");
  xcs=q(:,2)-0.19;
  t=q(:,1);
endif

logs = {"../RESU/20211109-2024/slurm-120662.out"};
if strcmp(gethostname,"cluster62");
  # logs = {"../RESU/20211108-0703/slurm-120593.out",...
  #         "../RESU/20211108-0656/slurm-120590.out",...
  #         "../RESU/20211108-0701/slurm-120591.out",...
  #         "../RESU/20211108-0702/slurm-120592.out"};
  ## new version
  ## logs = {"../RESU/20211117-1705/slurm-120950.out"};
  ## ols version
  resu="/share/storage/mstorti/PETSC/petscfem-cases/code-saturne/fsi/embedrot/RESU";
  ## logs = {[resu,"/20211117-1932/slurm-120954.out"]};
  ## logs = {[resu,"/20211117-2039/slurm-120955.out"]};
  logs = {[resu,"/20211118-0821/slurm-120963.out"]};
  logs{1}
elseif strcmp(gethostname,"urubu");
  logs = {"../DATA/nohup.log"};
elseif strcmp(gethostname,"galileo") || strcmp(gethostname,"wilbur");
  system("make cpy");
  logs = {"./nohup.log"};
else
  error("unknown host %s",gethostname);
endif

## logs = {"../DATA/nohup.log"};
## logs = {"../PROC/nohup.log"};

## system("traer ; tar xvf ~/llevar.tar");
nlog = length(logs);
for k=1:nlog
  if 1
    ## NO FAKE sym
    q=aloadg(logs{k},"^step.*xc");
    xcs=q(:,3)-0.19;
    t=q(:,2);
  else
    ## FAKE sym
    q=aloadg(logs{k},"^time.* x ");
    xcs=q(:,2)-0.19;
    t=q(:,1);
  endif
    d = xjson(logs{k});
  ## plot(t,xcs);
  printf("fext %g\n",d.fext);
  ## xvals=extrema(xcs);
  ## printf("%10.4g\n",xvals);
endfor
## load -f tempo.h5
##      tnew,xcsnew,"-r;new;",...
##      t,xcs,"-b;new2;");
## plot(told,xcsold,"-g;old;",t,xcs,"-r;new;");
return

Dt=1e-3;
nsteps=rows(q);
m=round(nsteps*0.7);
[w,coefs,xfit] = fitwave4(NaN,Dt,xcs(m:end));
plot(t,xcs,t(m:end),xfit);
A=l2(coefs(2:3)');
freq=w/(2*pi);
printf("freq %g, A %g\n",freq,A);
