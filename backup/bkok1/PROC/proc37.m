###key proc37.m
logname = "../DATA/nohup.log";
printf("loading NR convergence...\n");
## qnr = aloadg(logname,"^NR iter","./qnr.tmp");
qnr = aloadg(logname,"^NR iter","./qnr.tmp");
kend=9;
indx0 = find(qnr(:,1)==0);
indxe = find(qnr(:,1)==kend);
nbad = length(indxe);
if nbad;
  printf("not converged at %d/%d substeps\n",...
         nbad,length(indx0));
endif
## semilogy(qnr(:,2),"-k",...
##          indx0,qnr(indx0,2),"-ob",...
##          indxe,qnr(indxe,2),"-or");
