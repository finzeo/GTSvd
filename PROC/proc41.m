###key proc41.m
### $Id: $

1;

## h5f = csresu("-r /home/mstorti/pyresu ","xprtcl.h5");
## h5f = "/home/mstorti/pyresu/20220221-1144/xprtcl.h5"; 
## h5f = "/home/mstorti/pyresu/20220221-1755/xprtcl.h5";

function fun(runid,f);
  ## h5f = sprintf("/home/mstorti/pyresu/%s/xprtcl.h5",runid); 
  h5f = sprintf("../RESU/%s/xprtcl.h5",runid); 
  load("-f",h5f);
  xc = reshape(xc,3,[])';
  printf("freq %f\n",f);
  ax = abs(extrema(xc(:,1)-0.19))
  if !strcmp(gethostname,"cluster62");
    plot(ax);
    title(sprintf("freq %f",f));
    pause;
  endif
endfunction

## fun("20220224-1136",1.1);
fun("20220222-1303",0.9);
