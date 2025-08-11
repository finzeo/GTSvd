###key proc9.m
### $Id: $

## Generates strip1.svg and strip2.svg

## The H5 contains a cell array, each cell contains a struct with
## fields:
## DATA: the JSON file,
## FZ: 4 columns containint (time step, time, force numeric, force analytitc)

load -f stripresults.h5 

h = [];
## Read the data in the las run if needed
if 0
  q=aloadg("../DATA/nohup.log","fznum");
  data = loadjson("../DATA/data.json");
  h = data.h;
  rslt = struct("fz",q,"data",savejson("",data,"Compact",1));
  results{end+1} = rslt;
endif

curves = {};
nres = length(results);
for k=1:nres
  res = results{k};
  if isempty(h);
    data = loadjson(res.data);
    h = data.h;
  endif
  c.x=res.fz(:,2);
  if k==1
    c.y=res.fz(:,4)/h;
    c.label = "anly";
    curves{end+1} = c;
  endif
  c.y=res.fz(:,3)/h;
  data = loadjson(res.data);
  K0 = data.K0;
  c.label = sprintf("K0=%.2g",K0);
  curves{end+1} = c;
endfor

nplot(curves);
grid on;
xlabel("time [s]");
ylabel("Force [N]");
pause;
svg("strip1");

axis([2,2.5,3.3*[-1,1]]);
svg("strip2");

save -hdf5 stripresults.new.h5 results
