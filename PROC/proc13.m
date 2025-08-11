## dire = "../RESU/20190614-1938";
printf("loading data from dire %s\n",dire);

## EG results case
egcase = sprintf("%s/postprocessing/RESULTS.case",dire);
## Load pressure
data.rcase = [csresu,"/postprocessing/RESULTS.case"];
## data.step = 500;
## data.ttarget = [0.3,1000.233];
data.ttarget = [0,Inf];
data.fields = {{"Pressure","cell","scalar"}};
## data.fields = {{"Velocity","cell","vector"}};
egread(data,"pres.h5");
