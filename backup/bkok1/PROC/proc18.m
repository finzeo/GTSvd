###key proc18.m

## Load the results for the buoy from the coarse mesh (1~Mcell) read
## the fine results (8~Mcell) and plot
load -f qcf.octave
clear qf
## Load the fine results
qf=aloadg;
## Number of half-periods in each case
nc=length(qc);
nf=length(qf);
## make the curves
cc=struct("x",(1:nc)',"y",abs(qc),"label","coarse");
cf=struct("x",(1:nf)',"y",abs(qf),"label","fine");
## Do the plot
nplot({cc,cf});
grid;
