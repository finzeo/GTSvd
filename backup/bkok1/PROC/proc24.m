###key proc24.m

if 1
  q=aloadg("../DATA/nohup.log","NR.iter");
  indx0 = find(q(:,1)==0);
  indx1 = indx0-1;
  indx1 = indx1(indx1>0);
  ## semilogy(q(:,2),".",indx0,q(indx0,2),"-g",indx1,q(indx1,2),"-r");
  semilogy(q(indx0,2),"-g",q(indx1,2),"-r");
endif

q0=q(indx0,2);
q1=q(indx1,2);
semilogy(q0(1:3000),"-g",q1(1:3000),"-r");

## q=aloadg("../DATA/nohup.log","usjac");
## semilogy(q);
