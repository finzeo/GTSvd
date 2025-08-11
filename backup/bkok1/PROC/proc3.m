###key proc3.m

q=aloadg;
va=q(:,3);
ve=q(:,4);

n=rows(q);
for k=2:n
  alpha = (ve(k)-ve(k-1))/(va(k)-ve(k-1));
  printf("k %d, alpha %f\n",k,alpha);
endfor
