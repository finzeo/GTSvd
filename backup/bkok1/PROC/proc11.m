###key proc10.m

if 0
  plot(q(:,2),[fz,gfilt2(fz,2),gfilt2(fz,4),gfilt2(fz,6),gfilt2(fz,8)]);
  ## myaxis([1.6,1.8,NaN,NaN]);
  myaxis([1.65,1.7,NaN,NaN]);
endif

nfilt=8;
plot(t,gfilt(q(:,2,5)));
