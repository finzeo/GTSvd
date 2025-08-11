###key proc20.m

## Test the "extrema" function
if 0
  x=2*pi*(0:0.05:2)';
  y=sin(x);
  y=choose(y>0.5,0.5*ones(size(y)),y);
  [vals,ix,typ]=extrema(y);
  plot(x,y,x(ix),y(ix),"o");
endif

q=aloadg("../DATA/nohup.log","time.* x ");
extrema(q(:,2)-0.19)
