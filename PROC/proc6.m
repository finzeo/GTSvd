###key proc6.m

load -f data.h5
k=500;
plot(data.k0e2.time(k:end),...
     [data.k0e2.fxz(k:end,2),...
      data.k0e3.fxz(k:end,2),...
      data.k0e4.fxz(k:end,2)]);
xlabel("time[s]");
xlabel("Force[N]");
grid on;
