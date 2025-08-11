###key proc15.m
### $Id: $

## Plot the force on the plate moving normal to its face F(t) vs the
## analytitic value.
## The analytic value is computed in the same user function, using a
## second order approx for the derivative. 

q=aloadg("./nohup.log","fznum");
data=loadjson("./data.json");

frc=q(:,3:4)/data.h;
t=q(:,2);
scplot(t,frc,{"numeric","analytic"},struct("do_scale",0));
xlabel("time[s]");
ylabel("Force on the plate[s]");
grid on;
