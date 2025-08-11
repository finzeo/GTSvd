###key proc10.m
global dostop
dostop=0;

proc12;

## system("make -C results cpy");

if 0
  patt = "nohup-k0%s.log";
  logs = {"1e2","1e3","1e4","3e4"};
  octfile = "./results/cylrothre.curves.octave";
elseif 0
  patt = "./results/nohup-medre-k0%s.log";
  logs = {"1","3","10","30","1e2"};
  octfile = "./results/cylrotmre.curves.octave";
elseif 0
  patt = "./results/nohup-lowre-k0%s.log";
  logs = {"0.1","0.3","3"};
  octfile = "./results/cylrotlre.curves.octave";
elseif 0
  patt = "./results/nohup-sphr-k0%s.log";
  logs = {"10","100","1e3"};
  octfile = "./results/sphrrot.curves.octave";
elseif 0
  patt = "./results/nohup-mu1em4-k0%s.log";
  ## logs = {"10","100"};
  logs = {"10","100","3e2","1e3"};
  octfile = "./results/cylv1em4rot.curves.octave";
  nfilt=16;
elseif 1
  patt = "./results/nohup-b180-%sN400.log";
  ## logs = {"k010","k030","k0100","k03e2","k01e3","k03e3"};
  logs = {"k0300b"};
  octfile = "./results/cylv1em4rot.curves.octave";
  nfilt=16;
elseif 0
  patt = "./results/nohup-b9000-%s.log";
  logs = {"k03e2N400"};
  octfile = "./results/cylv1em4rot.curves.octave";
  nfilt=8;
else
  error("case was not not chosen");
endif

if 0
  nlog = length(logs);
  curves = {};
  for k=1:nlog
    logf = sprintf(patt,logs{k});
    if 1
      compute_coefs(logf);
    endif
    if 1
      d = xjson(logf);
      q=aloadg(logf,"torque");
      t = q(:,2);
      fz = 1000*q(:,5);
      fzf = gfilt(fz,nfilt);
      if d.dim==2; fzf /= d.h; endif
      if k==1;
        q2=aloadg(logf,"time.*pos.*xc");
        assert(rows(q)==rows(q2));
        xx = q2(:,7)-0.5*d.L;
        xx *= abs(min(fzf))/max(abs(xx));
        c = struct("x",q2(:,1),"y",xx,"label","x");
        curves{end+1} = c;
      endif
      c = struct("x",t,"y",fzf);
      c.label = logs{k};
      curves{end+1} = c;
      ## c = struct("x",q(:,2),"y",fz);
      ## c.label = sprintf("K0=%s(smooth)",logs{k});
      ## curves{end+1} = c;
    endif
  endfor
  save(octfile,"curves"),
endif

load(octfile,"-f");
nplot(curves);
xlabel("time[s]");
ylabel("Fz[N.m]");
grid on;
axis tight;
pause

tmax = max(t);
myaxis([3,4,NaN,NaN]);
return

pause
myaxis([1.8,2.0,NaN,NaN]);

## svg("cylrotlre");
