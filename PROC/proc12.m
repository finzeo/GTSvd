###key proc10.m
1;

function res=compute_coefs(logf);
  global dostop
  ## Computing the average dissipation rate per cycle for the cylinder
  ## The log
  ##  logf = "./results/nohup-b180-k03e2N400.log";
  ## logf = "./results/nohup-b9000-k03e2N1400.log";
  ## The data embedded in the log
  d = xjson(logf);
  ## Load the forces
  q=aloadg(logf,"torque");
  ## Time
  t = q(:,2);
  ## I used in the computations rho=1 but in the paper the computations
  ## are done with rho=1000. I simply scale the forces by this density
  rhof=1000;
  ## Axial force. Scale by 1000 for density
  fz = rhof*q(:,5);
  ## If problem is 2D divide by H
  ## to get the value per unit length in Y direction
  if d.dim==2; fz /= d.h; endif
  ## Filter because it is noisy
  ## fzf = gfilt(fz,16);
  fzf = fz;
  ## Load position and velocities
  q2=aloadg(logf,"time.*pos.*xc");
  ## Longitudinal position
  z = q2(:,7)-0.5*d.L;
  ## Axial velocity
  uz = q2(:,10);
  ## Compute the integral
  pow = cumsum(uz.*fzf)*d.Dt;
  res=[t,z,uz,fzf,pow];
  ## Plot the results
  if 1
    plot(t,pow);
    grid on;
    if dostop; error("stop!!"); endif
  endif
  ## Do a regression with the last half of the evolution
  n2 = length(t);
  t2 = max(t);
  t1 = t2-myceil(t2/2,d.T);
  n1 = max(find(t<t1));
  ## Number of cycles taken
  ncyc = round((t2-t1)/d.T);
  ## Compute from a linear regression
  coef = lsregre(t(n1:n2),pow(n1:n2));
  ## Average dissipated energy per unit Y length. 
  Pbar1 = -coef(1)*d.T;
  ## Compute from the difference in a given number of cycles
  Pbar2 = (pow(n1)-pow(n2))/(t2-t1);
  if 0
    t2 = max(t);
    m2 = length(t);
    while 1
      t1 = t2-d.T;
      if t1<0; break; endif
      m1 = max(find(t<t1));
      pb = (pow(m1)-pow(m2))/(t2-t1);
      printf("t (%f,%f) Pbar2 %f\n",t1,t2,pb);
      t2 = t1; m2=m1;
    endwhile
  endif
  Pbar = Pbar2;
  printf("P1, P2 %f %f\n",Pbar1,Pbar2);

  ## Computation of drag coef according to paper Costarelli (eq 15)
  f = 1/d.T;
  ## AREA is the frontal area of the object
  ## MDESP = displaced mass
  if d.dim==2;
    Area = 2*d.ax;
    mdesp = pi*d.ax^2*rhof;
  elseif d.dim==3;
    Area = pi*d.ax^2;
    mdesp = (4/3)*pi*d.ax^3*rhof;
  else error("unknown dim %d",d.dim);
  endif
  Cd = Pbar/((16*pi^2/3)*f^3*rhof*Area*d.Ab^3);
  printf("logfile: %s --------\n",logf);
  printf("Pbar %.10g, Cd %.10g\n",Pbar,Cd);

  ## Compute the added mass
  dz = q2(:,7)-0.5*d.L;
  ## Angular velo
  w = 2*pi/d.T;
  ## Added mass coef
  Ca = dot(fzf(n1:n2),dz(n1:n2))/dot(dz(n1:n2),dz(n1:n2));
  Ca /= w^2*mdesp;
  printf("added mass coef Ca %.10g\n",Ca);
endfunction

## compute_coefs("./results/nohup-b9000-k03e2N1400.log");
