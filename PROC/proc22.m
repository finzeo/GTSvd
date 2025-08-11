###key proc10.m
orgf="../../notes.org";

## Plot the curves of Abuoy vs freq, for the reference experimental
## values and the values obtained with the 6prtcl model
q038c=aloadg(orgf,"fext",[],"%6prtcl-model-freq-sweep-cma038-cd025%");

q1p=aloadg(orgf,"f ",[],"%1prtcl-fitted%");
q1pnew=aloadg(orgf,"",[],"%1prtcl-model-freq-sweep-cma054-cd025%");
q1pnewb=aloadg(orgf,"",[],"%1prtcl-model-freq-sweep-cma054-cd025b%");

q054=aloadg(orgf,"fext",[],"%6prtcl-model-freq-sweep-cma054%");
q054a0=aloadg(orgf,"fext",[],"%6prtcl-cma054-cd025-art0%");
q038a0=aloadg(orgf,"fext",[],"%6prtcl-cma038-cd022-art0%");

q04=aloadg(orgf,"fext",[],"%6prtcl-model-freq-sweep-cma04%");
q038=aloadg(orgf,"fext",[],"%6prtcl-model-freq-sweep-cma038%");
q038b=aloadg(orgf,"fext",[],"%6prtcl-model-freq-sweep-cma038-cd02%");
q038c=aloadg(orgf,"fext",[],"%6prtcl-model-freq-sweep-cma038-cd025%");
q038d=aloadg(orgf,"fext",[],"%6prtcl-model-freq-sweep-cma038-cd022%");

## Standard params,  6prtcls, articulated, bug fixed, frc.anly
q054a1fx=aloadg(orgf,"fext",[],"%6prtcl-cma054-cd025-art1%");
q05a1fx=aloadg(orgf,"fext",[],"%6prtcl-cma05-cd025-art1%");

qexp=aloadg(orgf,"",[],"%experimental%");
qexp(:,2)*=0.01;

## CS coupled 2way with 1Mcell mesh, 
qcs2w = aloadg(orgf,"fext",[],"%1prtcl-cs2way-1mcell%");
qcs2w6p = aloadg(orgf,"fext",[],"%6prtcl-cs2way-1mcell%");
qcs2w6pb = aloadg(orgf,"fext",[],"%6prtcl-cs2way-4mcell%");

## Results 1DOF CS 2way LB
qcs2wlb = aloadg(orgf,"",[],"%1dof-cs2way-lb%");

plot(qexp(:,1),qexp(:,2),"-og;exp;",...
     ## q054(:,1),q054(:,2),"-or;cma=0.54,Cd;",...
     ## q054a0(:,1),q054a0(:,2),"-or;Cma=0.54,Cd=0.25,art0;",...
     ## q054a1fx(:,1),q054a1fx(:,2),"-or;Cma=0.54,Cd=0.25,art1,fx;",...
     q05a1fx(:,1),q05a1fx(:,2),"-or;Cma=0.5,Cd=0.25,art1,fx;",...
     ## q038a0(:,1),q038a0(:,2),"-or;Cma=0.38,Cd=0.22,art0;",...
     ## q04(:,1),q04(:,2),"-ob;cma=0.4;",...
     ## q038(:,1),q038(:,2),"-ob;cma=0.38;",...
     ## q038b(:,1),q038b(:,2),"-ob;cma=0.38-cd=0.2;",...
     ## q1pnew(:,1),q1pnew(:,2),"-m;1p/ma=0.54-cd=0.25;",...
     ## qcs2w(:,1),qcs2w(:,2),"-ok;CS-2way,1Mcell;",...
     ## qcs2w6p(:,1),qcs2w6p(:,2),"-ok;CS-2way,6p,1Mcell;");
     ## qcs2w6pb(:,1),qcs2w6pb(:,2),"-ok;CS-2way,6p,4Mcell;",...
     qcs2wlb(:,1),qcs2wlb(:,2),"-ok;CS-2way,LB;");
     ## q1pnewb(:,1),q1pnewb(:,2),"-oro;1p(b)/ma=0.54-cd=0.25;",...
     ## q038c(:,1),q038c(:,2),"-ob;cma=0.38-cd=0.25;",...
     ## q038d(:,1),q038d(:,2),"-om;cma=0.38-cd=0.22;");
grid on
set(gca,"linewidth",2);
