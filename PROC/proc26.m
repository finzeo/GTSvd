###key proc25.m

## Try to determine id the system from DAESOLVE may be solved by
## blocks with more precision and stability

dire=csresu;
d=loadjson(sprintf("%s/djac.json",dire));
usJac = d.usJac;
fdJac = d.fdJac;
neq=round(sqrt(length(usJac)));
assert(length(usJac)==neq^2);
usJac=reshape(usJac,neq,neq)';
fdJac=reshape(fdJac,neq,neq)';
