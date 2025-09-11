1;

#pkg load matgeom

## Creates an array of nrb points well distanced in [0,1]x[0,1]
function xc = mkrandxc(nrb);
  m = 200;
  xc = rand(m,2);
  R = 0.05;
  xc = R+(1-2*R)*xc;
  ## Try NTRY times
  ntry=10;
  for k=1:ntry
    m = rows(xc);
    ## printf("try %d, nbr of points %d\n",k,rows(xc));
    [djk,ngbr] = nndist(xc);
    indx1 = find(djk<2*R);
    if length(indx1)==0; break; endif
    indx2 = ngbr(indx1);
    indx = min(indx1,indx2);
    indx = unique(indx);
    ## printf("remove %d points\n",length(indx));
    xc(indx,:) = [];
    if 0
      xedge=[xc,xc(indx,:),NaN*ones(nrb,2)];
      xedge = reshape(xedge',2,[])';
      plot(xc(:,1),xc(:,2),"o",xedge(:,1),xedge(:,2),"-");
    endif
  endfor

  m = rows(xc);
  assert(m>=nrb);
  if m>nrb
    xc(1:m-nrb,:) = [];
  endif
  xc = vec(xc')';
endfunction
