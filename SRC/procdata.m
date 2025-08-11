for i=2:1:size(time,2)
  if(abs(psi(i)+360-psi(i-1))<abs(psi(i)-psi(i-1)))
  psi(i)=psi(i)+360;
  elseif(abs(psi(i)-360-psi(i-1))<abs(psi(i)-psi(i-1)))
  psi(i)=psi(i)-360;
  else
  1;
  endif
endfor
