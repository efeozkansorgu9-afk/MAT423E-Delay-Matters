function Gd = delayed_G(s, tn, Gn, Fn, n, interp, Gb)
%DELAYED_G  Value of G at the past time s from the accepted nodes 1..n.
%   interp = 'linear'  : O(h^2) chord between neighbouring nodes
%   interp = 'hermite' : O(h^4) cubic Hermite using node values Gn and
%                        node slopes Fn = G'(t_k)  (Burden & Faires 3.4)
if s <= 0, Gd = Gb; return; end
lo = 1; hi = n;                       % binary search: tn(lo) <= s <= tn(lo+1)
if s >= tn(n), lo = n-1; else
  while hi - lo > 1
    mid = floor((lo+hi)/2);
    if tn(mid) <= s, lo = mid; else, hi = mid; end
  end
end
hk = tn(lo+1) - tn(lo);  th = (s - tn(lo))/hk;
if strcmp(interp, 'linear')
  Gd = (1-th)*Gn(lo) + th*Gn(lo+1);
else
  h00 = 2*th^3 - 3*th^2 + 1;  h10 = th^3 - 2*th^2 + th;
  h01 = -2*th^3 + 3*th^2;     h11 = th^3 - th^2;
  Gd = h00*Gn(lo) + h10*hk*Fn(lo) + h01*Gn(lo+1) + h11*hk*Fn(lo+1);
end
end
