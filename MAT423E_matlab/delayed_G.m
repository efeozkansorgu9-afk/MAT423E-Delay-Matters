function g = delayed_G(s, tn, nDone, Y, FR, FL, Gb, interp)
%DELAYED_G  G(s) from the computed nodes 1..nDone (s <= tn(nDone)).
%
%   s <= 0  : history function, G = Gb.
%   interp = 'linear'  : linear interpolation, error O(h^2)
%   interp = 'hermite' : cubic Hermite (node values + node slopes), error O(h^4)
%                        (Burden & Faires, Section 3.4)
%
%   FR(k,:) is the RIGHT slope at node k (after a meal jump), FL(k,:) the
%   LEFT slope (before the jump). On [t_k, t_{k+1}] the right slope at the
%   left end and the left slope at the right end are used.

if s <= 0
    g = Gb;
    return
end

% binary search: tn(k) <= s < tn(k+1), k <= nDone-1
lo = 1; hi = nDone;
if s >= tn(hi)
    k = nDone - 1;
else
    while hi - lo > 1
        mid = floor((lo + hi) / 2);
        if tn(mid) <= s, lo = mid; else, hi = mid; end
    end
    k = lo;
end
k = max(k, 1);

hk = tn(k+1) - tn(k);
th = (s - tn(k)) / hk;
g0 = Y(k, 3);  g1 = Y(k+1, 3);

if strcmp(interp, 'linear')
    g = (1 - th) * g0 + th * g1;
else
    d0 = FR(k, 3);  d1 = FL(k+1, 3);
    th2 = th * th;  th3 = th2 * th;
    g = (2*th3 - 3*th2 + 1) * g0 + (th3 - 2*th2 + th) * hk * d0 ...
      + (-2*th3 + 3*th2) * g1 + (th3 - th2) * hk * d1;
end
end
