function dy = sdm_rhs(y, Gdel, P)
%SDM_RHS  Right-hand side of the delayed glucose-insulin model.
%
%   y    = [Q1; Q2; G; x]   (stomach, gut, blood glucose, insulin action)
%   Gdel = G(t - tau)       (delayed glucose, supplied by the caller)
%
%   Q1' = -kabs Q1                        (Q1 jumps by D_j at meal t_j)
%   Q2' =  kabs Q1 - kabs Q2
%   G'  = -x G + xb Gb + f kabs Q2 / Vg
%   x'  = -Kxi x + Kxi xb phi(G(t - tau)) / phi(Gb)
%   phi(G) = (G/G*)^gamma / (1 + (G/G*)^gamma)

Kxi = P(2); gam = P(3); xb = P(4); kabs = P(5);
Vg  = P(6); Gb  = P(7); Gs = P(8); f  = P(9);

phiD = hill(Gdel, gam, Gs);
phiB = hill(Gb,   gam, Gs);

dy = [ -kabs * y(1);
        kabs * y(1) - kabs * y(2);
       -y(4) * y(3) + xb * Gb + f * kabs * y(2) / Vg;
       -Kxi * y(4) + Kxi * xb * phiD / phiB ];
end

function p = hill(G, gam, Gs)
r = (G / Gs)^gam;
p = r / (1 + r);
end
