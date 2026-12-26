function dy = sdm_rhs(y, Gd, p)
%SDM_RHS  Right-hand side; y = [Q1; Q2; G; x], Gd = G(t - tau).
phi  = @(G) (G/p.Gs).^p.gam ./ (1 + (G/p.Gs).^p.gam);
dy = [ -p.kabs*y(1);
        p.kabs*y(1) - p.kabs*y(2);
       -y(4)*y(3) + p.xb*p.Gb + p.f*p.kabs*y(2)/p.Vg;
       -p.Kxi*y(4) + p.Kxi*p.xb*phi(Gd)/phi(p.Gb) ];
end
