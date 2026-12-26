function [z, cost, info] = lm_fit(resfun, z0, lb, ub, opts)
%LM_FIT  Bound-constrained nonlinear least squares, Levenberg-Marquardt.
%
%   min 0.5*||r(z)||^2,  lb <= z <= ub
%
%   Needs no Optimization Toolbox (replaces lsqnonlin). The Jacobian uses
%   forward differences; trial steps are clipped to the bounds (projection).
%   Output: z, cost = 0.5*||r||^2, info.nfev, info.iter

if nargin < 5, opts = struct(); end
maxIter = getopt(opts, 'maxIter', 200);
tolF    = getopt(opts, 'tolF', 1e-12);
tolX    = getopt(opts, 'tolX', 1e-10);
fdStep  = getopt(opts, 'fdStep', 1e-6);

z = min(max(z0(:), lb(:)), ub(:));
r = resfun(z);  cost = 0.5 * (r' * r);  nfev = 1;
p = numel(z);  lambda = 1e-3;

for iter = 1:maxIter
    % forward-difference Jacobian (backward at the upper bound)
    J = zeros(numel(r), p);
    for i = 1:p
        dz = fdStep * max(1, abs(z(i)));
        if z(i) + dz > ub(i), dz = -dz; end
        zi = z;  zi(i) = zi(i) + dz;
        J(:, i) = (resfun(zi) - r) / dz;
        nfev = nfev + 1;
    end
    g = J' * r;  A = J' * J;

    improved = false;
    while lambda < 1e12
        step = -(A + lambda * diag(max(diag(A), 1e-12))) \ g;
        zt = min(max(z + step, lb(:)), ub(:));
        rt = resfun(zt);  nfev = nfev + 1;
        ct = 0.5 * (rt' * rt);
        if ct < cost
            dc = cost - ct;  dx = norm(zt - z);
            z = zt;  r = rt;  cost = ct;
            lambda = max(lambda / 3, 1e-12);
            improved = true;
            break
        end
        lambda = lambda * 4;
    end
    if ~improved, break, end
    if dc <= tolF * max(cost, 1e-30) || dx <= tolX * (1 + norm(z)), break, end
end
info.nfev = nfev;  info.iter = iter;
end

function v = getopt(s, name, def)
if isfield(s, name), v = s.(name); else, v = def; end
end
