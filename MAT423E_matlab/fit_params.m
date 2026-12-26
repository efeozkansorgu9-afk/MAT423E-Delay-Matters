function [P, rmse, info] = fit_params(simfun, y, use, P0, FREE, LB, UB, starts)
%FIT_PARAMS  Fits the selected parameters to data (LM in log-parameters).
%
%   simfun(P) -> model G at the observation times
%   y         -> data;  use -> logical mask of the samples used
%   FREE      -> indices of free parameters; LB, UB -> bounds (not log)
%   starts    -> start multipliers (P0(FREE) * starts(k)); the best fit is kept

if nargin < 8, starts = [1, 1.2, 0.85]; end
lb = log(LB(:));  ub = log(UB(:));
best = [];
for c = starts
    z0 = min(max(log(P0(FREE) * c), lb + 1e-6), ub - 1e-6);
    [z, cost, inf1] = lm_fit(@res, z0, lb, ub);
    if isempty(best) || cost < best.cost
        best.z = z;  best.cost = cost;  best.info = inf1;
    end
end
P = P0;  P(FREE) = exp(best.z);
rmse = sqrt(2 * best.cost / sum(use));
info = best.info;  info.cost = best.cost;

    function r = res(z)
        Pz = P0;  Pz(FREE) = exp(z);
        G = simfun(Pz);
        r = G(use) - y(use);
        r(~isfinite(r)) = 50;          % penalize blown-up solutions
        r = r(:);
    end
end
