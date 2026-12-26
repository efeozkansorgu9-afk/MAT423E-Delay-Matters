function [c, s] = tau_cost(tau, p, data, method, h, interp, bp)
%TAU_COST  Sum of squared glucose residuals for a trial delay tau.
q = p; q.tau = tau;
s = sdm_solve(q, method, h, interp, bp);
c = sum((sol_eval(s, p.t_obs) - data).^2);
if ~isfinite(c), c = 1e6; end
end
