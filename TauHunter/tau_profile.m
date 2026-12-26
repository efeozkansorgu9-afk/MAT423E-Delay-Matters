function [tau_hat, taus, J] = tau_profile(p, data, method, h, interp, bp, taus)
%TAU_PROFILE  Least-squares cost J(tau) for one solver, with all other
%   parameters held at their true values; tau_hat is its minimiser.
%   J(tau) = sum_i ( G_h(t_i; tau) - data_i )^2  over the CGM times.
%   A solve that explodes gets J = 1e6; if every solve explodes, tau_hat = NaN.
if nargin < 7, taus = 10:0.5:30; end
J = zeros(size(taus));
for k = 1:numel(taus), J(k) = tau_cost(taus(k), p, data, method, h, interp, bp); end
if all(J >= 1e6), tau_hat = NaN; return; end
[~, i] = min(J);
lo = taus(max(i-1,1)); hi = taus(min(i+1,numel(taus)));
tau_hat = fminbnd(@(tau) tau_cost(tau, p, data, method, h, interp, bp), lo, hi, ...
                  optimset('TolX', 1e-3));
end
