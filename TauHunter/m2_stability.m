%M2_STABILITY  Module 2 hands-on: absolute stability at the CGM step.
%   1) Builds the Jacobian of the model at the basal state numerically,
%      ignoring the delay (the delayed G is frozen at Gb).
%   2) Prints the real stability intervals. Compute h_max for every method
%      BY HAND first, then set show_answers = true and run again to check.
%   3) Runs every method at h = 5 min and reports what happened.
clear; p = sdm_params(); [Gref, ~] = ref_data(p);
show_answers = false;      % set to true after your own calculation
y0 = [0; 0; p.Gb; p.xb];  J = zeros(4);  d = 1e-7;
for k = 1:4
  e = zeros(4,1); e(k) = d;
  J(:,k) = (sdm_rhs(y0 + e, p.Gb, p) - sdm_rhs(y0 - e, p.Gb, p)) / (2*d);
end
lam = eig(J);
fprintf('Eigenvalues at the basal state: %s\n', mat2str(sort(lam)', 4));
names = {'euler', 'heun', 'rk4', 'ab4', 'abm4'};
ends  = [2 2 2.785 0.300 1.285];      % real stability interval (-end, 0)
fprintf('\nReal stability intervals (-z*, 0):\n');
for k = 1:numel(names), fprintf('  %-6s (-%.3f, 0)\n', names{k}, ends(k)); end
if ~show_answers
  fprintf('\nCompute h_max = z* / |lambda|_max for each method, then set show_answers = true.\n');
  return
end
fprintf('\nmethod   h_max [min]   run at h = 5\n');
for k = 1:numel(names)
  hmax = ends(k) / max(abs(lam));
  s = sdm_solve(p, names{k}, 5, 'hermite', false);
  if s.blown, res = 'EXPLODED';
  else, res = sprintf('bounded, max error %.2e mM', max(abs(sol_eval(s, p.t_obs) - Gref))); end
  fprintf('%-6s   %8.2f      %s\n', names{k}, hmax, res);
end
fprintf('\nThe method of steps also needs h <= tau = %.2f min.\n', p.tau);
