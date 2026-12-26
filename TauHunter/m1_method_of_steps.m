%M1_METHOD_OF_STEPS  Module 1 hands-on: the method of steps and the
%   observed order of convergence for the delayed glucose-insulin model.
%   1) Solves one day with RK4 and plots G(t) and the delayed G(t - tau).
%   2) Prints the error table for h = 5, 2.5, 1.25, 0.625 for the set-up
%      chosen below. Compute p = log2(E(h)/E(h/2)) by hand for each pair.
clear; p = sdm_params(); [Gref, ~] = ref_data(p);

% ---- choose a set-up ------------------------------------------------
method = 'rk4';        % 'euler' | 'heun' | 'rk4'
interp = 'linear';     % 'linear' | 'hermite'
bp     = false;        % true: breakpoints t_j + k*tau on the grid
% ----------------------------------------------------------------------

sol = sdm_solve(p, method, 5, interp, bp);
t = linspace(0, p.T, 2000);
G  = sol_eval(sol, t);
Gd = sol_eval(sol, max(t - p.tau, 0));  Gd(t < p.tau) = p.Gb;
figure; plot(t/60, G, 'k-', t/60, Gd, 'r--', 'LineWidth', 1.5); hold on
for j = 1:numel(p.meal_t)
  for k = 0:2
    xline_ = (p.meal_t(j) + k*p.tau)/60;
    plot([xline_ xline_], [4 12], ':', 'Color', [0.5 0.5 0.8]);
  end
end
hold off; grid on; xlim([0 24]);
xlabel('time [h]'); ylabel('glucose [mM]');
legend('G(t)', 'G(t - \tau): what the pancreas "sees"', 'Location', 'northeast');
title('Method of steps: on [t, t+h] the delayed value is already known (h \leq \tau)');

hs = [5 2.5 1.25 0.625];
fprintf('\n%s + %s interpolation, breakpoints %d\n', method, interp, bp);
fprintf('    h        max error [mM]    f-evaluations\n');
for k = 1:4
  s = sdm_solve(p, method, hs(k), interp, bp);
  fprintf('  %6.3f     %.4e        %6d\n', hs(k), max(abs(sol_eval(s, p.t_obs) - Gref)), s.nfe);
end
fprintf('Now compute p = log2(E(h)/E(h/2)) for the three pairs.\n');
