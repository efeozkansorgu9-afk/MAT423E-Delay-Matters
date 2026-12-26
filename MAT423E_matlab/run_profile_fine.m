function run_profile_fine(grid_tau, tag)
%RUN_PROFILE_FINE  Check of the two Euler minima (Section 5.3): fine profile.
%
%   Euler + linear, h = 5 min, same noise-free 3-day data as run_profile.
%   tau is fixed on a fine grid (default 18:0.05:22 min); at every tau the
%   other five parameters are refitted from up to FOUR starts and the lowest
%   cost is kept (three at the first point of a run, which has no warm start):
%     - the true values times 1, 1.2 and 0.85 (as in run_tau_bias), and
%     - a warm start from the previous grid point.
%   This removes the dependence on a single warm start and on the 0.5-min
%   grid of run_profile.
%
%   run_profile_fine                         % whole grid
%   run_profile_fine(18:0.05:19.95, 'a')     % parts, e.g. in parallel sessions
%   Result: results_profile_fine_<tag>.mat (grid_tau, J, J_each, winner)

if nargin < 1, grid_tau = 18:0.05:22; end
if nargin < 2, tag = 'all'; end
S = sdm_setup('3day'); Ptrue = S.P;
OTH = 2:6;
LB = [0.01 0.3 1e-3 3e-3 0.05];  UB = [1.0 8.0 0.3 0.3 0.8];
y   = reference_solution(Ptrue, S.T, S.meal_t, S.meal_D, S.t_obs);
use = (S.t_obs(:) >= 60);
sim = @(P) simulate_fixed(P, 5, S.T, S.meal_t, S.meal_D, S.t_obs, 'euler', 'linear', false);

n = numel(grid_tau);
J = zeros(1, n);  J_each = nan(4, n);  winner = zeros(1, n);
z_prev = [];
for j = 1:n
    P0 = Ptrue;  P0(1) = grid_tau(j);
    best_cost = inf;  best_P = [];
    mult = [1, 1.2, 0.85];
    for s = 1:3                                   % cold starts
        [P, ~, info] = fit_params(sim, y, use, P0, OTH, LB, UB, mult(s));
        J_each(s, j) = 2 * info.cost;
        if info.cost < best_cost, best_cost = info.cost; best_P = P; winner(j) = s; end
    end
    if ~isempty(z_prev)                           % warm start
        Pw = P0;  Pw(OTH) = z_prev;
        [P, ~, info] = fit_params(sim, y, use, Pw, OTH, LB, UB, 1);
        J_each(4, j) = 2 * info.cost;
        if info.cost < best_cost, best_cost = info.cost; best_P = P; winner(j) = 4; end
    end
    J(j) = 2 * best_cost;                         % sum of squared residuals
    z_prev = best_P(OTH);
    fprintf('tau = %6.2f   SSR = %.6f   (start %d)\n', grid_tau(j), J(j), winner(j));
    if exist('fflush', 'builtin'), fflush(stdout); end
end
save(sprintf('results_profile_fine_%s.mat', tag), 'grid_tau', 'J', 'J_each', 'winner', '-v7');
end
