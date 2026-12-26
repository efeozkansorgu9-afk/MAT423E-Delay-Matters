function run_profile(which)
%RUN_PROFILE  Inverse problem: profile of the least-squares cost in tau.
%
%   tau is fixed on a grid; the other five parameters (Kxi, gamma, xb, kabs,
%   Vg) are refitted for every tau (warm start from the nearest solved tau).
%   Same noise-free 3-day data as run_tau_bias. Does a crude method move the
%   minimum, or create several minima?
%
%   run_profile                    % all cases (long)
%   run_profile({'E5', 'H5'})      % selected cases, e.g. in parallel sessions
%   Cases: E5, E2, E1 = Euler h = 5, 2.5, 1.25;  H5 = Heun h = 5;
%          M5 = ABM4 + Hermite h = 5;  R5 = RK4 + Hermite + breakpoints h = 5.
%   Each case is saved to results_profile_<case>.mat; figure: plot_profile

allCases = { 'E5', 'Euler, h = 5',            'euler', 'linear',  false, 5
             'E2', 'Euler, h = 2.5',          'euler', 'linear',  false, 2.5
             'E1', 'Euler, h = 1.25',         'euler', 'linear',  false, 1.25
             'H5', 'Heun, h = 5',             'heun',  'linear',  false, 5
             'M5', 'ABM4 + Hermite, h = 5',   'abm4',  'hermite', false, 5
             'R5', 'RK4 + Herm. + bp, h = 5', 'rk4',   'hermite', true,  5 };
if nargin < 1, which = allCases(:,1)'; end
if ischar(which), which = {which}; end

S = sdm_setup('3day'); Ptrue = S.P;
T = S.T; MT = S.meal_t; MD = S.meal_D; TO = S.t_obs;
OTH = 2:6;
LB = [0.01 0.3 1e-3 3e-3 0.05];  UB = [1.0 8.0 0.3 0.3 0.8];

y   = reference_solution(Ptrue, T, MT, MD, TO);
use = (TO(:) >= 60);
N   = sum(use);
grid_tau = 12:0.5:28;
[~, order] = sort(abs(grid_tau - Ptrue(1)));      % from the true value outwards

for w = 1:numel(which)
    c = find(strcmp(allCases(:,1), which{w}));
    cs = allCases(c, :);
    J = zeros(1, numel(grid_tau));
    Z = nan(numel(OTH), numel(grid_tau));
    for j = order
        done = find(~isnan(Z(1,:)));
        if isempty(done)
            z0 = Ptrue(OTH);
        else
            [~, k] = min(abs(grid_tau(done) - grid_tau(j)));   % nearest solved tau
            z0 = exp(Z(:, done(k)));
        end
        P0 = Ptrue;  P0(1) = grid_tau(j);  P0(OTH) = z0;
        sim = @(P) simulate_fixed(P, cs{6}, T, MT, MD, TO, cs{3}, cs{4}, cs{5});
        [P, ~, info] = fit_params(sim, y, use, P0, OTH, LB, UB, 1);
        Z(:, j) = log(P(OTH));
        J(j) = 2 * info.cost;                      % sum of squared residuals
    end
    [~, k] = min(J);
    fprintf('%-24s minimum at tau = %5.1f min  (true %.2f)\n', cs{2}, grid_tau(k), Ptrue(1));
    if exist('fflush', 'builtin'), fflush(stdout); end
    name = cs{2};  code = cs{1};
    save(sprintf('results_profile_%s.mat', code), 'grid_tau', 'J', 'name', 'N', 'Ptrue');
end
end
