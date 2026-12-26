function rows = run_tau_bias(part)
%RUN_TAU_BIAS  Inverse problem: does the numerical method change the estimated delay?
%
%   3-day synthetic patient; data from the independent reference solution
%   (noise-free), sampled every 5 min, first hour excluded. Six parameters
%   are fitted (tau, Kxi, gamma, xb, kabs, Vg; Gb fixed at its true value)
%   with every method / step size. Reported: tau_hat - tau and the Kxi error.
%
%   run_tau_bias          % everything (long: tens of minutes in MATLAB)
%   run_tau_bias('A')     % only one part, to run parts in parallel:
%                         % 'A' Euler, Heun, AB4, ABM4   'B' RK4 variants   'C' RKF45
%   Results: results_tau_bias_<part>.mat; table and figure: plot_tau_bias

if nargin < 1, part = 'all'; end
S = sdm_setup('3day'); Ptrue = S.P;
T = S.T; MT = S.meal_t; MD = S.meal_D; TO = S.t_obs;
FREE = 1:6;
LB = [3.0 0.01 0.3 1e-3 3e-3 0.05];  UB = [60 1.0 8.0 0.3 0.3 0.8];

y   = reference_solution(Ptrue, T, MT, MD, TO);
use = (TO(:) >= 60);                       % first hour (start-up) excluded

fixedA = { 'Euler + linear',            'euler', 'linear',  false, [5 2.5 1.25 0.625]
           'Heun + linear',             'heun',  'linear',  false, [5 2.5 1.25 0.625]
           'Heun + Hermite + breakp.',  'heun',  'hermite', true,  [5 2.5 1.25 0.625]
           'AB4 + Hermite',             'ab4',   'hermite', false, [2.5 1.25 0.625]
           'ABM4 + Hermite',            'abm4',  'hermite', false, [5 2.5 1.25 0.625] };
fixedB = { 'RK4 + linear',              'rk4',   'linear',  false, [5 2.5 1.25 0.625]
           'RK4 + Hermite',             'rk4',   'hermite', false, [5 2.5 1.25 0.625]
           'RK4 + Hermite + breakp.',   'rk4',   'hermite', true,  [5 2.5 1.25 0.625] };
outfile = sprintf('results_tau_bias_%s.mat', part);
switch part
    case 'check5'   % re-run of the h = 5 fits only (check after a code change)
        fixed = [fixedA; fixedB];  fixed = fixed(~strcmp(fixed(:,2), 'ab4'), :);
        for i = 1:size(fixed,1), fixed{i,5} = 5; end
        doRKF = false;  outfile = 'check_tau_bias_h5.mat';
    case 'A',   fixed = fixedA; doRKF = false;
    case 'B',   fixed = fixedB; doRKF = false;
    case 'C',   fixed = cell(0, 5); doRKF = true;
    otherwise,  fixed = [fixedA; fixedB]; doRKF = true;
end

rows = struct('method', {}, 'setting', {}, 'h', {}, 'tol', {}, 'tau', {}, 'dtau', {}, ...
              'dKxi', {}, 'cost', {}, 'fev', {}, 'sec', {});
for i = 1:size(fixed, 1)
    for h = fixed{i,5}
        sim = @(P) simulate_fixed(P, h, T, MT, MD, TO, fixed{i,2}, fixed{i,3}, fixed{i,4});
        tic; [P, ~, info] = fit_params(sim, y, use, Ptrue, FREE, LB, UB);
        [~, fev] = simulate_fixed(Ptrue, h, T, MT, MD, TO, fixed{i,2}, fixed{i,3}, fixed{i,4});
        rows(end+1) = struct('method', fixed{i,1}, 'setting', sprintf('h=%g', h), 'h', h, 'tol', NaN, ...
            'tau', P(1), 'dtau', P(1) - Ptrue(1), 'dKxi', P(2)/Ptrue(2) - 1, 'cost', info.cost, ...
            'fev', fev, 'sec', toc); %#ok<AGROW>
        report(rows(end));
    end
end
if doRKF
    for bp = [false true]
        for tol = [1e-4 1e-5 1e-6 1e-7 1e-8]
            name = 'RKF45';  if bp, name = 'RKF45 + breakp.'; end
            sim = @(P) rkf_G(rkf45_dde(P, T, MT, MD, tol, bp), TO);
            tic; [P, ~, info] = fit_params(sim, y, use, Ptrue, FREE, LB, UB);
            sol = rkf45_dde(Ptrue, T, MT, MD, tol, bp);
            rows(end+1) = struct('method', name, 'setting', sprintf('TOL=%.0e', tol), 'h', NaN, 'tol', tol, ...
                'tau', P(1), 'dtau', P(1) - Ptrue(1), 'dKxi', P(2)/Ptrue(2) - 1, 'cost', info.cost, ...
                'fev', sol.nfev, 'sec', toc); %#ok<AGROW>
            report(rows(end));
        end
    end
end
save(outfile, 'rows', 'Ptrue');
end

function report(r)
fprintf('%-26s %-10s tau_hat=%7.3f  dtau=%+7.3f  dKxi=%+6.1f%%  cost=%.3e  f/solve=%6d (%.0f s)\n', ...
    r.method, r.setting, r.tau, r.dtau, 100*r.dKxi, r.cost, r.fev, r.sec);
if exist('fflush', 'builtin'), fflush(stdout); end
end
