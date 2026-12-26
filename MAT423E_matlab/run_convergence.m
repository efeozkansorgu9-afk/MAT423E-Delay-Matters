%RUN_CONVERGENCE  Forward problem: order of convergence and cost (1 day).
%
%   Euler, Heun, RK4, AB4, ABM4 x {linear, Hermite} x {no / with breakpoints}.
%   Error: max_i |G_h(t_i) - G_ref(t_i)| against the independent ode45 reference.
%   Cost:  number of right-hand-side (f) evaluations.
%   The observed order is the log-log slope over the stable points (E < 1 mM).
%   Output: results_convergence.mat, fig_convergence.png

clear; S = sdm_setup('1day'); P = S.P;
Gref = reference_solution(P, S.T, S.meal_t, S.meal_D, S.t_obs);

hs = 5 ./ 2.^(0:6);
combos = { 'Euler + linear',             'euler', 'linear',  false
           'Heun + linear',              'heun',  'linear',  false
           'Heun + Hermite',             'heun',  'hermite', false
           'Heun + Hermite + breakp.',   'heun',  'hermite', true
           'RK4 + linear',               'rk4',   'linear',  false
           'RK4 + Hermite',              'rk4',   'hermite', false
           'RK4 + Hermite + breakp.',    'rk4',   'hermite', true
           'AB4 + Hermite',              'ab4',   'hermite', false
           'ABM4 + linear',              'abm4',  'linear',  false
           'ABM4 + Hermite',             'abm4',  'hermite', false };

nc = size(combos, 1);
E = zeros(nc, numel(hs));  C = zeros(nc, numel(hs));  slope = zeros(nc, 1);
for i = 1:nc
    for j = 1:numel(hs)
        [G, C(i,j)] = simulate_fixed(P, hs(j), S.T, S.meal_t, S.meal_D, S.t_obs, ...
                                     combos{i,2}, combos{i,3}, combos{i,4});
        E(i,j) = max(abs(G - Gref));
        if ~isfinite(E(i,j)), E(i,j) = Inf; end
    end
    ok = E(i,:) < 1;
    c = polyfit(log(hs(ok)), log(E(i,ok)), 1);  slope(i) = c(1);
    fprintf('%-26s order %4.2f | E: %s\n', combos{i,1}, slope(i), sprintf('%8.1e', E(i,:)));
end
% RKF45: error and cost against the tolerance
tols = 10.^(-(4:9));
Erkf = zeros(2, numel(tols));  Crkf = zeros(2, numel(tols));  Nrkf = zeros(2, numel(tols));
for b = 1:2
    for j = 1:numel(tols)
        sol = rkf45_dde(P, S.T, S.meal_t, S.meal_D, tols(j), b == 2);
        Erkf(b,j) = max(abs(rkf_G(sol, S.t_obs) - Gref));
        Crkf(b,j) = sol.nfev;  Nrkf(b,j) = sol.nsteps;
    end
    fprintf('RKF45%-21s TOL %s\n   E: %s\n   f: %s\n', ...
        repmat(' + breakp.', 1, b == 2), mat2str(tols), sprintf('%8.1e', Erkf(b,:)), sprintf('%8d', Crkf(b,:)));
end
save('results_convergence.mat', 'hs', 'combos', 'E', 'C', 'slope', 'tols', 'Erkf', 'Crkf', 'Nrkf');

% figure
col = struct('euler', [0.12 0.47 0.71], 'heun', [0.17 0.63 0.17], 'rk4', [0.84 0.15 0.16], ...
             'ab4', [0.58 0.40 0.74], 'abm4', [0.55 0.34 0.29]);
mk  = struct('euler', 'o', 'heun', 's', 'rk4', 'd', 'ab4', '^', 'abm4', 'v');
fig = figure('Position', [100 100 1200 480]);
for pnl = 1:2
    subplot(1, 2, pnl); hold on
    hl = zeros(nc, 1);  lab = cell(nc, 1);
    for i = 1:nc
        m = combos{i,2};
        if strcmp(combos{i,3}, 'linear') && ~strcmp(m, 'euler'), ls = ':';
        elseif ~combos{i,4} && ~strcmp(m, 'euler'),              ls = '--';
        else,                                                     ls = '-';
        end
        ok = isfinite(E(i,:)) & E(i,:) < 1;
        if pnl == 1, xx = hs(ok); else, xx = C(i,ok); end
        hl(i) = loglog(xx, E(i,ok), [ls mk.(m)], 'Color', col.(m), 'MarkerSize', 4);
        lab{i} = sprintf('%s (%.1f)', combos{i,1}, slope(i));
    end
    if pnl == 2
        hr = loglog(Crkf(2,:), Erkf(2,:), '-*', 'Color', [0 0 0], 'MarkerSize', 5);
    end
    set(gca, 'XScale', 'log', 'YScale', 'log'); grid on
    ylabel('max |G_h - G_{ref}|  [mM]');
    if pnl == 1
        xlabel('step size h [min]'); title('Convergence (one day)');
        legend(hl, lab, 'Location', 'southeast', 'FontSize', 7);
    else
        xlabel('number of f evaluations'); title('Efficiency: error vs cost');
        legend(hr, {'RKF45 + breakp. (TOL = 1e-4 ... 1e-9)'}, 'Location', 'southwest', 'FontSize', 7);
    end
end
print(fig, '-dpng', '-r150', 'fig_convergence.png');
