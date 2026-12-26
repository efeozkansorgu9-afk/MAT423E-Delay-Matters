%PLOT_TAU_BIAS  Table and figure from the results of run_tau_bias.
%   Loads every results_tau_bias_*.mat found in the folder.
%   Output: fig_tau_bias.png, table printed to the command window.

clear; rows = [];
fl = dir('results_tau_bias_*.mat');
for k = 1:numel(fl)
    d = load(fl(k).name);  rows = [rows, d.rows]; %#ok<AGROW>
    Ptrue = d.Ptrue;
end
if isempty(rows), error('No results_tau_bias_*.mat found. Run run_tau_bias first.'); end

fprintf('%-26s %-10s %9s %9s %9s %8s\n', 'method', 'setting', 'tau_hat', 'dtau', 'dKxi[%]', 'f/solve');
for r = rows
    fprintf('%-26s %-10s %9.3f %+9.3f %+9.1f %8d\n', r.method, r.setting, r.tau, r.dtau, 100*r.dKxi, r.fev);
end

names = unique({rows.method}, 'stable');
cols = lines(numel(names));
mks = {'o', 's', 'd', '^', 'v', '>', '<', 'p', 'h', '*'};
fig = figure('Position', [100 100 850 520]); hold on
hl = zeros(numel(names), 1);
for k = 1:numel(names)
    r = rows(strcmp({rows.method}, names{k}));
    hl(k) = loglog([r.fev], max(abs([r.dtau]), 1e-4), ['-' mks{1 + mod(k-1, numel(mks))}], ...
                   'Color', cols(k,:), 'MarkerSize', 5);
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on
xlabel('f evaluations per solve'); ylabel('|\tau_{hat} - \tau|  [min]   (floor 10^{-4})');
title('Effect of the solver on the estimated delay (noise-free 3-day data)');
legend(hl, names, 'Location', 'southwest', 'FontSize', 7);
print(fig, '-dpng', '-r150', 'fig_tau_bias.png');
