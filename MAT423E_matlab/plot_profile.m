%PLOT_PROFILE  Figure from the results of run_profile.
%   Loads every results_profile_*.mat found in the folder.
%   Output: fig_profile.png

clear; J = []; names = {};
codes = {'E5', 'E2', 'E1', 'H5', 'M5', 'R5'};           % plotting order
for k = 1:numel(codes)
    f = sprintf('results_profile_%s.mat', codes{k});
    if exist(f, 'file')
        d = load(f);
        J = [J; d.J]; names{end+1, 1} = d.name; %#ok<AGROW>
        grid_tau = d.grid_tau;  N = d.N;  Ptrue = d.Ptrue;
    end
end
if isempty(J), error('No results_profile_*.mat found. Run run_profile first.'); end

mks = {'o', 's', 'd', '^', 'v', 'p'};
fig = figure('Position', [100 100 850 520]); hold on
hl = zeros(size(J,1), 1);
for k = 1:size(J,1)
    hl(k) = semilogy(grid_tau, J(k,:) / N, ['-' mks{k}], 'MarkerSize', 3);
    [~, i] = min(J(k,:));
    fprintf('%-24s minimum at tau = %5.1f min\n', names{k}, grid_tau(i));
end
set(gca, 'YScale', 'log'); grid on
yl = ylim;  hp = plot([Ptrue(1) Ptrue(1)], yl, 'k--');
legend([hl; hp], [names; {'true \tau'}], 'Location', 'southeast', 'FontSize', 8);
xlabel('\tau [min] (fixed)'); ylabel('mean squared residual [mM^2]');
title('Profile of the least-squares cost in \tau (noise-free 3-day data)');
print(fig, '-dpng', '-r150', 'fig_profile.png');
