function plot_profile_fine(files)
%PLOT_PROFILE_FINE  Figure of the fine Euler profile (run_profile_fine).
%   plot_profile_fine                       % uses the files that exist:
%                                           % results_profile_fine_all.mat, or the
%                                           % two parts _a and _b shipped here
%   plot_profile_fine({'results_profile_fine_a.mat', 'results_profile_fine_b.mat'})
if nargin < 1
    if exist('results_profile_fine_all.mat', 'file')
        files = {'results_profile_fine_all.mat'};
    else
        files = {'results_profile_fine_a.mat', 'results_profile_fine_b.mat'};
    end
end
tau = []; J = []; Je = [];
for k = 1:numel(files)
    R = load(files{k});
    tau = [tau, R.grid_tau]; J = [J, R.J]; Je = [Je, R.J_each]; %#ok<AGROW>
end
[tau, i] = sort(tau); J = J(i); Je = Je(:, i);
fig = figure('Position', [100 100 760 380]);
plot(tau, Je(1:3, :), '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 6); hold on
plot(tau, Je(4, :), '.', 'Color', [0.55 0.70 0.90], 'MarkerSize', 6);
plot(tau, J, 'k-', 'LineWidth', 1.6);
yl = ylim; plot([19.271 19.271], yl, 'k--'); ylim(yl);
xlabel('\tau [min]'); ylabel('sum of squared residuals [mM^2]');
title('Euler, h = 5 min: fine profile (0.05-min grid, best of up to four starts)');
grid on; hold off
print(fig, '-dpng', '-r150', 'fig_profile_fine.png');
end
