%RUN_MODEL_DEMO  Figure 1: one day of the synthetic patient.
%
%   Gut compartments, blood glucose G(t) with its delayed copy G(t - tau),
%   and insulin action x(t). Solved with RK4 + Hermite + breakpoints, h = 0.5.
%   Output: fig_model_day.png

clear; S = sdm_setup('1day'); P = S.P; tau = P(1);
[~, ~, tn, Y] = simulate_fixed(P, 0.5, S.T, S.meal_t, S.meal_D, S.t_obs, 'rk4', 'hermite', true);
th = tn / 60;                                   % hours

Gdel = P(7) * ones(size(tn));                   % G(t - tau) by linear lookup on the fine mesh
m = tn > tau;
Gdel(m) = interp1(tn, Y(:,3), tn(m) - tau);

fig = figure('Position', [100 100 900 720]);
subplot(3,1,1);
plot(th, Y(:,1), 'b-', th, Y(:,2), 'r-'); grid on
ylabel('mmol/kg'); legend({'Q_1 (stomach)', 'Q_2 (gut)'}, 'Location', 'northeast');
title(sprintf('Synthetic patient, one day: meals of %d, %d and %d g at 1, 6 and 12 h', S.carbs));

subplot(3,1,2);
plot(th, Y(:,3)*18, 'k-', th, Gdel*18, 'k--'); grid on; hold on
yl = ylim;
for tm = S.meal_t
    plot([tm tm]/60, yl, ':', 'Color', [0.8 0.4 0.1]);
end
ylabel('glucose [mg/dL]'); legend({'G(t)', 'G(t - \tau)'}, 'Location', 'northeast');

subplot(3,1,3);
plot(th, Y(:,4), 'm-'); grid on
xlabel('time [h]'); ylabel('x(t) [1/min]'); legend({'insulin action x'}, 'Location', 'northeast');
print(fig, '-dpng', '-r150', 'fig_model_day.png');
fprintf('Peak glucose: %.0f mg/dL, at t = %.0f min\n', max(Y(:,3))*18, tn(find(Y(:,3) == max(Y(:,3)), 1)));
