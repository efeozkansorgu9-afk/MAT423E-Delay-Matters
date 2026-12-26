%RUN_BREAKPOINTS  Where does RK4 + Hermite lose accuracy? (1 day, h = 1.25)
%
%   Error |G_h(t) - G_ref(t)| in time, with and without breakpoints in the
%   mesh. Vertical lines: meals t_j and breakpoints t_j + k*tau.
%   Output: fig_breakpoints.png

clear; S = sdm_setup('1day'); P = S.P; tau = P(1); h = 1.25;
tg = 0:h:S.T;
Gref = reference_solution(P, S.T, S.meal_t, S.meal_D, tg);
G0 = simulate_fixed(P, h, S.T, S.meal_t, S.meal_D, tg, 'rk4', 'hermite', false);
G1 = simulate_fixed(P, h, S.T, S.meal_t, S.meal_D, tg, 'rk4', 'hermite', true);
e0 = max(abs(G0 - Gref), 1e-16);  e1 = max(abs(G1 - Gref), 1e-16);

fig = figure('Position', [100 100 950 420]);
semilogy(tg/60, e0, 'r-', tg/60, e1, 'b-'); grid on; hold on
yl = [1e-12 1e-5]; ylim(yl);
for tm = S.meal_t
    plot([tm tm]/60, yl, 'k-');
    for k = 1:3
        plot([tm + k*tau, tm + k*tau]/60, yl, 'k:');
    end
end
xlabel('time [h]'); ylabel('|G_h(t) - G_{ref}(t)|  [mM]');
legend({'RK4 + Hermite', 'RK4 + Hermite + breakpoints'}, 'Location', 'southeast');
title(sprintf('Error in time, h = %.2f min (solid: meals, dotted: t_j + k\\tau)', h));
print(fig, '-dpng', '-r150', 'fig_breakpoints.png');
fprintf('max error without / with breakpoints: %.2e / %.2e mM\n', max(e0), max(e1));
