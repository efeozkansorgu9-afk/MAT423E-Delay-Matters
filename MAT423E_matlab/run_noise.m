%RUN_NOISE  Size of the statistical error, for comparison with the method bias.
%
%   Same 3-day synthetic patient; 20 data sets with Gaussian noise
%   (sigma = 0.3 mM, about 5 mg/dL); six parameters fitted with an accurate
%   solver (RK4 + Hermite + breakpoints, h = 5). The spread of tau_hat is the
%   uncertainty that comes from the data alone.
%   Output: results_noise.mat

clear; S = sdm_setup('3day'); Ptrue = S.P;
T = S.T; MT = S.meal_t; MD = S.meal_D; TO = S.t_obs;
FREE = 1:6;
LB = [3.0 0.01 0.3 1e-3 3e-3 0.05];  UB = [60 1.0 8.0 0.3 0.3 0.8];
sigma = 0.3;  R = 20;

y0  = reference_solution(Ptrue, T, MT, MD, TO);
use = (TO(:) >= 60);
sim = @(P) simulate_fixed(P, 5, T, MT, MD, TO, 'rk4', 'hermite', true);

rng(1);                                                     % reproducible noise
tau_hat = zeros(R, 1);  Kxi_hat = zeros(R, 1);
for r = 1:R
    y = y0 + sigma * randn(size(y0));
    P = fit_params(sim, y, use, Ptrue, FREE, LB, UB);
    tau_hat(r) = P(1);  Kxi_hat(r) = P(2);
    fprintf('rep %2d: tau_hat = %6.2f  Kxi_hat = %.4f\n', r, P(1), P(2));
    if exist('fflush', 'builtin'), fflush(stdout); end
end
fprintf('\ntau_hat: mean %.2f, sd %.2f min (true %.2f)\n', mean(tau_hat), std(tau_hat), Ptrue(1));
fprintf('Kxi_hat: mean %.4f, sd %.1f%% of true\n', mean(Kxi_hat), 100*std(Kxi_hat)/Ptrue(2));
save('results_noise.mat', 'tau_hat', 'Kxi_hat', 'sigma', 'Ptrue');
