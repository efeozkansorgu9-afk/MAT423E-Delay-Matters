function run_kink_check()
%RUN_KINK_CHECK  One-sided slopes of the PROFILED Euler cost at tau = 20 = 4h.
%   Euler + linear, h = 5, same data as run_profile_fine. The other five
%   parameters are refitted at tau = 20 +/- delta (delta = 0.05 ... 0.0025),
%   each from the true values (x1, x1.2, x0.85) and a warm start from the
%   fit at tau = 20; the lowest cost is kept. If the one-sided difference
%   quotients approach different limits as delta -> 0, the profiled cost has
%   a kink at tau = 20.  Result: results_kink_check.mat (MATLAB -v7 format).
S = sdm_setup('3day'); Ptrue = S.P;
OTH = 2:6;  LB = [0.01 0.3 1e-3 3e-3 0.05];  UB = [1.0 8.0 0.3 0.3 0.8];
y   = reference_solution(Ptrue, S.T, S.meal_t, S.meal_D, S.t_obs);
use = (S.t_obs(:) >= 60);
sim = @(P) simulate_fixed(P, 5, S.T, S.meal_t, S.meal_D, S.t_obs, 'euler', 'linear', false);
[J0, P20] = prof(20, []);
deltas = [0.05 0.02 0.01 0.005 0.0025];
Jm = zeros(size(deltas));  Jp = Jm;
for k = 1:numel(deltas)
    Jm(k) = prof(20 - deltas(k), P20(OTH));
    Jp(k) = prof(20 + deltas(k), P20(OTH));
    fprintf('delta = %.4f   left slope = %+.5f   right slope = %+.5f\n', deltas(k), ...
        (J0 - Jm(k)) / deltas(k), (Jp(k) - J0) / deltas(k));
    if exist('fflush', 'builtin'), fflush(stdout); end
end
slope_left = (J0 - Jm) ./ deltas;  slope_right = (Jp - J0) ./ deltas;
save('results_kink_check.mat', 'deltas', 'J0', 'Jm', 'Jp', 'slope_left', 'slope_right', '-v7');

    function [J, Pbest] = prof(tau, zwarm)
        P0 = Ptrue;  P0(1) = tau;  best = inf;  Pbest = [];
        for c = [1, 1.2, 0.85]
            [P, ~, info] = fit_params(sim, y, use, P0, OTH, LB, UB, c);
            if info.cost < best, best = info.cost; Pbest = P; end
        end
        if ~isempty(zwarm)
            Pw = P0;  Pw(OTH) = zwarm;
            [P, ~, info] = fit_params(sim, y, use, Pw, OTH, LB, UB, 1);
            if info.cost < best, best = info.cost; Pbest = P; end
        end
        J = 2 * best;
    end
end
