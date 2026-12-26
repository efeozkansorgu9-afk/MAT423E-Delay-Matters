%RUN_STABILITY  Forward problem: absolute stability (weeks 8-9).
%
%   1) Eigenvalues of the Jacobian at the basal equilibrium (Q1 = Q2 = 0,
%      G = Gb, x = xb), delay term neglected (test equation y' = lambda y).
%   2) Interval of absolute stability on the negative real axis for Euler,
%      Heun, RK4, AB4 and ABM4 (PECE), computed from the stability
%      polynomials, and the resulting step-size limits h < |z*| / |lambda|max.
%      The method of steps adds h <= tau.
%   3) Experiment: each method with growing h, max error vs the reference.
%   Output: results_stability.mat, fig_stability_regions.png

clear; S = sdm_setup('1day'); P = S.P;
tau = P(1); Kxi = P(2); xb = P(4); kabs = P(5); Vg = P(6); Gb = P(7); f = P(9);

J = [ -kabs      0             0     0
       kabs     -kabs          0     0
       0         f*kabs/Vg    -xb   -Gb
       0         0             0    -Kxi ];
lam = sort(eig(J));
lmax = max(abs(lam));
fprintf('Eigenvalues: %s   (stiffness ratio %.1f)\n', sprintf('%.4f  ', lam), max(abs(lam))/min(abs(lam)));

% --- stability functions: one-step R(z), multistep characteristic polynomials
amp.euler = @(z) abs(1 + z);
amp.heun  = @(z) abs(1 + z + z.^2/2);
amp.rk4   = @(z) abs(1 + z + z.^2/2 + z.^3/6 + z.^4/24);
amp.ab4   = @(z) max(abs(roots([1, -1 - 55*z/24, 59*z/24, -37*z/24, 9*z/24])));
% ABM4 = AB4 predictor + 3-step Adams-Moulton corrector, PECE, on y' = lambda y (a = z/24)
amp.abm4  = @(z) max(abs(roots([1, -(1 + 28*z/24 + 495*(z/24)^2), 5*z/24 + 531*(z/24)^2, ...
                                -(z/24 + 333*(z/24)^2), 81*(z/24)^2])));
names = {'euler', 'heun', 'rk4', 'ab4', 'abm4'};
lbl   = {'Euler', 'Heun', 'RK4', 'AB4', 'ABM4 (PECE)'};

zstar = zeros(1, numel(names));
for i = 1:numel(names)
    z = 0;  dz = 1e-4;
    while amp.(names{i})(z - dz) <= 1 + 1e-12 && z > -10
        z = z - dz;
    end
    zstar(i) = z;
end
hlim = abs(zstar) / lmax;
fprintf('\n%-12s %12s %18s\n', 'method', 'interval', 'h limit [min]');
for i = 1:numel(names)
    fprintf('%-12s  [%6.3f, 0]  %10.2f\n', lbl{i}, zstar(i), hlim(i));
end
fprintf('Method of steps: h <= tau = %.2f min\n\n', tau);

% --- experiment
Gref = reference_solution(P, S.T, S.meal_t, S.meal_D, S.t_obs);
hs = [2.5 5 10 15];
interp = struct('euler', 'linear', 'heun', 'hermite', 'rk4', 'hermite', 'ab4', 'hermite', 'abm4', 'hermite');
Emax = nan(numel(names), numel(hs));
for i = 1:numel(names)
    for j = 1:numel(hs)
        G = simulate_fixed(P, hs(j), S.T, S.meal_t, S.meal_D, S.t_obs, names{i}, interp.(names{i}), false);
        e = max(abs(G - Gref));
        if ~isfinite(e) || e > 1e3, e = Inf; end
        Emax(i,j) = e;
    end
    fprintf('%-12s max error at h = %s: %s\n', lbl{i}, mat2str(hs), sprintf('%9.2e', Emax(i,:)));
end
save('results_stability.mat', 'lam', 'zstar', 'hlim', 'hs', 'Emax', 'names', 'lbl');

% --- figure: stability regions and h*lambda for h = 5
[X, Yg] = meshgrid(linspace(-3.2, 0.8, 161), linspace(-3, 3, 161));
Z = X + 1i*Yg;
fig = figure('Position', [100 100 720 600]); hold on
cols = {[0.12 0.47 0.71], [0.17 0.63 0.17], [0.84 0.15 0.16], [0.58 0.40 0.74], [0.55 0.34 0.29]};
hl = zeros(1, numel(names));
for i = 1:numel(names)
    A = zeros(size(Z));
    for k = 1:numel(Z), A(k) = amp.(names{i})(Z(k)); end
    contour(X, Yg, A, [1 1], 'LineColor', cols{i}, 'LineWidth', 1.5);
    hl(i) = plot(NaN, NaN, '-', 'Color', cols{i}, 'LineWidth', 1.5);   % legend handle
end
hp = plot(5*lam, zeros(size(lam)), 'kx', 'MarkerSize', 10, 'LineWidth', 2);
plot([-3.2 0.8], [0 0], 'k-'); plot([0 0], [-3 3], 'k-');
axis equal; xlim([-3.2 0.8]); ylim([-3 3]); grid on
xlabel('Re(h\lambda)'); ylabel('Im(h\lambda)');
legend([hl hp], [lbl, {'h\lambda, h = 5 min'}], 'Location', 'northwest');
title('Boundaries of absolute stability regions');
print(fig, '-dpng', '-r150', 'fig_stability_regions.png');

