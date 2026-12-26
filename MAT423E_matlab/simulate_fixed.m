function [G, nfev, tn, Y] = simulate_fixed(P, h, T, meal_t, meal_D, t_obs, method, interp, bp)
%SIMULATE_FIXED  Blood glucose G at the observation times t_obs, from a
%                fixed-step solution.
%
%   Meal times must lie on the mesh. An observation time that is a mesh node
%   is read directly; any other observation time is read from the cubic
%   Hermite interpolant of the solution (same values and slopes as for the
%   delayed term), so the solution is always compared at the right time.
%   nfev: number of right-hand-side evaluations of the whole solve.

if nargin < 9, bp = false; end
tn = make_mesh(P, h, T, meal_t, bp);

jump = zeros(size(tn));
for j = 1:numel(meal_t)
    i = find(tn >= meal_t(j) - 1e-9, 1);
    jump(i) = jump(i) + meal_D(j);
end

[Y, FR, FL, nfev] = solve_fixed(P, tn, jump, method, interp);

G = zeros(numel(t_obs), 1);
for i = 1:numel(t_obs)
    k = find(abs(tn - t_obs(i)) < 1e-9, 1);
    if ~isempty(k)
        G(i) = Y(k, 3);                                  % observation on a node
    else
        G(i) = delayed_G(t_obs(i), tn, numel(tn), Y, FR, FL, P(7), 'hermite');
    end
end
end
