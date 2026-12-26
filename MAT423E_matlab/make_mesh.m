function tn = make_mesh(P, h, T, meal_t, bp, nprop)
%MAKE_MESH  Uniform mesh with step h; optionally adds breakpoints.
%
%   bp = true adds t_j + k*tau (k = 1..nprop): the meal jump comes back into
%   the model through G(t - tau) exactly at these times, where the solution
%   loses smoothness.

if nargin < 6, nprop = 3; end
tn = 0:h:(T + 0.5*h);
tn = tn(tn <= T + 1e-12);
if ~bp
    return
end
tau = P(1);
b = [];
for tm = meal_t
    for k = 1:nprop
        if tm + k*tau < T
            b(end+1) = tm + k*tau; %#ok<AGROW>
        end
    end
end
tn = unique([tn, b]);
keep = [true, diff(tn) >= 1e-9 * h];     % drop (almost) coinciding points
tn = tn(keep);
end
