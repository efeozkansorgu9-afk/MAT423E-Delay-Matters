function t = make_mesh(p, h, bp)
%MAKE_MESH  Uniform grid with step h, meal times always included.
%   bp = true adds the propagated breakpoints t_j + k*tau (k = 1,2,3):
%   the jump in Q1 at a meal travels through the delay and makes a higher
%   derivative of the solution discontinuous at these times.
t = 0:h:p.T;
t = [t, p.meal_t];
if bp
  for k = 1:3, t = [t, p.meal_t + k*p.tau]; end
end
t = sort(t(t <= p.T + 1e-12));
t = t([true, diff(t) > 1e-9*h]);   % drop duplicates
end
