function G = sol_eval(sol, s)
%SOL_EVAL  Read the glucose of a numerical solution at times s (Hermite).
G = zeros(size(s));
n = numel(sol.t);
for k = 1:numel(s)
  if sol.blown && s(k) > sol.t(find(isfinite(sol.Y(3,:)), 1, 'last'))
    G(k) = NaN;
  else
    G(k) = delayed_G(s(k), sol.t, sol.Y(3,:), sol.F, n, 'hermite', sol.Y(3,1));
  end
end
end
