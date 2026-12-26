function G = rkf_G(sol, t_obs)
%RKF_G  Glucose at t_obs from an RKF45 solution (cubic Hermite dense output).

n = numel(sol.tn);
G = zeros(numel(t_obs), 1);
for i = 1:numel(t_obs)
    s = t_obs(i);
    if s <= 0
        G(i) = sol.Y(1,3);
    elseif s >= sol.tn(end) - 1e-12
        G(i) = sol.Y(end,3);
    else
        G(i) = delayed_G(s, sol.tn, n, sol.Y, sol.FR, sol.FL, sol.Gb, 'hermite');
    end
end
end
