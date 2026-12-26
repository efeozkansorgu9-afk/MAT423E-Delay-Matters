function [G, ref] = reference_solution(P, T, meal_t, meal_D, t_obs, opts)
%REFERENCE_SOLUTION  Independent, highly accurate reference solution.
%
%   Method of steps + MATLAB ode45 (Dormand-Prince 5(4)), RelTol = 1e-13.
%   The time axis is cut at 0, T, the meals and the breakpoints t_j + k*tau,
%   and every piece is shorter than tau. So G(t - tau) inside a piece always
%   comes from earlier pieces, and the solution is smooth inside a piece.
%
%   The history is stored on a fine grid (step delta = 0.05 min) as G and G'
%   and read with cubic Hermite interpolation. G' = -x G + xb Gb + f kabs Q2/Vg
%   does not depend on the delay, so it is exact at the stored nodes.
%
%   This solution is independent of the tested methods.

if nargin < 6, opts = struct(); end
if isfield(opts, 'delta'), delta = opts.delta; else, delta = 0.05; end
if isfield(opts, 'rtol'),  rtol  = opts.rtol;  else, rtol  = 1e-13; end
nprop = 8;

tau = P(1);  Gb = P(7);  xb = P(4);  kabs = P(5);  Vg = P(6);  f = P(9);
odeopt = odeset('RelTol', rtol, 'AbsTol', rtol/10);

% piece boundaries
b = [0, T, meal_t];
for tm = meal_t
    for k = 1:nprop
        if tm + k*tau < T, b(end+1) = tm + k*tau; end %#ok<AGROW>
    end
end
b = unique(b);
pts = b(1);
for j = 2:numel(b)
    a = pts(end);
    while b(j) - a > 0.99*tau
        a = a + 0.99*tau;  pts(end+1) = a; %#ok<AGROW>
    end
    pts(end+1) = b(j); %#ok<AGROW>
end
pts = pts([true, diff(pts) > 1e-12]);

% history storage (preallocated)
cap = ceil(T/delta) + 10*numel(pts);
Th = zeros(cap,1);  Gh = zeros(cap,1);  dGh = zeros(cap,1);  m = 0;

y = [0; 0; Gb; xb];
y(1) = y(1) + sum(meal_D(abs(meal_t) < 1e-9));

for j = 1:numel(pts) - 1
    a = pts(j);  bb = pts(j+1);
    nseg = max(3, ceil((bb - a)/delta) + 1);
    ts = linspace(a, bb, nseg);
    rhs = @(t, yy) sdm_rhs(yy, histG(t - tau), P);
    [~, ys] = ode45(rhs, ts, y, odeopt);

    first = 1;
    if m > 0 && abs(Th(m) - ts(1)) < 1e-12, first = 2; end
    idx = first:nseg;
    k = numel(idx);
    Th(m+1:m+k)  = ts(idx);
    Gh(m+1:m+k)  = ys(idx,3);
    dGh(m+1:m+k) = -ys(idx,4).*ys(idx,3) + xb*Gb + f*kabs*ys(idx,2)/Vg;
    m = m + k;

    y = ys(end,:)';
    hit = abs(meal_t - bb) < 1e-9;
    if any(hit), y(1) = y(1) + sum(meal_D(hit)); end    % meal jump
end

G = zeros(numel(t_obs),1);
for i = 1:numel(t_obs), G(i) = histG(t_obs(i)); end
ref.t = Th(1:m);  ref.G = Gh(1:m);  ref.dG = dGh(1:m);

    function g = histG(s)
        % G(s): Gb for s <= 0, otherwise cubic Hermite on the stored grid
        if s <= 0, g = Gb; return, end
        lo = 1;  hi = m;
        if s >= Th(hi)
            lo = hi - 1;
        else
            while hi - lo > 1
                mid = floor((lo + hi)/2);
                if Th(mid) <= s, lo = mid; else, hi = mid; end
            end
        end
        hk = Th(lo+1) - Th(lo);  th = (s - Th(lo))/hk;
        th2 = th*th;  th3 = th2*th;
        g = (2*th3 - 3*th2 + 1)*Gh(lo) + (th3 - 2*th2 + th)*hk*dGh(lo) ...
          + (-2*th3 + 3*th2)*Gh(lo+1) + (th3 - th2)*hk*dGh(lo+1);
    end
end
