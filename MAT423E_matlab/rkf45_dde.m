function sol = rkf45_dde(P, T, meal_t, meal_D, TOL, bp, opts)
%RKF45_DDE  Runge-Kutta-Fehlberg 4(5) (Burden & Faires, Algorithm 5.3),
%           adapted to the delayed model.
%
%   sol = rkf45_dde(P, T, meal_t, meal_D, TOL, bp)
%
%   Adaptations:
%   * Delayed values G(t + c*h - tau) are computed by cubic Hermite
%     interpolation on the ACCEPTED nodes (node values + node slopes; left
%     and right slopes kept separately at meal jumps).
%   * h <= tau, so every delayed argument lies in the computed past.
%   * Steps are shortened to land exactly on meal times (Q1 jumps there)
%     and, if bp = true, on the breakpoints t_j + k*tau.
%   Step control as in B&F: R = |w5 - w4|_inf / h, accept if R <= TOL,
%   advance with the 4th-order w4, h <- q h, q = 0.84 (TOL/R)^(1/4) in [0.1, 4].
%
%   Two deviations from B&F Alg. 5.3, both documented in the report:
%   * at h = hmin a step is accepted even if R > TOL (B&F stops with a
%     failure); such steps are counted in sol.nforced;
%   * after a step shortened to land on a stop, the next trial step is the
%     previous proposal, not q*h of the shortened step.
%
%   Fields of sol: tn, Y, FR, FL, nsteps, nfev, nrej, nforced

if nargin < 6, bp = true; end
if nargin < 7, opts = struct(); end
nprop = getopt(opts, 'nprop', 3);
hmax  = getopt(opts, 'hmax', 10);
hmin  = getopt(opts, 'hmin', 1e-4);
h     = getopt(opts, 'h0', 1);

tau = P(1);  Gb = P(7);
hmax = min(hmax, tau);

% stops: meals (with jumps) + breakpoints (no jump)
stops = meal_t(:)';  jumps = meal_D(:)';
if bp
    for tm = meal_t
        for k = 1:nprop
            s = tm + k*tau;
            if s < T, stops(end+1) = s; jumps(end+1) = 0; end %#ok<AGROW>
        end
    end
end
[stops, ~, ic] = unique(stops);
jumps = accumarray(ic(:), jumps(:))';

NMAX = 20000;
tn = zeros(NMAX,1);  Y = zeros(NMAX,4);  FR = zeros(NMAX,4);  FL = zeros(NMAX,4);
Y(1,:) = [0, 0, Gb, P(4)];
js = 1;
if ~isempty(stops) && abs(stops(1)) < 1e-12
    Y(1,1) = Y(1,1) + jumps(1);  js = 2;
end
FR(1,:) = sdm_rhs(Y(1,:)', Gb, P)';  FL(1,:) = FR(1,:);

n = 1;  t = 0;  nfev = 1;  nrej = 0;  nforced = 0;
while t < T - 1e-10
    if n >= NMAX - 1                          % arrays full: grow
        tn = [tn; zeros(NMAX,1)];  Y = [Y; zeros(NMAX,4)];          %#ok<AGROW>
        FR = [FR; zeros(NMAX,4)];  FL = [FL; zeros(NMAX,4)];        %#ok<AGROW>
        NMAX = 2 * NMAX;
    end
    hh = min([h, hmax, T - t]);
    land = false;
    if js <= numel(stops) && t + hh >= stops(js) - 1e-10
        hh = stops(js) - t;  land = true;
    end

    yn = Y(n,:)';
    k1 = hh * FR(n,:)';
    G2 = delayed_G(t + hh/4      - tau, tn, n, Y, FR, FL, Gb, 'hermite');
    k2 = hh * sdm_rhs(yn + k1/4, G2, P);
    G3 = delayed_G(t + 3*hh/8    - tau, tn, n, Y, FR, FL, Gb, 'hermite');
    k3 = hh * sdm_rhs(yn + 3*k1/32 + 9*k2/32, G3, P);
    G4 = delayed_G(t + 12*hh/13  - tau, tn, n, Y, FR, FL, Gb, 'hermite');
    k4 = hh * sdm_rhs(yn + 1932*k1/2197 - 7200*k2/2197 + 7296*k3/2197, G4, P);
    G5 = delayed_G(t + hh        - tau, tn, n, Y, FR, FL, Gb, 'hermite');
    k5 = hh * sdm_rhs(yn + 439*k1/216 - 8*k2 + 3680*k3/513 - 845*k4/4104, G5, P);
    G6 = delayed_G(t + hh/2      - tau, tn, n, Y, FR, FL, Gb, 'hermite');
    k6 = hh * sdm_rhs(yn - 8*k1/27 + 2*k2 - 3544*k3/2565 + 1859*k4/4104 - 11*k5/40, G6, P);
    nfev = nfev + 5;

    R = max(abs(k1/360 - 128*k3/4275 - 2197*k4/75240 + k5/50 + 2*k6/55)) / hh;

    if R <= TOL || hh <= hmin * 1.0000001        % step accepted
        if R > TOL, nforced = nforced + 1; end
        w4 = yn + 25*k1/216 + 1408*k3/2565 + 2197*k4/4104 - k5/5;
        t = t + hh;
        if land, t = stops(js); end
        n = n + 1;
        tn(n) = t;  Y(n,:) = w4';
        if t - tau > 0
            Gd = delayed_G(t - tau, tn, n-1, Y, FR, FL, Gb, 'hermite');
        else
            Gd = Gb;
        end
        FL(n,:) = sdm_rhs(w4, Gd, P)';  nfev = nfev + 1;
        if land
            if jumps(js) ~= 0
                Y(n,1) = Y(n,1) + jumps(js);
                FR(n,:) = sdm_rhs(Y(n,:)', Gd, P)';  nfev = nfev + 1;
            else
                FR(n,:) = FL(n,:);
            end
            js = js + 1;
        else
            FR(n,:) = FL(n,:);
        end
    else
        nrej = nrej + 1;
    end

    if R == 0
        q = 4;
    else
        q = min(max(0.84 * (TOL / R)^0.25, 0.1), 4);
    end
    if land && R <= TOL
        h = max(h, hh);          % a step shortened to hit a stop says nothing about the next h
    else
        h = q * hh;
    end
    h = max(h, hmin);
end

sol.tn = tn(1:n);  sol.Y = Y(1:n,:);  sol.FR = FR(1:n,:);  sol.FL = FL(1:n,:);
sol.nsteps = n - 1;  sol.nfev = nfev;  sol.nrej = nrej;  sol.nforced = nforced;  sol.Gb = Gb;
end

function v = getopt(s, name, def)
if isfield(s, name), v = s.(name); else, v = def; end
end
