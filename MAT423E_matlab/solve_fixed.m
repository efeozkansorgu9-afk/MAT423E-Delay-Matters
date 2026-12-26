function [Y, FR, FL, nfev] = solve_fixed(P, tn, jump, method, interp)
%SOLVE_FIXED  Solves the delayed model on a given mesh with a fixed-step
%             method (method of steps).
%
%   method = 'euler' | 'heun' | 'rk4' | 'ab4' | 'abm4'
%   interp = 'linear' | 'hermite'    (for the delayed value G(t - tau))
%   jump(n) = meal amount D_j added to Q1 at node n
%
%   Requirement: h <= tau at every step, so that G(t + c*h - tau) always
%   lies in the already computed past.
%
%   Heun = Modified Euler (Burden & Faires): Euler predictor + average slope.
%   RK4  = classical four-stage Runge-Kutta.
%   AB4  = explicit four-step Adams-Bashforth.
%   ABM4 = Adams fourth-order predictor-corrector (B&F Algorithm 5.4):
%          AB4 predictor, three-step Adams-Moulton corrector, PECE mode.
%   Multistep methods need a uniform mesh. They are (re)started with RK4:
%   at t = 0 and after every meal, because the jump in Q1 makes the stored
%   slopes before the meal useless for the formula after it.
%
%   nfev = number of right-hand-side evaluations (the end-of-step slope is
%          reused as k1 / f_n of the next step).

N  = numel(tn) - 1;
Y  = zeros(N+1, 4);  FR = zeros(N+1, 4);  FL = zeros(N+1, 4);
tau = P(1);  Gb = P(7);
if max(diff(tn)) > tau + 1e-10
    % h > tau: a delayed argument would fall outside the computed past.
    % Return NaN so that a fit penalizes such a trial (tau < h).
    Y(:) = NaN;  FR(:) = NaN;  FL(:) = NaN;  nfev = 0;
    return
end
multistep = any(strcmp(method, {'ab4', 'abm4'}));
if multistep
    dt = diff(tn);
    if max(dt) - min(dt) > 1e-9 * max(dt)
        error('%s needs a uniform mesh (no breakpoints).', method);
    end
end

Y(1,:)  = [jump(1), 0, Gb, P(4)];          % history: G = Gb, x = xb, Q1 = Q2 = 0
FR(1,:) = sdm_rhs(Y(1,:)', Gb, P)';
FL(1,:) = FR(1,:);
nfev = 1;
lastStart = 1;                             % node where the multistep history (re)starts

for n = 1:N
    t = tn(n);  h = tn(n+1) - t;
    yn = Y(n,:)';
    k1 = FR(n,:)';                         % slope at the start of the step (after a jump)

    m = method;
    if multistep && n - lastStart < 3
        m = 'rk4';                         % starting values (B&F Alg. 5.4 uses RK4)
    end

    switch m
        case 'euler'
            ynew = yn + h * k1;

        case 'heun'
            Ge = delayed_G(t + h - tau, tn, n, Y, FR, FL, Gb, interp);
            k2 = sdm_rhs(yn + h * k1, Ge, P);
            ynew = yn + h/2 * (k1 + k2);
            nfev = nfev + 1;

        case 'rk4'
            Gm = delayed_G(t + h/2 - tau, tn, n, Y, FR, FL, Gb, interp);
            k2 = sdm_rhs(yn + h/2 * k1, Gm, P);
            k3 = sdm_rhs(yn + h/2 * k2, Gm, P);
            Ge = delayed_G(t + h - tau, tn, n, Y, FR, FL, Gb, interp);
            k4 = sdm_rhs(yn + h * k3, Ge, P);
            ynew = yn + h/6 * (k1 + 2*k2 + 2*k3 + k4);
            nfev = nfev + 3;

        case 'ab4'
            f0 = FR(n,:)'; f1 = FR(n-1,:)'; f2 = FR(n-2,:)'; f3 = FR(n-3,:)';
            ynew = yn + h/24 * (55*f0 - 59*f1 + 37*f2 - 9*f3);

        case 'abm4'
            f0 = FR(n,:)'; f1 = FR(n-1,:)'; f2 = FR(n-2,:)'; f3 = FR(n-3,:)';
            yp = yn + h/24 * (55*f0 - 59*f1 + 37*f2 - 9*f3);          % predict
            Ge = delayed_G(t + h - tau, tn, n, Y, FR, FL, Gb, interp);
            fp = sdm_rhs(yp, Ge, P);                                  % evaluate
            ynew = yn + h/24 * (9*fp + 19*f0 - 5*f1 + f2);            % correct
            nfev = nfev + 1;

        otherwise
            error('Unknown method: %s', method);
    end

    Y(n+1,:) = ynew';
    Gd = delayed_G(tn(n+1) - tau, tn, n, Y, FR, FL, Gb, interp);
    FL(n+1,:) = sdm_rhs(ynew, Gd, P)';     % left slope (evaluate)
    nfev = nfev + 1;
    if jump(n+1) ~= 0
        Y(n+1,1) = Y(n+1,1) + jump(n+1);   % meal: Q1 jumps
        FR(n+1,:) = sdm_rhs(Y(n+1,:)', Gd, P)';
        nfev = nfev + 1;
        lastStart = n + 1;                 % multistep history restarts here
    else
        FR(n+1,:) = FL(n+1,:);
    end
end
end
