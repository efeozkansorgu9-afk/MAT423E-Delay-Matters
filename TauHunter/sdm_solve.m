function sol = sdm_solve(p, method, h, interp, bp)
%SDM_SOLVE  Method of steps for the delayed glucose-insulin model.
%   method : 'euler' | 'heun' | 'rk4' | 'ab4' | 'abm4'
%   h      : step [min], must satisfy h <= tau
%   interp : 'linear' | 'hermite'   (delayed value G(t - tau))
%   bp     : true/false, put propagated breakpoints on the grid
%            (ignored by the Adams methods, which need a uniform grid)
%   sol.t, sol.Y (4 x N), sol.F (G' at the nodes), sol.nfe (f evaluations),
%   sol.blown (true if the solution exploded).
if nargin < 5, bp = false; end
multistep = any(strcmp(method, {'ab4','abm4'}));
if multistep, bp = false; end
if h > p.tau, error('Method of steps needs h <= tau.'); end
t = make_mesh(p, h, bp);  N = numel(t);
Y = zeros(4, N);  F = zeros(1, N);  Fall = zeros(4, N);
Y(:,1) = [0; 0; p.Gb; p.xb];
isMeal = false(1, N);
for j = 1:numel(p.meal_t), isMeal(abs(t - p.meal_t(j)) < 1e-9) = true; end
mealD = zeros(1, N);
for j = 1:numel(p.meal_t), mealD(abs(t - p.meal_t(j)) < 1e-9) = p.meal_D(j); end
nfe = 0; blown = false; since_restart = 0;
for i = 1:N-1
  if isMeal(i), Y(1,i) = Y(1,i) + mealD(i); since_restart = 0; end
  hi = t(i+1) - t(i);  ti = t(i);  y = Y(:,i);
  k1 = fev(ti, y, i, t, Y, F, interp, p);  nfe = nfe + 1;  F(i) = k1(3);  Fall(:,i) = k1;
  if multistep && since_restart >= 3
    f0 = Fall(:,i); f1 = Fall(:,i-1); f2 = Fall(:,i-2); f3 = Fall(:,i-3);
    yp = y + hi/24*(55*f0 - 59*f1 + 37*f2 - 9*f3);
    if strcmp(method, 'abm4')            % PECE with Adams-Moulton (3-step)
      fp = fev(t(i+1), yp, i, t, Y, F, interp, p);  nfe = nfe + 1;
      yp = y + hi/24*(9*fp + 19*f0 - 5*f1 + f2);
    end
    Y(:,i+1) = yp;
  else
    switch method
      case 'euler'
        Y(:,i+1) = y + hi*k1;
      case 'heun'
        k2 = fev(ti+hi, y + hi*k1, i, t, Y, F, interp, p);  nfe = nfe + 1;
        Y(:,i+1) = y + hi/2*(k1 + k2);
      otherwise   % rk4, and the RK4 starter of the Adams methods
        k2 = fev(ti+hi/2, y + hi/2*k1, i, t, Y, F, interp, p);
        k3 = fev(ti+hi/2, y + hi/2*k2, i, t, Y, F, interp, p);
        k4 = fev(ti+hi, y + hi*k3, i, t, Y, F, interp, p);  nfe = nfe + 3;
        Y(:,i+1) = y + hi/6*(k1 + 2*k2 + 2*k3 + k4);
    end
  end
  since_restart = since_restart + 1;
  if ~all(isfinite(Y(:,i+1))) || abs(Y(3,i+1)) > 1e3
    blown = true; Y(:,i+2:end) = NaN; F(i+1:end) = NaN; break
  end
end
if ~blown
  kN = fev(t(N), Y(:,N), N, t, Y, F, interp, p);  F(N) = kN(3);   % slope at the last node (not counted)
end
sol.t = t; sol.Y = Y; sol.F = F; sol.nfe = nfe; sol.blown = blown;
sol.method = method; sol.h = h; sol.interp = interp; sol.bp = bp;
end

function dy = fev(tt, y, n, t, Y, F, interp, p)
% f evaluation with the delayed value read from the accepted nodes 1..n
dy = sdm_rhs(y, delayed_G(tt - p.tau, t, Y(3,:), F, n, interp, p.Gb), p);
end
