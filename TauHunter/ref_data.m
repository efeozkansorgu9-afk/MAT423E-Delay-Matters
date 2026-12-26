function [Gref, noise] = ref_data(p)
%REF_DATA  Reference glucose curve at the CGM times and a fixed noise vector.
%   The reference is RK4 + cubic Hermite + breakpoints with h = 5/64 min
%   (max difference from an independent ode45 reference ~3e-11 mM in the
%   project report). It is cached in ref_cache.mat next to this file.
here = fileparts(mfilename('fullpath'));
f = fullfile(here, 'ref_cache.mat');
if exist(f, 'file')
  S = load(f);
  if isfield(S, 'Gref') && isfield(S, 'noise') && numel(S.Gref) == numel(p.t_obs)
    Gref = S.Gref; noise = S.noise; return
  end
end
disp('Computing the reference solution once (this can take a few seconds)...');
ref  = sdm_solve(p, 'rk4', 5/64, 'hermite', true);
Gref = sol_eval(ref, p.t_obs);
noise = 0.3 * randn(size(Gref));     % CGM noise, sigma = 0.3 mM (fixed draw)
save(f, 'Gref', 'noise', '-v7');
end
