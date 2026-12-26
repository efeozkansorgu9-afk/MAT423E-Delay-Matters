function p = sdm_params()
%SDM_PARAMS  Synthetic patient for the TauHunter learning station.
%   Single-delay glucose-insulin model (Panunzi, Palumbo & De Gaetano 2007)
%   with two-compartment gut absorption, re-parametrised with the insulin
%   action x = K_xgI * I (insulin is not measured).
%
%     Q1' = -kabs Q1                    (Q1 jumps by D_j at meal j)
%     Q2' =  kabs Q1 - kabs Q2
%     G'  = -x G + xb Gb + f kabs Q2 / Vg
%     x'  = -Kxi x + Kxi xb phi(G(t - tau)) / phi(Gb)
%     phi(G) = (G/Gs)^gam / (1 + (G/Gs)^gam)
%   History: G = Gb, x = xb, Q1 = Q2 = 0 for t <= 0.
p.tau  = 19.271;   % pancreatic delay [min]
p.Kxi  = 0.101;    % decay rate of insulin action [1/min]
p.gam  = 2.464;    % steepness of the secretion response [-]
p.xb   = 0.015;    % basal insulin action [1/min]
p.kabs = 0.025;    % absorption rate [1/min]
p.Vg   = 0.152;    % glucose distribution volume [L/kg]
p.Gb   = 5;        % basal glucose [mM]
p.Gs   = 9;        % half-saturation level G* [mM]
p.f    = 0.9;      % absorbed fraction [-]
p.BW   = 80;       % body weight [kg]
p.T    = 1440;     % one day [min]
p.meal_t = [60 360 720];   % meal times [min]
p.meal_g = [60 75 75];     % carbohydrates [g]
p.meal_D = p.meal_g * 1000 / 180.16 / p.BW;   % [mmol/kg]
p.t_obs  = 0:5:p.T;        % CGM sampling every 5 min
end
