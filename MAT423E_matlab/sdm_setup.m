function S = sdm_setup(caseName)
%SDM_SETUP  "True" parameters of the synthetic patient and the meal plan.
%
%   S = sdm_setup('1day')  -> 1 day, 3 meals  (convergence / stability)
%   S = sdm_setup('3day')  -> 3 days, 9 meals (parameter estimation)
%
%   Parameter vector P (9x1), order:
%     1 tau   [min]    pancreatic delay
%     2 Kxi   [1/min]  decay rate of insulin action
%     3 gamma [-]      Hill exponent of insulin secretion
%     4 xb    [1/min]  basal insulin action
%     5 kabs  [1/min]  absorption rate (two-compartment gut)
%     6 Vg    [L/kg]   glucose distribution volume
%     7 Gb    [mM]     basal glucose
%     8 Gstar [mM]     half-saturation glucose level (fixed)
%     9 f     [-]      absorbed fraction (fixed)
%   tau, Kxi, gamma, Vg, Gstar: Panunzi et al. (2007), Table 6 means;
%   xb and kabs chosen for the synthetic patient.

if nargin < 1, caseName = '1day'; end

S.P  = [19.271; 0.101; 2.464; 0.015; 0.025; 0.152; 5.0; 9.0; 0.9];
S.BW = 80;                                   % body weight [kg]

switch caseName
    case '1day'
        S.T      = 1440;
        S.meal_t = [60 360 720];
        carbs    = [60 75 75];
    case '3day'
        S.T      = 3 * 1440;
        S.meal_t = [60 360 720, 1500 1800 2160, 2940 3240 3600];
        carbs    = [60 75 75 45 90 60 70 55 85];
    otherwise
        error('Unknown case: %s', caseName);
end

S.carbs  = carbs;                            % grams of carbohydrate
S.meal_D = carbs * 1000 / 180 / S.BW;        % g -> mmol/kg
S.t_obs  = 0:5:S.T;                          % one sample every 5 min (CGM-like)
end
