function fig = tau_hunter()
%TAU_HUNTER  Game for the learning station "Delay Matters".
%   Four levels on a synthetic patient whose pancreas answers a rise in
%   blood glucose with a delay tau (delayed glucose-insulin model, DDE):
%
%     Module 1  Level 1  Hit the curve   - solve the DDE within a budget
%               Level 2  Order detective - measure the observed order
%     Module 2  Level 3  Don't blow up   - predict the largest stable step
%               Level 4  Tau hunt        - estimate tau from CGM data
%
%   Run:  >> tau_hunter
%   Works in MATLAB (R2016b or later) and GNU Octave (7 or later).
%   Author: Efe Ozkan Sorgu, MAT423E Numerical Solutions of ODEs, ITU.

S.p = sdm_params();
[S.Gref, S.noise] = ref_data(S.p);
S.stars = zeros(1, 4);          % best score per level (0..3)
S.l3_ok = {};                   % stability intervals estimated correctly (Level 3)
S.l2_ok = {};                   % set-ups whose order p was computed correctly (Level 2)
S.l2_four = false;              % correct p for the set-up with order 4 at every halving
S.patient = [];                 % hidden patient of Level 4 (drawn on first visit)
S.lvl = 1;

fig = figure('Name', 'TauHunter - Delay Matters (MAT423E learning station)', ...
  'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', ...
  'Units', 'pixels', 'Position', [60 60 1240 740], 'Color', [0.97 0.97 0.97]);

S.h.title = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
  'Position', [0.01 0.945 0.45 0.045], 'FontSize', 15, 'FontWeight', 'bold', ...
  'HorizontalAlignment', 'left', 'BackgroundColor', [0.97 0.97 0.97], ...
  'String', 'TauHunter: does the solver change the delay we find?');
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
  'Position', [0.46 0.948 0.05 0.035], 'String', 'Level:', 'FontSize', 11, ...
  'HorizontalAlignment', 'right', 'BackgroundColor', [0.97 0.97 0.97]);
S.h.level = uicontrol(fig, 'Style', 'popupmenu', 'Units', 'normalized', ...
  'Position', [0.515 0.95 0.19 0.035], 'FontSize', 11, 'String', ...
  {'1  Hit the curve (Module 1)', '2  Order detective (Module 1)', ...
   '3  Don''t blow up (Module 2)', '4  Tau hunt (Module 2)', '5  Summary'}, ...
  'Callback', @(src, ev) cb_level(fig));
S.h.next = uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
  'Position', [0.715 0.947 0.115 0.04], 'FontSize', 11, 'FontWeight', 'bold', ...
  'String', 'Next level →', 'Callback', @(src, ev) cb_next(fig));
S.h.score = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
  'Position', [0.835 0.948 0.16 0.035], 'FontSize', 11, 'FontWeight', 'bold', ...
  'BackgroundColor', [0.97 0.97 0.97], 'String', 'Stars: 0 / 12');

S.h.panel = uipanel(fig, 'Units', 'normalized', 'Position', [0.01 0.01 0.33 0.93], ...
  'BackgroundColor', [1 1 1], 'Title', 'Mission', 'FontSize', 11);
S.h.ax1 = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.40 0.56 0.58 0.36]);
S.h.ax2 = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.40 0.08 0.58 0.36]);
guidata(fig, S);
build_level(fig, 1);
end

% ======================================================================
%  Level construction
% ======================================================================
function build_level(fig, lvl)
S = guidata(fig);
S.lvl = lvl;
delete(get(S.h.panel, 'Children'));
cla(S.h.ax1, 'reset'); cla(S.h.ax2, 'reset');
P = S.h.panel;
switch lvl
  case 1
    mission = {'After a meal the pancreas releases insulin with a delay', ...
      '$\tau = 19.27$ min: the insulin action $x''(t)$ depends on $G(t-\tau)$,', ...
      'so the model is a delay differential equation.', ...
      'Solve one day (3 meals) with the method of steps.', ' ', ...
      '\textbf{Goal:} $\max_i |G_h(t_i) - G(t_i)| \le 10^{-3}$ mM', ...
      'with at most 1200 $f$-evaluations', ...
      '(about one CGM day with RK4 at $h = 5$ min).'};
    S.h.mission = mission_box(P, mission);
    S.h.method = labelled_popup(P, 0.52, 'Method', {'Euler', 'Heun (modified Euler)', 'RK4'});
    S.h.hstep  = labelled_popup(P, 0.45, 'Step h [min]', {'5', '2.5', '1.25', '0.625'});
    S.h.interp = labelled_popup(P, 0.38, 'Delayed value G(t − τ)', {'linear interpolation', 'cubic Hermite'});
    S.h.bp = uicontrol(P, 'Style', 'checkbox', 'Units', 'normalized', ...
      'Position', [0.05 0.32 0.9 0.045], 'BackgroundColor', [1 1 1], 'FontSize', 10, ...
      'String', 'Put breakpoints tⱼ + kτ on the grid');
    run_button(P, 'Solve one day', @(s, e) cb_l1_run(fig));
  case 2
    mission = {'Observed order: halve $h$ and watch the error.', ...
      'If $E(h) \approx C\,h^{p}$, then $p = \log_2\!\left(E(h)/E(h/2)\right)$.', ' ', ...
      '\textbf{Task A:} pick a set-up, run the four steps, then type $p$', ...
      'for the last pair ($h = 1.25 \to 0.625$).', ' ', ...
      '\textbf{Task B:} find the set-up in which RK4 is', ...
      'of order 4 at \textit{every} halving.', ' ', ...
      '\textbf{Stars:} (1) correct $p$ for one set-up; (2) for two', ...
      'different set-ups; (3) also for the order-4 set-up of Task B.'};
    S.h.mission = mission_box(P, mission);
    S.h.method = labelled_popup(P, 0.52, 'Method', {'Euler', 'Heun (modified Euler)', 'RK4'});
    S.h.interp = labelled_popup(P, 0.45, 'Delayed value G(t − τ)', {'linear interpolation', 'cubic Hermite'});
    S.h.bp = uicontrol(P, 'Style', 'checkbox', 'Units', 'normalized', ...
      'Position', [0.05 0.39 0.9 0.045], 'BackgroundColor', [1 1 1], 'FontSize', 10, ...
      'String', 'Put breakpoints tⱼ + kτ on the grid');
    uicontrol(P, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.05 0.33 0.9 0.05], ...
      'FontSize', 11, 'String', 'Run h = 5, 2.5, 1.25, 0.625', 'Callback', @(s, e) cb_l2_run(fig));
    uicontrol(P, 'Style', 'text', 'Units', 'normalized', 'Position', [0.05 0.265 0.55 0.045], ...
      'BackgroundColor', [1 1 1], 'FontSize', 10, 'HorizontalAlignment', 'left', ...
      'String', 'Your p (1.25 → 0.625):');
    S.h.pin = uicontrol(P, 'Style', 'edit', 'Units', 'normalized', 'Position', [0.60 0.27 0.15 0.045], ...
      'FontSize', 11, 'String', '', 'Enable', 'off');
    S.h.check = uicontrol(P, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.77 0.27 0.18 0.045], ...
      'FontSize', 10, 'String', 'Check', 'Enable', 'off', 'Callback', @(s, e) cb_l2_check(fig));
    S.l2 = struct('E', [], 'cfg', '', 'p_ok', false, 'four_ok', false);
  case 3
    mission = {'Linearise at the basal state (delay ignored).', ...
      'Jacobian eigenvalues [1/min]:', ...
      '$\lambda = -0.101,\ -0.025,\ -0.025,\ -0.015$', ' ', ...
      'Real stability intervals $(z^*, 0)$ of $y'' = \lambda y$:', ...
      'Euler, Heun $(-2,\,0)$; \ RK4 $(-2.785,\,0)$;', ...
      'AB4 $(-0.300,\,0)$; \ ABM4 (PECE) $(-1.285,\,0)$.', ' ', ...
      '\textbf{Task:} estimate $h_{\max} \approx |z^*| \,/\, |\lambda|_{\max}$ for the', ...
      'chosen method, then test it. This is an estimate', ...
      'for the full DDE, not an exact bound.', ...
      'CGM gives data every 5 min: is $h = 5$ safe?', ' ', ...
      '\textbf{Stars:} (1) one interval right; (2) two, including an', ...
      'Adams method; (3) all four intervals right.'};
    S.h.mission = mission_box(P, mission, 0.455);
    S.h.method = labelled_popup(P, 0.40, 'Method', {'Euler', 'Heun (modified Euler)', 'RK4', 'AB4 (Adams-Bashforth)', 'ABM4 (Adams PECE)'});
    uicontrol(P, 'Style', 'text', 'Units', 'normalized', 'Position', [0.05 0.335 0.55 0.045], ...
      'BackgroundColor', [1 1 1], 'FontSize', 10, 'HorizontalAlignment', 'left', ...
      'String', 'Your estimated hₘₐₓ [min]:');
    S.h.hpred = uicontrol(P, 'Style', 'edit', 'Units', 'normalized', 'Position', [0.62 0.34 0.33 0.045], ...
      'FontSize', 11, 'String', '');
    S.h.hstep = labelled_popup(P, 0.28, 'Test step h [min]', {'1.25', '2.5', '5', '10', '15'});
    set(S.h.hstep, 'Value', 3);
    run_button(P, 'Predict and run', @(s, e) cb_l3_run(fig), 0.21);
  case 4
    mission = {'A new patient: one day of CGM data (dots, every 5 min).', ...
      'The delay $\tau$ is hidden, somewhere between 12 and 28 min.', ...
      'Pick a solver, move the $\tau$ slider until the model fits,', ...
      'then lock in. Every slider move costs one solve of the DDE.', ' ', ...
      '\textbf{Stars:} (1) your $\tau$ is at your solver''s minimum;', ...
      '(2) that minimum is within 0.5 min of an accurate', ...
      'solver''s; (3) and it costs $\le 1200$ $f$-evaluations per solve.'};
    S.h.mission = mission_box(P, mission, 0.665);
    S.h.method = labelled_popup(P, 0.60, 'Method', {'Euler', 'Heun (modified Euler)', 'RK4', 'AB4 (Adams-Bashforth)', 'ABM4 (Adams PECE)'});
    S.h.hstep  = labelled_popup(P, 0.54, 'Step h [min]', {'5', '2.5', '1.25'});
    S.h.interp = labelled_popup(P, 0.48, 'Delayed value G(t − τ)', {'linear interpolation', 'cubic Hermite'});
    S.h.bp = uicontrol(P, 'Style', 'checkbox', 'Units', 'normalized', ...
      'Position', [0.05 0.425 0.9 0.04], 'BackgroundColor', [1 1 1], 'FontSize', 10, ...
      'String', 'Breakpoints tⱼ + kτ on the grid (one-step methods)');
    S.h.noise = uicontrol(P, 'Style', 'checkbox', 'Units', 'normalized', ...
      'Position', [0.05 0.385 0.9 0.04], 'BackgroundColor', [1 1 1], 'FontSize', 10, ...
      'String', 'Noisy sensor (σ = 0.3 mM)');
    S.h.taulab = uicontrol(P, 'Style', 'text', 'Units', 'normalized', 'Position', [0.05 0.335 0.9 0.04], ...
      'BackgroundColor', [1 1 1], 'FontSize', 10, 'HorizontalAlignment', 'left', 'String', 'τ = 15.00 min');
    S.h.slider = uicontrol(P, 'Style', 'slider', 'Units', 'normalized', 'Position', [0.05 0.295 0.9 0.04], ...
      'Min', 6, 'Max', 34, 'Value', 15, 'SliderStep', [0.25/28 2/28]);
    % every change of the set-up redraws the model curve
    for hh = [S.h.method, S.h.hstep, S.h.interp, S.h.bp, S.h.noise, S.h.slider]
      set(hh, 'Callback', @(s, e) cb_l4_slide(fig));
    end
    uicontrol(P, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.05 0.215 0.6 0.06], ...
      'FontSize', 12, 'FontWeight', 'bold', 'String', 'Lock in τ and reveal', 'Callback', @(s, e) cb_l4_lock(fig));
    uicontrol(P, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.67 0.215 0.28 0.06], ...
      'FontSize', 11, 'String', 'New patient', 'Callback', @(s, e) cb_l4_newpatient(fig));
    if isempty(S.patient), S.patient = new_patient(S.p); end
    S.l4 = struct('nsolve', 0, 'profile_key', '');
  case 5
    lines = {'\textbf{Station summary}', ' '};
    names = {'Hit the curve', 'Order detective', 'Don''t blow up', 'Tau hunt'};
    for k = 1:4
      lines{end+1} = sprintf('Level %d \\ %s: \\ %s', k, names{k}, star_tex(S.stars(k))); %#ok<AGROW>
    end
    lines{end+1} = ' ';
    lines{end+1} = sprintf('\\textbf{Total:} %d / 12 stars', sum(S.stars));
    if all(S.stars >= 2)
      lines{end+1} = '\textbf{Game completed.}';
      lines{end+1} = 'Do the quiz to finish the station.';
    else
      lines{end+1} = 'To finish the game: at least 2 stars in every level.';
      lines{end+1} = 'Then do the quiz to finish the station.';
    end
    S.h.mission = mission_box(P, lines, 0.45);
    uicontrol(P, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.05 0.36 0.9 0.06], ...
      'FontSize', 12, 'FontWeight', 'bold', 'String', 'Play again (reset stars)', 'Callback', @(s, e) cb_reset(fig));
    ax = S.h.ax1;
    bar(ax, 1:4, S.stars, 0.5, 'FaceColor', [0.95 0.70 0.15]); hold(ax, 'on');
    plot(ax, [0.5 4.5], [2 2], 'k--'); hold(ax, 'off');
    set(ax, 'XTick', 1:4, 'XTickLabel', names, 'YTick', 0:3); ylim(ax, [0 3.2]); xlim(ax, [0.5 4.5]); grid(ax, 'on');
    ylabel(ax, 'stars'); title(ax, 'Stars per level (dashed: 2 stars needed in each level)');
    ax = S.h.ax2; axis(ax, 'off'); set(ax, 'XLim', [0 1], 'YLim', [0 1]);
    latex_lines(ax, {'\textbf{What each level showed}', ' ', ...
      '\textbf{Level 1:} the delayed value must be as accurate as', ...
      '\quad the method; RK4 needs cubic Hermite interpolation.', ...
      '\textbf{Level 2:} meals create breakpoints $t_j + k\tau$;', ...
      '\quad RK4 is of order 4 only with them on the grid.', ...
      '\textbf{Level 3:} AB4 is the cheapest per step, but at $h = 5$ min', ...
      '\quad it is outside its stability interval.', ...
      '\textbf{Level 4:} with a poor solver the estimated $\tau$ moves', ...
      '\quad by minutes, even with perfect data.'}, 13, 0.0);
end
S.h.result = uicontrol(P, 'Style', 'edit', 'Max', 2, 'Min', 0, 'Enable', 'inactive', ...
  'Units', 'normalized', 'Position', [0.03 0.01 0.94 0.19], ...
  'BackgroundColor', [0.95 0.97 1], 'FontSize', 10, 'HorizontalAlignment', 'left', ...
  'String', '');
if lvl == 5, set(S.h.result, 'Visible', 'off'); end
labels = {'Next level →', 'Next level →', 'Next level →', 'Finish →', 'Done'};
set(S.h.next, 'String', labels{lvl}, 'Enable', ternary(lvl < 5, 'on', 'off'));
set(S.h.level, 'Value', lvl);
guidata(fig, S);
if lvl == 4, cb_l4_slide(fig); end
end

function h = mission_box(P, lines, ybot)
%MISSION_BOX  Mission card typeset with the LaTeX interpreter.
if nargin < 3, ybot = 0.585; end
h = axes('Parent', P, 'Units', 'normalized', 'Position', [0.03 ybot 0.94 0.985 - ybot], ...
  'Color', [1 0.98 0.92], 'XTick', [], 'YTick', [], 'Box', 'on', ...
  'XColor', [0.80 0.75 0.60], 'YColor', [0.80 0.75 0.60], 'XLim', [0 1], 'YLim', [0 1]);
latex_lines(h, lines, 13, 0.03);
end

function latex_lines(ax, lines, fs, x0)
% one text object per line (works the same in MATLAB and GNU Octave)
pos = getpixelposition(ax);  dy = 1.45 * fs / pos(4);  y = 1 - 0.6 * dy;
for k = 1:numel(lines)
  if isempty(strtrim(lines{k})), y = y - 0.6 * dy; continue; end
  text(x0, y, lines{k}, 'Parent', ax, 'Units', 'normalized', 'Interpreter', 'latex', ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', 'FontSize', fs);
  y = y - dy;
end
end

function h = labelled_popup(P, y, label, items)
uicontrol(P, 'Style', 'text', 'Units', 'normalized', 'Position', [0.05 y 0.42 0.045], ...
  'BackgroundColor', [1 1 1], 'FontSize', 10, 'HorizontalAlignment', 'left', 'String', label);
h = uicontrol(P, 'Style', 'popupmenu', 'Units', 'normalized', 'Position', [0.48 y+0.005 0.47 0.045], ...
  'FontSize', 10, 'String', items);
end

function run_button(P, label, cb, y)
if nargin < 4, y = 0.24; end
uicontrol(P, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.05 y 0.9 0.06], ...
  'FontSize', 12, 'FontWeight', 'bold', 'String', label, 'Callback', cb);
end

% ======================================================================
%  Callbacks
% ======================================================================
function cb_level(fig)
S = guidata(fig);
build_level(fig, get(S.h.level, 'Value'));
end

function cb_next(fig)
S = guidata(fig);
if S.lvl < 5, build_level(fig, S.lvl + 1); end
end

function cb_reset(fig)
S = guidata(fig);
S.stars = zeros(1, 4); S.l3_ok = {}; S.l2_ok = {}; S.l2_four = false; S.patient = [];
S = add_stars(S, 1, 0); guidata(fig, S);
build_level(fig, 1);
end

function [method, mname] = read_method(S)
keys  = {'euler', 'heun', 'rk4', 'ab4', 'abm4'};
names = {'Euler', 'Heun', 'RK4', 'AB4', 'ABM4'};
k = get(S.h.method, 'Value');
method = keys{k}; mname = names{k};
end

function interp = read_interp(S)
if get(S.h.interp, 'Value') == 1, interp = 'linear'; else, interp = 'hermite'; end
end

function h = read_h(S)
items = get(S.h.hstep, 'String');
h = str2double(items{get(S.h.hstep, 'Value')});
end

function busy(fig, on)
if on, set(fig, 'Pointer', 'watch'); else, set(fig, 'Pointer', 'arrow'); end
drawnow;
end

% ---------------------------------------------------------------- Level 1
function cb_l1_run(fig)
S = guidata(fig); busy(fig, true);
[method, mname] = read_method(S); h = read_h(S); interp = read_interp(S);
bp = logical(get(S.h.bp, 'Value'));
sol = sdm_solve(S.p, method, h, interp, bp);
G = sol_eval(sol, S.p.t_obs); err = abs(G - S.Gref); E = max(err);
to_mgdl = 18.016;
ax = S.h.ax1; cla(ax);
plot(ax, S.p.t_obs/60, S.Gref*to_mgdl, 'k-', 'LineWidth', 2); hold(ax, 'on');
plot(ax, S.p.t_obs/60, G*to_mgdl, '--', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.5);
plot(ax, S.p.meal_t/60, 90*ones(size(S.p.meal_t)), 'v', 'MarkerSize', 9, ...
  'MarkerFaceColor', [0.2 0.6 0.2], 'Color', [0.2 0.6 0.2]);
hold(ax, 'off'); grid(ax, 'on'); xlim(ax, [0 24]);
xlabel(ax, 'time [h]'); ylabel(ax, 'glucose [mg/dL]');
legend(ax, {'reference', sprintf('%s, h = %g', mname, h), 'meals'}, 'Location', 'northeast');
title(ax, 'One day of the synthetic patient');
ax = S.h.ax2; cla(ax);
semilogy(ax, S.p.t_obs/60, max(err, 1e-14), '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.2);
hold(ax, 'on'); semilogy(ax, [0 24], [1e-3 1e-3], 'k:', 'LineWidth', 1.2);
bpt = sort([S.p.meal_t + S.p.tau, S.p.meal_t + 2*S.p.tau]) / 60;
for k = 1:numel(bpt), semilogy(ax, [bpt(k) bpt(k)], [1e-12 1e2], '-', 'Color', [0.7 0.7 0.9]); end
hold(ax, 'off'); grid(ax, 'on'); xlim(ax, [0 24]); ylim(ax, [1e-10 10]);
xlabel(ax, 'time [h]'); ylabel(ax, '|error| [mM]');
title(ax, 'Error in time (dotted: goal 10^{-3}; blue lines: breakpoints t_j + \tau, t_j + 2\tau)');
st = 0;
if E <= 1e-2, st = 1; end
if E <= 1e-3, st = 2; end
if E <= 1e-3 && sol.nfe <= 1200, st = 3; end
msg = sprintf(['%s, h = %g, %s, breakpoints %s\nmax error = %.2e mM,  f-evaluations = %d / 1200\n', ...
  'Score: %s\n%s'], mname, h, interp, onoff(bp), E, sol.nfe, starstr(st), l1_hint(method, interp, E, sol.nfe));
S = add_stars(S, 1, st); set(S.h.result, 'String', msg); guidata(fig, S); busy(fig, false);
end

function s = l1_hint(method, interp, E, nfe)
if E <= 1e-3 && nfe <= 1200
  s = 'Mission complete: with a 4th-order delayed value, RK4 meets the goal at the CGM step.';
elseif strcmp(method, 'rk4') && strcmp(interp, 'linear')
  s = 'Hint: RK4 is 4th order, but the delayed value from a straight line is only O(h²) accurate.';
elseif nfe > 1200
  s = 'Over budget: a smaller step is expensive. Can a better method do it at h = 5?';
else
  s = 'Hint: compare the error of each method at the same number of f-evaluations.';
end
end

% ---------------------------------------------------------------- Level 2
function cb_l2_run(fig)
S = guidata(fig); busy(fig, true);
[method, mname] = read_method(S); interp = read_interp(S); bp = logical(get(S.h.bp, 'Value'));
hs = [5 2.5 1.25 0.625]; E = zeros(size(hs));
for k = 1:4
  sol = sdm_solve(S.p, method, hs(k), interp, bp);
  E(k) = max(abs(sol_eval(sol, S.p.t_obs) - S.Gref));
end
S.l2.E = E; S.l2.cfg = sprintf('%s + %s, breakpoints %s', mname, interp, onoff(bp));
S.l2.method = method; S.l2.interp = interp; S.l2.bp = bp; S.l2.p_ok = false;
lines = {S.l2.cfg, '   h        max error [mM]'};
for k = 1:4, lines{end+1} = sprintf('  %6.3f     %.3e', hs(k), E(k)); end %#ok<AGROW>
lines{end+1} = 'Type p for the last pair and press Check.';
set(S.h.result, 'String', lines);
set(S.h.pin, 'Enable', 'on', 'String', ''); set(S.h.check, 'Enable', 'on');
cla(S.h.ax1); cla(S.h.ax2);
title(S.h.ax1, 'Compute the order first, then the log-log plot appears');
guidata(fig, S); busy(fig, false);
end

function cb_l2_check(fig)
S = guidata(fig);
if isempty(S.l2.E), return; end
hs = [5 2.5 1.25 0.625]; E = S.l2.E;
pairs = log2(E(1:3) ./ E(2:4));
p_user = str2double(get(S.h.pin, 'String'));
ok = isfinite(p_user) && abs(p_user - pairs(3)) <= 0.15;
four = strcmp(S.l2.method, 'rk4') && all(abs(pairs - 4) <= 0.2);
key = sprintf('%s|%s|%d', S.l2.method, S.l2.interp, S.l2.bp);
if ok && ~any(strcmp(S.l2_ok, key)), S.l2_ok{end+1} = key; end
if ok && four, S.l2_four = true; end
S.l2.p_ok = S.l2.p_ok || ok;
ax = S.h.ax1; cla(ax);
loglog(ax, hs, E, 'o-', 'LineWidth', 1.8, 'MarkerSize', 8, 'Color', [0.85 0.33 0.10]); hold(ax, 'on');
for q = [1 2 4]
  loglog(ax, hs, E(1)*(hs/hs(1)).^q, ':', 'Color', [0.5 0.5 0.5]);
  text(hs(end), E(1)*(hs(end)/hs(1))^q, sprintf('  slope %d', q), 'Parent', ax, 'Color', [0.4 0.4 0.4]);
end
hold(ax, 'off'); grid(ax, 'on'); set(ax, 'XDir', 'reverse');
xlabel(ax, 'step h [min]'); ylabel(ax, 'max error [mM]'); title(ax, S.l2.cfg);
ax = S.h.ax2; cla(ax);
bar(ax, 1:3, pairs, 0.5, 'FaceColor', [0.30 0.45 0.70]); hold(ax, 'on');
plot(ax, [0.5 3.5], [4 4], 'k--'); hold(ax, 'off');
set(ax, 'XTick', 1:3, 'XTickLabel', {'5 -> 2.5', '2.5 -> 1.25', '1.25 -> 0.625'});
ylim(ax, [0 6]); grid(ax, 'on'); ylabel(ax, 'observed order p');
title(ax, 'Order at each halving (dashed: 4, the order of RK4)');
n_ok = numel(S.l2_ok);
st = 0;
if n_ok >= 1, st = 1; end
if n_ok >= 2, st = 2; end
if n_ok >= 2 && S.l2_four, st = 3; end
if ok, a = 'correct'; else, a = sprintf('not quite: log2(%.3e / %.3e) = %.2f', E(3), E(4), pairs(3)); end
if four
  tip = 'RK4 is 4th order again: Hermite gives O(h⁴) delayed values and the breakpoints sit on the grid.';
elseif strcmp(S.l2.method, 'rk4') && strcmp(S.l2.interp, 'hermite')
  tip = 'Hermite helps, but the order jumps around: the jump at a meal travels to tⱼ + τ.';
elseif strcmp(S.l2.method, 'rk4')
  tip = 'Linear interpolation of G(t − τ) caps every method at order 2.';
else
  tip = 'Try RK4 next. What limits it?';
end
msg = {S.l2.cfg, sprintf('pairs: %.2f  %.2f  %.2f', pairs), ['Your p: ', a], ...
  sprintf('Set-ups with a correct p: %d.  Score: %s', n_ok, starstr(st)), tip};
S = add_stars(S, 2, st); set(S.h.result, 'String', msg); guidata(fig, S);
end

% ---------------------------------------------------------------- Level 3
function cb_l3_run(fig)
S = guidata(fig);
[method, mname] = read_method(S); h = read_h(S);
ends = struct('euler', 2, 'heun', 2, 'rk4', 2.785, 'ab4', 0.300, 'abm4', 1.285);
hmax = ends.(method) / S.p.Kxi;
hp = str2double(get(S.h.hpred, 'String'));
if ~isfinite(hp)
  set(S.h.result, 'String', 'Type your estimate of hₘₐₓ first (a number in minutes).'); return
end
busy(fig, true);
sol = sdm_solve(S.p, method, h, 'hermite', false);
G = sol_eval(sol, S.p.t_obs); E = max(abs(G - S.Gref));
ax = S.h.ax1; cla(ax);
plot(ax, S.p.t_obs/60, S.Gref*18.016, 'k-', 'LineWidth', 2); hold(ax, 'on');
Gp = G*18.016; Gp(abs(Gp) > 600) = NaN;
plot(ax, S.p.t_obs/60, Gp, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.5);
hold(ax, 'off'); grid(ax, 'on'); xlim(ax, [0 24]); ylim(ax, [0 400]);
xlabel(ax, 'time [h]'); ylabel(ax, 'glucose [mg/dL]');
if sol.blown, ttl = sprintf('%s, h = %g: the solution EXPLODED', mname, h);
else, ttl = sprintf('%s, h = %g: bounded, max error %.2e mM', mname, h, E); end
title(ax, ttl);
ax = S.h.ax2; cla(ax);
names = {'Euler', 'Heun', 'RK4', 'AB4', 'ABM4'};
hm = [2 2 2.785 0.300 1.285] / S.p.Kxi;
barh(ax, 1:5, hm, 0.5, 'FaceColor', [0.75 0.80 0.90]); hold(ax, 'on');
plot(ax, [5 5], [0.4 5.6], 'r--', 'LineWidth', 1.5);
plot(ax, [S.p.tau S.p.tau], [0.4 5.6], 'k:', 'LineWidth', 1.5);
plot(ax, h, find(strcmp(names, mname)), 'kp', 'MarkerSize', 14, 'MarkerFaceColor', [1 0.8 0]);
hold(ax, 'off'); set(ax, 'YTick', 1:5, 'YTickLabel', names); xlim(ax, [0 30]); grid(ax, 'on');
xlabel(ax, 'step h [min]');
title(ax, 'Estimated h_{max} from the linear test (red: CGM step 5 min, dotted: h \leq \tau, star: your run)');
good = abs(hp - hmax) <= 0.05*hmax;
group = method; if strcmp(method, 'heun'), group = 'euler'; end   % same interval
if good && ~any(strcmp(S.l3_ok, group)), S.l3_ok{end+1} = group; end
n_ok = numel(S.l3_ok);  adams = any(strcmp(S.l3_ok, 'ab4')) || any(strcmp(S.l3_ok, 'abm4'));
st = 0;
if n_ok >= 1, st = 1; end
if n_ok >= 2 && adams, st = 2; end
if n_ok >= 4, st = 3; end
if good, a = 'correct'; else, a = sprintf('not quite: %.3f / %.3f = %.2f min', ends.(method), S.p.Kxi, hmax); end
pred_stable = h < hmax;
if pred_stable == ~sol.blown, agree = 'The linear theory predicted this run correctly.';
else, agree = 'Theory and run disagree here: the test equation ignores the delay and the nonlinearity.'; end
msg = {sprintf('%s: estimated hₘₐₓ = %.2f min (yours: %g, %s)', mname, hmax, hp, a), ...
  agree, sprintf('Intervals estimated correctly: %d of 4.  Score: %s', n_ok, starstr(st))};
if strcmp(method, 'ab4') && h >= 5
  msg{end+1} = 'AB4 is the cheapest per step, but at the CGM step it is outside its stability interval.';
end
S = add_stars(S, 3, st); set(S.h.result, 'String', msg); guidata(fig, S); busy(fig, false);
end

% ---------------------------------------------------------------- Level 4
function P4 = new_patient(p)
%NEW_PATIENT  Hidden patient: a random delay in [12, 28] min and its CGM day,
%   computed with RK4 + Hermite + breakpoints at h = 0.625 min (error ~1e-7 mM).
try, rng('shuffle'); catch, end
P4.tau = round((12 + 16*rand) * 100) / 100;
q = p; q.tau = P4.tau;
P4.G = sol_eval(sdm_solve(q, 'rk4', 0.625, 'hermite', true), p.t_obs);
P4.tau_ref_noisy = [];
end

function cb_l4_newpatient(fig)
S = guidata(fig); busy(fig, true);
S.patient = new_patient(S.p); S.l4.nsolve = 0; S.l4.profile_key = '';
cla(S.h.ax2, 'reset'); guidata(fig, S); busy(fig, false);
cb_l4_slide(fig);
end

function data = l4_data(S)
data = S.patient.G;
if get(S.h.noise, 'Value'), data = data + S.noise; end
end

function [method, mname, h, interp, bp] = l4_setup(S)
[method, mname] = read_method(S); h = read_h(S); interp = read_interp(S);
bp = logical(get(S.h.bp, 'Value'));
end

function key = l4_key(S)
[method, ~, h, interp, bp] = l4_setup(S);
key = sprintf('%s|%g|%s|%d|%d', method, h, interp, bp, get(S.h.noise, 'Value'));
end

function cb_l4_slide(fig)
S = guidata(fig); busy(fig, true);
tau = round(get(S.h.slider, 'Value') * 4) / 4; set(S.h.slider, 'Value', tau);
set(S.h.taulab, 'String', sprintf('τ = %.2f min', tau));
[method, mname, h, interp, bp] = l4_setup(S);
data = l4_data(S);
if ~strcmp(S.l4.profile_key, l4_key(S))      % profile drawn for another set-up
  cla(S.h.ax2, 'reset'); S.l4.profile_key = '';
end
[J, sol] = tau_cost(tau, S.p, data, method, h, interp, bp);
S.l4.nsolve = S.l4.nsolve + 1;
ax = S.h.ax1; cla(ax);
plot(ax, S.p.t_obs/60, data*18.016, '.', 'Color', [0.3 0.3 0.3], 'MarkerSize', 8); hold(ax, 'on');
G = sol_eval(sol, S.p.t_obs)*18.016; G(abs(G) > 600) = NaN;
plot(ax, S.p.t_obs/60, G, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.8);
hold(ax, 'off'); grid(ax, 'on'); xlim(ax, [0 24]); ylim(ax, [60 300]);
xlabel(ax, 'time [h]'); ylabel(ax, 'glucose [mg/dL]');
legend(ax, {'CGM data', sprintf('model with \\tau = %.2f', tau)}, 'Location', 'northeast');
if sol.blown
  title(ax, sprintf('%s, h = %g: the solution EXPLODED', mname, h));
  set(S.h.result, 'String', {sprintf('%s at h = %g is unstable here (see Level 3).', mname, h), ...
    'No τ can be estimated with it. Choose another method or a smaller h.'});
else
  title(ax, sprintf('%s, h = %g:  cost J = %.4g mM^2', mname, h, J));
  set(S.h.result, 'String', {sprintf('τ = %.2f min,  J = %.4g mM²', tau, J), ...
    sprintf('f-evaluations per solve: %d.  Solves so far: %d', sol.nfe, S.l4.nsolve), ...
    'Move the τ slider to lower J, then lock in.'});
end
guidata(fig, S); busy(fig, false);
end

function cb_l4_lock(fig)
S = guidata(fig);
[method, mname, h, interp, bp] = l4_setup(S);
data = l4_data(S);
tau_user = get(S.h.slider, 'Value');
[~, sol] = tau_cost(tau_user, S.p, data, method, h, interp, bp);
if sol.blown
  set(S.h.result, 'String', {sprintf('%s at h = %g explodes, so there is nothing to fit.', mname, h), ...
    'No stars. Choose a stable method or a smaller h (Level 3).'});
  return
end
set(S.h.result, 'String', 'Scanning τ = 6 … 34 with your solver...'); busy(fig, true);
[tau_hat, taus, J] = tau_profile(S.p, data, method, h, interp, bp, 6:0.5:34);
if ~isfinite(tau_hat)
  set(S.h.result, 'String', 'The solver exploded for every τ: no estimate. Choose a stable set-up.');
  busy(fig, false); return
end
if get(S.h.noise, 'Value')
  if isempty(S.patient.tau_ref_noisy)      % accurate solver on the same noisy data
    S.patient.tau_ref_noisy = tau_profile(S.p, data, 'rk4', 2.5, 'hermite', true, 6:0.5:34);
  end
  tau_ref = S.patient.tau_ref_noisy;
else
  tau_ref = S.patient.tau;
end
ax = S.h.ax2; cla(ax);
ok = J < 1e6;
semilogy(ax, taus(ok), J(ok), '-', 'Color', [0.30 0.45 0.70], 'LineWidth', 1.8); hold(ax, 'on');
yl = [min(J(ok))/3, max(J(ok))*3];
semilogy(ax, [S.patient.tau S.patient.tau], yl, 'k-', 'LineWidth', 1.5);
semilogy(ax, [tau_hat tau_hat], yl, '--', 'Color', [0.30 0.45 0.70], 'LineWidth', 1.5);
semilogy(ax, [tau_user tau_user], yl, ':', 'Color', [0.85 0.33 0.10], 'LineWidth', 2);
hold(ax, 'off'); grid(ax, 'on'); ylim(ax, yl); xlim(ax, [6 34]);
xlabel(ax, '\tau [min]'); ylabel(ax, 'cost J(\tau) [mM^2]');
legend(ax, {'J(\tau) with your solver', 'true \tau', 'your solver''s best \tau', 'your \tau'}, 'Location', 'northeast');
title(ax, sprintf('Profile of the cost for %s, h = %g', mname, h));
S.l4.profile_key = l4_key(S);
st = 0;
if abs(tau_user - tau_hat) <= 0.5, st = 1; end
if st == 1 && abs(tau_hat - tau_ref) <= 0.5, st = 2; end
if st == 2 && sol.nfe <= 1200, st = 3; end
if abs(tau_hat - tau_ref) > 0.5
  tip = sprintf(['Your solver''s best τ is %.2f min, %+.2f min away from what an accurate solver ', ...
    'finds (%.2f). A perfect search cannot fix this: the bias comes from the solver, not the data.'], ...
    tau_hat, tau_hat - tau_ref, tau_ref);
else
  tip = sprintf('Your solver is accurate enough: its best τ (%.2f) is within 0.5 min of an accurate solver''s (%.2f).', tau_hat, tau_ref);
end
if get(S.h.noise, 'Value')
  tip = sprintf('%s Noise alone moves the estimate away from the true %.2f.', tip, S.patient.tau);
end
msg = {sprintf('Your τ = %.2f, solver''s best = %.2f, true τ = %.2f min', tau_user, tau_hat, S.patient.tau), ...
  sprintf('f-evaluations per solve: %d.  Score: %s', sol.nfe, starstr(st)), tip};
S = add_stars(S, 4, st); set(S.h.result, 'String', msg); guidata(fig, S); busy(fig, false);
end

% ======================================================================
%  Scoring helpers
% ======================================================================
function S = add_stars(S, lvl, st)
S.stars(lvl) = max(S.stars(lvl), st);
set(S.h.score, 'String', sprintf('Stars: %d / 12   [%s]', sum(S.stars), ...
  sprintf('%d', S.stars)));
end

function s = starstr(n)
s = [repmat('*', 1, n), repmat('-', 1, 3 - n), sprintf('  (%d/3)', n)];
end

function s = onoff(b)
if b, s = 'on'; else, s = 'off'; end
end

function s = star_tex(n)
s = ['$', repmat('\star', 1, n), repmat('\circ', 1, 3 - n), '$'];
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
