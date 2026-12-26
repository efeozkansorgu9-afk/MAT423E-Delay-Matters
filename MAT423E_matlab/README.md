# MAT423E project: numerical methods for a delayed glucose–insulin model (MATLAB)

Plain MATLAB; no toolbox (Optimization Toolbox etc.) is needed. Also tested in GNU Octave 8.

## Model

States y = [Q1; Q2; G; x]:

    Q1' = -kabs Q1                     (Q1 jumps by D_j at meal t_j)
    Q2' =  kabs Q1 - kabs Q2
    G'  = -x G + xb Gb + f kabs Q2 / Vg
    x'  = -Kxi x + Kxi xb φ(G(t − τ)) / φ(Gb),   φ(G) = (G/G*)^γ / (1 + (G/G*)^γ)

History (t ≤ 0): G = Gb, x = xb, Q1 = Q2 = 0.

## Files

| File | Purpose |
|---|---|
| `sdm_setup.m` | Parameters and meal plan (`'1day'` or `'3day'`) |
| `sdm_rhs.m` | Right-hand side f(y, G(t−τ), P) |
| `delayed_G.m` | Delayed value G(t−τ) from computed nodes: linear or cubic Hermite |
| `make_mesh.m` | Uniform mesh (+ optional breakpoints t_j + kτ) |
| `solve_fixed.m` | Method of steps: Euler / Heun (Modified Euler) / RK4 / AB4 / ABM4 (B&F Alg. 5.4) |
| `simulate_fixed.m` | G at the observation times and number of f evaluations |
| `rkf45_dde.m`, `rkf_G.m` | Runge–Kutta–Fehlberg 4(5) (B&F Alg. 5.3), adapted to the delay |
| `reference_solution.m` | Independent reference: method of steps + `ode45`, RelTol 1e-13 |
| `lm_fit.m`, `fit_params.m` | Levenberg–Marquardt fitting (log-parameters, bounds) |
| `run_model_demo.m` | Figure: one day of the synthetic patient |
| `run_convergence.m` | Order of convergence and cost (1 day) |
| `run_breakpoints.m` | Error in time with and without breakpoints |
| `run_stability.m` | Eigenvalues, stability intervals, step-size limits, experiment |
| `run_tau_bias.m`, `plot_tau_bias.m` | τ̂ − τ for every method and step size (3 days; long) |
| `run_profile.m`, `plot_profile.m` | Profile of the cost in τ (long) |
| `run_profile_fine.m`, `plot_profile_fine.m` | Fine Euler profile at h = 5 (18–22 min, 0.05-min grid, up to four starts per point). The results are shipped as `results_profile_fine_a.mat` and `_b.mat` (MATLAB v7 format); `plot_profile_fine` with no argument reads these two files and draws Figure 7. To recompute: `run_profile_fine(18:0.05:19.95, 'a')` and `run_profile_fine(22:-0.05:20, 'b')`, e.g. in two sessions. |
| `run_kink_check.m` | One-sided slopes of the profiled Euler cost at τ = 20 = 4h (Section 5.3); result in `results_kink_check.mat` |
| `run_noise.m` | Spread of τ̂ from measurement noise alone (long) |

## Running

    run_model_demo
    run_convergence
    run_breakpoints
    run_stability
    run_tau_bias        % or run_tau_bias('A'), ('B'), ('C') in separate sessions
    plot_tau_bias
    run_profile         % or run_profile('A'), ('B')
    plot_profile
    run_noise

## Notes

- h ≤ τ at every step, so G(t + c·h − τ) always lies in the computed past.
- Meal times must lie on the mesh. Observation times that are not mesh nodes (e.g. h = 10 or 15 with 5-min samples) are read from the cubic Hermite interpolant of the solution.
- A mesh with a step larger than τ returns NaN, so a fit rejects trial values τ < h.
- AB4/ABM4 need a uniform mesh (no breakpoints); they are restarted with RK4 after every meal.
- Python cross-check: Euler, Heun, RK4 and RKF45 give the same values as the
  earlier Python code (difference 0); the two reference solutions agree to ~1e-11 mM.
