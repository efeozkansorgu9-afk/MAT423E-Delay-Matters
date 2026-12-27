# TauHunter: a game for the learning station "Delay Matters"

MAT423E Numerical Solutions of ODEs, ITU, Fall 2026–27. Author: Efe Özkan Sorgu.

The pancreas answers a rise in blood glucose after a delay τ ≈ 19 min, so the
glucose–insulin model is a delay differential equation (DDE). TauHunter lets you
solve this DDE with the course methods and see how the choice of method changes
both the solution and the delay τ estimated from sensor (CGM) data.

## Run

```matlab
>> cd TauHunter
>> tau_hunter
```

Runs in MATLAB (R2016b or later) and GNU Octave (7 or later). No toolboxes are needed.

## Levels

| Level | Module | Task | Stars |
|---|---|---|---|
| 1 Hit the curve | 1 | Solve one day (3 meals). Choose the method, h, the delayed-value interpolation and breakpoints. | max error ≤ 1e-2 / ≤ 1e-3 mM / ≤ 1e-3 mM with ≤ 1200 f-evaluations |
| 2 Order detective | 1 | Pick a set-up and run h = 5, 2.5, 1.25, 0.625. The game shows the observed order p at every halving. Find the set-up in which RK4 is 4th order at every halving. | one set-up run / two different set-ups / the order-4 set-up found |
| 3 Don't blow up | 2 | Pick a method and a step and run it. The game shows h_max from the Jacobian eigenvalues and the stability interval (linear test, delay ignored) and whether the solution survives. | one method run / a run that explodes / the same method made to survive with a smaller step |
| 4 Tau hunt | 2 | A hidden patient (τ drawn between 12 and 28 min; "New patient" draws another). Move the τ slider to fit the CGM data, lock in, and see the cost profile J(τ) of your solver. An unstable set-up gets no estimate and no stars. | your τ at your solver's minimum / that minimum within 0.5 min of an accurate solver's / with ≤ 1200 f-evaluations per solve |

"Next level" leads through the four levels to a summary screen with the stars of each level.

## Files

| File | Purpose |
|---|---|
| `tau_hunter.m` | The game (figure + uicontrol, one file) |
| `m1_method_of_steps.m` | Module 1 hands-on: plot G(t) and G(t − τ), print the error table |
| `m2_stability.m` | Module 2 hands-on: Jacobian eigenvalues, h_max table, runs at h = 5 |
| `sdm_params.m` | Model parameters and the synthetic patient (80 kg, meals at 1, 6, 12 h) |
| `sdm_rhs.m` | Right-hand side of the model |
| `sdm_solve.m` | Method of steps with Euler, Heun, RK4, AB4, ABM4 (PECE) |
| `delayed_G.m` | Delayed value G(t − τ): linear or cubic Hermite interpolation |
| `make_mesh.m` | Grid with meal times and (optionally) breakpoints t_j + kτ |
| `sol_eval.m` | Reads a numerical solution at any time (cubic Hermite) |
| `tau_cost.m`, `tau_profile.m` | Cost J(τ) and its minimiser for one solver |
| `ref_data.m`, `ref_cache.mat` | Reference curve (RK4 + Hermite + breakpoints, h = 5/64 min) and a fixed noise draw |

## Agreement with the project report

The forward-problem errors at the CGM step match the report: for example, at h = 5 min the
max error is 1.3 mM for Euler, 1.8e-2 mM for RK4 + linear, 6.6e-4 mM for RK4 + Hermite,
6.1e-4 mM with breakpoints, and AB4 explodes.

**f-evaluations.** The game counts one evaluation per stage (Euler 1, Heun 2, RK4 4, ABM4 2 per
step). The report also counts the evaluation at t = 0 and one re-evaluation after each meal jump,
so its counts are 4 higher for one day (e.g. 1156 instead of 1152). The game computes the slope
only once, after the jump, so it does not make those extra evaluations.

**τ estimates.** In Level 4 only τ is estimated from one day of synthetic data, while the report
jointly estimates six parameters from three days of data, with a different search range and a
Levenberg–Marquardt optimizer. Consequently, the magnitude and even the direction of the delay
bias can differ between the two experiments (Euler at h = 5 min: −5.65 min in the game, +1.85 min
in the report; Heun: +0.39 and +1.25 min). For a patient with τ = 19.271 min and noise-free data,
the best τ of each solver in the game is:

| Solver (h = 5 min unless stated) | best τ [min] | shift from 19.271 |
|---|---|---|
| Euler + linear | 13.62 | −5.65 |
| Euler + linear, h = 2.5 | 16.65 | −2.63 |
| Euler + linear, h = 1.25 | 18.00 | −1.27 |
| Heun + linear | 19.66 | +0.39 |
| RK4 + linear | 19.30 | +0.02 |
| RK4 + Hermite (+ breakpoints) | 19.27 | < 0.01 |
| ABM4 + Hermite | 19.27 | < 0.01 |

## Model

Panunzi, Palumbo & De Gaetano (2007) single-delay model with two-compartment gut absorption:

    Q1' = -kabs Q1                    (Q1 jumps by D_j at meal j)
    Q2' =  kabs Q1 - kabs Q2
    G'  = -x G + xb Gb + f kabs Q2 / Vg
    x'  = -Kxi x + Kxi xb phi(G(t - tau)) / phi(Gb),   phi(G) = (G/G*)^gam / (1 + (G/G*)^gam)

with τ = 19.271 min, Kxi = 0.101 1/min, γ = 2.464, xb = 0.015 1/min, kabs = 0.025 1/min,
Vg = 0.152 L/kg, Gb = 5 mM, G* = 9 mM and f = 0.9.
