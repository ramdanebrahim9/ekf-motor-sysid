# DC Motor State Estimation on STM32H755 — From UKF to an Optimized EKF

This repo holds the MATLAB side of a real-time state estimator for a brushed DC motor, running on an STM32H755 (Cortex-M7 + Cortex-M4 dual-core). The estimator tracks position, speed, current, and an unmodeled disturbance from noisy encoder ticks and current sensing, and the goal from the start was to get this running inside a hard real-time control loop, not just to get it accurate offline in MATLAB.

I'm putting this up mainly to document the actual estimator design and, more specifically, the optimization work that took it from "accurate but too slow" to something that comfortably fits inside the control loop budget. Everything below is a brief of the reasoning and the numbers, not a code walkthrough — the code itself is in the repo.

## Why I moved from a UKF to an EKF

I built the estimator as a UKF first. With a 4-state augmented model (position, speed, current, disturbance), an unscented transform needs 2n+1 = 9 sigma points, which means 9 full ODE evaluations of the nonlinear motor model every single step, plus the weighted mean/covariance reconstruction around them. I validated this UKF against FilterPy and Simulink and it tracked well, but once I ported it to C++ on the STM32 and actually timed it, it came out to 160µs per step.

The control loop runs at 20kHz, so the sample period is 50µs. 160µs is more than 3x over budget before the rest of the control code even runs. No amount of micro-optimizing 9 ODE calls was going to close that gap, so I dropped the UKF and moved to an EKF, which only needs one ODE evaluation per step (the actual nonlinear propagation) plus an analytical Jacobian for the linearized covariance update. The vanilla EKF — straight textbook predict/correct, no shortcuts — came in at 65µs. Still over budget, but now in a range where targeted optimization could actually get it there, instead of fighting an architecture that fundamentally needs 9x the model evaluations.

The control/estimation loop itself runs on the Cortex-M7 core at 400MHz. The Cortex-M4 core runs in parallel handling SD card logging (DMA-based, ping-pong buffered), so the 65µs→24µs optimization work below is entirely M7 budget, isolated from the logging side.

## How the EKF is built

The state vector is `[theta, omega, i, d]`: position, angular velocity, motor current, and a disturbance term I added to absorb whatever the model doesn't capture (mostly unmodeled current drift). `d` is treated as a slow random walk, not something physically measured — it only exists because the EKF correction step infers it from the mismatch between predicted and measured current.

The process model is a nonlinear ODE: the electrical side (`di/dt`) depends on the applied voltage, resistance, inductance, back-EMF, and `d`; the mechanical side (`domega/dt`) depends on torque from current and a Stribeck friction model (a tanh-based sign term blended with a Gaussian-shaped static/Coulomb friction term, plus viscous damping). One design choice worth calling out: rather than feeding the EKF's own current and speed estimates back into each other's derivative (which couples noise from one channel directly into the other), I run a separate open-loop RK4 reference model alongside the EKF and inject its `i_rk4` into the mechanical equation and its `omega_rk4` into the electrical equation. This decouples the cross-terms and kept the filter noticeably more stable than letting it reference its own noisy internal state.

The measurement model is linear and constant: `[theta, omega, i]` come straight from the encoder ticks and current sense, `d` is never measured directly. Theta comes from absolute tick count, omega comes from tick-interval timing (a coarse, real-time, causal estimate computed online — I call it the "dirty" omega since it's noisier and steppier than a properly filtered offline version, but it's honest, fresh information rather than a guess).

Both the process noise (Q) and measurement noise (R) are scheduled rather than fixed. Q's current term varies with operating voltage, because the model mismatch on the electrical side isn't flat across the voltage range — some regions track the real plant better than others. R is scheduled two ways: the current noise term scales with speed (current ripple and ringing aren't flat across the speed range), and the theta/omega noise terms switch depending on whether an encoder tick actually fired that sample — fresh tick means trust theta almost exactly and omega fairly tightly, no tick means loosen both since theta is only known to one tick's resolution and omega is coasting on a stale estimate.

On top of the EKF math, there's a practical robustness layer: a disturbance-clipping step that compares a firmware-matched IIR-filtered mean current against the RK4 model's current prediction, and clamps the disturbance estimate to a voltage-dependent threshold pulled from a characterization sweep. This stops the disturbance term from absorbing noise it has no business absorbing. The raw EKF omega output also goes through a 1st-order low-pass post-filter before use, since the EKF's own speed estimate still carries some residual noise from the tick-based measurement.

## The optimization journey

This is the part I actually want to highlight. Every step below is a deliberate trade I made and measured, not a guess.

| Stage | Time/step | Gain | What I did |
|---|---|---|---|
| Vanilla UKF | 160µs | — | 9 ODE calls (2n+1 sigma points), way above the 50µs budget |
| Vanilla EKF | 65µs | — | Single ODE call + full textbook Jacobian/covariance math |
| *(reference)* single ODE call alone | 6µs | — | Cost of just evaluating the nonlinear model once, no filter math |
| EKF, optimized predict | 52µs | −13µs | Replaced the general `F_d·P·F_d' + Q` matrix multiply with a scalar-expanded covariance propagation |
| EKF, optimized correct | 40µs | −12µs | Exploited the measurement model's `H = [I₃ \| 0]` structure to skip real matrix multiplies |
| EKF, no Joseph form | 30µs | −10µs | Dropped the Joseph-form covariance update for the simple form |
| EKF, approximated tanh/exp | 24µs | −5 to −6µs | Replaced the friction model's tanh/exp calls with a clamp approximation |

A few notes on each step:

**Predict optimization.** `F_d` (the discretized process Jacobian) only has one entry that actually depends on the current state — everything else is constant. So instead of doing a real 4x4 matrix multiply every step, I expanded `F_d·P·F_d'` symbolically offline, once, and hardcoded the resulting scalar expressions directly. Same math, no matmul left at runtime.

**Correct optimization.** The measurement model only directly observes 3 of the 4 states, so `H` is `[I₃ | 0]`. Every place the textbook EKF correction multiplies by `H` or `H'` is structurally just "take these 3 rows/columns" — so I replaced those multiplies with slices, and the innovation covariance inversion shrinks from a 4x4-relevant operation down to a clean 3x3 inverse.

**Dropping Joseph form.** Joseph-form covariance updates are more numerically robust but cost two extra 4x4 matrix multiplies per step. I checked that this system never actually gets ill-conditioned enough to need that extra stability margin, so I switched to the simple form. Joseph form is kept commented out as a fallback in case that assumption stops holding later.

**Fast tanh/exp.** The Cortex-M7 has no hardware transcendental unit, and the friction model calls both tanh and exp, twice per step. I noticed that outside a narrow window near zero speed, both functions are already saturated at their limit value — tanh hits ±1 almost immediately, the Gaussian term decays to ~0 well before the real operating range ends. So I clamp: outside the transition zone, return the constant and skip the function call entirely. I validated this against the exact functions across the real measured operating range pulled from logged data, confirmed the error is effectively zero outside the transition zone, and checked how often the clamp actually triggers in practice — it's not a free lunch I assumed, I measured it.

Stacking all of this together took the filter from 65µs down to 24µs, a little over 60% off the vanilla EKF, and well clear of the 50µs budget that the original 160µs UKF blew straight through.

## How I validated the optimizations weren't just assumptions

Two of the optimizations above are backed by formal symbolic checks rather than hand-derived guesses: I derived the full process Jacobian symbolically from the actual nonlinear ODE and cross-checked it element-by-element against the hand-optimized F22 term used in production, and I symbolically expanded the `F_d·P·F_d'` product to get the exact scalar covariance propagation rather than approximating it.

On top of that, the whole pipeline gets validated end-to-end against the real firmware: I export real bench-logged data into a static array the STM32 replays from flash (so MATLAB and firmware run on identical samples, not just similar ones), then overlay the STM32's actual EKF output — current, speed, disturbance, and raw tick count — against the MATLAB version of the same filter. Same data in, same math, two different runtimes, checked side by side.

## What's in this repo

| File | Role |
|---|---|
| `Main_script.m` | Top-level driver: loads logged bench data, runs the open-loop RK4 reference model, runs the augmented EKF loop, overlays against the STM32 firmware capture |
| `motor_ode_Aug.m` | The 4-state nonlinear process model (theta, omega, i, d) with the Stribeck friction term |
| `motor_ode_sim.m` | A simpler 2-state version of the same model (omega, i only), used for earlier open-loop work |
| `EKF_euler_step.m` / `EKF_euler_step_Aug.m` | Single-Euler-step discretization wrappers around the ODE models — one ODE evaluation instead of RK4's four |
| `jacobian_F_Aug.m` / `jacobian_H_Aug.m` | Hand-derived process and measurement Jacobians used in the EKF loop |
| `Derive_jacobians.m` | Symbolic derivation that proves the hand-derived F22 term matches the true derivative of the nonlinear ODE |
| `ekf_predict.m` / `ekf_propagate_P.m` | The optimized predict step and its scalar-expanded covariance propagation |
| `ekf_correct.m` | Reference correction step, with the H-slice-optimized version documented as pseudocode for the C++ port |
| `symbolic_covariance_expansion.m` | Offline symbolic expansion of `F_d·P·F_d'` that produced the scalars hardcoded in `ekf_propagate_P.m` |
| `get_Q.m` / `get_R.m` | The adaptive process and measurement noise scheduling |
| `compute_omega_dirty_rt.m` | Real-time, causal tick-interval speed estimate — the same logic the firmware runs online |
| `exponential_tanh_approx.m` | Pulls the real operating range from logged data and validates the fast tanh/exp clamp approximation against the exact functions |
| `script.m` | Exports a real bench-data slice into a static C++ array, used to replay identical test data on the firmware for the MATLAB-vs-STM32 overlay comparisons |
