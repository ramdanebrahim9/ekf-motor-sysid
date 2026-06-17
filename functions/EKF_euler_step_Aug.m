%% ── EULER STEP (CHEAP RK4 ALTERNATIVE) ──────────────────────────────────
% one ODE evaluation instead of RK4's four — trades a bit of accuracy for
% speed, same call signature as rk4_step_Aug so it's a drop-in swap.
function x_next = EKF_euler_step_Aug(x, V, i_rk4_k, omega_rk4_k, dt)
    dx     = motor_ode_Aug(x, V, i_rk4_k, omega_rk4_k);
    x_next = x + dt * dx;
end