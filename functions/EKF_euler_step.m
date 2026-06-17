%% ── EULER STEP (CHEAP RK4 ALTERNATIVE) ──────────────────────────────────
% one ODE evaluation instead of RK4's four — same idea as EKF_euler_step_Aug,
% just the plain 2-state model (no disturbance term), drop-in for rk4_step.
function x_next = EKF_euler_step(x, V, dt)
    dx     = motor_ode_sim(x, V);
    x_next = x + dt * dx;
end