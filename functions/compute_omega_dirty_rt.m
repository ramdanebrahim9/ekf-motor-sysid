%% ── REAL-TIME DIRTY OMEGA (tick-interval speed estimate) ────────────────
% causal, stateful version of "omega from encoder ticks" — no offline
% array, just whatever's known up to this sample, same as how the
% firmware actually has to compute it online.
%
% logic: if a tick just fired, trust it — speed = one tick's angle /
% time since the last tick, fresh and accurate. If no tick fired this
% sample, hold the last value instead of guessing; better to feed the
% EKF a slightly stale but honest number than a noisy made-up one.
% it's coarse, but it's still real information, and it's enough to
% help the EKF converge toward the true speed between ticks.
function omega_dirty_k = compute_omega_dirty_rt(ticks_k, Ts)
    persistent ticks_prev omega_held last_tick_count initialized
    tick_rad = 2*pi / (64 * 13.7335);
if isempty(initialized)
        ticks_prev       = ticks_k;
        omega_held        = 0.0;   % will be overwritten by caller's warm-start if needed
        last_tick_count   = 0;     % samples since last tick, starts at 0
        initialized       = true;
        omega_dirty_k     = omega_held;
return;
end
    last_tick_count = last_tick_count + 1;
if ticks_k ~= ticks_prev
        delta_t         = last_tick_count * Ts;
        omega_held      = tick_rad / delta_t;
        last_tick_count = 0;
        ticks_prev      = ticks_k;
end
    omega_dirty_k = omega_held;
end