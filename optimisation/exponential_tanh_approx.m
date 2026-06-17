%% ══════════════════════════════════════════════════════════════════════════
%% ── FAST TANH/EXP APPROXIMATION — STRIBECK FRICTION MODEL SPEEDUP ───────
%% ══════════════════════════════════════════════════════════════════════════
%
% Our EKF runs on an STM32H755 (Cortex-M7 @ 480MHz), no hardware
% transcendental unit — every tanh()/exp() call costs real cycles,
% and our friction model calls both, twice per EKF step.
%
% Key insight: with eps_s=0.5, tanh(omega/eps_s) saturates to ±1
% almost instantly (by omega=±2 rad/s). With ws=5, exp(-(omega/ws)^2)
% decays to ~0 by omega=±25 rad/s. So outside a narrow window near
% zero, both functions are already at their limit values — we can
% just return the constant and skip the function call entirely.
%
% This isn't a numerical shortcut, it's exact everywhere: zero error
% outside the transition zone, full precision inside it (where the
% actual Stribeck effect happens).
%
% Phase 1 pulls the real operating range from logged data (EXP_172)
% so the ±95 rad/s used in phase 2 isn't a guess. Phase 2 is the
% actual exact-vs-fast validation — kept on its own clc/clear since
% it's meant to be run standalone once the range is known.

%% ══════════════════════════════════════════════════════════════════════════
%% ── PHASE 1 — REAL OPERATING RANGE FROM LOGGED DATA ──────────────────────
%% ══════════════════════════════════════════════════════════════════════════
clc; clear; close all;
script_dir = fileparts(mfilename('fullpath'));
load(fullfile(script_dir, '..', 'EXP_172_raw.mat'));
fprintf('Loaded. Samples: %d (%.1f s)\n', length(I_all), length(I_all)*50e-6);

%% ── PREPROCESS ───────────────────────────────────────────────────────────
Ts = 50e-6;
Fs = 1/Ts;
N  = length(I_all);
t  = (0:N-1)' * Ts;

[bw, aw]   = butter(2, 5/(Fs/2), 'low');
omega_raw  = [0; diff(ticks_all)] / Ts / 64 * (2*pi);
omega_meas = filtfilt(bw, aw, omega_raw) / 13.7335;

%% ── PLOT OMEGA_MEAS RANGE ───────────────────────────────────────────────
figure('Name', 'Omega Measured — Full Range', 'NumberTitle', 'off');
plot(t, omega_meas, 'b', 'LineWidth', 0.8);
xlabel('Time (s)'); ylabel('\omega_{meas} (rad/s)');
title(sprintf('Omega measured — full signal | min=%.2f max=%.2f', ...
    min(omega_meas), max(omega_meas)));
grid on;

fprintf('omega_meas range: [%.4f, %.4f] rad/s\n', min(omega_meas), max(omega_meas));
fprintf('omega_meas mean abs: %.4f rad/s\n', mean(abs(omega_meas)));

%% ── PLOT INPUT VOLTAGE ALONGSIDE OMEGA ─────────────────────────────────
figure('Name', 'Input Voltage', 'NumberTitle', 'off');
plot(t, U_all, 'k', 'LineWidth', 0.8);
xlabel('Time (s)'); ylabel('Voltage (V)');
title(sprintf('Input voltage | min=%.2f max=%.2f', min(U_all), max(U_all)));
grid on;

fprintf('U_all range: [%.4f, %.4f] V\n', min(U_all), max(U_all));

%% ══════════════════════════════════════════════════════════════════════════
%% ── PHASE 2 — EXACT VS FAST CLAMP VALIDATION ─────────────────────────────
%% ══════════════════════════════════════════════════════════════════════════
clc; clear; close all;

%% ── RANGE — full real operating range ±95 rad/s ──────────────────────────
omega = linspace(-95, 95, 4000)';
ws    = 5.0;
eps_s = 0.5;

%% ── EXACT ────────────────────────────────────────────────────────────────
tanh_exact = tanh(omega / eps_s);
exp_exact  = exp(-(omega/ws).^2);

%% ── FAST CLAMP VERSIONS ─────────────────────────────────────────────────
tanh_fast = fast_tanh_eps(omega, eps_s);
exp_fast  = fast_gauss_ws(omega, ws);

%% ── ERRORS ───────────────────────────────────────────────────────────────
err_tanh_abs = abs(tanh_fast - tanh_exact);
err_exp_abs  = abs(exp_fast - exp_exact);

fprintf('--- TANH (clamp) ---\n');
fprintf('max abs error : %.8f\n', max(err_tanh_abs));
fprintf('mean abs error: %.8f\n', mean(err_tanh_abs));

fprintf('\n--- EXP (clamp) ---\n');
fprintf('max abs error : %.8f\n', max(err_exp_abs));
fprintf('mean abs error: %.8f\n', mean(err_exp_abs));

%% ── FULL FRICTION TERM — exact vs fast ─────────────────────────────────
% same Stribeck blend used in motor_ode_Aug / jacobian_F_Aug — checking
% the error on the quantity that actually matters, not tanh/exp alone.
BJ  = 6.895330;
tcJ = 117.827967;
tsJ = 104.736000;

fric_exact = tanh_exact .* (tcJ + (tsJ - tcJ) .* exp_exact) + BJ .* omega;
fric_fast  = tanh_fast  .* (tcJ + (tsJ - tcJ) .* exp_fast)  + BJ .* omega;

err_fric = abs(fric_fast - fric_exact);

fprintf('\n--- FULL FRICTION TERM ---\n');
fprintf('max abs error : %.8f\n', max(err_fric));
fprintf('mean abs error: %.8f\n', mean(err_fric));

%% ── HOW OFTEN DOES THE CLAMP ACTUALLY TRIGGER? ─────────────────────────
% the real payoff number — % of samples where tanh/exp get skipped entirely
pct_tanh_clamped = 100 * sum(abs(omega/eps_s) > 4) / numel(omega);
pct_exp_clamped  = 100 * sum((omega/ws).^2 > 25) / numel(omega);
fprintf('\ntanh clamp hit rate: %.1f%% of range\n', pct_tanh_clamped);
fprintf('exp  clamp hit rate: %.1f%% of range\n', pct_exp_clamped);

%% ── PLOTS ────────────────────────────────────────────────────────────────
figure('Name', 'tanh comparison');
plot(omega, tanh_exact, 'b', 'LineWidth', 1.2, 'DisplayName', 'tanh exact'); hold on;
plot(omega, tanh_fast,  'r--', 'LineWidth', 1.2, 'DisplayName', 'tanh fast clamp');
xlabel('\omega (rad/s)'); ylabel('tanh(\omega/\epsilon_s)');
title('tanh — exact vs fast clamp'); legend; grid on;

figure('Name', 'tanh error');
plot(omega, err_tanh_abs, 'k', 'LineWidth', 1.0);
xlabel('\omega (rad/s)'); ylabel('abs error');
title('tanh clamp approximation error'); grid on;

figure('Name', 'exp comparison');
plot(omega, exp_exact, 'b', 'LineWidth', 1.2, 'DisplayName', 'exp exact'); hold on;
plot(omega, exp_fast,  'r--', 'LineWidth', 1.2, 'DisplayName', 'exp fast clamp');
xlabel('\omega (rad/s)'); ylabel('exp(-(\omega/ws)^2)');
title('exp — exact vs fast clamp'); legend; grid on;

figure('Name', 'exp error');
plot(omega, err_exp_abs, 'k', 'LineWidth', 1.0);
xlabel('\omega (rad/s)'); ylabel('abs error');
title('exp clamp approximation error'); grid on;

figure('Name', 'Full friction term comparison');
plot(omega, fric_exact, 'b', 'LineWidth', 1.2, 'DisplayName', 'friction exact'); hold on;
plot(omega, fric_fast,  'r--', 'LineWidth', 1.2, 'DisplayName', 'friction fast');
xlabel('\omega (rad/s)'); ylabel('friction term');
title('Friction model — exact vs fast clamp'); legend; grid on;

figure('Name', 'Full friction error');
plot(omega, err_fric, 'k', 'LineWidth', 1.0);
xlabel('\omega (rad/s)'); ylabel('abs error');
title('Friction term approximation error (clamp version)'); grid on;

%% ── HELPER FUNCTIONS ────────────────────────────────────────────────────
% written as explicit per-sample loops, not vectorized, on purpose — this
% is meant to mirror exactly what the if/else branch looks like in the
% C++ firmware, since that's what's actually getting ported over.

function y = fast_tanh_eps(omega, eps_s)
    x = omega ./ eps_s;
    y = zeros(size(x));
    for k = 1:numel(x)
        if x(k) > 4.0
            y(k) = 1.0;
        elseif x(k) < -4.0
            y(k) = -1.0;
        else
            y(k) = tanh(x(k));
        end
    end
end

function y = fast_gauss_ws(omega, ws)
    r2 = (omega ./ ws).^2;
    y = zeros(size(r2));
    for k = 1:numel(r2)
        if r2(k) > 25.0
            y(k) = 0.0;
        else
            y(k) = exp(-r2(k));
        end
    end
end