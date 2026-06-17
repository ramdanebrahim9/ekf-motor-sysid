clc; clear; close all;
addpath('functions');
addpath('optimisation');
set(groot, 'DefaultLegendItemHitFcn', @(src,evnt) set(evnt.Peer, 'Visible', char(setdiff({'on','off'}, evnt.Peer.Visible))));

%% ── SELECT PARTITION ─────────────────────────────────────────────────────
SELECT = '10v';            % change this to pick a region

load('EXP_172_raw.mat');
fprintf('Loaded. Samples: %d (%.1f s)\n', length(I_all), length(I_all)*50e-6);

%% ── PREPROCESS ───────────────────────────────────────────────────────────
Ts = 50e-6;
Fs = 1/Ts;

[bV, aV] = butter(2,   95/(Fs/2), 'low');
[bI, aI] = butter(2, 2000/(Fs/2), 'low');
[bw, aw] = butter(2,    5/(Fs/2), 'low');

V_filt     = filtfilt(bV, aV, Vb_all - Va_all);
I_filt     = filtfilt(bI, aI, I_all);
omega_raw  = [0; diff(ticks_all)] / Ts / 64 * (2*pi);
omega_meas = filtfilt(bw, aw, omega_raw) / 13.7335;

%% ── MEAN CURRENT — FIRMWARE-MATCHED IIR ─────────────────────────────────
% single-pole exponential filter, mirrors EKF::iir_update on the STM32 exactly
N = length(I_all);
alpha = exp(-2*pi*200/Fs);   % matches EKF_IIR_ALPHA = 0.9391 on the firmware side
mean_I2k = zeros(N, 1);
mean_I2k(1) = I_filt(1);     % same init as EKF::init() -> s_iir_mean_i = ic.i_0
for k = 2:N
    mean_I2k(k) = alpha * mean_I2k(k-1) + (1 - alpha) * I_filt(k);
end

%% ── SELECT INPUT SOURCE ──────────────────────────────────────────────────
USE_CMD = false;   % true = V_cmd | false = V_measured

if USE_CMD
    V_in = U_all;
else
    V_in = V_filt;
end

%% ── VOLTAGE PARTITIONS ───────────────────────────────────────────────────
partitions = {
    '5v',    0.0,  6.5;
    '3v',    6.5,  13.0;
    '8.5v', 13.0,  19.5;
    '2v',   19.5,  26.0;
    '10v',  26.0,  32.5;
    '4v',   32.5,  39.0;
    '7.5v', 39.0,  45.5;
    '1v',   45.5,  52.0;
    '11v',  52.0,  58.5;
    '6.5v', 58.5,  65.0;
    '9v',   65.0,  71.5;
    '12v',  71.5,  78.0;
};

idx = find(strcmp(partitions(:,1), SELECT));
if isempty(idx)
    error('Unknown partition "%s". Valid options: %s', SELECT, ...
        strjoin(partitions(:,1)', ', '));
end

t_start = partitions{idx, 2};
if t_start > 0
    t_start = t_start - 0.5;   % grab half a second of run-up before the step
end
t_end = t_start + 2;

i_start = round(t_start / Ts) + 1;
i_end   = min(round(t_end / Ts), length(I_all));

fprintf('Selected: %s  |  [%.1f -> %.1f s]  |  samples [%d -> %d]\n', ...
    SELECT, t_start, t_end, i_start, i_end);

%% ── PRESERVE ORIGINALS ───────────────────────────────────────────────────
% keep full-length copies around before slicing down to the partition window
I_filt_orig     = I_filt;
mean_I2k_orig   = mean_I2k;
omega_meas_orig = omega_meas;

%% ── APPLY PARTITION TO ALL SIGNALS ──────────────────────────────────────
t          = (0 : Ts : (i_end - i_start) * Ts)';
I_filt     = I_filt_orig(i_start:i_end);
mean_I2k   = mean_I2k_orig(i_start:i_end);
ticks_meas = ticks_all(i_start:i_end);
omega_meas = omega_meas_orig(i_start:i_end);
N          = length(t);
V_in       = V_in(i_start:i_end);

fprintf('N = %d samples | %.4f s duration\n', N, N*Ts);

%% ── THETA FROM TICKS (ground truth position) ─────────────────────────────
theta_from_ticks = ticks_all * (2*pi / 64) / 13.7335;   % rad, output shaft
theta_meas = theta_from_ticks(i_start:i_end);
theta_meas = theta_meas - theta_meas(1);   % zero at partition start

%% ── OPEN LOOP MODEL (RK4) ────────────────────────────────────────────────
x_rk4 = [omega_meas(1); I_filt(1)];   % 2-state, no disturbance term here
X_rk4 = zeros(N, 2);

for k = 1:N
    X_rk4(k,:) = x_rk4';
    x_rk4 = EKF_euler_step(x_rk4, V_in(k), Ts);
end

omega_rk4 = X_rk4(:,1);
i_rk4     = X_rk4(:,2);

%% ── EKF INIT ─────────────────────────────────────────────────────────────
theta_0 = theta_from_ticks(i_start);

x0 = [theta_0;        % theta
      omega_meas(1);  % omega
      I_filt(1);      % i
      0.0];           % d, disturbance starts at zero

P0 = diag([0.01^2,    % theta
           0.5^2,     % omega
           0.1^2,     % i
           0.08^2]);  % d

x_est = x0;
P_est = P0;

x_log     = zeros(N, 4);   % [theta, omega, i, d]
innov_log = zeros(N, 3);   % [theta, omega, i]
d_log     = zeros(N, 1);

h_func = @(x) [x(1); x(2); x(3)];

%% ── OFFSET TABLE ─────────────────────────────────────────────────────────
% model offset vs voltage, pulled from the characterization sweep
V_offset_table = [1.193, 1.852, 2.881, 3.946, 5.077, 6.286, ...
                   7.459, 8.404, 9.207, 10.034, 10.927, 11.902];
offset_table   = [0.0127, -0.0024, -0.0181, -0.0271, -0.0269, -0.0331, ...
                   -0.0466, -0.0257, -0.0277, -0.0743, -0.0908, -0.1680];

%% ══════════════════════════════════════════════════════════════════════════
%% ── EKF LOOP (real-time style) ───────────────────────────────────────────
%% ══════════════════════════════════════════════════════════════════════════
for k = 1:N

    %% ── tick edge detection ─────────────────────────────────
    if k == 1
        tick_fired = (ticks_all(i_start) ~= 0);
    else
        tick_fired = (ticks_all(i_start + k - 1) ~= ticks_all(i_start + k - 2));
    end

    %% ── dirty omega ────
    omega_dirty_k = compute_omega_dirty_rt(ticks_meas(k), Ts);

    z_k = [theta_meas(k); omega_dirty_k; I_filt(k)];

    %% ── adaptive noise ──────────────────────────────────────
    Q_k = get_Q(V_in(k));
    R_k = get_R(V_in(k), omega_rk4(k), tick_fired);

    f_func = @(x, dt) EKF_euler_step_Aug(x, V_in(k), i_rk4(k), omega_rk4(k), dt);

    F_k = jacobian_F_Aug(x_est);
    H_k = jacobian_H_Aug();

    %% ── predict / correct ───────────────────────────────────
    [x_pred, P_pred]      = ekf_predict(x_est, P_est, F_k, Q_k, f_func, Ts);
    [x_est, P_est, ~, ~]  = ekf_correct(x_pred, P_pred, H_k, z_k, h_func, R_k);

    %% ── disturbance clipping ────────────────────────────────
    V_c      = min(max(abs(V_in(k)), V_offset_table(1)), V_offset_table(end));
    offset_k = abs(interp1(V_offset_table, offset_table, V_c, 'linear'));

    if     offset_k >= 0.06;  thresh_k = 0.035;
    elseif offset_k >= 0.039; thresh_k = 0.042;
    else;                     thresh_k = 0.0615;
    end

    drift_k  = mean_I2k(k) - i_rk4(k);
    d_clip_k = 0;
    if abs(drift_k) > thresh_k
        d_clip_k = abs(drift_k);
    end
    x_est(4) = max(min(x_est(4), d_clip_k), -d_clip_k);

    innov_log(k,:) = (z_k - h_func(x_pred))';
    d_log(k)       = x_est(4);
    x_log(k,:)     = x_est';
end

theta_EKF = x_log(:,1);
omega_EKF = x_log(:,2);
i_EKF     = x_log(:,3);
% d is read from d_log directly — it's already clipped per-step

%% ── ADAPTIVE POST-FILTER ─────────────────────────────────────────────────
[b_ekf, a_ekf] = butter(1, 10/(Fs/2), 'low');
[~, zi]        = filter(b_ekf, a_ekf, ones(1000,1) * omega_EKF(1));
omega_EKF_filt = filter(b_ekf, a_ekf, omega_EKF, zi);

%% ══════════════════════════════════════════════════════════════════════════
%% ── PLOTS ────────────────────────────────────────────────────────────────
%% ══════════════════════════════════════════════════════════════════════════
figure('Name', 'Omega Comparison', 'NumberTitle', 'off');
plot(t, omega_meas,     'b--', 'LineWidth', 1.0, 'DisplayName', '\omega measured');  hold on;
plot(t, omega_EKF_filt, 'm',   'LineWidth', 1.4, 'DisplayName', '\omega EKF (filtered)');
plot(t, omega_rk4,      'k--', 'LineWidth', 0.8, 'DisplayName', '\omega RK4');
xlabel('Time (s)');  ylabel('\omega (rad/s)');
title(sprintf('Omega — EKF_Aug vs encoder | %s', SELECT));
legend('Location', 'best');  grid on;

figure('Name', 'Theta Comparison', 'NumberTitle', 'off');
plot(t, theta_meas, 'b--', 'LineWidth', 1.0, 'DisplayName', '\theta ticks (rad)');  hold on;
plot(t, theta_EKF,  'r',   'LineWidth', 1.2, 'DisplayName', '\theta EKF (rad)');
xlabel('Time (s)');  ylabel('\theta (rad)');
title(sprintf('Position — EKF_Aug vs ticks | %s', SELECT));
legend('Location', 'best');  grid on;

figure('Name', 'Current Comparison', 'NumberTitle', 'off');
plot(t, I_filt, 'b--', 'LineWidth', 1.0, 'DisplayName', 'Current 2000Hz');  hold on;
plot(t, i_EKF,  'r',   'LineWidth', 1.2, 'DisplayName', 'Current EKF');
plot(t, i_rk4,  'k--', 'LineWidth', 0.8, 'DisplayName', 'Current RK4');
xlabel('Time (s)');  ylabel('Current (A)');
title(sprintf('Current — EKF_Aug vs measured | %s', SELECT));
legend('Location', 'best');  grid on;

figure('Name', 'Disturbance', 'NumberTitle', 'off');
plot(t, d_log, 'r', 'LineWidth', 0.8);
xlabel('Time (s)');  ylabel('d (A)');
title(sprintf('Estimated Disturbance — %s', SELECT));
grid on;

figure('Name', 'Model Drift', 'NumberTitle', 'off');
plot(t, mean_I2k - i_rk4, 'Color', [0.6 0.3 0.0], 'LineWidth', 1.2);
xlabel('Time (s)');  ylabel('\Delta I (A)');
title(sprintf('Model Drift (mean_I2k - i_rk4) — %s', SELECT));

figure('Name', 'Innovation', 'NumberTitle', 'off');
plot(t, innov_log(:,1), 'b', 'LineWidth', 0.8, 'DisplayName', '\nu_\theta');  hold on;
plot(t, innov_log(:,2), 'g', 'LineWidth', 0.8, 'DisplayName', '\nu_\omega');
plot(t, innov_log(:,3), 'r', 'LineWidth', 0.8, 'DisplayName', '\nu_i');
xlabel('Time (s)');  ylabel('Innovation');
title(sprintf('Innovation — EKF_Aug | %s', SELECT));
legend;  grid on;

if true   % flip to false to skip the STM32 overlay entirely
    %% ── LOAD STM32 BIN FOR COMPARISON ───────────────────────────────────
    % same EKF, same data samples — this is the actual firmware output,
    % executed live on the STM32H755ZIQ at 400MHz, not a MATLAB replay.
    % region: 10v only.
    EXP_NUM_STM  = 320;
    bin_file_stm = sprintf('EXP_%d.bin', EXP_NUM_STM);

    fid2 = fopen(bin_file_stm, 'rb');
    if fid2 == -1
        warning('Cannot open %s — skipping STM32 overlay', bin_file_stm);
    else
        MAGIC_EXPECTED = hex2dec('ABCD1234');
        U_stm = []; I_stm = []; ticks_stm = [];
        est_current_stm = []; est_speed_stm = [];
        est_position_stm = []; est_disturbance_stm = [];

        while ~feof(fid2)
            magic = fread(fid2, 1, 'uint32');
            if isempty(magic), break; end
            version = fread(fid2, 1, 'uint32');
            count   = fread(fid2, 1, 'uint32');
            if magic ~= MAGIC_EXPECTED
                warning('Magic mismatch — stopping STM32 read');
                break;
            end
            u               = fread(fid2, count, 'float32');
            current         = fread(fid2, count, 'float32');
            ticks           = fread(fid2, count, 'int32');
            est_current     = fread(fid2, count, 'float32');
            est_speed       = fread(fid2, count, 'float32');
            est_position    = fread(fid2, count, 'float32');
            est_disturbance = fread(fid2, count, 'float32');

            U_stm               = [U_stm;               u];
            I_stm               = [I_stm;               current];
            ticks_stm           = [ticks_stm;           ticks];
            est_current_stm     = [est_current_stm;     est_current];
            est_speed_stm       = [est_speed_stm;       est_speed];
            est_position_stm    = [est_position_stm;    est_position];
            est_disturbance_stm = [est_disturbance_stm; est_disturbance];
        end
        fclose(fid2);
        fprintf('STM32 EXP_%d | Samples: %d (%.1f s)\n', ...
            EXP_NUM_STM, length(I_stm), length(I_stm)*50e-6);

        %% ── align sizes — crop both to shorter ────────────────────
        N_stm  = length(I_stm);
        N_mat  = length(t);
        N_comp = min(N_stm, N_mat);
        t_comp = (0:N_comp-1)' * Ts;

        %% ── crop MATLAB signals ─────────────────────────────────────
        i_EKF_c  = i_EKF(1:N_comp);
        omega_c  = omega_EKF_filt(1:N_comp);
        d_c      = d_log(1:N_comp);
        ticks_mc = ticks_all(i_start : i_start + N_comp - 1);

        %% ── crop STM signals ────────────────────────────────────────
        i_stm_c     = est_current_stm(1:N_comp);
        omega_stm_c = est_speed_stm(1:N_comp);
        d_stm_c     = est_disturbance_stm(1:N_comp);
        ticks_sc    = ticks_stm(1:N_comp);

        %% ── CURRENT overlay ─────────────────────────────────────────
        figure('Name', 'OVERLAY — Current', 'NumberTitle', 'off');
        plot(t_comp, i_EKF_c,          'r',   'LineWidth', 1.0, 'DisplayName', 'MATLAB EKF');  hold on;
        plot(t_comp, i_stm_c,          'c',   'LineWidth', 2.0, 'DisplayName', 'STM32 EKF');
        plot(t_comp, I_stm(1:N_comp),  'm--', 'LineWidth', 0.8, 'DisplayName', 'STM32 measured');
        plot(t_comp, i_rk4(1:N_comp),  'g--', 'LineWidth', 0.8, 'DisplayName', 'RK4 current');
        plot(t_comp, I_filt(1:N_comp), 'k--', 'LineWidth', 0.8, 'DisplayName', 'Measured 2kHz');
        xlabel('Time (s)'); ylabel('Current (A)');
        title(sprintf('OVERLAY Current — MATLAB vs STM32 | EXP_%d', EXP_NUM_STM));
        legend('Location', 'best'); grid on;

        %% ── SPEED overlay ───────────────────────────────────────────
        figure('Name', 'OVERLAY — Speed', 'NumberTitle', 'off');
        plot(t_comp, omega_c,              'r',   'LineWidth', 1.0, 'DisplayName', 'MATLAB EKF');  hold on;
        plot(t_comp, omega_stm_c,          'c',   'LineWidth', 2.0, 'DisplayName', 'STM32 EKF');
        plot(t_comp, omega_rk4(1:N_comp),  'g--', 'LineWidth', 0.8, 'DisplayName', 'RK4 omega');
        plot(t_comp, omega_meas(1:N_comp), 'k--', 'LineWidth', 0.8, 'DisplayName', 'Encoder omega');
        xlabel('Time (s)'); ylabel('\omega (rad/s)');
        title(sprintf('OVERLAY Speed — MATLAB vs STM32 | EXP_%d', EXP_NUM_STM));
        legend('Location', 'best'); grid on;

        %% ── DISTURBANCE overlay ─────────────────────────────────────
        figure('Name', 'OVERLAY — Disturbance', 'NumberTitle', 'off');
        plot(t_comp, d_c,     'r', 'LineWidth', 1.0, 'DisplayName', 'MATLAB EKF');  hold on;
        plot(t_comp, d_stm_c, 'c', 'LineWidth', 2.0, 'DisplayName', 'STM32 EKF');
        xlabel('Time (s)'); ylabel('d (A)');
        title(sprintf('OVERLAY Disturbance — MATLAB vs STM32 | EXP_%d', EXP_NUM_STM));
        legend('Location', 'best'); grid on;

        %% ── TICKS overlay ───────────────────────────────────────────
        figure('Name', 'OVERLAY — Ticks', 'NumberTitle', 'off');
        plot(t_comp, ticks_mc, 'r',   'LineWidth', 1.0, 'DisplayName', 'MATLAB (from EXP_172)');  hold on;
        plot(t_comp, ticks_sc, 'c--', 'LineWidth', 2.0, 'DisplayName', 'STM32');
        xlabel('Time (s)'); ylabel('Tick count');
        title(sprintf('OVERLAY Ticks — MATLAB vs STM32 | EXP_%d', EXP_NUM_STM));
        legend('Location', 'best'); grid on;
    end
end
