clc; clear; close all;

%% ══════════════════════════════════════════════════════════════════════════
%% ── EXPORT REAL BENCH DATA TO FIRMWARE — REPLACES FAKE TEST VECTORS ──────
%% ══════════════════════════════════════════════════════════════════════════
%
% what: takes one voltage-partition slice of the real EXP_172 logged run
% (command voltage, current, raw encoder ticks, tick-derived dirty omega)
% and bakes it into a static C++ array (estimator_data.hpp/.cpp), then
% copies those two files straight into the STM32 firmware project,
% overwriting whatever fake/synthetic test data was sitting there.
%
% why: this is how the embedded EKF gets validated against the exact same
% samples the MATLAB-side EKF runs on — no live sensors needed, the
% firmware just replays real bench data from flash. that's what makes
% the MATLAB-vs-STM32 overlay comparisons (current/speed/disturbance/
% ticks) an apples-to-apples check instead of two different inputs.
%
% one detail that matters: omega_dirty is computed on the FULL dataset
% before any slicing, not on the slice alone. the tick-timing math needs
% to know when the last tick fired even if that was before the partition
% start — slice first and the first sample(s) of the window get a wrong
% (too-short) delta_t. compute on the whole signal, slice after.

%% ── SELECT PARTITION ─────────────────────────────────────────────────────
SELECT = '10v';   % ← change this to select region
script_dir = fileparts(mfilename('fullpath'));
load(fullfile(script_dir, '..', 'EXP_172_raw.mat'));
fprintf('Loaded. Samples: %d (%.1f s)\n', length(I_all), length(I_all)*50e-6);

%% ── PREPROCESS (full dataset, before any slicing) ─────────────────────────
Ts = 50e-6;
Fs = 1/Ts;
N  = length(I_all);
t  = (0:N-1)' * Ts;

[bI, aI] = butter(2, 2000/(Fs/2), 'low');
[bw, aw] = butter(2,   10/(Fs/2), 'low');

I_filt     = filtfilt(bI, aI, I_all);
omega_raw  = [0; diff(ticks_all)] / Ts / 64 * (2*pi);
omega_meas = filtfilt(bw, aw, omega_raw) / 13.7335;

%% ── THETA FROM TICKS (full dataset, absolute — no zero-ref here) ─────────
tick_rad       = 2*pi / (64 * 13.7335);
theta_rad_full = double(ticks_all) * (2*pi / 64) / 13.7335;   % rad, output shaft

%% ── COMPUTE OMEGA DIRTY (full dataset — tick timing needs full history) ──
omega_dirty_full    = zeros(N, 1);
omega_dirty_full(1) = omega_meas(1);
last_tick_k         = 1;

for k = 2:N
    if theta_rad_full(k) ~= theta_rad_full(k-1)
        delta_t             = (k - last_tick_k) * Ts;
        omega_dirty_full(k) = tick_rad / delta_t;
        last_tick_k         = k;
    else
        omega_dirty_full(k) = omega_dirty_full(k-1);
    end
end

%% ── VOLTAGE PARTITIONS ───────────────────────────────────────────────────
partitions = {
    '5v',    0.0,   6.5;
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
    error('Unknown partition "%s".', SELECT);
end

t_start = partitions{idx, 2};
if t_start > 0
    t_start = t_start - 0.5;
end
t_end = t_start + 2;

i_start = round(t_start / Ts) + 1;
i_end   = min(round(t_end / Ts), N);
N_slice = i_end - i_start + 1;

fprintf('Selected: %s | [%.2f -> %.2f s] | %d samples\n', ...
    SELECT, t_start, t_end, N_slice);

%% ── SLICE ALL SIGNALS (everything was computed on the full set first) ────
U_slice           = U_all(i_start:i_end);
I_slice           = I_filt(i_start:i_end);
omega_meas_slice  = omega_meas(i_start:i_end);          % filtered, clean
omega_dirty_slice = omega_dirty_full(i_start:i_end);     % correct tick timing, history-aware

theta_slice     = ticks_all(i_start:i_end);              % raw int32 ticks, ABSOLUTE
theta_rad_slice = theta_rad_full(i_start:i_end);          % rad, ABSOLUTE

%% ── EXPORT .hpp — struct definition + extern declarations only ──────────
% written next to this script (script_dir), not wherever pwd happens to be
hpp_path = fullfile(script_dir, 'estimator_data.hpp');
fid = fopen(hpp_path, 'w');

fprintf(fid, '#pragma once\n');
fprintf(fid, '#include <array>\n');
fprintf(fid, '#include <cstdint>\n\n');

fprintf(fid, 'struct estimator_sample_t {\n');
fprintf(fid, '    float   u;\n');
fprintf(fid, '    float   i;\n');
fprintf(fid, '    int32_t theta_ticks;\n');
fprintf(fid, '    float   omega_dirty;\n');
fprintf(fid, '};\n\n');

fprintf(fid, 'constexpr uint32_t ESTIMATOR_N = %d;\n\n', N_slice);
fprintf(fid, 'extern const std::array<estimator_sample_t, ESTIMATOR_N> estimator_data;\n\n');

fprintf(fid, '// ── initial conditions only — first sample of the slice ───────────────────\n');
fprintf(fid, 'extern const int32_t ESTIMATOR_TICK_0;\n');
fprintf(fid, 'extern const float   ESTIMATOR_THETA_MEAS_0;\n');
fprintf(fid, 'extern const float   ESTIMATOR_OMEGA_MEAS_0;\n');
fprintf(fid, 'extern const float   ESTIMATOR_CURRENT_MEAS_0;\n');

fclose(fid);

%% ── EXPORT .cpp — actual data, plus x0 so the firmware can warm-start ───
% same initial state the MATLAB EKF used for this slice, so both runs
% start from an identical x0 instead of drifting apart from sample one
cpp_path = fullfile(script_dir, 'estimator_data.cpp');
fid = fopen(cpp_path, 'w');

fprintf(fid, '#include "estimator_data.hpp"\n\n');

fprintf(fid, '// ── initial conditions only — first sample of the slice ───────────────────\n');
fprintf(fid, 'const int32_t ESTIMATOR_TICK_0         = %d;\n',     int32(theta_slice(1)));
fprintf(fid, 'const float   ESTIMATOR_THETA_MEAS_0   = %.6ff;\n',  theta_rad_slice(1));
fprintf(fid, 'const float   ESTIMATOR_OMEGA_MEAS_0   = %.6ff;\n',  omega_meas_slice(1));
fprintf(fid, 'const float   ESTIMATOR_CURRENT_MEAS_0 = %.6ff;\n\n', I_slice(1));

fprintf(fid, 'const std::array<estimator_sample_t, ESTIMATOR_N> estimator_data = {{\n');

for k = 1:N_slice
    fprintf(fid, '    { %.6ff, %.6ff, %d, %.6ff }', ...
        U_slice(k), I_slice(k), int32(theta_slice(k)), omega_dirty_slice(k));
    if k < N_slice
        fprintf(fid, ',\n');
    else
        fprintf(fid, '\n');
    end
end

fprintf(fid, '}};\n');

fclose(fid);

fprintf('Done. Written %d samples to estimator_data.hpp / .cpp\n', N_slice);