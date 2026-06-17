%% ── PROCESS NOISE (Q) ─────────────────────────────────────────────────
% theta/omega process noise are fixed — the encoder/RK4 model for those
% two states is trusted about the same regardless of operating point.
% current process noise (q_i) is scheduled on V instead, since the model
% mismatch in the current dynamics isn't flat across the voltage range —
% some regions track the real plant better than others.
% d (disturbance) gets a fixed small variance — it's a slow random-walk
% term, not something that needs to track V.
function Q = get_Q(V)
    V_table = [1,     2,     3,     4,     5,     6.5,   7.5,   8.5,   9,      10   ];
    Q_table = [0.025, 0.025, 0.025, 0.025, 0.022, 0.033, 0.03, 0.033, 0.0255, 0.018] * 0.45;
    V_clamped = min(max(V, V_table(1)), V_table(end));
    q_i = interp1(V_table, Q_table, V_clamped, 'linear');
    q_d = 0.01;
    Q = diag([1e-8,    % theta   — variance directly
              1e-4,    % omega   — variance directly
              q_i^2,   % i       — adaptive, squared std
              q_d^2]); % d       — squared std
end