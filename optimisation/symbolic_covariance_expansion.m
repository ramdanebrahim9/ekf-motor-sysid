clc; clear;

%% ── SYMBOLIC F_d AND P ───────────────────────────────────────────────────
% goal: expand F_d * P * F_d' symbolically once, offline, so the resulting
% scalar terms can be hardcoded straight into ekf_propagate_P.m — no real
% 4x4 matrix multiply left at runtime on the embedded side. this isn't
% about avoiding a matrix inverse (that's a separate thing, happens with
% S in ekf_correct) — this is just killing the matmul cost in predict.
syms f22 dt real
syms R_m L_m tau_d real positive

% F_d = I + F*dt — exploit sparsity, only 6 nonzero elements
f00  = 1;
f01  = dt;
f11  = 1 + f22*dt;
f22e = 1 - (R_m/L_m)*dt;
f23  = dt/L_m;
f33  = 1 - dt/tau_d;
F_d = [f00, f01, 0,    0;
       0,   f11, 0,    0;
       0,   0,   f22e, f23;
       0,   0,   0,    f33];

% P — symmetric 4x4, 10 unique elements
syms p00 p01 p02 p03 ...
     p11 p12 p13 ...
     p22 p23 ...
     p33 real
P = [p00, p01, p02, p03;
     p01, p11, p12, p13;
     p02, p12, p22, p23;
     p03, p13, p23, p33];

%% ── EXPAND F_d * P * F_d' ────────────────────────────────────────────────
P_pred = F_d * P * F_d';
P_pred = simplify(P_pred);
disp('P_pred = F_d * P * F_d-transpose:');
disp(P_pred)

%% ── PLUG IN MOTOR CONSTANTS — keep f22 and P symbolic ───────────────────
% substituting R_m/L_m/tau_d/dt collapses the algebra into the exact
% scalar expressions that ended up hardcoded in ekf_propagate_P.m
P_pred_num = subs(P_pred, ...
    [R_m, L_m, tau_d, dt], ...
    [1.438907, 0.415e-3, 0.1, 50e-6]);
P_pred_num = simplify(P_pred_num);
disp('P_pred with motor constants and dt substituted:');
disp(vpa(P_pred_num, 4))
