%% ── EKF PREDICT (OPTIMIZED) ─────────────────────────────────────────────
% same predict step as the reference version below, just routed through
% the scalar-expanded covariance propagation instead of the full
% F_d*P*F_d' + Q matrix multiply — see ekf_propagate_P.m for the math.
function [x_pred, P_pred] = ekf_predict(x, P, F, Q, f_func, Ts)
% State propagation
x_pred = f_func(x, Ts);
% extract f11 — the only dynamic element of F_d
f11 = 1 + F(2,2) * Ts;
% fast scalar covariance propagation
P_pred = ekf_propagate_P(P, f11, Q, Ts);
end

%% ── REFERENCE VERSION — full matrix form, kept for comparison ──────────
% function [x_pred, P_pred] = ekf_predict(x, P, F, Q, f_func, Ts)
% State propagation — via passed model function
% x_pred = f_func(x, Ts);
% Discretize Jacobian — first order (Euler)
% F_d = eye(size(F)) + F * Ts;
% Covariance propagation with discrete Jacobian
% P_pred = F_d * P * F_d' + Q;
% end