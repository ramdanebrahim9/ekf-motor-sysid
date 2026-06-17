%% ── EKF CORRECTION STEP (REFERENCE / MATLAB) ────────────────────────────
% generic H, generic inv(S) — this is the reference implementation for
% validating the math. The optimized version, exploiting H = [I|0] to
% skip the actual matrix multiplies, lives in the embedded EKF C++ project.
function [x_est, P_est, K, S] = ekf_correct(x_pred, P_pred, H, z, h_func, R)
% Innovation covariance
PHT = P_pred * H';
S   = H * PHT + R;
% Kalman gain
K = PHT * inv(S);
% Residual
y = z - h_func(x_pred);
% State update
x_est = x_pred + K * y;
% Covariance update — Joseph form (numerically stable)
% n   = length(x_pred);
% I   = eye(n);
% IKH = I - K * H;
% P_est = IKH * P_pred * IKH' + K * R * K';
% Covariance update — simple form
P_est = (eye(length(x_pred)) - K * H) * P_pred;
end

%% ══════════════════════════════════════════════════════════════════════════
%% ── OPTIMIZED VERSION — PSEUDOCODE (implemented in the C++ EKF project) ──
%% ══════════════════════════════════════════════════════════════════════════
% EKF correct, optimized for H = [I3 | 0]  (theta/omega/i measured directly, d is not)
%
%   PHT       = P[:, 0:3]                       // H' is just a column-select, no multiply needed
%   S         = P[0:3, 0:3] + R                  // H*PHT keeps only the top-left 3x3 block of P
%   K         = PHT * inverse(S)                 // gain, but inverse is only 3x3 now instead of 4x4
%   residual  = z - x_pred[0:3]                  // h(x) IS the first 3 states, skip the function call
%   x_est     = x_pred + K * residual
%   IKH       = identity(4);  IKH[:, 0:3] -= K    // K*H only ever touches 3 of the 4 columns
%   P_est     = IKH * P_pred                      // simple form, not Joseph
%
% why: every place the textbook formula multiplies by H or H', that multiply
% is structurally just "take these 3 rows/cols" — so it's replaced by a slice
% instead of an actual matmul. Saves real cycles on the H750.
% simple-form covariance instead of Joseph: this system never gets ill-
% conditioned enough to need Joseph's extra stability, so it's skipped to
% avoid two more 4x4 multiplies per step. Joseph form kept commented in
% the .cpp as a fallback if that assumption ever stops holding.