%% ── OPTIMIZED COVARIANCE PROPAGATION ────────────────────────────────────
% scalar-expanded replacement for the textbook P_pred = F_d*P*F_d' + Q.
% F_d only has one entry that actually depends on the state (f11, the
% current-row term), so the full 4x4 matmul collapses into a handful of
% scalar terms — expressions below were worked out via symbolic expansion
% offline and hardcoded here, no matrix ops left at runtime.

function P_pred = ekf_propagate_P(P, f11, Q, Ts)

R_m   = 1.438907;
L_m   = 0.415e-3;
tau_d = 0.1;
dt    = Ts;

dt2      = dt * dt;
dt_Lm    = dt / L_m;
dt_taud  = dt / tau_d;

% ── sigmas ────────────────────────────────────────────────────────────────
s5 = (R_m * dt / L_m) - 1;                      % Rm*dt/Lm - 1
s4 = P(2,3)*s5 - dt_Lm*P(2,4);                  % p12*s5 - dt/Lm*p13
s3 = P(3,4)*s5 - dt_Lm*P(4,4);                  % p23*s5 - dt/Lm*p33
s2 = (P(1,2) + dt*P(2,2)) * f11;                % (p01 + dt*p11)*f11
s1 = -P(2,4) * f11 * (dt_taud - 1);             % -p13*f11*(dt/tau-1)

% ── upper triangle ────────────────────────────────────────────────────────
P_pred = zeros(4,4);

P_pred(1,1) = P(2,2)*dt2 + 2*P(1,2)*dt + P(1,1);
P_pred(1,2) = s2;
P_pred(1,3) = dt_Lm*(P(1,4) + dt*P(2,4)) - (P(1,3) + dt*P(2,3))*s5;
P_pred(1,4) = -(P(1,4) + dt*P(2,4)) * (dt_taud - 1);

P_pred(2,2) = P(2,2) * f11^2;
P_pred(2,3) = f11 * (L_m*P(2,3) + dt*P(2,4) - R_m*dt*P(2,3)) / L_m;
P_pred(2,4) = s1;

P_pred(3,3) = s5*(P(3,3)*s5 - dt_Lm*P(3,4)) - dt_Lm*s3;
P_pred(3,4) = s3*(dt_taud - 1);

P_pred(4,4) = P(4,4) * (dt_taud - 1)^2;

% ── symmetrise + Q ────────────────────────────────────────────────────────
P_pred = P_pred + P_pred' - diag(diag(P_pred));
P_pred = P_pred + Q;

end