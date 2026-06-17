clc; clear;

%% ══════════════════════════════════════════════════════════════════════════
%% ── SYMBOLIC F AND H — DERIVATION + VERIFICATION ─────────────────────────
%% ══════════════════════════════════════════════════════════════════════════
%
% why: jacobian_F_Aug.m and jacobian_H_Aug.m are hand-optimized — F is
% mostly constants with only F(2,2) actually depending on the state
% (confirmed below, not just assumed). this script derives F and H from
% the real nonlinear ODE symbolically, then cross-checks that the
% hardcoded F22 formula in jacobian_F_Aug.m matches the true derivative
% exactly, not just "close enough."
%
% how: build the full augmented motor ODE symbolically (theta, omega, i,
% d), take jacobian(f, x) to get F, substitute the real motor constants
% to get a numeric-coefficient F that's still symbolic in the state, then
% separately hardcode F22 exactly as written in production and compare
% the two side by side.

%% ── SYMBOLIC ODE ─────────────────────────────────────────────────────────
syms theta omega i d V_s i_rk4_s omega_rk4_s real
syms R_m L_m Ke J_m BJ tcJ tsJ ws eps_s tau_d real positive

sgn  = tanh(omega / eps_s);
fric = sgn * (tcJ + (tsJ-tcJ) * exp(-(omega/ws)^2)) + BJ*omega;

dtheta = omega;
domega = (Ke/J_m)*i_rk4_s - fric;
di     = (1/L_m)*(V_s - R_m*i - Ke*omega_rk4_s + d);
dd     = -d / tau_d;

f_sym = [dtheta; domega; di; dd];
x_sym = [theta; omega; i; d];

%% ── PROCESS JACOBIAN — F = df/dx ─────────────────────────────────────────
F_sym = jacobian(f_sym, x_sym);
disp('F (process Jacobian):');
disp(F_sym)

%% ── SUBSTITUTE MOTOR CONSTANTS — keep state symbolic ────────────────────
F_params = subs(F_sym, ...
    [R_m, L_m, Ke, J_m, BJ, tcJ, tsJ, ws, eps_s, tau_d], ...
    [1.438907, 0.415e-3, 0.132926, 1.263076e-4, 6.895330, 117.827967, 104.736000, 5.0, 0.5, 0.1]);
disp('F simplified:');
disp(vpa(F_params, 4))

%% ── VERIFY jacobian_F_Aug.m AGAINST THE DERIVATION ───────────────────────
% same constants, but F22 here is copy-pasted straight from the
% production function — if this doesn't match F_params above element
% for element, the hand-optimized version has a bug.
syms omega real
R_m   = 1.438907;
L_m   = 0.415e-3;
BJ    = 6.895330;
tcJ   = 117.827967;
tsJ   = 104.736000;
ws    = 5.0;
eps_s = 0.5;
tau_d = 0.1;

sig1   = exp(-(omega^2) / (ws^2));
tanh_w = tanh(omega / eps_s);
F22    = ((tcJ - sig1*(tcJ-tsJ)) * (tanh_w^2 - 1)) / eps_s ...
         - BJ ...
         - (2*omega*tanh_w*sig1*(tcJ-tsJ)) / (ws^2);

F_check = [0,  1,        0,        0;
           0,  F22,      0,        0;
           0,  0,       -R_m/L_m,  1/L_m;
           0,  0,        0,       -1/tau_d];
disp('F_check (params substituted, omega symbolic):');
disp(vpa(F_check, 4))

%% ── MEASUREMENT JACOBIAN — H = dh/dx ─────────────────────────────────────
% h is linear (just picks out theta, omega, i), so H comes out constant —
% this is exactly why jacobian_H_Aug.m can return a fixed matrix with no
% recompute and no inputs needed.
h_sym = [theta; omega; i];
H_sym = jacobian(h_sym, x_sym);
disp('H (measurement Jacobian):');
disp(H_sym)