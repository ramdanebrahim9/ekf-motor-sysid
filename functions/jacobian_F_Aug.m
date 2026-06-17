%% ── STATE JACOBIAN ──────────────────────────────────────────────────────
% df/dx — mostly constant except F(2,2), the friction term, which depends
% on omega through the Stribeck model so it has to be recomputed every step.
function F = jacobian_F_Aug(x, omega)
    % Motor parameters
    R_m   = 1.438907;
    L_m   = 0.415e-3;
    BJ    = 6.895330;
    tcJ   = 117.827967;
    tsJ   = 104.736000;
    ws    = 5.0;
    eps_s = 0.5;
    tau_d = 0.1;
    omega = x(2);
    % sigma1
    sig1 = exp(-(omega^2) / (ws^2));
    % F(2,2) — the friction Jacobian term
    tanh_w  = tanh(omega / eps_s);
    F22     = ((tcJ - sig1*(tcJ-tsJ)) * (tanh_w^2 - 1)) / eps_s ...
              - BJ ...
              - (2*omega*tanh_w*sig1*(tcJ-tsJ)) / (ws^2);
    F = [0,  1,        0,        0;
         0,  F22,      0,        0;
         0,  0,       -R_m/L_m,  1/L_m;
         0,  0,        0,       -1/tau_d];
end