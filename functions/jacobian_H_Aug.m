%% ── MEASUREMENT JACOBIAN ────────────────────────────────────────────────
% dh/dx — h(x) just picks out [theta; omega; i] from the state, so H is
% constant: linear measurement model, no need to recompute every step.
function H = jacobian_H_Aug()
    H = [1, 0, 0, 0;
         0, 1, 0, 0;
         0, 0, 1, 0];
end