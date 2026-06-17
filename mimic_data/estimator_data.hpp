#pragma once
#include <array>
#include <cstdint>

struct estimator_sample_t {
    float   u;
    float   i;
    int32_t theta_ticks;
    float   omega_dirty;
};

constexpr uint32_t ESTIMATOR_N = 40000;

extern const std::array<estimator_sample_t, ESTIMATOR_N> estimator_data;

// ── initial conditions only — first sample of the slice ───────────────────
extern const int32_t ESTIMATOR_TICK_0;
extern const float   ESTIMATOR_THETA_MEAS_0;
extern const float   ESTIMATOR_OMEGA_MEAS_0;
extern const float   ESTIMATOR_CURRENT_MEAS_0;
