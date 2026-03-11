# PDDP Implementation – Results Archive

> **中文说明**：本文档归档所有关键仿真数值结果，包括矩阵条件数、终端约束残差、收敛历史等调试信息，以及与论文（Chen et al., CJA 2025）的对标数据。

## Overview

This document archives all key numerical results from the PDDP hypersonic vehicle
trajectory optimisation implementation.

---

## Baseline Problem (Chen et al., CJA 2025)

### Problem Parameters

| Parameter | Value | Unit |
|-----------|-------|------|
| Initial altitude | 80 000 | m |
| Terminal altitude | 30 000 | m |
| Initial speed | 6 000 | m/s |
| Terminal speed | 1 800 | m/s |
| Initial FPA | −1 | deg |
| Terminal FPA | −5 | deg |
| Vehicle mass | 2 000 | kg |
| Reference area | 10.0 | m² |
| LGR nodes (N) | 30 | — |
| Max iterations | 30 | — |

### Non-Dimensionalisation Scales

| Quantity | Scale | Value |
|----------|-------|-------|
| Length | Re | 6.3781 × 10⁶ m |
| Velocity | √(μ/Re) | ≈ 7 905 m/s |
| Time | Re/V_scale | ≈ 807 s |
| Angle | 1 | rad |

---

## Case 0 – Nominal (No Perturbation)

> *To be filled after running `main_case0.m`*

| Metric | Value | Paper Reference |
|--------|-------|-----------------|
| Optimal flight time a_opt | TBD s | ~600 s |
| Terminal position error | TBD m | < 0.1 m |
| Terminal velocity error | TBD m/s | < 0.1 m/s |
| Iterations to converge | TBD | ≤ 5 (paper) |
| Final qiter | TBD | < 1e-4 |
| cond(D_LGR) | TBD | — |
| cond(As) at convergence | TBD | — |
| Solver time | TBD s | — |

### Numerical Debug Log (Case 0)

```
[To be populated after first run]
```

---

## Case 1 – Perturbed Aerodynamics (+20%)

> *To be filled after running `main_case1.m`*

| Metric | Value |
|--------|-------|
| aero_scale | 1.20 |
| Optimal flight time | TBD s |
| Terminal error | TBD |
| Iterations | TBD |

---

## Feedback Replay Results

> *To be filled after running `main_feedback.m`*

| Metric | Closed-Loop | Open-Loop |
|--------|-------------|-----------|
| Terminal error (2% IC perturb) | TBD | TBD |
| Feedback improvement factor | TBD× | — |

---

## Monte Carlo Robustness (N=200)

> *To be filled after running `monte_carlo_sim.m`*

| Metric | Closed-Loop | Open-Loop |
|--------|-------------|-----------|
| Mean terminal error | TBD | TBD |
| Std terminal error | TBD | TBD |
| Max terminal error | TBD | TBD |
| Success rate (err < 1e3) | TBD% | TBD% |

---

## Matrix Conditioning Summary

| Matrix | Expected Condition | Healthy Threshold |
|--------|--------------------|-------------------|
| D (LGR, N=30) | ~1e4–1e6 | < 1e10 |
| As (TPBVP system) | TBD | < 1e12 |
| G1 (H_xx) | TBD | — |
| Huu | ~1–10 | < 1e8 |

---

## Known Deviations from Paper

| Item | Current Implementation | Paper (Eq.) |
|------|----------------------|-------------|
| TPBVP-1 | Simplified (Vxx≈0) | Full Riccati (Eqs. 105–110) |
| Vxa update | Finite-difference approximation | Exact from TPBVP-1 solution |
| qiter | Norm ratio | Spectral radius (Eq. 124) |
| G1 (H_xx) | L_xx + Vx^T f_xx only | Includes f_x^T Vxx + Vxx f_x |

---

## Change Log

| Date | Version | Description |
|------|---------|-------------|
| 2026-03-11 | v0.1 | Initial implementation: all core files created |
