# PDDP Implementation – Next Steps

> **中文摘要**（研究规划简介）：本文档追踪 PDDP 超声速飞行器轨迹优化实现的所有研究与工程任务，包括数值调试、矩阵稳定性、无量纲化处理、闭环反馈回放、Monte Carlo 鲁棒性分析，以及后续的 TPBVP-1 完整实现、参数灵敏度扫描等。完整中文文档请参阅 [README_zh.md](README_zh.md)。

## Overview

This document tracks the planned research and engineering tasks for the
PDDP (Pseudospectral Differential Dynamic Programming) hypersonic vehicle
trajectory optimisation implementation based on Chen et al. (CJA 2025).

---

## Phase 1 – Core Implementation ✅ (Current)

- [x] `sim_params.m` – centralised parameter management with non-dimensionalisation
- [x] `lgr_points.m` – LGR nodes, weights, differentiation matrix with condition monitoring
- [x] `dynamics_model.m` – 3-DOF hypersonic vehicle EOM with complex-step Jacobians
- [x] `aero_model.m` – aerodynamic coefficients with perturbation scaling
- [x] `rotation_matrix.m` – body-to-inertial rotation utilities
- [x] `running_cost.m` – quadratic running cost and full derivative outputs
- [x] `terminal_cost.m` – augmented-Lagrangian terminal cost (φ_xx, φ_xa, φ_aa)
- [x] `hamiltonian_matrices.m` – G1–G6, g1–g3, Huu inverse, optimal control correction
- [x] `solve_scaled_linear_system.m` – robust solver with row/col equilibration, Tikhonov regularisation, condition monitoring
- [x] `pddp_solver.m` – full TPBVP-2 sparse assembly, feedback extraction (Ku, Ka), augmented-Lagrangian update, convergence criterion qiter
- [x] `main_case0.m` – nominal trajectory optimisation and visualisation
- [x] `main_case1.m` – perturbed aerodynamics case with Case 0 comparison
- [x] `main_feedback.m` – closed-loop feedback replay with perturbations
- [x] `monte_carlo_sim.m` – 200-sample Monte Carlo robustness analysis

---

## Phase 2 – Numerical Debug and Stability 🔄 (In Progress)

### 2.1 Matrix Conditioning Improvements
- [ ] Add explicit condition number logging for all key matrices (D, G1–G6, As, Huu) at every iteration
- [ ] Implement automatic node redistribution if LGR differentiation matrix becomes too ill-conditioned (N > 40)
- [ ] Improve G1 computation to include the Vxx propagation term (currently omitted in first-pass)
- [ ] Add cond(Huu) monitoring and tighter regularisation logic in `hamiltonian_matrices.m`

### 2.2 TPBVP-1 Full Implementation
- [ ] Assemble the complete TPBVP-1 system (Eqs. 105–110) for the sensitivity matrix X(s)
- [ ] Solve for K(s), M(s), A_sens, P_sens via the unified sparse format (Eq. 119)
- [ ] Use K(s) and X(s) to compute exact Vxa from each iteration: Vxa = K * X^{-1}
- [ ] Update Ku from exact Vxx formula: Ku = -Huu^{-1} * (G5 + fu^T * Vxx)

### 2.3 Non-Dimensionalisation Audit
- [ ] Verify all state/control scales are self-consistent across dynamics_model, running_cost, terminal_cost
- [ ] Add non-dimensionalisation unit tests (each variable should have component magnitudes ∈ [0.1, 10])
- [ ] Implement automatic scale detection if any component exceeds 10× the reference scale

### 2.4 Augmented Lagrangian Tuning
- [ ] Implement automatic rho_term doubling schedule (Bertsekas ALM)
- [ ] Add feasibility monitoring: print ||c(xf)||_2 at each iteration
- [ ] Support user-specified terminal constraint weights per state component

---

## Phase 3 – Algorithm Extensions

### 3.1 Full TPBVP-1 + TPBVP-2 Unified Solver
- [ ] Combine TPBVP-1 and TPBVP-2 into a single (2N*nx + nx)^2 sparse system
- [ ] Verify shared homogeneous matrix As is assembled correctly per Eq. (122)
- [ ] Validate with Case 0: expected convergence in ≤ 5 iterations, a_opt ≈ 600 s

### 3.2 Spectral Convergence Criterion
- [ ] Replace current norm-ratio qiter with the analytical spectral radius estimate (Eq. 124)
- [ ] Track spectral radius across iterations and flag super-linear vs. linear convergence

### 3.3 6-DOF Model Extension (Case 2)
- [ ] Extend state to 16 dimensions: add attitude quaternion (4) + angular rates (3) + mass (1)
- [ ] Implement moment equations and aerodynamic moment coefficients
- [ ] Add thrust vectoring control channels

---

## Phase 4 – Robustness and Sensitivity

### 4.1 Extreme Perturbation Experiments
- [ ] Run Monte Carlo with ±30% aero perturbation and compare CL vs. OL improvement
- [ ] Test with deliberately wrong initial conditions (10% perturbation)
- [ ] Document failure modes (when does feedback become insufficient?)

### 4.2 Parameter Sensitivity Analysis
- [ ] Batch sweep of R, Ra0, rho_term to quantify effect on convergence rate
- [ ] Batch sweep of N (LGR nodes: 10, 20, 30, 40) to study accuracy vs. cost trade-off
- [ ] Output: sensitivity tables for results.md

### 4.3 Online Re-Optimisation
- [ ] Implement warm-start from previous solution (for mid-flight replanning)
- [ ] Demonstrate re-convergence within 2–3 iterations after a large perturbation

---

## Phase 5 – Engineering Tools

### 5.1 Automated Simulation Management
- [ ] `run_all_cases.m` – batch runner for Cases 0, 1, 2 with auto-save
- [ ] `compare_cases.m` – load all case results and produce comparison plots
- [ ] `param_sweep.m` – structured parameter sweep with result archiving

### 5.2 Logging and Visualisation
- [ ] Structured log file output (CSV) with: iter, qiter, cond(As), term_err, a_opt
- [ ] Post-processing visualisation: altitude-range plot, Hamiltonian vs. time
- [ ] Animation of optimal trajectory on a 3-D globe

### 5.3 Code Quality
- [ ] Replace hardcoded `end` in `main_feedback.m` (remove stray `end` statement)
- [ ] Add input validation to all functions (check dimensions, NaN/Inf, bounds)
- [ ] Add inline `%TEST` comments for lightweight unit testing

---

## Phase 6 – Theory and Documentation

- [ ] Annotate each function with the exact paper equation it implements
- [ ] Write `theory_notes.md` summarising PDDP derivation with key equation references
- [ ] Document the non-dimensionalisation convention in detail
- [ ] Archive final results in `results.md` with comparison to paper Table 3 and Fig. 11

---

## Known Issues / Bugs

| ID | Description | Status |
|----|-------------|--------|
| B1 | `main_feedback.m` had a stray `end` at the bottom — fixed | Resolved |
| B2 | `pddp_solver.m` used illegal nested function `add_entry` inside loop — rewritten without nested functions | Resolved |
| B3 | `pddp_solver.m` TPBVP-1 not fully assembled (G1 missing Vxx term, Vxa only approximate) | Open |
| B4 | `hamiltonian_matrices.m` uses finite difference for Hessian (Vx^T * f_xx), which doubles cost vs complex-step Hessian | Low priority |

---

## References

- Chen et al., "Pseudospectral Differential Dynamic Programming for Hypersonic Trajectory Optimisation," *Chinese Journal of Aeronautics*, 2025.
- Garg et al., "A Unified Framework for the Numerical Solution of Optimal Control Problems Using Pseudospectral Methods," *Automatica*, 2010.
- Bertsekas, *Constrained Optimization and Lagrange Multiplier Methods*, 1982.
