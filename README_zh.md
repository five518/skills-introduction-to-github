# PDDP 超声速飞行器轨迹优化

> **语言 / Language**: [English (README.md)](README.md) | 中文（本文件）

基于 **Chen 等人（CJA 2025）** 的论文，实现了 **伪谱微分动态规划（PDDP）** 算法，用于超声速滑翔飞行器的最优轨迹生成与闭环反馈律合成。

---

## 目录

1. [算法理论背景](#算法理论背景)
2. [文件结构](#文件结构)
3. [快速开始](#快速开始)
4. [参数说明](#参数说明)
5. [数值稳定性与无量纲化处理](#数值稳定性与无量纲化处理)
6. [仿真场景](#仿真场景)
7. [调试与监控](#调试与监控)
8. [研究规划](#研究规划)
9. [参考文献](#参考文献)

---

## 算法理论背景

### 核心思想

PDDP 方法将最优控制问题的求解分三个层次进行：

```
最优控制问题
    ↓  动态规划 (DP) 原理
值函数二阶近似 → 黎卡提型 TPBVP（两点边值问题）
    ↓  Legendre-Gauss-Radau (LGR) 伪谱离散化
大型稀疏矩阵方程组
    ↓  求解
最优反馈律 Ku(s)、Ka(s)
```

### 数学描述

**最优控制问题（自由终端时间）：**

$$\min_{u(\cdot),\, t_f} \; \Phi\bigl(x(t_f),\, t_f\bigr) + \int_0^{t_f} L\bigl(x(t),\, u(t)\bigr)\, dt$$

$$\text{s.t.} \quad \dot{x} = f(x, u), \quad x(0) = x_0$$

**时间归一化**（令 $s = t/t_f$，$a = t_f$）：

$$\frac{dx}{ds} = a \cdot f(x, u), \quad s \in [0, 1]$$

**PDDP 主循环：**

1. 在所有 LGR 节点处计算 Hamiltonian 二阶矩阵 $G_1\sim G_6$
2. 组装并求解 TPBVP-1（敏感度矩阵 $X(s)$、反馈核 $K(s)$）
3. 组装并求解 TPBVP-2（状态偏差 $\delta x$、伴随偏差 $\delta V_x$、时间偏差 $\delta a$）
4. 按 $u^*(s) = \bar{u}(s) + K_u(s)\,\delta x + K_a(s)\,\delta a$ 更新最优控制
5. 计算收敛准则 $q_\text{iter}$（Eq. 124），直至 $q_\text{iter} < q_\text{tol}$

---

## 文件结构

```
.
├── sim_params.m                 % 参数管理（含无量纲化尺度）
├── lgr_points.m                 % LGR 节点、权重、微分矩阵 D
├── dynamics_model.m             % 飞行器动力学方程（复步 Jacobian）
├── aero_model.m                 % 气动力系数模型
├── rotation_matrix.m            % 坐标变换矩阵
├── running_cost.m               % 阶段代价函数及全阶导数
├── terminal_cost.m              % 增广 Lagrangian 终端代价
├── hamiltonian_matrices.m       % Hamiltonian 所有矩阵（G1~G6、g1~g3）
├── solve_scaled_linear_system.m % 鲁棒缩放线性系统求解器
├── pddp_solver.m                % PDDP 核心求解器（主循环）
├── main_case0.m                 % Case 0：标称仿真入口
├── main_case1.m                 % Case 1：气动扰动仿真入口
├── main_feedback.m              % 闭环反馈回放仿真
├── monte_carlo_sim.m            % Monte Carlo 鲁棒性分析
├── next_steps.md                % 研究规划（英文）
├── results.md                   % 仿真结果归档（英文）
└── README_zh.md                 % 本文件（中文文档）
```

---

## 快速开始

### 环境要求

- MATLAB R2019b 或更高版本
- 无需额外工具箱（使用内置 `sparse`、`eig`、`lu` 等）

### 运行 Case 0（标称轨迹优化）

```matlab
% 在 MATLAB 命令行中运行：
cd /path/to/repo
main_case0
```

**预期输出：**
```
========== PDDP Solver (Case 0) ==========
[lgr_points] N=30  cond(D)=x.xxxe+xx
[pddp] LGR grid: N=30, cond(D)=x.xxxe+xx
[pddp] iter= 1: qiter=x.xxxxe+xx  |dx|=x.xxxe+xx  |da|=x.xxxe+xx
...
[pddp] CONVERGED at iter=xx (qiter=x.xxxxe-xx)
[pddp] Final terminal error: x.xxxxe+xx  a_opt=xxx.xxxx s  iter=xx
============================================
```

### 运行闭环反馈回放

```matlab
main_case0       % 先生成标称解（保存到 case0_result.mat）
main_feedback    % 再运行闭环回放
```

### 运行 Monte Carlo 鲁棒性分析

```matlab
main_case0       % 先生成标称解
monte_carlo_sim  % 运行 200 次随机扰动仿真
```

---

## 参数说明

### 主要参数（`sim_params.m`）

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `p.N` | 30 | LGR 配点数量 |
| `p.a0` | 600 s | 飞行时间初始猜测 |
| `p.max_iter` | 30 | 最大迭代次数 |
| `p.q_tol` | 1e-4 | 收敛准则阈值 |
| `p.R` | diag([100,100]) | 控制代价权重矩阵 |
| `p.Ra0` | 1 | 飞行时间惩罚系数 |
| `p.rho_term` | 10 | 增广 Lagrangian 惩罚因子初值 |
| `p.reg_eps` | 1e-8 | Tikhonov 正则化下界 |
| `p.aero_scale` | 1.0 | 气动系数扰动倍数 |
| `p.mass_scale` | 1.0 | 质量扰动倍数 |

### 状态向量（6 维）

| 分量 | 符号 | 物理意义 | 单位 |
|------|------|---------|------|
| `x(1)` | $r$ | 地心距离 | m |
| `x(2)` | $\theta$ | 经度 | rad |
| `x(3)` | $\phi$ | 纬度 | rad |
| `x(4)` | $V$ | 飞行速度 | m/s |
| `x(5)` | $\gamma$ | 弹道倾角 | rad |
| `x(6)` | $\psi$ | 航迹方位角 | rad |

### 控制向量（2 维）

| 分量 | 符号 | 物理意义 | 范围 |
|------|------|---------|------|
| `u(1)` | $\alpha$ | 攻角 | [−5°, 25°] |
| `u(2)` | $\sigma$ | 倾侧角 | [−85°, 85°] |

### Case 对应关系

| Case | `aero_scale` | `mass_scale` | 用途 |
|------|-------------|-------------|------|
| 0 | 1.00 | 1.00 | 标称轨迹优化 |
| 1 | 1.20 | 1.00 | 气动 +20% 扰动 |
| 2 | 0.80 | 1.05 | 气动 −20% + 质量 +5% 扰动 |

---

## 数值稳定性与无量纲化处理

### 无量纲化尺度

所有求解器内部计算均在无量纲化坐标下进行：

| 量 | 参考尺度 | 典型值 |
|---|---------|-------|
| 长度（半径、高度） | $R_e = 6.3781 \times 10^6$ m | — |
| 速度 | $V_\text{ref} = \sqrt{\mu/R_e} \approx 7905$ m/s | — |
| 时间 | $t_\text{ref} = R_e / V_\text{ref} \approx 807$ s | — |
| 角度 | 1 rad | — |

**变量缩放方式：**
```matlab
x_nd = x_phys ./ p.nd.state_scale;   % 无量纲化
u_nd = u_phys ./ p.nd.control_scale;
a_nd = a_phys  / p.nd.time_scale;
% 恢复物理量：
x_phys = x_nd .* p.nd.state_scale;
```

### 矩阵病态性监控

每次迭代均输出以下条件数信息：

| 矩阵 | 说明 | 健康阈值 |
|------|------|---------|
| $D$（LGR 微分矩阵） | 在 `lgr_points` 中计算并打印 | < 1e10 |
| $A_s$（TPBVP 大型稀疏矩阵） | 在 `solve_scaled_linear_system` 中打印 | < 1e12 |
| $H_{uu}$（控制 Hessian） | 在 `hamiltonian_matrices` 中正则化 | 正定 |

### 正则化机制

1. **行列均衡缩放**：`solve_scaled_linear_system` 自动对矩阵进行行/列最大值归一化
2. **Tikhonov 正则化**：当 `rcond(A_s) < reg_eps` 时，自动添加 $\varepsilon I$ 并逐步加倍
3. **$H_{uu}$ 正定保证**：通过 Cholesky 分解检测，失败时自动补偿最小特征值

### 增广 Lagrangian 终端约束

终端代价：
$$\Phi(x_f, a) = \lambda^T c(x_f) + \frac{\rho}{2}\|c(x_f)\|^2 + R_{a0}\,a^2$$

乘子更新（每次迭代后自动执行）：
$$\lambda \leftarrow \lambda + \rho \cdot c(x_f), \quad \rho \leftarrow \min(2\rho,\, 10^5)$$

---

## 仿真场景

### Case 0：标称最优轨迹

| 初始条件 | 值 |
|---------|---|
| 初始高度 | 80 000 m |
| 初始速度 | 6 000 m/s |
| 初始弹道倾角 | −1° |
| 初始航迹方位角 | 90° |

| 终端条件（目标） | 值 |
|---------------|---|
| 终端高度 | 30 000 m |
| 终端经度 | 5° |
| 终端速度 | 1 800 m/s |
| 终端弹道倾角 | −5° |

### Case 1：气动扰动

在 Case 0 基础上，升阻力系数均乘以 1.20（+20% 气动不确定性），验证算法对气动模型误差的鲁棒性。

### 闭环反馈回放

使用 PDDP 提取的线性反馈律：
$$u^*(x,a) = \bar{u}(s) + K_u(s)\bigl(x - \bar{x}(s)\bigr) + K_a(s)(a - \bar{a})$$

从带 2% 随机初始偏差的状态出发，通过 RK4 积分验证反馈律的纠偏能力。

### Monte Carlo 分析

| 扰动源 | 范围 |
|--------|------|
| 气动系数扰动 | ±15%（均匀分布） |
| 质量扰动 | ±5%（均匀分布） |
| 初始状态扰动 | ±2%（逐分量，均匀分布） |
| 仿真样本数 | 200 次 |

---

## 调试与监控

### 开启详细输出

```matlab
p = sim_params(0);
p.verbose = true;    % 开启逐节点调试输出
result = pddp_solver(p);
```

### 关键输出字段

```matlab
result.iter         % 实际迭代次数
result.qiter        % 每次迭代的收敛判据 q_iter 历史
result.term_err     % 终端约束残差（物理量，m/s/rad）
result.a_opt        % 最优飞行时间 [s]
result.info.cond_D  % LGR 微分矩阵条件数
result.info.sol_info.cond_orig   % 最后一次线性系统的条件数
result.info.sol_info.reg_eps     % 最后一次使用的正则化量
result.info.rho_term             % 最终增广 Lagrangian 惩罚因子
```

### 常见问题排查

| 现象 | 可能原因 | 解决建议 |
|------|---------|---------|
| `qiter` 不收敛 | LGR 节点数太少或初始猜测差 | 减小 `p.N` 或改善 `p.a0` |
| 终端误差大 | `rho_term` 太小 | 增大 `p.rho_term` 初值（如 100）|
| `cond(As)` > 1e12 | 无量纲化比例不匹配 | 检查 `p.nd.state_scale` 与状态量级是否一致 |
| 求解器报警 `Huu regularised` | 控制 Hessian 非正定 | 增大 `p.reg_eps`（如 1e-6）|

---

## 研究规划

详见 [`next_steps.md`](next_steps.md)（英文）。主要阶段：

- **Phase 2**：完整 TPBVP-1 实现（精确灵敏度矩阵 $X(s)$、Vxa）
- **Phase 3**：谱收敛判据（Eq. 124 精确谱半径形式）
- **Phase 4**：极端扰动实验与参数灵敏度批量扫描
- **Phase 5**：自动化批量仿真管理与可视化工具

---

## 参考文献

1. Chen 等, "Pseudospectral Differential Dynamic Programming for Hypersonic Trajectory Optimisation," *Chinese Journal of Aeronautics*, 2025.
2. Garg 等, "A Unified Framework for the Numerical Solution of Optimal Control Problems Using Pseudospectral Methods," *Automatica*, 46(11), 2010.
3. Bertsekas, *Constrained Optimization and Lagrange Multiplier Methods*, Academic Press, 1982.

---

## 许可证

[MIT License](LICENSE)
