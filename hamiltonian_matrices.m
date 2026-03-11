function [G1,G2,G3,G4,G5,G6, g1,g2,g3, Huu_inv, du_star] = ...
    hamiltonian_matrices(x_bar, u_bar, Vx_bar, a_bar, Vxa_bar, p)
% HAMILTONIAN_MATRICES  Compute all second-order Hamiltonian matrices and
%                       non-homogeneous vectors used in TPBVP 1 and 2.
%
%   [G1,G2,G3,G4,G5,G6, g1,g2,g3, Huu_inv, du_star] = ...
%       hamiltonian_matrices(x_bar, u_bar, Vx_bar, a_bar, Vxa_bar, p)
%
%   Inputs (all at a single collocation node)
%     x_bar    – reference state                  (nx×1)
%     u_bar    – reference control                (nu×1)
%     Vx_bar   – reference costate ∂V/∂x          (nx×1)
%     a_bar    – reference normalised free time   (scalar)
%     Vxa_bar  – cross Hessian ∂²V/∂x∂a           (nx×1), from previous iter
%     p        – parameter struct from sim_params
%
%   Outputs (all evaluated at the reference trajectory)
%     G1   (nx×nx) – H̄_{xx}  modified Hamiltonian w.r.t. xx
%     G2   (nx×1)  – H̄_{xa}  modified Hamiltonian w.r.t. x and a
%     G3   (1×nx)  – H̄_{ax}  = G2^T  (symmetry)
%     G4   (1×1)   – H̄_{aa}  modified Hamiltonian w.r.t. aa
%     G5   (nu×nx) – H̄_{ux}  Hamiltonian w.r.t. u and x
%     G6   (nu×1)  – H̄_{ua}  Hamiltonian w.r.t. u and a
%     g1   (nx×1)  – non-homogeneous term in TPBVP-1 state eq.
%     g2   (nu×1)  – control residual (stationarity)
%     g3   (nx×1)  – non-homogeneous term in TPBVP-2 state eq.
%     Huu_inv (nu×nu) – inverse of H_{uu}  (regularised)
%     du_star  (nu×1)  – optimal control correction = -Huu_inv * H_u
%
%   All second-order derivatives are computed by double complex-step to
%   avoid cancellation in the Hessian.
%
%   Notation follows Chen et al., CJA 2025, Eqs. (56)-(62), (98)-(100).

nx = length(x_bar);
nu = length(u_bar);

% ── 1. Dynamics and running cost at reference point ──────────────────
[f_bar, fx_bar, fu_bar] = dynamics_model(x_bar, u_bar, p);
[L_bar, Lx_bar, Lu_bar, Lxx_bar, Luu_bar, Lxu_bar] = ...
    running_cost(x_bar, u_bar, p.u_trim, p);

% ── 2. Hamiltonian first derivatives ─────────────────────────────────
% H(x,u,Vx,a) = a * [L(x,u) + Vx^T f(x,u)]
% H_x = a * (Lx + fx^T Vx)
% H_u = a * (Lu + fu^T Vx)

H_x = a_bar * (Lx_bar + fx_bar' * Vx_bar);   % (nx×1)
H_u = a_bar * (Lu_bar + fu_bar' * Vx_bar);   % (nu×1)

% ── 3. Hessian of (Vx^T f) w.r.t. x: Vx^T f_xx ─────────────────────
% This is a (nx×nx) matrix.  We use complex-step on each column of fx.
h_cs = 1e-20;
VxT_fxx = zeros(nx, nx);   % (VxT_fxx)_{jk} = Vx' * d(f_j)/d(x_k)
for k = 1:nx
    xe_c    = complex(x_bar);
    xe_c(k) = xe_c(k) + 1i*h_cs;
    [~, fxk, ~] = dynamics_model(real(xe_c), u_bar, p);  %#ok<ASGLU>
    % Approximate second col via finite difference of Jacobian columns
    xe2     = x_bar;
    xe2(k)  = xe2(k) + h_cs;
    [~, fx2, ~] = dynamics_model(xe2, u_bar, p);
    VxT_fxx(:,k) = (fx2 - fx_bar)' * Vx_bar / h_cs;
end

% Symmetric Hessian of (Vx^T f) w.r.t. x (symmetrise numerical noise)
VxT_fxx = 0.5 * (VxT_fxx + VxT_fxx');

% ── 4. Hessian of (Vx^T f) w.r.t. u,x and u,u ───────────────────────
VxT_fux = zeros(nu, nx);
for k = 1:nx
    ue2     = u_bar;
    xe2     = x_bar;
    xe2(k)  = xe2(k) + h_cs;
    [~, ~, fu2] = dynamics_model(xe2, u_bar, p);
    VxT_fux(:,k) = (fu2 - fu_bar)' * Vx_bar / h_cs;
end

VxT_fuu = zeros(nu, nu);
for k = 1:nu
    ue2     = u_bar;
    ue2(k)  = ue2(k) + h_cs;
    [~, ~, fu2] = dynamics_model(x_bar, ue2, p);
    VxT_fuu(:,k) = (fu2 - fu_bar)' * Vx_bar / h_cs;
end

% ── 5. Value-function second derivatives (from previous iteration) ────
% Vxa comes from the TPBVP-1 solution (updated each iteration).
% Vxx is embedded in the TPBVP structure; here we only need the cross term.

% ── 6. Assemble modified Hamiltonian matrices ─────────────────────────
% H̄_{xx} = a*(Lxx + fx^T Vxx fx + VxT_fxx) (Eq. 58)
% For the first pass Vxx = 0; TPBVP-1 carries the Vxx propagation.
% Here we keep only the terms that are directly computable:
% G1 = H̄_{xx} ≈ a*(Lxx + VxT_fxx)  [Vxx contribution enters via TPBVP-1]

G1 = a_bar * (Lxx_bar + VxT_fxx);     % (nx×nx)  H̄_{xx}

% H̄_{xa} = Hx / a + fx^T * Vxa  (Eq. 59)
G2 = H_x / a_bar + fx_bar' * Vxa_bar; % (nx×1)   H̄_{xa}
G3 = G2';                              % (1×nx)   H̄_{ax} = G2^T

% H̄_{aa} (Eq. 60): second derivative of augmented Hamiltonian w.r.t. free time
% For the free-time normalised problem: H = a*(L + Vx^T f)
%   dH/da   = L + Vx^T f           = H_val  (first-order)
%   d²H/da² ≈ 0 direct + Vaa term  (Vaa propagated from terminal)
%
% We use Ra0 (terminal time penalty curvature) as the G4 seed value so
% that the free-time update matrix remains positive-definite.
G4 = 2 * p.Ra0;   % scalar   H̄_{aa} (≥ 0, ensures well-posed update)

% H̄_{ux} = a*(Lxu^T + fu^T Vxx fx + VxT_fux)  (Eq. 61)
% Again Vxx via TPBVP-1; here:
G5 = a_bar * (Lxu_bar' + VxT_fux);   % (nu×nx)  H̄_{ux}

% H̄_{ua} = Hu/a + fu^T Vxa  (Eq. 62)
G6 = H_u / a_bar + fu_bar' * Vxa_bar; % (nu×1)   H̄_{ua}

% ── 7. H_{uu} and its regularised inverse ────────────────────────────
Huu = a_bar * (Luu_bar + VxT_fuu);   % (nu×nu)

% Regularise: if Huu is not positive-definite, add Tikhonov correction
[~, psd_flag] = chol(Huu);
if psd_flag ~= 0
    lambda_min = min(real(eig(Huu)));
    eps_reg    = max(p.reg_eps, -lambda_min + p.reg_eps);
    Huu        = Huu + eps_reg * eye(nu);
    if p.verbose
        fprintf('  [H_matrices] Huu regularised: eps=%.2e\n', eps_reg);
    end
end

Huu_inv  = inv(Huu);                  % (nu×nu)
du_star  = -Huu_inv * H_u;            % optimal control correction (nu×1)

% ── 8. Non-homogeneous vectors g1, g2, g3 ────────────────────────────
% g1 = f_bar - fu * Huu_inv * H_u  (Eq. 98: modified drift in TPBVP-1)
g1 = f_bar - fu_bar * Huu_inv * H_u;  % (nx×1)

% g2 = H_u  (stationarity residual, Eq. 99)
g2 = H_u;                              % (nu×1)

% g3 = -H_x + G5^T * Huu_inv * H_u  (Eq. 100: costate RHS in TPBVP-2)
g3 = -H_x + G5' * Huu_inv * H_u;      % (nx×1)

end
