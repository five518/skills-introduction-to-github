function [phi, phi_x, phi_xx, phi_xa, phi_aa] = terminal_cost(xf, a, p)
% TERMINAL_COST  Terminal cost with augmented-Lagrangian terminal constraint.
%
%   [phi, phi_x, phi_xx, phi_xa, phi_aa] = terminal_cost(xf, a, p)
%
%   The terminal cost is:
%     Phi(xf, a) = lambda^T * c(xf) + (rho/2) * ||c(xf)||^2
%
%   where the terminal constraint is c(xf) = xf - p.xf (reach target state).
%   This is the standard augmented-Lagrangian penalty formulation.
%
%   Additionally a free-time penalty is included:
%     Phi += Ra0 * a^2
%
%   Inputs
%     xf   – terminal state   (nx×1)
%     a    – normalised free flight time (scalar)
%     p    – parameter struct (uses p.xf, p.lambda_term, p.rho_term, p.Ra0)
%
%   Outputs
%     phi     – scalar terminal cost
%     phi_x   – (nx×1)  ∂Phi/∂xf
%     phi_xx  – (nx×nx) ∂²Phi/∂xf²   (needed for TPBVP boundary condition)
%     phi_xa  – (nx×1)  ∂²Phi/∂xf∂a  (zero for uncoupled terminal cost)
%     phi_aa  – scalar  ∂²Phi/∂a²
%
%   Augmented Lagrangian update (call externally after convergence):
%     lambda_new = lambda + rho * c(xf)
%
%   Reference: Chen et al., CJA 2025, Eqs. (16)–(18), Section 3.4.

nx  = length(xf);
Ra0 = p.Ra0;

c    = xf - p.xf;          % terminal constraint residual (nx×1)
lam  = p.lambda_term;      % Lagrange multiplier (nx×1)
rho  = p.rho_term;         % penalty factor (scalar)

% ── Augmented Lagrangian cost ─────────────────────────────────────────
phi = lam' * c + (rho/2) * (c' * c) + Ra0 * a^2;

% ── First derivatives ─────────────────────────────────────────────────
phi_x = lam + rho * c;    % (nx×1)

% ── Second derivatives ────────────────────────────────────────────────
phi_xx = rho * eye(nx);   % (nx×nx)
phi_xa = zeros(nx, 1);    % no xf-a coupling
phi_aa = 2 * Ra0;         % scalar

end
