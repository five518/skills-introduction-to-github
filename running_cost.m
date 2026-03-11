function [L, Lx, Lu, Lxx, Luu, Lxu] = running_cost(x, u, u_ref, p)
% RUNNING_COST  Quadratic running (stage) cost and derivatives.
%
%   [L, Lx, Lu, Lxx, Luu, Lxu] = running_cost(x, u, u_ref, p)
%
%   Cost:  L(x,u) = (u - u_ref)^T * R * (u - u_ref)
%
%   The cost is purely control-quadratic (no explicit state penalty in the
%   running cost; terminal cost handles the endpoint accuracy).
%
%   Inputs
%     x      – current state  (nx×1)
%     u      – current control (nu×1)
%     u_ref  – reference control (nu×1), typically zero or trim
%     p      – parameter struct (uses p.R)
%
%   Outputs
%     L      – scalar cost
%     Lx     – (nx×1) partial w.r.t. x  (always zero here)
%     Lu     – (nu×1) partial w.r.t. u
%     Lxx    – (nx×nx) second partial w.r.t. x  (zero)
%     Luu    – (nu×nu) second partial w.r.t. u  = 2*R
%     Lxu    – (nx×nu) cross partial            (zero)
%
%   Reference: Chen et al., CJA 2025, Eq. (15).

nx = length(x);
nu = length(u);
R  = p.R;

du = u - u_ref;
L  = du' * R * du;

Lx  = zeros(nx, 1);
Lu  = 2 * R * du;

Lxx = zeros(nx, nx);
Luu = 2 * R;
Lxu = zeros(nx, nu);

end
