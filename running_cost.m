function [L, Lx, Lu, La, Lxx, Luu, Lxu, Lxa, Lua] = running_cost(x, u, a, params)
% RUNNING_COST  Quadratic running cost and derivatives.
%
%   [L, Lx, Lu, La, Lxx, Luu, Lxu, Lxa, Lua] = running_cost(x, u, a, params)
%
%   L(x,u,a) = (1/2) * u' * R * u
%
%   Paper Table 1:  R = diag([100, 100, 100])  (units: cost/N^2 or per
%   normalised thrust^2, depending on control definition).
%
%   Inputs:
%     x      - (nx x 1) state
%     u      - (nu x 1) control
%     a      - scalar flight time (not used in quadratic cost)
%     params - struct with field R (nu x nu positive definite)
%
%   Outputs:
%     L    - scalar running cost
%     Lx   - (nx x 1) gradient w.r.t. x
%     Lu   - (nu x 1) gradient w.r.t. u
%     La   - scalar gradient w.r.t. a
%     Lxx  - (nx x nx) Hessian w.r.t. x
%     Luu  - (nu x nu) Hessian w.r.t. u
%     Lxu  - (nx x nu) cross Hessian d^2L/(dx du)
%     Lxa  - (nx x 1) cross derivative d^2L/(dx da)
%     Lua  - (nu x 1) cross derivative d^2L/(du da)

R  = params.R;
nx = length(x);
nu = length(u);

L   = 0.5 * u' * R * u;
Lu  = R * u;
Luu = R;

% All other derivatives are zero for pure control-quadratic cost
Lx  = zeros(nx, 1);
La  = 0;
Lxx = zeros(nx, nx);
Lxu = zeros(nx, nu);
Lxa = zeros(nx, 1);
Lua = zeros(nu, 1);

end
