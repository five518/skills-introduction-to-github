function [phi, phi_x, phi_a, phi_xx, phi_xa, phi_aa] = terminal_cost(x, a, params)
% TERMINAL_COST  Terminal cost and second-order derivatives.
%
%   [phi, phi_x, phi_a, phi_xx, phi_xa, phi_aa] = terminal_cost(x, a, params)
%
%   The terminal cost captures the cost at the final time of the trajectory.
%   For the powered descent problem, terminal constraints (position and velocity
%   reaching the target) are handled via Lagrange multipliers in the TPBVP.
%   Any soft penalty on terminal state deviation can be included here.
%
%   For Case 0:  phi = (1/2) * (x - xf)' * Qf * (x - xf)  (soft landing penalty)
%   The hard terminal constraints C*x(tf) = cf are handled separately through
%   the multiplier mu in TPBVP 2.
%
%   For a pure Lagrange-multiplier formulation (paper convention):
%   phi = 0  (all terminal conditions enforced via multipliers),
%   but small diagonal Qf helps numerical conditioning.
%
%   Inputs:
%     x      - (nx x 1) state at terminal time
%     a      - scalar flight time
%     params - struct with fields:
%                xf     - (nx x 1) target terminal state
%                Qf     - (nx x nx) terminal cost weighting (set zeros for hard constraints)
%
%   Outputs:
%     phi    - scalar terminal cost
%     phi_x  - (nx x 1) gradient d(phi)/dx
%     phi_a  - scalar gradient d(phi)/da
%     phi_xx - (nx x nx) Hessian d^2(phi)/dx^2
%     phi_xa - (nx x 1) cross Hessian d^2(phi)/(dx da)
%     phi_aa - scalar Hessian d^2(phi)/da^2

xf = params.xf;
Qf = params.Qf;   % terminal soft penalty (can be zeros)
nx = length(x);

dx = x - xf;

phi    = 0.5 * dx' * Qf * dx;
phi_x  = Qf * dx;
phi_a  = 0;
phi_xx = Qf;
phi_xa = zeros(nx, 1);
phi_aa = 0;

end
