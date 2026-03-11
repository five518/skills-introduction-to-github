function [G1,G2,G3,G4,G5,G6, g1,g2,g3, Hu, Huu_inv] = ...
         hamiltonian_matrices(x_ref, u_ref, a_ref, Vx_ref, Va_ref, Vxx_ref, Vxa_ref, params)
% HAMILTONIAN_MATRICES  Compute the G matrices and non-homogeneous vectors
%   for the PDDP TPBVP equations (paper Eqs. 75-80, 98-100).
%
%   [G1,G2,G3,G4,G5,G6, g1,g2,g3, Hu, Huu_inv] = ...
%       hamiltonian_matrices(x_ref, u_ref, a_ref, Vx_ref, Va_ref, Vxx_ref, Vxa_ref, params)
%
%   G matrices (homogeneous part of reduced dynamics, Eqs. 75-80):
%     G1 = fx  - fu * inv(Huu) * H̄xu'
%     G2 = fu  * inv(Huu) * fu'           (positive semi-definite)
%     G3 = H̄xx - H̄xu * inv(Huu) * H̄xu'   (>= 0 if Huu > 0)
%     G4 = fa  - fu * inv(Huu) * H̄ua
%     G5 = H̄xa - H̄xu * inv(Huu) * H̄ua    (sign: -H̄xa + ...)
%     G6 = H̄aa - H̄ua' * inv(Huu) * H̄ua
%
%   Note: the problem statement uses -G3, -G5 on the RHS; the G definitions
%   here keep the positive-definite convention (G3 >= 0).
%
%   Non-homogeneous vectors (Eqs. 98-100):
%     g1 = -G1*x̄ - G2*V̄x' - G4*ā  +  f  - fu*inv(Huu)*Hu'
%     g2 = +G3*x̄ - G1'*V̄x' + G5*ā  -  H̄x' + H̄xu*inv(Huu)*Hu'
%     g3 = +G5'*x̄ - G4'*V̄x' - G6*ā  - H̄a  + H̄ua'*inv(Huu)*Hu'
%
%   Double-bar Hamiltonian matrices (Eqs. 58-62):
%     H̄xu = Hxu + Vxx * fu
%     H̄ua = Hua + fu' * Vxa
%     H̄xx = Hxx + fx' * Vxx + Vxx * fx        (ignores Vxxx term)
%     H̄xa = Hxa + Vxx * fa                     (ignores Vxxa term)
%     H̄aa = Haa + fa' * Vxa + Vxa' * fa        (ignores Vxaa term)
%
%   Raw Hamiltonian matrices (Eqs. 48-57):
%     H   = L + Vx * f
%     Hx  = Lx + Vx * fx
%     Hu  = Lu + Vx * fu           (stationarity residual)
%     Ha  = La + Vx * fa
%     Hxx = Lxx + Vx_tensor * fxx  ≈ Lxx  (ignoring Vx*fxx, or use finite diff)
%     Huu = Luu                    (for linear-in-control dynamics, fuu=0)
%     Hxu = Lxu + Vx_tensor * fxu ≈ Lxu  (≈ 0 for separable cost)
%     Hua = Lua + Vx_tensor * fua ≈ Lua   (≈ 0 for separable cost)
%     Hxa = Lxa + Vx_tensor * fxa ≈ Lxa   (≈ 0)
%     Haa = Laa + Vx_tensor * faa ≈ Laa   (≈ 0 for time-scaling)
%
%   Inputs:
%     x_ref   - (nx x 1)    reference state
%     u_ref   - (nu x 1)    reference control
%     a_ref   - scalar      reference flight time
%     Vx_ref  - (1 x nx)    costate row vector  (value function gradient w.r.t. x)
%     Va_ref  - scalar      value function gradient w.r.t. a
%     Vxx_ref - (nx x nx)   value function Hessian w.r.t. x  (0 on first iter)
%     Vxa_ref - (nx x 1)    value function cross Hessian d²V/(dx da) (0 on first iter)
%     params  - struct from sim_params (contains R, g0, Isp, etc.)
%
%   Outputs:
%     G1      - (nx x nx)
%     G2      - (nx x nx)  positive semi-definite
%     G3      - (nx x nx)  positive semi-definite
%     G4      - (nx x 1)
%     G5      - (nx x 1)
%     G6      - scalar
%     g1      - (nx x 1)   non-homogeneous for state ODE
%     g2      - (nx x 1)   non-homogeneous for costate ODE
%     g3      - scalar      non-homogeneous for time-sensitivity ODE
%     Hu      - (nu x 1)   Hamiltonian gradient w.r.t. u (stationarity residual)
%     Huu_inv - (nu x nu)  inverse of Huu

nx = length(x_ref);
nu = length(u_ref);

% --- Use column vector convention for Vx (1×nx stored as nx×1 internally) ---
if size(Vx_ref, 1) == 1
    Vx_col = Vx_ref';   % (nx x 1)
else
    Vx_col = Vx_ref;
end

% =========================================================================
% 1. Dynamics Jacobians
% =========================================================================
[f_val, fx, fu, fa, fxx_Vx] = dynamics_model(x_ref, u_ref, a_ref, Vx_col', params);

% =========================================================================
% 2. Running cost derivatives
% =========================================================================
[~, Lx, Lu, La, Lxx, Luu, Lxu, Lxa, Lua] = running_cost(x_ref, u_ref, a_ref, params);

% =========================================================================
% 3. Raw Hamiltonian derivatives
% =========================================================================
% H = L + Vx * f  (scalar)
% Hx = Lx + fx' * Vx'   (nx x 1)
% Hu = Lu + fu' * Vx'   (nu x 1)
% Ha = La + fa' * Vx'   (scalar, but stored as 1x1)
% Hxx = Lxx + fxx_Vx (nx x nx, using finite-diff contraction)
% Huu = Luu  (nu x nu, since fuu = 0 for the thrust dynamics)
% Hxu = Lxu  (nx x nu, assuming separable cost and linear-in-u dynamics)
% Hua = Lua  (nu x 1)
% Hxa = Lxa  (nx x 1)
% Haa = 0    (running cost has no explicit a, and faa ≈ 0 for scaled linear dynamics)

Hx  = Lx  + fx' * Vx_col;          % (nx x 1)
Hu  = Lu  + fu' * Vx_col;          % (nu x 1)
Ha  = La  + fa' * Vx_col;          % scalar
Hxx = Lxx + fxx_Vx;                % (nx x nx)
Huu = Luu;                         % (nu x nu)  Luu = R
Hxu = Lxu;                         % (nx x nu)  ≈ 0
Hua = Lua;                         % (nu x 1)   ≈ 0
Hxa = Lxa;                         % (nx x 1)   ≈ 0
Haa = 0;                            % scalar

% =========================================================================
% 4. Double-bar Hamiltonian matrices (Eqs. 58-62)
% =========================================================================
%   H̄xu = Hxu + Vxx * fu       (nx x nu)
%   H̄ua = Hua + fu' * Vxa      (nu x 1)
%   H̄xx = Hxx + fx'*Vxx + Vxx*fx   (nx x nx)
%   H̄xa = Hxa + Vxx * fa       (nx x 1)
%   H̄aa = Haa + fa'*Vxa + Vxa'*fa  (scalar)

dbar_Hxu = Hxu + Vxx_ref * fu;                         % (nx x nu)
dbar_Hua = Hua + fu' * Vxa_ref;                        % (nu x 1)
dbar_Hxx = Hxx + fx' * Vxx_ref + Vxx_ref * fx;        % (nx x nx)
dbar_Hxa = Hxa + Vxx_ref * fa;                        % (nx x 1)
dbar_Haa = Haa + fa' * Vxa_ref + Vxa_ref' * fa;       % scalar

% =========================================================================
% 5. G matrices (Eqs. 75-80)
%    Note: sign convention follows the paper's ODE form, where G3 appears
%    with a minus sign in the costate ODE.
% =========================================================================
% Regularise Huu for inversion
Huu_reg = Huu + 1e-10 * eye(nu);
Huu_inv = inv(Huu_reg);

G1 = fx  - fu * Huu_inv * dbar_Hxu';   % (nx x nx)
G2 = fu  * Huu_inv * fu';              % (nx x nx), >= 0
G3 = dbar_Hxx - dbar_Hxu * Huu_inv * dbar_Hxu';  % (nx x nx), note: in ODE appears as -G3
G4 = fa  - fu * Huu_inv * dbar_Hua;    % (nx x 1)
G5 = dbar_Hxa - dbar_Hxu * Huu_inv * dbar_Hua;   % (nx x 1), in ODE as -G5^T*x + ...
G6 = dbar_Haa - dbar_Hua' * Huu_inv * dbar_Hua;  % scalar

% =========================================================================
% 6. Non-homogeneous terms (Eqs. 98-100)
%    g1 = -G1*x̄ - G2*V̄x' - G4*ā + f - fu*inv(Huu)*Hu'
%    g2 = G3*x̄ - G1'*V̄x' + G5*ā - H̄x' + H̄xu*inv(Huu)*Hu'
%         (note: sign on G3 and G5 relative to paper's "costate ODE" sign)
%    g3 = G5'*x̄ - G4'*V̄x' - G6*ā - H̄a + H̄ua'*inv(Huu)*Hu'
% =========================================================================
% H̄x = Hx + Vxx*f ... but H̄x row vector:
%   H̄x' = Hx + Vxx * f  (nx x 1) -- gradient of augmented Hamiltonian w.r.t. x
%   H̄a  = Ha + fa'*Vx' -- wait, this is confusing notation. Let me be explicit.
%   H̄x  = Lx + Vx*fx ... no.
%   Actually H̄x^T = Hx = Lx + fx' * Vx'  already computed above.
%   H̄a  = Ha = La + fa' * Vx'  already computed above.

% Compute the optimal control residual term: fu*Huu_inv*Hu
fu_Huu_inv_Hu = fu * (Huu_inv * Hu);    % (nx x 1)

g1 = -G1 * x_ref - G2 * Vx_col - G4 * a_ref ...
     + f_val - fu_Huu_inv_Hu;           % (nx x 1)

g2 = G3 * x_ref - G1' * Vx_col + G5 * a_ref ...
     - Hx + dbar_Hxu * (Huu_inv * Hu); % (nx x 1)

g3 = G5' * x_ref - G4' * Vx_col - G6 * a_ref ...
     - Ha + dbar_Hua' * (Huu_inv * Hu); % scalar

end
