function [f, fx, fu, fa, fxx_Vx] = dynamics_model(x, u, a, Vx, params)
% DYNAMICS_MODEL  Powered descent dynamics and Jacobians (scaled time).
%
%   [f, fx, fu, fa, fxx_Vx] = dynamics_model(x, u, a, Vx, params)
%
%   State:   x  = [r; v; m]  ∈ R^7
%              r ∈ R^3  position  (m)
%              v ∈ R^3  velocity  (m/s)
%              m ∈ R    mass      (kg)
%   Control: u  = T  ∈ R^3  thrust force (N)
%   Param:   a       flight time (s)
%
%   Physical ODE:  dx/dt = f_phys(x,u)
%     dr/dt = v
%     dv/dt = T/m  +  g  +  F_aero/m
%     dm/dt = -||T|| / (Isp * g0)
%
%   Scaled ODE (tau ∈ [-1,1)):  f = (a/2) * f_phys
%   so that  D * x_nodes = f  in the LGR collocation.
%
%   Inputs:
%     x      - (7 x 1) state vector
%     u      - (3 x 1) control (thrust force, N)
%     a      - scalar  flight time (s)
%     Vx     - (1 x 7) costate row vector (optional; used for fxx_Vx)
%     params - struct from sim_params
%
%   Outputs:
%     f       - (7 x 1) scaled dynamics f = (a/2)*f_phys
%     fx      - (7 x 7) df/dx
%     fu      - (7 x 3) df/du
%     fa      - (7 x 1) df/da = f_phys/2
%     fxx_Vx  - (7 x 7) contraction  Vx * f_xx  = sum_k Vx(k) * fxx[:,:,k]
%               (approximated by finite differences)

g_vec = params.g_vec;   % [0;0;-g0]
Isp   = params.Isp;
g0    = params.g0;

r = x(1:3);
v = x(4:6);
m = x(7);
T = u;   % thrust force (N)

% ---- Aerodynamic force ----
[F_aero, dF_dr, dF_dv] = aero_model(r, v, params);

% ---- Thrust magnitude (with regularisation to avoid division by zero) ----
T_norm  = norm(T);
T_norm2 = T_norm^2 + 1e-6^2;  % regularised squared norm
T_normR = sqrt(T_norm2);       % regularised norm

% ---- Physical dynamics f_phys ----
f_phys = zeros(7,1);
f_phys(1:3) = v;
f_phys(4:6) = T/m + g_vec + F_aero/m;
f_phys(7)   = -T_normR / (Isp * g0);

% ---- Scaled dynamics ----
f = (a/2) * f_phys;

if nargout < 2
    return;
end

% ---- Jacobian df/dx (scaled) ----
% df/dr: only through F_aero
% df/dv: identity (dr) + F_aero Jacobian (dv) + aero Jacobian
% df/dm: -T/m^2 (in velocity rows)

% f_phys Jacobians:
fp_fx = zeros(7,7);
% Position sub-block (dr/dr = 0, dr/dv = I)
fp_fx(1:3, 4:6) = eye(3);
% Velocity sub-block
fp_fx(4:6, 1:3) = dF_dr / m;          % daero/dr / m
fp_fx(4:6, 4:6) = dF_dv / m;          % daero/dv / m
fp_fx(4:6, 7)   = -(T + F_aero) / m^2; % d(T/m + F_aero/m)/dm
% Mass sub-block: dm/dx = 0 (mass rate doesn't depend on state)

fx = (a/2) * fp_fx;

% ---- Jacobian df/du (scaled) ----
% f_phys:  dv/dT = I/m,   dm/dT = -T^T / (T_normR * Isp * g0)
fp_fu = zeros(7,3);
fp_fu(4:6, 1:3) = eye(3) / m;
fp_fu(7, 1:3)   = -T' / (T_normR * Isp * g0);

fu = (a/2) * fp_fu;

% ---- Jacobian df/da ----
fa = f_phys / 2;   % d((a/2)*f_phys)/da = f_phys/2

% ---- Contracted second derivative: Vx * fxx ----
% fxx[:,:,k] = second derivative of f_k w.r.t. x^2.
% Computed by finite differences of fx.
if nargout >= 5 && ~isempty(Vx)
    eps_fd = 1e-5;
    fxx_Vx = zeros(7,7);
    for j = 1:7
        x_fwd        = x;
        x_fwd(j)     = x(j) + eps_fd;
        [~, fx_fwd]  = dynamics_model(x_fwd, u, a, [], params);
        x_bwd        = x;
        x_bwd(j)     = x(j) - eps_fd;
        [~, fx_bwd]  = dynamics_model(x_bwd, u, a, [], params);
        dfx_dxj      = (fx_fwd - fx_bwd) / (2 * eps_fd);  % (7x7)
        % fxx_Vx(:,j) = sum_k Vx(k) * fxx(:,j,k) = Vx * dfx_dxj^T
        fxx_Vx(:,j)  = dfx_dxj' * Vx';   % (7x1)
    end
else
    fxx_Vx = zeros(7,7);
end

end
