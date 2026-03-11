function [F_aero, dF_dr, dF_dv] = aero_model(r, v, params)
% AERO_MODEL  Compute aerodynamic drag force for powered descent.
%
%   [F_aero, dF_dr, dF_dv] = aero_model(r, v, params)
%
%   Uses an exponential atmosphere model and simple drag law:
%     F_D = -0.5 * rho(h) * Cd * A_ref * ||v|| * v
%
%   where h = r(3) is altitude (z-component of position).
%
%   Inputs:
%     r      - (3 x 1) position vector [x; y; z] (m), z = altitude
%     v      - (3 x 1) velocity vector (m/s)
%     params - struct with fields:
%                rho0    - sea-level air density (kg/m^3), default 1.225
%                h_scale - scale height (m), default 8500
%                CdA     - drag coefficient * reference area (m^2)
%
%   Outputs:
%     F_aero - (3 x 1) aerodynamic force vector (N)
%     dF_dr  - (3 x 3) Jacobian dF/dr (for Jacobian of dynamics)
%     dF_dv  - (3 x 3) Jacobian dF/dv

% ---- Atmosphere model ----
rho0    = params.rho0;
h_scale = params.h_scale;
CdA     = params.CdA;

altitude = r(3);                        % vertical component (m)
rho      = rho0 * exp(-altitude / h_scale);

% ---- Velocity magnitude ----
v_norm = norm(v);

% ---- Drag force ----
if v_norm < 1e-6
    F_aero = zeros(3,1);
    dF_dr  = zeros(3,3);
    dF_dv  = zeros(3,3);
    return;
end

q_dyn  = 0.5 * rho * CdA;        % dynamic pressure * area term (kg/m)
F_aero = -q_dyn * v_norm * v;    % drag force (N), opposes velocity

% ---- Jacobian w.r.t. altitude (through rho) ----
% dF_aero/dr = partial through rho only (x,y components of r don't affect rho)
drho_daltitude = -rho / h_scale;  % drho/dh
dq_daltitude   = 0.5 * drho_daltitude * CdA;

% dF/dr = dF/dq_dyn * dq_dyn/daltitude * e_z^T
%       = -v_norm*v * dq_daltitude * [0 0 1]
dF_dr = zeros(3,3);
dF_dr(:, 3) = -v_norm * v * dq_daltitude;   % only altitude (z) column nonzero

% ---- Jacobian w.r.t. velocity ----
% F = -q_dyn * ||v|| * v
% dF/dv = -q_dyn * (v * v^T / ||v|| + ||v|| * I)  (product rule)
dF_dv = -q_dyn * (v * v' / v_norm + v_norm * eye(3));

end
