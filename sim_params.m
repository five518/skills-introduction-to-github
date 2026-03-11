function params = sim_params(case_id)
% SIM_PARAMS  Simulation parameters for endoatmospheric powered descent.
%
%   params = sim_params(case_id)
%
%   Returns the parameter struct for the specified problem case.
%   Case 0: simplified 3-DoF powered descent, no attitude dynamics.
%
%   Inputs:
%     case_id - integer case identifier (0 = baseline, default)
%
%   Output:
%     params - struct with all physical and numerical parameters

if nargin < 1 || isempty(case_id)
    case_id = 0;
end

% =========================================================================
%  Physical constants
% =========================================================================
params.g0      = 9.81;                    % gravity acceleration (m/s^2)
params.g_vec   = [0; 0; -params.g0];     % gravity vector (m/s^2)
params.Isp     = 300;                     % specific impulse (s)

% =========================================================================
%  Aerodynamic model
% =========================================================================
params.rho0    = 1.225;       % sea-level air density (kg/m^3)
params.h_scale = 8500;        % atmospheric scale height (m)
params.CdA     = 10.0;        % drag coefficient × reference area (m^2)
                               %   (set to 0 to disable aerodynamics)

% =========================================================================
%  Vehicle parameters (Case 0)
% =========================================================================
switch case_id
    case 0
        params.m0     = 155000;       % initial mass (kg)
        params.T_max  = 1900000;      % maximum thrust (N)
        params.T_min  = 190000;       % minimum thrust (N, ~10% throttle)

        % --- Initial state ---
        % Position: 250 m lateral offset, 150 m altitude
        params.x0  = [250; 100; 150;   % position [x;y;z] (m)
                       10;   5; -12;   % velocity [vx;vy;vz] (m/s)
                       params.m0];    % mass (kg)

        % --- Target terminal state ---
        params.xf  = [0; 0; 0;        % target position (m)
                      0; 0; 0;        % target velocity (m/s)
                      0];             % mass (not constrained; handled by C matrix)

        % --- Terminal constraint matrix (position + velocity only) ---
        % C * x(tf) = cf   (nc x nx matrix)
        params.nc  = 6;
        params.C   = [eye(6), zeros(6,1)];  % (6 x 7): constrain r and v, not m
        params.cf  = zeros(6, 1);           % target: land at origin with zero velocity

        % --- Initial flight time guess ---
        params.a_guess = 20.0;   % initial guess for flight time (s)

        % --- Control cost (paper Table 1) ---
        % R0 = diag([100, 100, 100]) — units: cost per (N^2)
        % Normalise by T_max^2 to keep cost O(1)
        params.R   = diag([100, 100, 100]) / params.T_max^2;

        % --- Terminal soft cost (optional, helps conditioning) ---
        % Qf diagonal: small penalty on pos and vel, zero on mass
        params.Qf  = diag([1e-4*ones(1,3), 1e-4*ones(1,3), 0]);

    otherwise
        error('sim_params: unknown case_id %d', case_id);
end

% =========================================================================
%  PDDP / collocation parameters
% =========================================================================
params.N       = 20;         % number of LGR collocation nodes
params.nx      = 7;          % state dimension  [r(3); v(3); m(1)]
params.nu      = 3;          % control dimension [Tx; Ty; Tz]
params.na      = 1;          % number of time parameters (flight time)

params.max_iter    = 20;     % maximum PDDP iterations
params.tol_conv    = 1e-4;   % convergence tolerance (on relative update)

end
