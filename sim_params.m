function p = sim_params(case_id)
% SIM_PARAMS  Centralised parameter management for PDDP hypersonic vehicle.
%
%   p = sim_params(case_id)
%
%   case_id = 0  : nominal problem, no perturbations (paper baseline)
%   case_id = 1  : perturbed aerodynamics (aero_scale ~= 1)
%   case_id = 2  : augmented state with atmospheric uncertainty
%
% All physical quantities are specified in SI units.
% Non-dimensionalisation scales are stored in p.nd so that every solver
% module can normalise / restore states and controls consistently.
%
% Reference: Chen et al., CJA 2025, Tables 1-2 and Section 4.

if nargin < 1, case_id = 0; end
p.case_id = case_id;

% ── Physical constants ──────────────────────────────────────────────────
p.mu_earth = 3.986004418e14;   % gravitational parameter  [m^3/s^2]
p.Re       = 6.3781e6;         % Earth mean radius        [m]
p.g0       = 9.80665;          % sea-level gravity        [m/s^2]
p.Omega    = 7.2921150e-5;     % Earth rotation rate      [rad/s]
p.rho0     = 1.225;            % sea-level air density    [kg/m^3]
p.H_atm    = 7200;             % atmospheric scale height [m]

% ── Vehicle parameters ──────────────────────────────────────────────────
p.m0   = 2000;    % initial mass [kg]
p.Sref = 10.0;    % reference area [m^2]
p.Isp  = 300;     % specific impulse [s]  (unused in gliding case 0)
p.Tmax = 50e3;    % maximum thrust [N]    (unused in gliding case 0)

% Aerodynamic coefficients (polynomial fit, see aero_model.m)
p.CL0 = 0.05;   p.CLa = 2.8;
p.CD0 = 0.06;   p.CDa = 0.5;  p.CDa2 = 1.2;

% ── Initial conditions (Case 0 – paper Table 2) ────────────────────────
p.r0    = p.Re + 80e3;   % initial radius      [m]
p.theta0 = 0;            % longitude           [rad]
p.phi0   = 0;            % latitude            [rad]
p.V0    = 6000;          % initial speed       [m/s]
p.gamma0 = -1*pi/180;    % flight path angle   [rad]
p.psi0  = 90*pi/180;     % heading angle       [rad]

p.x0 = [p.r0; p.theta0; p.phi0; p.V0; p.gamma0; p.psi0];

% ── Terminal conditions (Case 0) ───────────────────────────────────────
p.rf    = p.Re + 30e3;   % terminal radius     [m]
p.thetaf = 5*pi/180;     % terminal longitude  [rad]
p.phif   = 0;            % terminal latitude   [rad]
p.Vf    = 1800;          % terminal speed      [m/s]
p.gammaf = -5*pi/180;    % terminal FPA        [rad]
p.psif  = 90*pi/180;     % terminal heading    [rad]

p.xf = [p.rf; p.thetaf; p.phif; p.Vf; p.gammaf; p.psif];

% ── State / control dimensions ─────────────────────────────────────────
p.nx = 6;   % state dimension
p.nu = 2;   % control dimension: [alpha (AoA), sigma (bank angle)]

% Control bounds
p.u_min = [-5*pi/180; -85*pi/180];   % [alpha_min; sigma_min]
p.u_max = [ 25*pi/180;  85*pi/180];  % [alpha_max; sigma_max]

% Trim / initial control guess
p.u_trim = [5*pi/180; 0];

% ── Case-specific overrides ─────────────────────────────────────────────
p.aero_scale = 1.0;   % multiplicative perturbation to aero coefficients
p.mass_scale = 1.0;   % multiplicative perturbation to mass
switch case_id
    case 1
        p.aero_scale = 1.20;   % +20 % aero coefficients
    case 2
        p.aero_scale = 0.80;   % -20 % aero coefficients
        p.mass_scale = 1.05;   %  +5 % mass
end

% ── Collocation grid ───────────────────────────────────────────────────
p.N  = 30;    % number of LGR nodes
p.a0 = 600;   % initial guess for physical flight time [s]; the solver
%              internally non-dimensionalises to a0_nd = a0 / nd.time_scale

% ── Cost weights (paper Table 1) ──────────────────────────────────────
% Running cost:  L = (u-u0)^T R (u-u0)
p.R    = diag([100, 100]);   % control penalty

% TPBVP-2 terminal constraint weights
p.Rx   = diag([1e-6, 1, 1, 1e-6, 1, 1]);  % state deviation scaling
p.Ru   = diag([1, 1]);                     % control deviation scaling
p.Ra0  = 1;                                % free-time penalty

% Augmented Lagrangian for terminal constraint
p.lambda_term = zeros(p.nx, 1);  % initial Lagrange multiplier
p.rho_term    = 10.0;            % initial penalty factor

% ── Non-dimensionalisation reference scales ────────────────────────────
% All quantities are divided by these scales before solver operations.
% Restoring: x_phys = x_nd .* state_scale
p.nd.r_scale  = p.Re;            % [m]
p.nd.V_scale  = sqrt(p.mu_earth / p.Re);  % [m/s] ~7905 m/s
p.nd.t_scale  = p.Re / p.nd.V_scale;      % [s]
p.nd.ang_scale = 1;              % angles remain in [rad]

% Compound state scale vector  [r, theta, phi, V, gamma, psi]
p.nd.state_scale = [p.nd.r_scale;
                    p.nd.ang_scale;
                    p.nd.ang_scale;
                    p.nd.V_scale;
                    p.nd.ang_scale;
                    p.nd.ang_scale];

% Control scale vector  [alpha, sigma]
p.nd.control_scale = [p.u_max(1) - p.u_min(1);   % alpha range
                      p.u_max(2) - p.u_min(2)];   % sigma range

% Time scale
p.nd.time_scale = p.nd.t_scale;

% ── Solver tuning ──────────────────────────────────────────────────────
p.max_iter   = 30;      % maximum PDDP iterations
p.q_tol      = 1e-4;   % convergence tolerance on qiter (Eq. 124)
p.reg_eps    = 1e-8;    % Tikhonov regularisation floor
p.cond_warn  = 1e10;    % condition number warning threshold
p.verbose    = true;    % print iteration log

end
