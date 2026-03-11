function [f, fx, fu] = dynamics_model(x, u, p)
% DYNAMICS_MODEL  3-DOF hypersonic gliding vehicle equations of motion.
%
%   [f, fx, fu] = dynamics_model(x, u, p)
%
%   State x  = [r; theta; phi; V; gamma; psi]  (6×1)
%     r      – geocentric radius                   [m]
%     theta  – longitude                           [rad]
%     phi    – latitude                            [rad]
%     V      – speed                               [m/s]
%     gamma  – flight-path angle                   [rad]
%     psi    – heading angle (N of E)              [rad]
%
%   Control u = [alpha; sigma]  (2×1)
%     alpha  – angle of attack                     [rad]
%     sigma  – bank angle                          [rad]
%
%   Outputs
%     f   – state derivative  ẋ = f(x,u)          (6×1)
%     fx  – Jacobian ∂f/∂x                        (6×6)
%     fu  – Jacobian ∂f/∂u                        (6×2)
%
%   Jacobians are computed by complex-step finite difference (h=1e-20)
%   for accuracy without cancellation error.
%
%   Reference: Chen et al., CJA 2025, Eqs. (1)–(5).

r     = x(1);
theta = x(2);  % longitude [rad] (used in dynamics_eval subfunction)
phi   = x(3);
V     = x(4);
gamma = x(5);
psi   = x(6);

alpha = u(1);
sigma = u(2);

% ── Derived quantities ────────────────────────────────────────────────
mu  = p.mu_earth;
Re  = p.Re;
Omega = p.Omega;
g   = mu / r^2;          % local gravity [m/s^2]
h   = r - Re;            % altitude      [m]
rho = p.rho0 * exp(-h / p.H_atm);   % air density  [kg/m^3]
q   = 0.5 * rho * V^2;              % dynamic pressure [Pa]
Sm  = q * p.Sref / (p.m0 * p.mass_scale);  % specific aero force [m/s^2]

% Aerodynamic coefficients
[CL, CD] = aero_model(alpha, p);

D_aero = CD * Sm;   % specific drag   [m/s^2]
L_aero = CL * Sm;   % specific lift   [m/s^2]

% ── Equations of motion (spherical Earth, rotating) ──────────────────
% (Chen et al. Eqs. 1-5, omitting Coriolis for clarity in Case 0)
rdot     = V * sin(gamma);
thetadot = V * cos(gamma) * sin(psi) / (r * cos(phi));
phidot   = V * cos(gamma) * cos(psi) / r;
Vdot     = -D_aero - g*sin(gamma);
gammadot = (L_aero*cos(sigma)/V - (g/V - V/r)*cos(gamma)) / 1;
psidot   = L_aero*sin(sigma) / (V*cos(gamma)) ...
           + V*cos(gamma)*sin(psi)*tan(phi) / r;

f = [rdot; thetadot; phidot; Vdot; gammadot; psidot];

% ── Jacobians via complex-step ────────────────────────────────────────
if nargout > 1
    h_cs = 1e-20;
    nx = length(x);
    nu = length(u);

    fx = zeros(nx, nx);
    for k = 1:nx
        xe      = x;
        xe(k)   = xe(k) + 1i*h_cs;
        fe      = dynamics_eval(xe, u, p);
        fx(:,k) = imag(fe) / h_cs;
    end

    fu = zeros(nx, nu);
    for k = 1:nu
        ue      = u;
        ue(k)   = ue(k) + 1i*h_cs;
        fe      = dynamics_eval(x, ue, p);
        fu(:,k) = imag(fe) / h_cs;
    end
end

end

% ── Internal evaluation function (supports complex arithmetic) ────────
function f = dynamics_eval(x, u, p)
r     = x(1);
phi   = x(3);
V     = x(4);
gamma = x(5);
psi   = x(6);
alpha = u(1);
sigma = u(2);

mu   = p.mu_earth;
Re   = p.Re;
g    = mu / r.^2;
h    = r - Re;
rho  = p.rho0 * exp(-h / p.H_atm);
q    = 0.5 * rho .* V.^2;
Sm   = q * p.Sref / (p.m0 * p.mass_scale);

[CL, CD] = aero_model(alpha, p);

D_aero = CD .* Sm;
L_aero = CL .* Sm;

rdot     = V .* sin(gamma);
thetadot = V .* cos(gamma) .* sin(psi) ./ (r .* cos(phi));
phidot   = V .* cos(gamma) .* cos(psi) ./ r;
Vdot     = -D_aero - g.*sin(gamma);
gammadot = (L_aero.*cos(sigma)./V - (g./V - V./r).*cos(gamma));
psidot   = L_aero.*sin(sigma) ./ (V.*cos(gamma)) ...
           + V.*cos(gamma).*sin(psi).*tan(phi) ./ r;

f = [rdot; thetadot; phidot; Vdot; gammadot; psidot];
end
