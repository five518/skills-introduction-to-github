function R = rotation_matrix(psi, gamma, sigma)
% ROTATION_MATRIX  Body-to-inertial rotation matrix for trajectory dynamics.
%
%   R = rotation_matrix(psi, gamma, sigma)
%
%   Inputs
%     psi    – heading angle     [rad]
%     gamma  – flight-path angle [rad]
%     sigma  – bank angle        [rad]
%
%   Output
%     R  – 3×3 rotation matrix mapping velocity-frame forces to
%          inertial (NED) frame
%
%   The composition is R = R_psi * R_gamma * R_sigma using
%   standard 3-2-1 (Z-Y-X) convention.
%
%   Reference: Chen et al., CJA 2025, Appendix.

cpsi = cos(psi);    spsi = sin(psi);
cgam = cos(gamma);  sgam = sin(gamma);
csig = cos(sigma);  ssig = sin(sigma);

% Rotation about Z by psi
Rz = [ cpsi  spsi  0;
      -spsi  cpsi  0;
        0     0    1];

% Rotation about Y by -gamma
Ry = [cgam  0  -sgam;
        0   1    0;
      sgam  0   cgam];

% Rotation about X by sigma
Rx = [1    0     0;
      0   csig  ssig;
      0  -ssig  csig];

R = Rz' * Ry' * Rx';

end
