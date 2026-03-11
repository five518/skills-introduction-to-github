function R = rotation_matrix(euler)
% ROTATION_MATRIX  Compute rotation matrix from body to inertial frame.
%
%   R = rotation_matrix(euler)
%
%   Computes the 3x3 Direction Cosine Matrix (DCM) from body frame to
%   inertial (North-East-Down or Earth-fixed) frame using ZYX Euler angles.
%
%   Inputs:
%     euler - (3 x 1) Euler angles [phi; theta; psi] (rad)
%               phi   = roll  (rotation about x-axis)
%               theta = pitch (rotation about y-axis)
%               psi   = yaw   (rotation about z-axis)
%
%   Outputs:
%     R - (3 x 3) DCM: v_inertial = R * v_body

phi   = euler(1);   % roll
theta = euler(2);   % pitch
psi   = euler(3);   % yaw

% Individual rotation matrices
Rx = [1,          0,           0;
      0,  cos(phi),  -sin(phi);
      0,  sin(phi),   cos(phi)];

Ry = [ cos(theta), 0, sin(theta);
       0,          1,          0;
      -sin(theta), 0, cos(theta)];

Rz = [cos(psi), -sin(psi), 0;
      sin(psi),  cos(psi), 0;
      0,         0,        1];

% ZYX convention: R = Rz * Ry * Rx
R = Rz * Ry * Rx;
end
