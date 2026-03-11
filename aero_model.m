function [CL, CD] = aero_model(alpha, p)
% AERO_MODEL  Aerodynamic lift and drag coefficients.
%
%   [CL, CD] = aero_model(alpha, p)
%
%   Inputs
%     alpha  – angle of attack  [rad]  (may be complex for CS-FD)
%     p      – parameter struct from sim_params
%
%   Outputs
%     CL  – lift coefficient   (dimensionless)
%     CD  – drag coefficient   (dimensionless)
%
%   Model: simple quadratic polar valid for hypersonic glider.
%     CL = CL0 + CLa * alpha
%     CD = CD0 + CDa * |alpha| + CDa2 * alpha^2
%
%   The parameter p.aero_scale multiplies both CL and CD to represent
%   aerodynamic uncertainty (Case 1: +20 %, Case 2: −20 %).
%
%   Reference: Chen et al., CJA 2025, Table 1.

CL = (p.CL0 + p.CLa * alpha) * p.aero_scale;
CD = (p.CD0 + p.CDa * abs(real(alpha)) + p.CDa2 * alpha.^2) * p.aero_scale;

end
