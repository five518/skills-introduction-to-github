% MAIN_FEEDBACK  Closed-loop feedback replay simulation.
%
%   This script demonstrates the closed-loop feedback law extracted from the
%   PDDP solver.  Starting from the optimal trajectory, the simulation
%   introduces mid-course perturbations and uses the linear feedback gain
%   Ku(s) and Ka(s) to correct the trajectory online.
%
%   The feedback control law is (Chen et al. CJA 2025, Eq. 88):
%     u*(x,a) = u_bar(s) + Ku(s)*(x - x_bar(s)) + Ka(s)*(a - a_bar)
%
%   Usage: Run main_case0.m first to generate case0_result.mat.

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

fprintf('====================================================\n');
fprintf('  PDDP Closed-Loop Feedback Replay\n');
fprintf('====================================================\n\n');

% ── Load pre-computed optimal trajectory and gains ────────────────────
if ~exist('case0_result.mat', 'file')
    error('case0_result.mat not found. Run main_case0.m first.');
end
load('case0_result.mat', 'result', 'p');

% ── Perturbation magnitude ────────────────────────────────────────────
perturb_magnitude = 0.02;   % 2% of nominal initial state

% ── RK4 integration with feedback ────────────────────────────────────
dt      = result.a_opt / 500;    % integration step [s]
t_span  = 0 : dt : result.a_opt;
N_sim   = length(t_span);
nx      = p.nx;
nu      = p.nu;

% Perturb initial condition
rng(42);   % reproducible
x_pert = p.x0 .* (1 + perturb_magnitude * (2*rand(nx,1) - 1));

% Storage
x_cl  = zeros(nx, N_sim);   % closed-loop state
u_cl  = zeros(nu, N_sim);   % closed-loop control
x_ol  = zeros(nx, N_sim);   % open-loop (no feedback) for comparison

x_cl(:,1) = x_pert;
x_ol(:,1) = x_pert;

% Normalised time
s_nodes = result.s;   % N LGR nodes in [0,1)
N_nodes = length(s_nodes);

for k = 1:N_sim-1
    t_k = t_span(k);
    s_k = t_k / result.a_opt;    % normalised time

    % Find nearest LGR node for gain interpolation
    [~, node_idx] = min(abs(s_nodes - s_k));
    node_idx = max(1, min(N_nodes, node_idx));

    % Reference trajectory at this node
    x_ref_k = result.x_traj(:, node_idx);
    u_ref_k = result.u_traj(:, node_idx);
    Ku_k    = result.Ku_traj(:,:, node_idx);
    Ka_k    = result.Ka_traj(:, node_idx);

    % Feedback control
    dx_k    = x_cl(:,k) - x_ref_k;
    da_k    = result.a_opt - result.a_opt;   % time not perturbed
    u_fb    = u_ref_k + Ku_k * dx_k + Ka_k * da_k;

    % Clamp to bounds
    u_fb = max(p.u_min, min(p.u_max, u_fb));
    u_cl(:,k) = u_fb;

    % Open-loop control (no feedback)
    u_ol = u_ref_k;
    u_ol = max(p.u_min, min(p.u_max, u_ol));

    % RK4 step
    x_cl(:,k+1) = rk4_step(@(x,u) dynamics_model(x, u, p), ...
                            x_cl(:,k), u_fb, dt);
    x_ol(:,k+1) = rk4_step(@(x,u) dynamics_model(x, u, p), ...
                            x_ol(:,k), u_ol, dt);
end
u_cl(:,end) = u_cl(:,end-1);

% ── Terminal accuracy ─────────────────────────────────────────────────
err_cl = norm(x_cl(:,end) - p.xf);
err_ol = norm(x_ol(:,end) - p.xf);
fprintf('Perturbation magnitude: %.1f%%\n', perturb_magnitude*100);
fprintf('Terminal error (CL)  : %.4e\n', err_cl);
fprintf('Terminal error (OL)  : %.4e\n', err_ol);
fprintf('Feedback improvement : %.1fx\n', err_ol / max(err_cl, 1e-15));

% ── Plots ─────────────────────────────────────────────────────────────
state_labels = {'r [m]', '\theta [rad]', '\phi [rad]', ...
                'V [m/s]', '\gamma [rad]', '\psi [rad]'};

figure('Name', 'Feedback vs Open-Loop', 'NumberTitle', 'off', ...
       'Position', [100 100 1200 700]);
for ii = 1:nx
    subplot(2,3,ii);
    plot(t_span, x_cl(ii,:),  'b-',  'LineWidth', 1.5); hold on;
    plot(t_span, x_ol(ii,:),  'r--', 'LineWidth', 1.5);
    plot(result.s*result.a_opt, result.x_traj(ii,:), 'k:', 'LineWidth', 1.0);
    yline(p.xf(ii), 'g--', 'Target');
    xlabel('Time [s]'); ylabel(state_labels{ii});
    title(state_labels{ii}); grid on;
    if ii == 1
        legend('Closed-loop', 'Open-loop', 'Nominal');
    end
end
sgtitle(sprintf('Feedback vs Open-Loop (perturb=%.0f%%)', perturb_magnitude*100));

figure('Name', 'Feedback Control History', 'NumberTitle', 'off');
ctrl_labels = {'\alpha [deg]', '\sigma [deg]'};
for ii = 1:nu
    subplot(1,2,ii);
    plot(t_span, u_cl(ii,:)*180/pi, 'b-', 'LineWidth', 1.5); hold on;
    plot(result.s*result.a_opt, result.u_traj(ii,:)*180/pi, 'k--', 'LineWidth', 1.0);
    xlabel('Time [s]'); ylabel(ctrl_labels{ii});
    title(ctrl_labels{ii}); grid on;
    legend('Feedback control', 'Nominal');
end
sgtitle('Closed-Loop Control History');

% ── Save results ──────────────────────────────────────────────────────
save('feedback_result.mat', 'x_cl', 'x_ol', 'u_cl', 't_span', ...
     'err_cl', 'err_ol', 'p', 'result');
fprintf('\nResults saved to feedback_result.mat\n');

% ── RK4 helper ───────────────────────────────────────────────────────
function x_next = rk4_step(f, x, u, dt)
k1 = f(x,        u);
k2 = f(x+dt/2*k1, u);
k3 = f(x+dt/2*k2, u);
k4 = f(x+dt*k3,   u);
x_next = x + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
end
