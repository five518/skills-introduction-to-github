% MAIN_CASE0  Case 0: nominal PDDP trajectory optimisation (no perturbations).
%
%   This script runs the full PDDP solver on the baseline (no-perturbation)
%   hypersonic gliding vehicle problem and plots all key results.
%
%   Expected result (Chen et al., CJA 2025, Table 3 / Fig. 11):
%     Optimal flight time a_opt ≈ 600 s  (physical)
%     Terminal position error < 0.1 m
%     Convergence within 30 iterations
%
%   Usage: run this script from MATLAB; no arguments required.

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

fprintf('====================================================\n');
fprintf('  PDDP Case 0: Nominal Trajectory Optimisation\n');
fprintf('  Chen et al., CJA 2025\n');
fprintf('====================================================\n\n');

% ── Load parameters ───────────────────────────────────────────────────
p = sim_params(0);

% ── Run solver ───────────────────────────────────────────────────────
tic;
result = pddp_solver(p);
t_solve = toc;
fprintf('Solver time: %.2f s\n', t_solve);

% ── Print summary ─────────────────────────────────────────────────────
fprintf('\n--- Case 0 Summary ---\n');
fprintf('  Optimal flight time : %.4f s\n',  result.a_opt);
fprintf('  Terminal error      : %.4e\n',    result.term_err);
fprintf('  Iterations          : %d\n',      result.iter);
fprintf('  Final qiter         : %.4e\n',    result.qiter(end));

% ── Plot 1: Convergence history ───────────────────────────────────────
figure('Name', 'Convergence History', 'NumberTitle', 'off');
semilogy(1:result.iter, result.qiter, 'bo-', 'LineWidth', 1.5);
xlabel('Iteration'); ylabel('q_{iter}');
title('PDDP Convergence (Case 0)');
grid on;
yline(p.q_tol, 'r--', 'Tolerance');
legend('q_{iter}', 'Tolerance');

% ── Plot 2: State trajectories ────────────────────────────────────────
t_phys = result.s * result.a_opt;   % physical time vector

state_labels = {'r [m]', '\theta [rad]', '\phi [rad]', ...
                'V [m/s]', '\gamma [rad]', '\psi [rad]'};

figure('Name', 'State Trajectories', 'NumberTitle', 'off', ...
       'Position', [100 100 1200 700]);
for ii = 1:p.nx
    subplot(2,3,ii);
    plot(t_phys, result.x_traj(ii,:), 'b-', 'LineWidth', 1.5); hold on;
    % Mark terminal target
    plot(t_phys(end), p.xf(ii), 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
    xlabel('Time [s]'); ylabel(state_labels{ii});
    title(state_labels{ii});
    grid on;
end
sgtitle('Optimal State Trajectory (Case 0)');

% ── Plot 3: Control trajectories ──────────────────────────────────────
ctrl_labels = {'\alpha [deg]', '\sigma [deg]'};

figure('Name', 'Control Trajectories', 'NumberTitle', 'off', ...
       'Position', [100 100 900 400]);
for ii = 1:p.nu
    subplot(1, p.nu, ii);
    plot(t_phys, result.u_traj(ii,:) * 180/pi, 'r-', 'LineWidth', 1.5);
    xlabel('Time [s]'); ylabel(ctrl_labels{ii});
    title(ctrl_labels{ii});
    grid on;
    yline(p.u_min(ii)*180/pi, 'k--', 'u_{min}');
    yline(p.u_max(ii)*180/pi, 'k--', 'u_{max}');
end
sgtitle('Optimal Control (Case 0)');

% ── Plot 4: 3-D ground track ─────────────────────────────────────────
r_traj     = result.x_traj(1,:);
theta_traj = result.x_traj(2,:);
phi_traj   = result.x_traj(3,:);

x3d = r_traj .* cos(phi_traj) .* cos(theta_traj);
y3d = r_traj .* cos(phi_traj) .* sin(theta_traj);
z3d = r_traj .* sin(phi_traj);

figure('Name', 'Ground Track (3-D)', 'NumberTitle', 'off');
plot3(theta_traj*180/pi, phi_traj*180/pi, (r_traj - p.Re)/1e3, 'b-', ...
      'LineWidth', 2);
hold on;
plot3(p.x0(2)*180/pi, p.x0(3)*180/pi, (p.x0(1)-p.Re)/1e3, 'g^', ...
      'MarkerSize', 12, 'MarkerFaceColor', 'g');
plot3(p.xf(2)*180/pi, p.xf(3)*180/pi, (p.xf(1)-p.Re)/1e3, 'rv', ...
      'MarkerSize', 12, 'MarkerFaceColor', 'r');
xlabel('Longitude [deg]'); ylabel('Latitude [deg]'); zlabel('Altitude [km]');
title('Ground Track (Case 0)');
grid on; legend('Trajectory', 'Initial', 'Target');

% ── Plot 5: qiter vs iteration (condition numbers) ────────────────────
fprintf('\n--- Debug Info ---\n');
fprintf('  cond(D_LGR)  = %.3e\n', result.info.cond_D);
fprintf('  cond(As)     = %.3e\n', result.info.sol_info.cond_orig);
fprintf('  reg_eps used = %.3e\n', result.info.sol_info.reg_eps);
fprintf('  rho_term     = %.3e\n', result.info.rho_term);
fprintf('  |lambda_term| = %.3e\n', norm(result.info.lambda_term));

% ── Save results ──────────────────────────────────────────────────────
save('case0_result.mat', 'result', 'p');
fprintf('\nResults saved to case0_result.mat\n');
