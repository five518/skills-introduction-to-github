% MAIN_CASE1  Case 1: PDDP with aerodynamic perturbation (+20% aero coefficients).
%
%   This script replicates the Case 1 scenario from Chen et al. (CJA 2025),
%   which applies a +20% scaling to all aerodynamic coefficients.  The PDDP
%   solver is run and results are compared with the nominal (Case 0) solution.
%
%   Usage: run this script from MATLAB after running main_case0.m.

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

fprintf('====================================================\n');
fprintf('  PDDP Case 1: Perturbed Aero (aero_scale = 1.20)\n');
fprintf('  Chen et al., CJA 2025\n');
fprintf('====================================================\n\n');

% ── Load parameters ───────────────────────────────────────────────────
p = sim_params(1);   % Case 1: aero_scale = 1.20

% ── Run solver ───────────────────────────────────────────────────────
tic;
result1 = pddp_solver(p);
t_solve  = toc;
fprintf('Solver time: %.2f s\n', t_solve);

% ── Print summary ─────────────────────────────────────────────────────
fprintf('\n--- Case 1 Summary ---\n');
fprintf('  aero_scale          : %.2f\n',  p.aero_scale);
fprintf('  Optimal flight time : %.4f s\n',  result1.a_opt);
fprintf('  Terminal error      : %.4e\n',    result1.term_err);
fprintf('  Iterations          : %d\n',      result1.iter);
fprintf('  Final qiter         : %.4e\n',    result1.qiter(end));

% ── Load Case 0 for comparison ────────────────────────────────────────
if exist('case0_result.mat', 'file')
    load('case0_result.mat', 'result');
    result0 = result;
    has_case0 = true;
else
    warning('case0_result.mat not found.  Run main_case0.m first for comparison.');
    has_case0 = false;
end

% ── Plot comparison ────────────────────────────────────────────────────
state_labels = {'r [m]', '\theta [rad]', '\phi [rad]', ...
                'V [m/s]', '\gamma [rad]', '\psi [rad]'};

t1_phys = result1.s * result1.a_opt;

figure('Name', 'Case 0 vs Case 1 State Comparison', 'NumberTitle', 'off', ...
       'Position', [100 100 1200 700]);
for ii = 1:p.nx
    subplot(2,3,ii);
    if has_case0
        t0_phys = result0.s * result0.a_opt;
        plot(t0_phys, result0.x_traj(ii,:), 'b-', 'LineWidth', 1.5); hold on;
    end
    plot(t1_phys, result1.x_traj(ii,:), 'r--', 'LineWidth', 1.5);
    plot(t1_phys(end), p.xf(ii), 'kv', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
    xlabel('Time [s]'); ylabel(state_labels{ii});
    title(state_labels{ii}); grid on;
    if ii == 1
        if has_case0
            legend('Case 0 (nominal)', 'Case 1 (+20% aero)', 'Target');
        else
            legend('Case 1 (+20% aero)', 'Target');
        end
    end
end
sgtitle('State Trajectories: Case 0 vs Case 1');

% ── Plot convergence ──────────────────────────────────────────────────
figure('Name', 'Case 1 Convergence', 'NumberTitle', 'off');
semilogy(1:result1.iter, result1.qiter, 'ro-', 'LineWidth', 1.5); hold on;
if has_case0
    semilogy(1:result0.iter, result0.qiter, 'bo-', 'LineWidth', 1.5);
    legend('Case 1 (+20% aero)', 'Case 0 (nominal)');
end
xlabel('Iteration'); ylabel('q_{iter}');
title('PDDP Convergence: Case 0 vs Case 1');
grid on;

% ── Debug info ────────────────────────────────────────────────────────
fprintf('\n--- Debug Info ---\n');
fprintf('  cond(D_LGR)  = %.3e\n', result1.info.cond_D);
fprintf('  cond(As)     = %.3e\n', result1.info.sol_info.cond_orig);
fprintf('  reg_eps used = %.3e\n', result1.info.sol_info.reg_eps);

% ── Save results ──────────────────────────────────────────────────────
save('case1_result.mat', 'result1', 'p');
fprintf('\nResults saved to case1_result.mat\n');
