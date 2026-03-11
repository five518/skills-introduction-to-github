% MONTE_CARLO_SIM  Monte Carlo robustness analysis for PDDP feedback law.
%
%   This script runs N_mc closed-loop simulations with randomised aerodynamic
%   and initial-condition perturbations to assess the robustness of the PDDP
%   feedback law.
%
%   Perturbation model:
%     aero_scale  ~ Uniform[0.85, 1.15]   (±15% aero uncertainty)
%     mass_scale  ~ Uniform[0.95, 1.05]   (±5%  mass uncertainty)
%     x0_pert     ~ Uniform[-sigma, sigma] per state component
%
%   Usage: run main_case0.m first to generate case0_result.mat.

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

fprintf('====================================================\n');
fprintf('  PDDP Monte Carlo Robustness Analysis\n');
fprintf('====================================================\n\n');

% ── Load pre-computed optimal gains ──────────────────────────────────
if ~exist('case0_result.mat', 'file')
    error('case0_result.mat not found. Run main_case0.m first.');
end
load('case0_result.mat', 'result', 'p');

% ── Monte Carlo settings ──────────────────────────────────────────────
N_mc              = 200;          % number of Monte Carlo samples
aero_scale_range  = [0.85, 1.15]; % ±15%
mass_scale_range  = [0.95, 1.05]; % ±5%
ic_sigma_frac     = 0.02;         % ±2% initial state perturbation
rng(0);                            % fixed seed for reproducibility

% ── Storage ───────────────────────────────────────────────────────────
term_err_cl = zeros(N_mc, 1);  % terminal error with feedback
term_err_ol = zeros(N_mc, 1);  % terminal error without feedback
a_scales    = zeros(N_mc, 1);
m_scales    = zeros(N_mc, 1);

dt          = result.a_opt / 200;   % integration step
t_span      = 0 : dt : result.a_opt;
N_sim       = length(t_span);
nx          = p.nx;
nu          = p.nu;
N_nodes     = length(result.s);

fprintf('Running %d Monte Carlo samples...\n', N_mc);
for mc = 1:N_mc
    % ── Sample perturbations ─────────────────────────────────────────
    a_scale = aero_scale_range(1) + diff(aero_scale_range) * rand();
    m_scale = mass_scale_range(1) + diff(mass_scale_range) * rand();
    ic_pert = ic_sigma_frac * (2*rand(nx,1) - 1) .* p.x0;
    x_pert  = p.x0 + ic_pert;

    a_scales(mc) = a_scale;
    m_scales(mc) = m_scale;

    % ── Perturbed parameter struct ────────────────────────────────────
    p_mc               = p;
    p_mc.aero_scale    = a_scale;
    p_mc.mass_scale    = m_scale;

    % ── Integrate CL and OL ──────────────────────────────────────────
    x_cl = zeros(nx, N_sim);  x_ol = zeros(nx, N_sim);
    x_cl(:,1) = x_pert;       x_ol(:,1) = x_pert;

    for k = 1:N_sim-1
        t_k     = t_span(k);
        s_k     = t_k / result.a_opt;
        [~, ni] = min(abs(result.s - s_k));
        ni      = max(1, min(N_nodes, ni));

        x_ref   = result.x_traj(:, ni);
        u_ref   = result.u_traj(:, ni);
        Ku_k    = result.Ku_traj(:,:, ni);

        u_fb = u_ref + Ku_k * (x_cl(:,k) - x_ref);
        u_fb = max(p.u_min, min(p.u_max, u_fb));
        u_ol_k = max(p.u_min, min(p.u_max, u_ref));

        x_cl(:,k+1) = rk4_step(@(x,u) dynamics_model(x,u,p_mc), x_cl(:,k), u_fb, dt);
        x_ol(:,k+1) = rk4_step(@(x,u) dynamics_model(x,u,p_mc), x_ol(:,k), u_ol_k, dt);
    end

    term_err_cl(mc) = norm(x_cl(:,end) - p.xf);
    term_err_ol(mc) = norm(x_ol(:,end) - p.xf);

    if mod(mc, 50) == 0
        fprintf('  Completed %d / %d samples\n', mc, N_mc);
    end
end

% ── Statistics ───────────────────────────────────────────────────────
fprintf('\n--- Monte Carlo Statistics (N=%d) ---\n', N_mc);
fprintf('  CL terminal error: mean=%.4e  std=%.4e  max=%.4e\n', ...
        mean(term_err_cl), std(term_err_cl), max(term_err_cl));
fprintf('  OL terminal error: mean=%.4e  std=%.4e  max=%.4e\n', ...
        mean(term_err_ol), std(term_err_ol), max(term_err_ol));
fprintf('  CL success rate (err<1e3): %.1f%%\n', ...
        100*mean(term_err_cl < 1e3));

% ── Plots ─────────────────────────────────────────────────────────────
figure('Name', 'Monte Carlo Terminal Errors', 'NumberTitle', 'off', ...
       'Position', [100 100 900 500]);
subplot(1,2,1);
histogram(term_err_cl, 20, 'FaceColor', 'b', 'FaceAlpha', 0.6); hold on;
histogram(term_err_ol, 20, 'FaceColor', 'r', 'FaceAlpha', 0.6);
xlabel('Terminal Error'); ylabel('Count');
title('Monte Carlo Terminal Error Distribution');
legend('Closed-loop', 'Open-loop');
grid on;

subplot(1,2,2);
scatter(a_scales, term_err_cl, 20, 'b', 'filled'); hold on;
scatter(a_scales, term_err_ol, 20, 'r', 'filled');
xlabel('Aero Scale'); ylabel('Terminal Error');
title('Error vs Aerodynamic Uncertainty');
legend('Closed-loop', 'Open-loop');
grid on;

% ── Save results ──────────────────────────────────────────────────────
mc_results = struct('N_mc', N_mc, 'term_err_cl', term_err_cl, ...
                    'term_err_ol', term_err_ol, ...
                    'a_scales', a_scales, 'm_scales', m_scales);
save('monte_carlo_result.mat', 'mc_results');
fprintf('\nResults saved to monte_carlo_result.mat\n');

% ── RK4 helper ───────────────────────────────────────────────────────
function x_next = rk4_step(f, x, u, dt)
k1 = f(x,         u);
k2 = f(x+dt/2*k1, u);
k3 = f(x+dt/2*k2, u);
k4 = f(x+dt*k3,   u);
x_next = x + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
end
