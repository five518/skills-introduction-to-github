function [y, info] = solve_scaled_linear_system(A, b, opts)
% SOLVE_SCALED_LINEAR_SYSTEM  Robust scaled solver for potentially ill-conditioned
%                              large linear systems arising in PDDP TPBVP assembly.
%
%   [y, info] = solve_scaled_linear_system(A, b, opts)
%
%   Solves  A * y = b  with the following numerical safeguards:
%
%     1. Row and column equilibration (diagonal scaling) to reduce condition
%        number before factorisation.
%     2. Tikhonov regularisation if the scaled matrix is still singular or
%        nearly singular (rcond < opts.rcond_floor).
%     3. MATLAB's built-in sparse direct solver (\ operator) or dense
%        LU/QR depending on matrix type.
%     4. Iterative refinement for dense systems.
%
%   Inputs
%     A     – (m×n) coefficient matrix (sparse or dense)
%     b     – (m×k) right-hand side
%     opts  – (optional) struct with fields:
%               .rcond_floor  (default 1e-14)  – minimum acceptable rcond
%               .reg_eps      (default 1e-10)  – initial Tikhonov epsilon
%               .max_reg_iter (default 5)      – max regularisation doublings
%               .verbose      (default false)
%
%   Outputs
%     y     – (n×k) solution
%     info  – struct with fields:
%               .cond_orig   – condition number estimate of A before scaling
%               .cond_scaled – condition number estimate after scaling
%               .reg_eps     – regularisation used (0 if none)
%               .rcond       – reciprocal condition number after scaling
%               .converged   – true if solution residual is acceptable
%
%   Debug monitoring: condition numbers are always returned in info.

% ── Defaults ─────────────────────────────────────────────────────────
if nargin < 3, opts = struct(); end
if ~isfield(opts, 'rcond_floor'),  opts.rcond_floor  = 1e-14; end
if ~isfield(opts, 'reg_eps'),      opts.reg_eps      = 1e-10; end
if ~isfield(opts, 'max_reg_iter'), opts.max_reg_iter = 5;     end
if ~isfield(opts, 'verbose'),      opts.verbose      = false; end

[m, n] = size(A);
info   = struct('cond_orig', NaN, 'cond_scaled', NaN, ...
                'reg_eps', 0, 'rcond', NaN, 'converged', false);

% ── Condition estimate of original system ────────────────────────────
if m == n
    try
        info.rcond    = rcond(full(A));
        info.cond_orig = 1 / info.rcond;
    catch
        info.cond_orig = Inf;
        info.rcond     = 0;
    end
end
if opts.verbose
    fprintf('  [solver] cond(A_orig) = %.3e\n', info.cond_orig);
end

% ── Row equilibration (scale rows so max |A_ij| per row = 1) ─────────
row_scale = max(abs(A), [], 2);
row_scale(row_scale == 0) = 1;   % avoid division by zero
Dr_inv  = spdiags(1./row_scale, 0, m, m);
As      = Dr_inv * A;
bs      = Dr_inv * b;

% ── Column equilibration ──────────────────────────────────────────────
col_scale = max(abs(As), [], 1)';
col_scale(col_scale == 0) = 1;
Dc_inv  = spdiags(1./col_scale, 0, n, n);
As      = As * Dc_inv;

% ── Condition estimate after scaling ─────────────────────────────────
if m == n
    try
        info.rcond      = rcond(full(As));
        info.cond_scaled = 1 / info.rcond;
    catch
        info.cond_scaled = Inf;
    end
end
if opts.verbose
    fprintf('  [solver] cond(A_scaled) = %.3e\n', info.cond_scaled);
end

% ── Tikhonov regularisation loop ─────────────────────────────────────
eps_reg = 0;
for iter = 1:opts.max_reg_iter
    rcond_val = info.rcond;
    if isnan(rcond_val) || rcond_val < opts.rcond_floor
        if eps_reg == 0
            eps_reg = opts.reg_eps;
        else
            eps_reg = eps_reg * 10;
        end
        As_reg = As + eps_reg * speye(m, n);
        try
            info.rcond      = rcond(full(As_reg));
            info.cond_scaled = 1 / info.rcond;
        catch
            % pass
        end
        if opts.verbose
            fprintf('  [solver] Tikhonov eps=%.2e, rcond=%.3e\n', ...
                    eps_reg, info.rcond);
        end
    else
        break
    end
end
info.reg_eps = eps_reg;
if eps_reg > 0
    As = As + eps_reg * speye(m, n);
end

% ── Solve ─────────────────────────────────────────────────────────────
if issparse(A)
    ys = As \ bs;
else
    if m == n
        [Lf, Uf, pf] = lu(As, 'vector');
        ys = zeros(n, size(bs,2));
        for col = 1:size(bs,2)
            ys(:,col) = Uf \ (Lf \ bs(pf,col));
        end
    else
        ys = As \ bs;
    end
end

% ── Undo column scaling ───────────────────────────────────────────────
y = Dc_inv * ys;

% ── Iterative refinement (one step, non-recursive) ───────────────────
if m == n && ~issparse(A)
    res = A * y - b;
    res_norm = norm(res, 'fro');
    if res_norm > 1e-8 * norm(b, 'fro')
        % Reuse the already-computed LU factorisation of the scaled system
        % to solve for the correction without calling the full solver again.
        bs_corr = Dr_inv * (-res);
        if m == n
            [Lf2, Uf2, pf2] = lu(As, 'vector');
            ys_corr = zeros(n, size(bs_corr, 2));
            for col = 1:size(bs_corr, 2)
                ys_corr(:,col) = Uf2 \ (Lf2 \ bs_corr(pf2,col));
            end
        else
            ys_corr = As \ bs_corr;
        end
        dy           = Dc_inv * ys_corr;
        y            = y + dy;
        res_norm_new = norm(A*y - b, 'fro');
        if opts.verbose
            fprintf('  [solver] iterative refinement: %.3e -> %.3e\n', ...
                    res_norm, res_norm_new);
        end
    end
end

% ── Convergence check ─────────────────────────────────────────────────
res_norm = norm(A*y - b, 'fro') / (norm(b,'fro') + 1e-30);
info.converged = (res_norm < 1e-6);
if opts.verbose
    fprintf('  [solver] rel residual = %.3e  converged=%d\n', ...
            res_norm, info.converged);
end

end
