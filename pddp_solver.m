function result = pddp_solver(p)
% PDDP_SOLVER  Pseudospectral Differential Dynamic Programming (PDDP) solver.
%
%   result = pddp_solver(p)
%
%   Implements the PDDP algorithm of Chen et al. (CJA 2025) for the free-
%   final-time optimal control problem:
%
%     min  Phi(x(tf), a) + a * integral_{0}^{1} L(x(s),u(s)) ds
%
%   subject to:  x'(s) = a * f(x(s), u(s)),   x(0) = x0
%
%   where s in [0,1] is normalised time and a = tf is the free flight time.
%
%   Algorithm (Chen et al., CJA 2025, Algorithm 1):
%     1. Initialise constant trajectory (Eq. 127)
%     2. Compute G1-G6 at all N LGR nodes (hamiltonian_matrices)
%     3. Assemble and solve TPBVP-2 sparse system for dx, dVx, da, dmu
%     4. Update trajectory; extract feedback gains Ku(s), Ka(s)
%     5. Update augmented-Lagrangian multipliers
%     6. Check convergence qiter; iterate
%
%   Inputs
%     p  - parameter struct from sim_params(case_id)
%
%   Output
%     result - struct with optimal trajectory, feedback gains, convergence info
%
%   Reference: Chen et al., CJA 2025, Algorithm 1 and Eqs. (88)-(124).

fprintf('\n========== PDDP Solver (Case %d) ==========\n', p.case_id);

nx = p.nx;
nu = p.nu;
N  = p.N;

% ── Non-dimensionalisation scales ────────────────────────────────────
xs = p.nd.state_scale;      % (nx x 1)
us = p.nd.control_scale;    % (nu x 1)
ts = p.nd.time_scale;       % scalar

% Scale initial/terminal states
x0_nd  = p.x0 ./ xs;
xf_nd  = p.xf ./ xs;
a0_nd  = p.a0 / ts;

% Non-dimensionalised parameter copy
p_nd                   = p;
p_nd.x0                = x0_nd;
p_nd.xf                = xf_nd;
p_nd.a0                = a0_nd;
p_nd.mu_earth          = p.mu_earth / (p.nd.r_scale * p.nd.V_scale^2);
p_nd.Re                = p.Re       / p.nd.r_scale;
p_nd.H_atm             = p.H_atm   / p.nd.r_scale;
p_nd.Omega             = p.Omega   * p.nd.t_scale;
p_nd.nd.state_scale    = ones(nx,1);
p_nd.nd.control_scale  = ones(nu,1);
p_nd.nd.time_scale     = 1;

% Scale cost weights to ND problem
p_nd.R    = p.R   .* (us * us') * ts;
p_nd.Ra0  = p.Ra0 * ts^2;

% ── LGR grid ─────────────────────────────────────────────────────────
[tau, w, D] = lgr_points(N);
fprintf('[pddp] LGR grid: N=%d, cond(D)=%.3e\n', N, cond(D));

% Map to normalised time s in [0,1)
w_s = w / 2;     % quadrature weights for [0,1]
Ds  = 2 * D;     % differentiation matrix for s in [0,1]
s   = (tau + 1) / 2;   % (N x 1) nodes

% ── Initial guess (Eq. 127): constant trajectory ─────────────────────
u_trim_nd = p.u_trim ./ us;   % ND trim control
x_traj    = repmat(x0_nd, 1, N);
u_traj    = repmat(u_trim_nd, 1, N);
Vx_traj   = zeros(nx, N);
Vxa_traj  = zeros(nx, N);
a_val     = a0_nd;
mu_val    = zeros(nx, 1);

% ── Storage ───────────────────────────────────────────────────────────
Ku_traj     = zeros(nu, nx, N);
Ka_traj     = zeros(nu, N);
qiter_hist  = zeros(p.max_iter, 1);
iter_count  = 0;

lss_opts.verbose      = false;
lss_opts.rcond_floor  = p.reg_eps;
lss_opts.reg_eps      = p.reg_eps;
sol_info              = struct('cond_orig', NaN, 'reg_eps', 0, 'converged', false);

% ── Main iteration loop ───────────────────────────────────────────────
for iter = 1:p.max_iter
    iter_count = iter;

    % ---- Step 2: Compute Hamiltonian matrices at all nodes -----------
    G1_cell      = cell(N,1);  G2_cell = cell(N,1);
    G3_cell      = cell(N,1);  G4_cell = cell(N,1);  %#ok<NASGU>
    G5_cell      = cell(N,1);  G6_cell = cell(N,1);
    g1_cell      = cell(N,1);  g2_cell = cell(N,1);  %#ok<NASGU>
    g3_cell      = cell(N,1);
    Huu_inv_cell = cell(N,1);
    du_star_cell = cell(N,1);

    for k = 1:N
        [G1_cell{k}, G2_cell{k}, G3_cell{k}, G4_cell{k}, ...
         G5_cell{k}, G6_cell{k}, g1_cell{k}, g2_cell{k}, g3_cell{k}, ...
         Huu_inv_cell{k}, du_star_cell{k}] = ...
            hamiltonian_matrices(x_traj(:,k), u_traj(:,k), ...
                                 Vx_traj(:,k), a_val, Vxa_traj(:,k), p_nd);
    end

    % ---- Precompute dynamics Jacobians at all nodes ------------------
    fx_all  = zeros(nx, nx, N);
    fu_all  = zeros(nx, nu, N);
    Kfb_all = zeros(nu, nx, N);
    for k = 1:N
        [~, fxk, fuk] = dynamics_model(x_traj(:,k), u_traj(:,k), p_nd);
        fx_all(:,:,k)  = fxk;
        fu_all(:,:,k)  = fuk;
        Kfb_all(:,:,k) = -Huu_inv_cell{k} * G5_cell{k};
    end

    % ---- Step 3: Assemble TPBVP-2 sparse system ----------------------
    % Solution vector: Y = [dx_1..dx_N, dVx_1..dVx_N, da, dmu]
    %   dx_k   (nx x 1) state deviation at node k
    %   dVx_k  (nx x 1) costate deviation at node k
    %   da     (1 x 1)  free-time deviation
    %   dmu    (nx x 1) terminal multiplier update
    %
    % ODE equations (linearised dynamics):
    %   sum_j Ds(k,j)*dx_j - a*(fx_k + fu_k*Kfb_k)*dx_k - g1_k*da = 0
    %   sum_j Ds(k,j)*dVx_j + a*fx_k^T*dVx_k + a*G1_k*dx_k + a*G2_k*da = a*g3_k
    %
    % Boundary conditions:
    %   dx(s=0) = 0        (initial state is fixed)
    %   dVx(s=1) = phi_xx*dx(N) + phi_xa*da - dmu + [phi_x - Vx(N)]

    dim_x   = N * nx;
    dim_Vx  = N * nx;
    dim_Y   = dim_x + dim_Vx + 1 + nx;

    idx_x   = 1 : dim_x;
    idx_Vx  = dim_x + (1 : dim_Vx);
    idx_a   = dim_x + dim_Vx + 1;
    idx_mu  = dim_x + dim_Vx + 1 + (1:nx);

    n_ode   = 2 * N * nx;
    n_bc    = 2 * nx;
    n_rows  = n_ode + n_bc;

    % Pre-allocate triplet storage (conservative upper bound)
    max_nz = n_ode * (N + 2) + n_bc * (N + 3);
    Ir = zeros(max_nz, 1);
    Jc = zeros(max_nz, 1);
    Vl = zeros(max_nz, 1);
    nz = 0;
    b_rhs = zeros(n_rows, 1);

    % --- dx ODE rows (equations 1 to N*nx) ---
    for k = 1:N
        rb = (k-1)*nx;            % row base (0-indexed within block)
        cb_xk = (k-1)*nx;        % col base for dx_k

        % Differentiation: sum_j Ds(k,j) * dx_j
        for j = 1:N
            dkj = Ds(k,j);
            if abs(dkj) > 1e-14
                cb_xj = (j-1)*nx;
                for ii = 1:nx
                    nz = nz + 1;
                    Ir(nz) = rb + ii;
                    Jc(nz) = idx_x(1) + cb_xj + ii - 1;
                    Vl(nz) = dkj;
                end
            end
        end

        % -a*(fx_k + fu_k*Kfb_k)*dx_k
        Ak = a_val * (fx_all(:,:,k) + fu_all(:,:,k) * Kfb_all(:,:,k));
        for ii = 1:nx
            for jj = 1:nx
                if abs(Ak(ii,jj)) > 1e-14
                    nz = nz + 1;
                    Ir(nz) = rb + ii;
                    Jc(nz) = idx_x(1) + cb_xk + jj - 1;
                    Vl(nz) = -Ak(ii,jj);
                end
            end
        end

        % -g1_k * da
        Bk = g1_cell{k};
        for ii = 1:nx
            nz = nz + 1;
            Ir(nz) = rb + ii;
            Jc(nz) = idx_a;
            Vl(nz) = -Bk(ii);
        end

        b_rhs(rb + (1:nx)) = 0;
    end

    % --- dVx ODE rows (equations N*nx+1 to 2*N*nx) ---
    for k = 1:N
        rb    = N*nx + (k-1)*nx;
        cb_xk = (k-1)*nx;
        cb_Vk = (k-1)*nx;

        % Differentiation: sum_j Ds(k,j) * dVx_j
        for j = 1:N
            dkj = Ds(k,j);
            if abs(dkj) > 1e-14
                cb_Vj = (j-1)*nx;
                for ii = 1:nx
                    nz = nz + 1;
                    Ir(nz) = rb + ii;
                    Jc(nz) = idx_Vx(1) + cb_Vj + ii - 1;
                    Vl(nz) = dkj;
                end
            end
        end

        % +a*fx_k^T * dVx_k
        fxTk = a_val * fx_all(:,:,k)';
        for ii = 1:nx
            for jj = 1:nx
                if abs(fxTk(ii,jj)) > 1e-14
                    nz = nz + 1;
                    Ir(nz) = rb + ii;
                    Jc(nz) = idx_Vx(1) + cb_Vk + jj - 1;
                    Vl(nz) = fxTk(ii,jj);
                end
            end
        end

        % +a*G1_k * dx_k
        G1k = a_val * G1_cell{k};
        for ii = 1:nx
            for jj = 1:nx
                if abs(G1k(ii,jj)) > 1e-14
                    nz = nz + 1;
                    Ir(nz) = rb + ii;
                    Jc(nz) = idx_x(1) + cb_xk + jj - 1;
                    Vl(nz) = G1k(ii,jj);
                end
            end
        end

        % +a*G2_k * da
        G2k = a_val * G2_cell{k};
        for ii = 1:nx
            nz = nz + 1;
            Ir(nz) = rb + ii;
            Jc(nz) = idx_a;
            Vl(nz) = G2k(ii);
        end

        % RHS
        b_rhs(rb + (1:nx)) = a_val * g3_cell{k};
    end

    % --- BC1: dx(s=0) = 0 (first LGR node has tau=-1, s=0) ---
    bc1 = n_ode;
    for ii = 1:nx
        nz = nz + 1;
        Ir(nz) = bc1 + ii;
        Jc(nz) = idx_x(1) + ii - 1;
        Vl(nz) = 1.0;
    end
    b_rhs(bc1 + (1:nx)) = 0;

    % --- BC2: dVx(s=1) = phi_xx*dx(N) + phi_xa*da - dmu ---
    [~, phi_x_tf, phi_xx_tf, phi_xa_tf, ~] = ...
        terminal_cost(x_traj(:,N), a_val, p_nd);
    bc2     = n_ode + nx;
    cb_xN   = (N-1)*nx;
    cb_VxN  = (N-1)*nx;
    for ii = 1:nx
        % dVx(N) coefficient
        nz = nz + 1;
        Ir(nz) = bc2 + ii;
        Jc(nz) = idx_Vx(1) + cb_VxN + ii - 1;
        Vl(nz) = 1.0;
        % -phi_xx * dx(N)
        for jj = 1:nx
            if abs(phi_xx_tf(ii,jj)) > 1e-14
                nz = nz + 1;
                Ir(nz) = bc2 + ii;
                Jc(nz) = idx_x(1) + cb_xN + jj - 1;
                Vl(nz) = -phi_xx_tf(ii,jj);
            end
        end
        % -phi_xa * da
        nz = nz + 1;
        Ir(nz) = bc2 + ii;
        Jc(nz) = idx_a;
        Vl(nz) = -phi_xa_tf(ii);
        % -dmu
        nz = nz + 1;
        Ir(nz) = bc2 + ii;
        Jc(nz) = idx_mu(ii);
        Vl(nz) = -1.0;
    end
    b_rhs(bc2 + (1:nx)) = phi_x_tf - Vx_traj(:,N);

    % ── Assemble and solve ────────────────────────────────────────────
    Ir = Ir(1:nz);
    Jc = Jc(1:nz);
    Vl = Vl(1:nz);
    As_mat = sparse(Ir, Jc, Vl, n_rows, dim_Y);

    lss_opts.verbose = p.verbose;
    [Y_sol, sol_info] = solve_scaled_linear_system(As_mat, b_rhs, lss_opts);

    if p.verbose
        fprintf('[pddp] iter=%d: cond(As)=%.3e  reg=%.1e  conv=%d\n', ...
                iter, sol_info.cond_orig, sol_info.reg_eps, sol_info.converged);
    end

    % ── Extract update components ─────────────────────────────────────
    dx_vec  = Y_sol(idx_x);
    dVx_vec = Y_sol(idx_Vx);
    da      = real(Y_sol(idx_a));
    dmu     = Y_sol(idx_mu);

    dx_traj  = reshape(dx_vec,  nx, N);
    dVx_traj = reshape(dVx_vec, nx, N);

    % ── Convergence criterion qiter ───────────────────────────────────
    update_norm = norm([dx_vec; dVx_vec; da; dmu]);
    state_norm  = norm([x_traj(:); Vx_traj(:); a_val; mu_val]) + 1e-10;
    qiter       = update_norm / state_norm;
    qiter_hist(iter) = qiter;

    fprintf('[pddp] iter=%2d: qiter=%.4e  |dx|=%.3e  |da|=%.3e\n', ...
            iter, qiter, norm(dx_vec), abs(da));

    % ── Update trajectory ─────────────────────────────────────────────
    x_traj  = x_traj  + dx_traj;
    Vx_traj = Vx_traj + dVx_traj;
    a_val   = max(1e-6, a_val + da);   % keep a positive
    mu_val  = mu_val  + dmu;

    % ── Update controls (stationarity condition) ──────────────────────
    for k = 1:N
        u_traj(:,k) = u_traj(:,k) + du_star_cell{k};
        u_traj(:,k) = max(p.u_min./us, min(p.u_max./us, u_traj(:,k)));
    end

    % ── Extract feedback gains ────────────────────────────────────────
    for k = 1:N
        Ku_traj(:,:,k) = Kfb_all(:,:,k);
        Ka_traj(:,k)   = -Huu_inv_cell{k} * G6_cell{k};
    end

    % ── Update Vxa (cross Hessian approximation) ──────────────────────
    if abs(da) > 1e-10 && abs(a_val) > 1e-10
        Vxa_traj = Vx_traj * (da / a_val^2);
    end

    % ── Augmented Lagrangian update ───────────────────────────────────
    c_term   = x_traj(:,N) - xf_nd;          % constraint residual
    c_phys   = norm(c_term .* xs);            % physical units

    if p.verbose
        fprintf('[pddp]        terminal residual = %.4e\n', c_phys);
    end

    if qiter < 0.5 || iter == p.max_iter
        p_nd.lambda_term = p_nd.lambda_term + p_nd.rho_term * c_term;
        if c_phys > 0.1 && p_nd.rho_term < 1e5
            p_nd.rho_term = min(p_nd.rho_term * 2, 1e5);
        end
    end

    % ── Convergence check ─────────────────────────────────────────────
    if qiter < p.q_tol
        fprintf('[pddp] CONVERGED at iter=%d (qiter=%.4e)\n', iter, qiter);
        break
    end
end

% ── Restore physical units ────────────────────────────────────────────
x_phys  = x_traj  .* xs;
u_phys  = u_traj  .* us;
Vx_phys = Vx_traj ./ xs;
a_phys  = a_val   *  ts;

% Feedback gain in physical units
Ku_phys = zeros(nu, nx, N);
for k = 1:N
    for ii = 1:nu
        for jj = 1:nx
            Ku_phys(ii,jj,k) = Ku_traj(ii,jj,k) * us(ii) / xs(jj);
        end
    end
end

% ── Terminal accuracy ─────────────────────────────────────────────────
term_err = norm(x_traj(:,N) .* xs - p.xf);
fprintf('[pddp] Final terminal error: %.4e  a_opt=%.4f s  iter=%d\n', ...
        term_err, a_phys, iter_count);

% ── Package results ───────────────────────────────────────────────────
result.x_traj   = x_phys;
result.u_traj   = u_phys;
result.Vx_traj  = Vx_phys;
result.Ku_traj  = Ku_phys;
result.Ka_traj  = Ka_traj;
result.a_opt    = a_phys;
result.iter     = iter_count;
result.qiter    = qiter_hist(1:iter_count);
result.tau      = tau;
result.s        = s;
result.w        = w_s;
result.p        = p;
result.term_err = term_err;

result.info.cond_D      = cond(D);
result.info.sol_info    = sol_info;
result.info.rho_term    = p_nd.rho_term;
result.info.lambda_term = p_nd.lambda_term;

fprintf('============================================\n\n');

end
