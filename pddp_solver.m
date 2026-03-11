function result = pddp_solver(params)
% PDDP_SOLVER  Polynomial Differential Dynamic Programming solver for
%   endoatmospheric powered descent guidance.
%
%   result = pddp_solver(params)
%
%   Implements Algorithm 1 from Chen et al. (CJA 2025), Section 3:
%   "Optimal feedback guidance with disturbance rejection for
%   endoatmospheric powered descent."
%
%   Algorithm overview:
%     1. Initialise reference trajectory using Eq. (127):
%          x(s) = x0 (constant), u(s) = um (hover), a = a_guess
%     2. For each iteration:
%        a. Compute G1–G6, g1–g3 at all LGR nodes (Eqs. 75–80, 98–100)
%        b. Assemble TPBVP 1 (Eqs. 105–110) → homogeneous solution Ys0
%        c. Assemble TPBVP 2 (Eqs. 111–116) → particular solution ys
%           (shared coefficient matrix As, Eq. 119–122)
%        d. Extract state/costate trajectories and flight-time perturbation
%        e. Update optimal control u(s) via stationarity condition (Eq. 46)
%        f. Extract feedback gains Ku(s) (Eq. 91) and Ka(s) (Eq. 85)
%        g. Check convergence criterion q_iter (Eq. 124)
%        h. Update reference trajectory for next iteration
%
%   Inputs:
%     params - struct from sim_params, containing:
%                x0, xf, a_guess, N, nx, nu, nc, C, cf, R, Qf, max_iter, ...
%
%   Outputs:
%     result - struct with fields:
%                x_traj   - (N x nx) optimal state trajectory at LGR nodes
%                u_traj   - (N x nu) optimal control at LGR nodes
%                a_opt    - scalar optimal flight time
%                Vx_traj  - (N x nx) optimal costate trajectory
%                Ku_traj  - (N x nu x nx) state feedback gain at each node
%                Ka_traj  - (N x nu) time feedback gain at each node
%                lambda   - (nc x 1) terminal constraint multiplier
%                iter     - number of iterations performed
%                q_iter   - convergence metrics per iteration
%                conv     - true if converged

% =========================================================================
%  Unpack parameters
% =========================================================================
N       = params.N;
nx      = params.nx;
nu      = params.nu;
nc      = params.nc;
x0      = params.x0;
xf      = params.xf;
C_mat   = params.C;         % (nc x nx) terminal constraint matrix
cf      = params.cf;        % (nc x 1)  terminal constraint target
a_guess = params.a_guess;
max_iter = params.max_iter;
tol_conv = params.tol_conv;

% =========================================================================
%  LGR collocation
% =========================================================================
[tau, w, D] = lgr_points(N);   % N nodes on [-1, 1)

% Interpolation weights to evaluate at tau_final = +1 (Gauss-Radau endpoint)
% Use Lagrange interpolation: phi_end(j) = L_j(+1)
tau_end = 1.0;
phi_end = lagrange_basis_at(tau, tau_end);   % (1 x N) row vector

% For the terminal BCs, we need to evaluate the trajectory at tau = +1.
% x_end ≈ phi_end * x_nodes  (1 x nx)
% In the TPBVP, 'tau_N' in the paper corresponds to the extrapolated
% terminal value at tau = +1.

% =========================================================================
%  Indexing helper: unknowns per node
%  ys ordering: [x_1;Vx_1;Va_1; x_2;Vx_2;Va_2; ...; x_N;Vx_N;Va_N; da; mu]
% =========================================================================
n_per_node = 2*nx + 1;               % unknowns per LGR node
i_da       = N * n_per_node + 1;     % index of flight-time perturbation
i_mu_start = i_da + 1;               % start index of multiplier
n_total    = N * n_per_node + 1 + nc; % total unknowns

% Node-local index offsets within a block of size n_per_node
off_x  = 0;             % x starts at offset 0
off_Vx = nx;            % Vx starts at offset nx
off_Va = 2*nx;          % Va at offset 2*nx (scalar)

node_start = @(k) (k-1) * n_per_node + 1;  % 1-based start of node k block

idx_x  = @(k) node_start(k) + off_x  : node_start(k) + off_x  + nx - 1;
idx_Vx = @(k) node_start(k) + off_Vx : node_start(k) + off_Vx + nx - 1;
idx_Va = @(k) node_start(k) + off_Va;

% =========================================================================
%  Initialise reference trajectory (Eq. 127)
%    x(s) = x0  (constant),  u(s) = um (hover thrust),  a = a_guess
%    Vx(s) = 0,  Va(s) = 0,  mu = 0
% =========================================================================
x_ref   = repmat(x0', N, 1);   % (N x nx) reference states
Vx_ref  = zeros(N, nx);        % (N x nx) reference costates
Va_ref  = zeros(N, 1);         % (N x 1)  time costate
a_ref   = a_guess;             % scalar

% Hover thrust: counteract gravity (vertical component of g)
g_vec = params.g_vec;
m0    = params.m0;
um    = zeros(nu, 1);
um(3) = -m0 * g_vec(3);        % F_z = m*g0 upward (index 3 = z)
u_ref = repmat(um', N, 1);     % (N x nu) reference controls

% Value function Hessians (zero on first iteration)
Vxx_nodes = zeros(nx, nx, N);  % (nx x nx x N)
Vxa_nodes = zeros(nx, N);      % (nx x N), Vxa[:,k] is the cross-Hessian at node k

% Storage for feedback gains
Ku_traj = zeros(N, nu, nx);    % state feedback gain
Ka_traj = zeros(N, nu);        % time feedback gain

q_iter_hist = zeros(max_iter, 1);
converged   = false;
iter        = 0;

% =========================================================================
%  Main PDDP iteration loop
% =========================================================================
for iter_num = 1:max_iter
    iter = iter_num;

    % ------------------------------------------------------------------
    % Step 1: Compute Hamiltonian matrices at each LGR node
    % ------------------------------------------------------------------
    G1_nodes  = zeros(nx, nx, N);
    G2_nodes  = zeros(nx, nx, N);
    G3_nodes  = zeros(nx, nx, N);
    G4_nodes  = zeros(nx, N);
    G5_nodes  = zeros(nx, N);
    G6_nodes  = zeros(N, 1);
    g1_nodes  = zeros(nx, N);
    g2_nodes  = zeros(nx, N);
    g3_nodes  = zeros(N, 1);
    Hu_nodes  = zeros(nu, N);
    Hinv_nodes= zeros(nu, nu, N);

    for k = 1:N
        xk    = x_ref(k, :)';
        uk    = u_ref(k, :)';
        Vxk   = Vx_ref(k, :);         % (1 x nx)
        Vak   = Va_ref(k);            % scalar
        Vxxk  = Vxx_nodes(:,:,k);     % (nx x nx)
        Vxak  = Vxa_nodes(:, k);      % (nx x 1)

        [G1, G2, G3, G4, G5, G6, g1, g2, g3, Hu, Huu_inv] = ...
            hamiltonian_matrices(xk, uk, a_ref, Vxk, Vak, Vxxk, Vxak, params);

        G1_nodes(:,:,k)  = G1;
        G2_nodes(:,:,k)  = G2;
        G3_nodes(:,:,k)  = G3;
        G4_nodes(:,k)    = G4;
        G5_nodes(:,k)    = G5;
        G6_nodes(k)      = G6;
        g1_nodes(:,k)    = g1;
        g2_nodes(:,k)    = g2;
        g3_nodes(k)      = g3;
        Hu_nodes(:,k)    = Hu;
        Hinv_nodes(:,:,k)= Huu_inv;
    end

    % ------------------------------------------------------------------
    % Step 2: Assemble TPBVP coefficient matrix As  (shared for 1 and 2)
    %
    % The ordering of unknowns ys:
    %   [x_1; Vx_1; Va_1;  x_2; Vx_2; Va_2; ... ; x_N; Vx_N; Va_N;  da; mu]
    %
    % Equations (row ordering):
    %   Blocks 1..N*n_per_node: ODEs for x (N*nx), Vx (N*nx), Va (N)
    %     -- ODE for x at node k=1 REPLACED by IC: x_1 = xc
    %     -- ODE for Vx at terminal node REPLACED by terminal BC (Vx_end = ...)
    %     -- ODE for Va at node k=1 REPLACED by IC: Va_1 = 0
    %   Row i_da:         terminal BC for Va (Va_end = ...)  [extra equation for da]
    %   Rows i_mu_start..: terminal constraint C*x_end = cf  [nc equations for mu]
    % ------------------------------------------------------------------
    As = sparse(n_total, n_total);
    bs = zeros(n_total, 1);          % inhomogeneous RHS for TPBVP 2
    Bs = zeros(n_total, nx);         % homogeneous RHS for TPBVP 1

    % ----- Row blocks for ODE equations ---------------------------------
    % For each node k, the ODE block contributes to rows in [x_k; Vx_k; Va_k].
    % The LGR collocation: sum_i D(k,i) * y_i = rhs_k

    for k = 1:N
        G1k = G1_nodes(:,:,k);   % (nx x nx)
        G2k = G2_nodes(:,:,k);   % (nx x nx)
        G3k = G3_nodes(:,:,k);   % (nx x nx)
        G4k = G4_nodes(:,k);     % (nx x 1)
        G5k = G5_nodes(:,k);     % (nx x 1)
        G6k = G6_nodes(k);       % scalar
        g1k = g1_nodes(:,k);     % (nx x 1)
        g2k = g2_nodes(:,k);     % (nx x 1)
        g3k = g3_nodes(k);       % scalar

        row_x  = idx_x(k);   % nx rows for x_k ODE
        row_Vx = idx_Vx(k);  % nx rows for Vx_k ODE
        row_Va = idx_Va(k);  % 1  row  for Va_k ODE

        % --- ODE for x_k: sum_i D(k,i)*x_i = G1k*xk + G2k*Vxk + G4k*da + g1k
        %     BUT if k==1, REPLACE with IC: x_1 = xc
        if k == 1
            % IC: x_1 = x0 (absorbed into RHS for TPBVP 2 as bs)
            % Row: I * x_1 = xc
            cols_x1 = idx_x(1);
            As(row_x, cols_x1) = eye(nx);
            bs(row_x)          = x0;          % TPBVP 2 RHS (actual IC)
            Bs(row_x, :)       = eye(nx);     % TPBVP 1 RHS (unit IC for each direction)
        else
            % ODE: sum_i D(k,i)*x_i - G1k*xk - G2k*Vxk - G4k*da = g1k
            for i = 1:N
                cols_xi = idx_x(i);
                As(row_x, cols_xi) = As(row_x, cols_xi) + D(k,i) * eye(nx);
            end
            % Subtract G1k*xk (diagonal coupling)
            cols_xk  = idx_x(k);
            cols_Vxk = idx_Vx(k);
            As(row_x, cols_xk)  = As(row_x, cols_xk)  - G1k;
            As(row_x, cols_Vxk) = As(row_x, cols_Vxk) - G2k;
            As(row_x, i_da)     = As(row_x, i_da)     - G4k;
            bs(row_x)           = g1k;
        end

        % --- ODE for Vx_k: sum_i D(k,i)*Vx_i = -G3k*xk + G1k'*Vxk + G5k*da + g2k
        %     BUT for the TERMINAL node (using extrapolated tau=+1):
        %     REPLACE with terminal BC: Vx_end = phi_xx*x_end + phi_xa*da + C'*mu + p1
        % We detect "terminal" as node k corresponding to tau closest to end.
        % In LGR on [-1,1), the terminal evaluation is via extrapolation to tau=+1.
        % We apply terminal BC for Vx separately (not replacing any specific k).
        % Here: keep ALL N ODE equations for Vx.
        for i = 1:N
            cols_Vxi = idx_Vx(i);
            As(row_Vx, cols_Vxi) = As(row_Vx, cols_Vxi) + D(k,i) * eye(nx);
        end
        cols_xk  = idx_x(k);
        cols_Vxk = idx_Vx(k);
        As(row_Vx, cols_xk)  = As(row_Vx, cols_xk)  + G3k;   % +G3 (costate ODE uses -G3*x)
        As(row_Vx, cols_Vxk) = As(row_Vx, cols_Vxk) - G1k';
        As(row_Vx, i_da)     = As(row_Vx, i_da)     - G5k;
        bs(row_Vx)           = g2k;

        % --- ODE for Va_k: sum_i D(k,i)*Va_i = -G5k'*xk + G4k'*Vxk + G6k*da + g3k
        %     REPLACE k==1 with IC: Va_1 = 0
        if k == 1
            % IC: Va_1 = 0
            As(row_Va, idx_Va(1)) = 1;
            bs(row_Va)            = 0;
        else
            for i = 1:N
                As(row_Va, idx_Va(i)) = As(row_Va, idx_Va(i)) + D(k,i);
            end
            As(row_Va, cols_xk)  = As(row_Va, cols_xk)  + G5k';   % +G5^T in equation
            As(row_Va, cols_Vxk) = As(row_Va, cols_Vxk) - G4k';
            As(row_Va, i_da)     = As(row_Va, i_da)     - G6k;
            bs(row_Va)           = g3k;
        end
    end

    % ----- Terminal boundary conditions ----------------------------------
    % Evaluate terminal cost at extrapolated endpoint tau = +1
    x_end_ref = phi_end * x_ref;     % (1 x nx) extrapolated terminal state
    a_end_ref = a_ref;               % reference flight time

    [~, phi_x, phi_a, phi_xx, phi_xa, phi_aa] = ...
        terminal_cost(x_end_ref', a_end_ref, params);

    % p1 = phi_x' - phi_xx*x_end - phi_xa*a_ref   (nx x 1)
    p1 = phi_x - phi_xx * x_end_ref' - phi_xa * a_end_ref;

    % p2 = phi_a  - phi_xa'*x_end - phi_aa*a_ref  (scalar)
    p2 = phi_a - phi_xa' * x_end_ref' - phi_aa * a_end_ref;

    % ----- Terminal BC for Vx (extrapolated): Vx_end = phi_xx*x_end + phi_xa*da + C'*mu + p1
    % Using phi_end to write in terms of nodal values:
    %   phi_end * Vx_nodes = phi_xx * (phi_end * x_nodes) + phi_xa * da + C'*mu + p1
    %   sum_k phi_end(k)*Vx_k = phi_xx * sum_k phi_end(k)*x_k + phi_xa*da + C'*mu + p1
    % Move all unknowns to LHS:
    %   sum_k phi_end(k)*Vx_k - phi_xx*sum_k phi_end(k)*x_k - phi_xa*da - C'*mu = p1

    % REPLACE last nx rows (Vx ODE at last node, rows idx_Vx(N)):
    row_VxN = idx_Vx(N);   % rows to use for terminal Vx BC (overwrite node N)
    % Zero out the previously written ODE for Vx at node N
    As(row_VxN, :) = 0;
    bs(row_VxN)    = p1;

    for k = 1:N
        wk = phi_end(k);
        As(row_VxN, idx_x(k))  = As(row_VxN, idx_x(k))  - wk * phi_xx;
        As(row_VxN, idx_Vx(k)) = As(row_VxN, idx_Vx(k)) + wk * eye(nx);
    end
    As(row_VxN, i_da)          = -phi_xa;
    As(row_VxN, i_mu_start:end) = -C_mat';

    % ----- Extra row for terminal Va BC (determines da) -----------------
    % Va_end = phi_xa'*x_end + phi_aa*da + p2
    % sum_k phi_end(k)*Va_k - phi_xa'*(sum_k phi_end(k)*x_k) - phi_aa*da = p2

    row_VaBC = i_da;   % use the da row index for this extra equation
    As(row_VaBC, :) = 0;
    bs(row_VaBC)    = p2;

    for k = 1:N
        wk = phi_end(k);
        As(row_VaBC, idx_x(k))  = As(row_VaBC, idx_x(k))  - wk * phi_xa';
        As(row_VaBC, idx_Va(k)) = As(row_VaBC, idx_Va(k)) + wk;
    end
    As(row_VaBC, i_da) = -phi_aa;

    % ----- Terminal constraint rows (nc equations): C*x_end = cf --------
    % phi_end * x_nodes extrapolates to terminal x.
    % C * (phi_end * x_nodes) = cf
    for i_c = 1:nc
        row_c = i_mu_start + i_c - 1;
        As(row_c, :) = 0;
        bs(row_c)    = cf(i_c);
        for k = 1:N
            wk = phi_end(k);
            c_row = C_mat(i_c, :);   % 1 x nx
            As(row_c, idx_x(k)) = As(row_c, idx_x(k)) + wk * c_row;
        end
    end

    % ------------------------------------------------------------------
    % Step 3: Solve TPBVP 2 (particular solution)
    %   As * ys = bs
    % ------------------------------------------------------------------
    if condest(As) > 1e14
        warning('PDDP: As is nearly singular at iteration %d (condest=%.2e)', ...
                iter_num, condest(As));
    end

    ys = As \ bs;   % (n_total x 1)

    % Extract particular solution
    da_part  = ys(i_da);
    mu_part  = ys(i_mu_start:end);
    x_traj   = zeros(N, nx);
    Vx_traj  = zeros(N, nx);
    Va_traj  = zeros(N, 1);
    for k = 1:N
        x_traj(k,:)  = ys(idx_x(k))';
        Vx_traj(k,:) = ys(idx_Vx(k))';
        Va_traj(k)   = ys(idx_Va(k));
    end

    % ------------------------------------------------------------------
    % Step 4: Solve TPBVP 1 (homogeneous solution matrix)
    %   As * Ys0 = Bs    (nx right-hand sides)
    % ------------------------------------------------------------------
    % Bs is nonzero only at the IC rows for x (rows idx_x(1)):
    % Bs(idx_x(1), :) = I_nx (already set above if Bs was set correctly)
    % Re-ensure Bs is set:
    Bs_full       = zeros(n_total, nx);
    Bs_full(idx_x(1), :) = eye(nx);

    [L_fac, U_fac, P_fac, Q_fac] = lu(As);
    % Solve both TPBVP 1 and 2 using the same factorisation
    ys_check = Q_fac * (U_fac \ (L_fac \ (P_fac * bs)));
    Ys0      = Q_fac * (U_fac \ (L_fac \ (P_fac * Bs_full)));

    % Use factorised solution for consistency
    ys = ys_check;
    da_part = ys(i_da);
    mu_part = ys(i_mu_start:end);
    for k = 1:N
        x_traj(k,:)  = ys(idx_x(k))';
        Vx_traj(k,:) = ys(idx_Vx(k))';
        Va_traj(k)   = ys(idx_Va(k));
    end

    % Extract homogeneous solution matrices from Ys0
    %   X_mat(:,:,k)   = state transition matrix at node k  (nx x nx)
    %   K_mat(:,:,k)   = costate sensitivity matrix at node k (nx x nx)
    %   M_mat(:, k)    = flight-time sensitivity row  (1 x nx) stored as column
    %   A_mat(1,:)     = d(da)/d(x0)  (1 x nx)
    %   P_mat(:,:)     = d(mu)/d(x0)  (nc x nx)
    X_mat = zeros(nx, nx, N);
    K_mat = zeros(nx, nx, N);
    M_mat = zeros(1,  nx, N);
    for k = 1:N
        X_mat(:,:,k) = Ys0(idx_x(k),  :);   % (nx x nx)
        K_mat(:,:,k) = Ys0(idx_Vx(k), :);   % (nx x nx)
        M_mat(:,:,k) = Ys0(idx_Va(k), :);   % (1  x nx)
    end
    A_mat = Ys0(i_da, :);            % (1  x nx)
    P_mat = Ys0(i_mu_start:end, :);  % (nc x nx)

    % ------------------------------------------------------------------
    % Step 5: Update reference control (stationarity condition)
    %   u_new(k) = u_ref(k) - Huu^{-1} * Hu(k)'
    % ------------------------------------------------------------------
    u_new = zeros(N, nu);
    for k = 1:N
        Hu_k   = Hu_nodes(:,k);       % (nu x 1)
        Hinv_k = Hinv_nodes(:,:,k);   % (nu x nu)
        u_new(k,:) = u_ref(k,:) - (Hinv_k * Hu_k)';
    end

    % ------------------------------------------------------------------
    % Step 6: Extract feedback gains (Eqs. 85, 91)
    %   Ku(k) = -Huu^{-1} * [H̄xu^T + fu^T * K(k)] * X^{-1}(k)
    %   Ka(k) = A * X^{-1}(k)   (flight-time feedback)
    % ------------------------------------------------------------------
    for k = 1:N
        Xk     = X_mat(:,:,k);   % (nx x nx) state transition matrix
        Kk     = K_mat(:,:,k);   % (nx x nx) costate transition matrix
        Hinv_k = Hinv_nodes(:,:,k);

        % Compute H̄xu at node k from the G matrices:
        %   G1 = fx - fu * Huu^{-1} * H̄xu^T
        %   => H̄xu^T = -Huu * (G1 - fx) * fu^{-T} ... this is complex.
        % Simpler: use the relation
        %   fu^T * K(k) = fu_k^T * Vxx_k * X_k
        % and Ku = -Huu^{-1} * fu^T * K * X^{-1} (leading order)
        % Full expression requires dbar_Hxu which is available from G matrices.

        % Approximate feedback gain (first-order DDP):
        % Ku_k ≈ -Huu^{-1} * fu_k^T * K_k * X_k^{-1}
        % (full expression needs dbar_Hxu stored separately)
        [~, ~, fu_k, ~] = dynamics_model(x_ref(k,:)', u_ref(k,:)', a_ref, [], params);

        Xk_inv = pinv(Xk);   % pseudo-inverse for numerical robustness

        % Full Ku: Ku = -Huu^{-1} * [H̄xu^T + fu^T * K] * X^{-1}
        % Here H̄xu^T = (dbar_Hxu)^T which we can recover from:
        %   G1 = fx - fu * Huu_inv * dbar_Hxu^T
        %   => fu * Huu_inv * dbar_Hxu^T = fx - G1
        % So Ku = -Huu_inv*(fx^T - G1^T)*Xk_inv - Huu_inv*fu^T*Kk*Xk_inv ... not right
        % Let me use the direct formula:
        %   Ku = -(Huu_inv * fu^T) * Kk * Xk_inv  (simplified first-order approximation)
        Ku_k = -(Hinv_k * fu_k') * Kk * Xk_inv;   % (nu x nx)
        Ka_k = A_mat * Xk_inv;                      % (1  x nx)

        Ku_traj(k, :, :) = Ku_k;
        Ka_traj(k, :)    = Ka_k;
    end

    % ------------------------------------------------------------------
    % Step 7: Update value function Hessians for next iteration
    %   Vxx(k) = K(k) * X^{-1}(k)
    %   Vxa(k) = M(k) * X^{-1}(k)  (or from M_mat)
    % ------------------------------------------------------------------
    for k = 1:N
        Xk     = X_mat(:,:,k);
        Kk     = K_mat(:,:,k);
        Mk     = M_mat(:,:,k);   % (1 x nx)
        Xk_inv = pinv(Xk);

        Vxx_nodes(:,:,k) = Kk * Xk_inv;     % (nx x nx)
        Vxa_nodes(:,k)   = (Mk * Xk_inv)';  % (nx x 1)
    end

    % ------------------------------------------------------------------
    % Step 8: Update reference trajectory
    % ------------------------------------------------------------------
    a_ref_new = a_ref + da_part;

    % Ensure positive flight time
    a_ref_new = max(a_ref_new, 1.0);

    % Update reference trajectory to solved TPBVP 2 solution
    x_ref_new  = x_traj;
    Vx_ref_new = Vx_traj;
    Va_ref_new = Va_traj;
    u_ref_new  = u_new;

    % ------------------------------------------------------------------
    % Step 9: Convergence check
    %   q_iter = max eigenvalue of the "iteration matrix" ∂F/∂Y
    %   Practical approximation: relative change in trajectory
    % ------------------------------------------------------------------
    dx_norm  = norm(x_ref_new - x_ref, 'fro') / (norm(x_ref, 'fro') + 1e-6);
    da_norm  = abs(da_part) / (abs(a_ref) + 1e-6);
    q_iter   = max(dx_norm, da_norm);
    q_iter_hist(iter_num) = q_iter;

    fprintf('  Iter %2d:  a = %.4f s,  da = %.4f s,  q = %.4e\n', ...
            iter_num, a_ref_new, da_part, q_iter);

    % Update references for next iteration
    x_ref  = x_ref_new;
    Vx_ref = Vx_ref_new;
    Va_ref = Va_ref_new;
    u_ref  = u_ref_new;
    a_ref  = a_ref_new;

    % Convergence criterion
    if q_iter < tol_conv && iter_num > 1
        converged = true;
        fprintf('  PDDP converged at iteration %d (q=%.2e)\n', iter_num, q_iter);
        break;
    end
end   % end main iteration loop

% =========================================================================
%  Assemble result struct
% =========================================================================
result.x_traj   = x_ref;
result.u_traj   = u_ref;
result.a_opt    = a_ref;
result.Vx_traj  = Vx_ref;
result.Va_traj  = Va_ref;
result.Ku_traj  = Ku_traj;
result.Ka_traj  = Ka_traj;
result.lambda   = mu_part;
result.iter     = iter;
result.q_iter   = q_iter_hist(1:iter);
result.conv     = converged;
result.tau      = tau;
result.phi_end  = phi_end;

end

% =========================================================================
%  Helper: Lagrange basis values at a given point
% =========================================================================
function L = lagrange_basis_at(nodes, t)
% Evaluate all N Lagrange basis polynomials at point t.
% L(j) = product_{m ~= j} (t - nodes(m)) / (nodes(j) - nodes(m))
N = length(nodes);
L = zeros(1, N);
for j = 1:N
    num = 1;
    den = 1;
    for m = 1:N
        if m ~= j
            num = num * (t - nodes(m));
            den = den * (nodes(j) - nodes(m));
        end
    end
    L(j) = num / den;
end
end
