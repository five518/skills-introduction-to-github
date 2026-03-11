function [tau, w, D] = lgr_points(N)
% LGR_POINTS  Legendre-Gauss-Radau (LGR) nodes, weights and differentiation
%             matrix on the interval [-1, 1).
%
%   [tau, w, D] = lgr_points(N)
%
%   Inputs
%     N   – number of collocation nodes  (N >= 2)
%
%   Outputs
%     tau – (N×1) LGR nodes in [-1, +1)   (last node is NOT +1)
%     w   – (N×1) quadrature weights
%     D   – (N×N) pseudospectral differentiation matrix such that
%               ẋ ≈ D * x   on the scaled problem interval
%
%   The implementation uses the barycentric Lagrange interpolation formula
%   for the differentiation matrix, which is numerically superior to the
%   Vandermonde approach for large N.
%
%   Condition-number info is printed to the console for monitoring.
%
%   Reference: Garg et al. (2010), Automatica 46(11), pp. 1931-1938.
%              Also used in: Chen et al., CJA 2025.

if N < 2
    error('lgr_points: N must be >= 2.');
end

% ── 1. Find LGR nodes as roots of P_{N-1} + P_N ─────────────────────
% We use the companion-matrix approach (eigenvalue method) for robustness.
%
% The LGR nodes on [-1,1) satisfy:
%   P_{N-1}(tau) + P_N(tau) = 0,  with tau == -1 always included.
% We compute the roots of P_{N-1} + P_N via the Jacobi-matrix eigenvalue
% method for the (N-1)-point Gauss nodes, then append tau = -1.

% Compute Gauss–Lobatto points for initial bracketing using the
% standard tridiagonal Jacobi approach for Gauss points of degree N-1.
n = N - 1;  % degree for interior nodes

if n == 0
    tau = -1;
    w   =  2;
    D   =  0;
    return
end

% Tridiagonal Jacobi matrix for Legendre polynomials (order n)
beta = (1:n-1) ./ sqrt(4*(1:n-1).^2 - 1);
J    = diag(beta, 1) + diag(beta, -1);
[V, L] = eig(J);
tau_g  = sort(diag(L));     % Gauss nodes for degree n  (interior nodes)

% LGR nodes include -1 and the N-1 Gauss nodes of P_{N-1} + P_N.
% A stable approach: the LGR nodes are the zeros of (1+x)*P_{N-1}(x),
% i.e. the N-1 Gauss nodes of the Jacobi polynomial P^{1,0}_{N-1}.

% Use the known recurrence for Jacobi P^{1,0} nodes via eigenvalues.
% Jacobi (alpha=1, beta=0) tridiagonal elements:
% a_k = (beta^2 - alpha^2) / ((2k-2+alpha+beta)(2k+alpha+beta))   (off-diag)
% b_k diagonal = 0 for alpha=beta; for alpha=1,beta=0:
%   b_k = (alpha-beta) / (2k-2+alpha+beta+2) * something – see below.

alpha_j = 1;  beta_j = 0;
a_diag = zeros(n, 1);
b_diag = zeros(n-1, 1);
for k = 1:n
    % diagonal entries
    if k == 1
        a_diag(k) = (beta_j - alpha_j) / (2 + alpha_j + beta_j);
    else
        a_diag(k) = (beta_j^2 - alpha_j^2) / ...
                    ((2*k - 2 + alpha_j + beta_j) * (2*k + alpha_j + beta_j));
    end
end
for k = 1:n-1
    num = 4*k*(k + alpha_j)*(k + beta_j)*(k + alpha_j + beta_j);
    den = (2*k + alpha_j + beta_j)^2 * ...
          ((2*k + alpha_j + beta_j)^2 - 1);
    b_diag(k) = sqrt(num / den);
end

Jac  = diag(a_diag) + diag(b_diag, 1) + diag(b_diag, -1);
tau_int = sort(real(eig(Jac)));   % N-1 interior LGR nodes in (-1,1)

tau = [-1; tau_int];   % full N-node vector, first node is always -1

% ── 2. Quadrature weights ─────────────────────────────────────────────
% LGR weights: w_i = 1/(N^2 * P_{N-1}(tau_i)^2)  for i != -1
% Special weight at tau = -1: w_0 = 2 / N^2
%
% Compute via Legendre polynomial evaluation at nodes.
[~, P] = legendre_eval(tau, N);   % P is the N-th Legendre polynomial

w = zeros(N, 1);
for i = 1:N
    if abs(tau(i) + 1) < 1e-14
        w(i) = 2 / N^2;
    else
        % LGR weight formula (Garg 2010, Eq. 6)
        Pn_1 = legendre_eval(tau(i), N-1);
        w(i) = (1 - tau(i)) / (N * Pn_1)^2;
    end
end

% ── 3. Differentiation matrix (barycentric formula) ──────────────────
% The N×N LGR differentiation matrix D satisfies
%   ẋ(tau_i) ≈ sum_j D_{ij} x(tau_j)
%
% Barycentric weights c_i for Lagrange interpolant through tau_1..tau_N:
c = ones(N, 1);
for i = 1:N
    for j = 1:N
        if i ~= j
            c(i) = c(i) * (tau(i) - tau(j));
        end
    end
    c(i) = 1 / c(i);
end

D = zeros(N, N);
for i = 1:N
    for j = 1:N
        if i ~= j
            D(i,j) = (c(j)/c(i)) / (tau(i) - tau(j));
        end
    end
    D(i,i) = -sum(D(i,:));   % diagonal by row-sum property
end

% ── 4. Condition-number monitoring ───────────────────────────────────
cond_D = cond(D);
if cond_D > 1e10
    warning('lgr_points: D matrix is ill-conditioned (cond = %.3e, N = %d).', ...
            cond_D, N);
end
fprintf('[lgr_points] N=%d  cond(D)=%.3e\n', N, cond_D);

end

% ── Helper: evaluate Legendre polynomial P_n and P_{n+1} at x ────────
function [Pn, Pnp1] = legendre_eval(x, n)
% Returns P_n(x) using three-term recurrence.  x may be a vector.
if n == 0
    Pn   = ones(size(x));
    Pnp1 = x;
    return
end
Pm1 = ones(size(x));
P0  = x;
for k = 1:n-1
    Pp1 = ((2*k+1)*x.*P0 - k*Pm1) / (k+1);
    Pm1 = P0;
    P0  = Pp1;
end
Pn   = P0;
Pnp1 = ((2*n+1)*x.*Pn - n*Pm1) / (n+1);
end
