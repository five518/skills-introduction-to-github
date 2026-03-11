function [tau, w, D] = lgr_points(N)
% LGR_POINTS  Compute N Legendre-Gauss-Radau (left) collocation points,
%             quadrature weights, and differentiation matrix on [-1, 1).
%
%   [tau, w, D] = lgr_points(N)
%
%   Returns N LGR nodes that include tau(1) = -1 (left endpoint).  The
%   remaining N-1 nodes are the roots of P_{N-1}(tau) + P_N(tau) on (-1,1),
%   found by Newton-Raphson iteration with Chebyshev initial guesses.
%
%   The differentiation matrix D satisfies:
%       D * f_vec  ≈  df/dtau  at the N LGR nodes
%   where  f_vec = [f(tau_1); ...; f(tau_N)].
%
%   LGR exactly integrates polynomials of degree 2N-2.
%   LGR exactly differentiates polynomials of degree N-1.
%
%   References:
%     Garg et al. (2010), "A unified framework for the numerical solution
%     of optimal control problems using pseudospectral methods", Automatica.
%
%   Inputs:
%     N  - Number of collocation nodes (integer >= 1)
%
%   Outputs:
%     tau  - (N x 1) LGR node coordinates, tau(1) = -1, tau(end) < 1
%     w    - (N x 1) LGR quadrature weights (sum = 2)
%     D    - (N x N) pseudospectral differentiation matrix

if N == 1
    tau = -1.0;  w = 2.0;  D = 0.0;
    return;
end

% =========================================================================
% 1. Compute LGR interior nodes: N-1 roots of f(x) = P_{N-1}(x) + P_N(x)
%    using Newton-Raphson with Chebyshev initial guesses.
% =========================================================================
j   = (1 : N-1)';
x0  = -cos(pi .* j ./ (N - 0.5));   % Chebyshev-like initial guesses in (-1,1)

interior = zeros(N-1, 1);
for i = 1:N-1
    x = x0(i);
    for iter = 1:100
        [pn1, dpn1] = legendre_recur(x, N-1);
        [pn,  dpn ] = legendre_recur(x, N);
        fv  = pn1 + pn;
        dfv = dpn1 + dpn;
        if abs(dfv) < 1e-15,  break;  end
        dx = -fv / dfv;
        x  = x + dx;
        if abs(dx) < 1e-14,  break;  end
    end
    interior(i) = x;
end

tau = [-1.0; sort(interior)];

% =========================================================================
% 2. Quadrature weights (LGR left-Radau formula)
%    w(1)   = 2 / N^2
%    w(k)   = (1 - tau(k)) / (N * P_{N-1}(tau(k)))^2   for k = 2,...,N
% =========================================================================
w = zeros(N, 1);
w(1) = 2.0 / N^2;
for k = 2:N
    [pn1, ~] = legendre_recur(tau(k), N-1);
    w(k) = (1 - tau(k)) / (N * pn1)^2;
end
w = w .* (2.0 / sum(w));   % rescale so sum(w) = 2

% =========================================================================
% 3. Differentiation matrix via barycentric weights
%    D_{ij} = (bary(j) / bary(i)) / (tau(i) - tau(j))   i ~= j
%    D_{ii} = -sum_{j~=i} D_{ij}                          (negative row sum)
% =========================================================================
bary = ones(N, 1);
for k = 1:N
    for m = 1:N
        if m ~= k
            bary(k) = bary(k) / (tau(k) - tau(m));
        end
    end
end

D = zeros(N, N);
for i = 1:N
    for j = 1:N
        if i ~= j
            D(i,j) = (bary(j) / bary(i)) / (tau(i) - tau(j));
        end
    end
    D(i,i) = -sum(D(i,:)) + D(i,i);   % ensure row sum = 0
end

end   % function lgr_points

% =========================================================================
% Helper: Legendre polynomial P_n(x) and P_n'(x) via three-term recurrence.
% =========================================================================
function [P, dP] = legendre_recur(x, n)
% Returns P_n(x) and P_n'(x) using the standard recurrence and the
% identity  (1-x^2)*P_n'(x) = n*(P_{n-1}(x) - x*P_n(x)).
if n == 0
    P = 1.0;  dP = 0.0;
    return;
end
if n == 1
    P = x;  dP = 1.0;
    return;
end
p0 = 1.0;  p1 = x;
for k = 2:n
    p2 = ((2*k - 1) * x * p1 - (k - 1) * p0) / k;
    p0 = p1;  p1 = p2;
end
P = p1;
if abs(x) < 1.0 - 1e-12
    dP = n * (p0 - x * p1) / (1 - x^2);
else
    % Limit at x = ±1: P_n'(±1) = ±n*(n+1)/2
    dP = sign(x)^(n+1) * n * (n + 1) / 2.0;
end
end   % function legendre_recur
