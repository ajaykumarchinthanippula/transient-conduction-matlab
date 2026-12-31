function T = slab_exact(x, t, p, n_terms)
%SLAB_EXACT  Series solution for a slab insulated at x = 0 and cooled at x = L.
%   x: positions (m), t: one time (s), p: problem data (see main.m)
%   n_terms: number of series terms (default 50; 1 gives the one-term solution)

if nargin < 4
    n_terms = 50;
end

alpha = p.k / (p.rho * p.cp);
Bi = p.h * p.L / p.k;
Fo = alpha * t / p.L^2;

theta = zeros(size(x));
for n = 1:n_terms
    % Root of zeta*tan(zeta) = Bi, written without tan to avoid its asymptotes
    f = @(z) z .* sin(z) - Bi * cos(z);
    zeta = fzero(f, [(n-1)*pi, (n-1)*pi + pi/2]);
    C = 4 * sin(zeta) / (2*zeta + sin(2*zeta));
    theta = theta + C * exp(-zeta^2 * Fo) * cos(zeta * x / p.L);
end

T = p.T_inf + (p.T0 - p.T_inf) * theta;
end
