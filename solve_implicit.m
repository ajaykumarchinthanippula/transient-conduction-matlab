function [x, T] = solve_implicit(p, dx, dt, t_end)
%SOLVE_IMPLICIT  Implicit (backward Euler) finite differences, solved with TDMA.
%   Returns node positions x and temperatures T at t_end.
%   Same boundary cells as solve_explicit, but stable for any time step.

n = round(p.L / dx) + 1;
x = linspace(0, p.L, n)';
Fo = p.k / (p.rho * p.cp) * dt / dx^2;
Bi = p.h * dx / p.k;

a = -Fo * ones(n, 1);
b = (1 + 2*Fo) * ones(n, 1);
c = -Fo * ones(n, 1);

c(1) = -2*Fo;                    % x = 0, insulated
a(n) = -2*Fo;                    % x = L, convection
b(n) = 1 + 2*Fo * (1 + Bi);

T = p.T0 * ones(n, 1);
for step = 1:round(t_end / dt)
    d = T;
    d(n) = d(n) + 2*Fo*Bi * p.T_inf;
    T = tdma(a, b, c, d);
end
end
