function [x, T] = solve_explicit(p, dx, dt, t_end)
%SOLVE_EXPLICIT  Explicit (forward Euler) finite differences.
%   Returns node positions x and temperatures T at t_end.
%   The two boundary nodes are half-size cells from an energy balance.

n = round(p.L / dx) + 1;
x = linspace(0, p.L, n)';
Fo = p.k / (p.rho * p.cp) * dt / dx^2;   % cell Fourier number
Bi = p.h * dx / p.k;                     % cell Biot number

if Fo * (1 + Bi) > 0.5
    error('Unstable: Fo*(1 + Bi) = %.3f, must be 0.5 or less. Use a smaller dt.', ...
          Fo * (1 + Bi));
end

T = p.T0 * ones(n, 1);
for step = 1:round(t_end / dt)
    Told = T;
    % x = 0, insulated
    T(1) = Told(1) + 2*Fo * (Told(2) - Told(1));
    % Interior
    T(2:n-1) = Told(2:n-1) + Fo * (Told(3:n) - 2*Told(2:n-1) + Told(1:n-2));
    % x = L, convection
    T(n) = Told(n) + 2*Fo * (Told(n-1) - Told(n) + Bi * (p.T_inf - Told(n)));
end
end
