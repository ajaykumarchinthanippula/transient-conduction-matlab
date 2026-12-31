% Cooling of an aluminum slab: insulated at x = 0, convection at x = L.
% Compares explicit and implicit finite differences with the exact solution.
clear; close all; clc;

% Problem data
p.k     = 150;    % thermal conductivity (W/m-K)
p.cp    = 900;    % specific heat (J/kg-K)
p.rho   = 2700;   % density (kg/m^3)
p.L     = 0.5;    % thickness (m)
p.h     = 60;     % convection coefficient (W/m^2-K)
p.T0    = 100;    % initial temperature (deg C)
p.T_inf = 30;     % air temperature (deg C)

if ~exist('figures', 'dir'), mkdir('figures'); end

%% 1. TDMA check against MATLAB's own solver
n = 8;
a = -ones(n,1); b = 4*ones(n,1); c = -2*ones(n,1); d = (1:n)';
A = diag(b) + diag(a(2:n), -1) + diag(c(1:n-1), 1);
fprintf('TDMA check, largest difference from A\\d: %.1e\n\n', max(abs(tdma(a,b,c,d) - A\d)));

%% 2. Temperatures after 10 hours
t_end = 36000;  dx = 0.05;  dt = 1;
xq = (0.1:0.1:0.5)';
[x, Te] = solve_explicit(p, dx, dt, t_end);
[~, Ti] = solve_implicit(p, dx, dt, t_end);

fprintf('Temperature (deg C) at t = %d s, dx = %.2f m, dt = %g s\n', t_end, dx, dt);
fprintf('  x (m)    exact  one-term  explicit  implicit\n');
fprintf('  %4.1f  %8.3f  %8.3f  %8.3f  %8.3f\n', ...
    [xq, slab_exact(xq,t_end,p), slab_exact(xq,t_end,p,1), interp1(x,Te,xq), interp1(x,Ti,xq)]');
T_lumped = p.T_inf + (p.T0-p.T_inf) * exp(-p.h*t_end/(p.rho*p.cp*p.L));
fprintf('Lumped capacitance, one value for the whole slab: %.3f (Bi = %.2f)\n\n', ...
    T_lumped, p.h*p.L/p.k);

%% 3. Grid refinement at t = 1 h (dt scales with dx^2, so Fo stays constant)
dxs = [0.1 0.05 0.025 0.0125];
dts = [60 15 3.75 0.9375];
err = zeros(numel(dxs), 2);
for i = 1:numel(dxs)
    [x, T] = solve_explicit(p, dxs(i), dts(i), 3600);
    err(i,1) = max(abs(T - slab_exact(x, 3600, p)));
    [x, T] = solve_implicit(p, dxs(i), dts(i), 3600);
    err(i,2) = max(abs(T - slab_exact(x, 3600, p)));
end
fprintf('Largest error (deg C) at t = 3600 s\n');
fprintf('  dx (m)   dt (s)    explicit  implicit\n');
fprintf('  %6.4f  %7.4f  %8.5f  %8.5f\n', [dxs; dts; err']);
order = log2(err(1:end-1,:) ./ err(2:end,:));
fprintf('Observed order, last refinement: explicit %.2f, implicit %.2f\n\n', order(end,:));

%% 4. Large time step: implicit still works, explicit does not
dt_big = 600;
[x, T] = solve_implicit(p, 0.05, dt_big, t_end);
fprintf('Implicit with dt = %d s, largest error at 10 h: %.3f deg C\n', ...
    dt_big, max(abs(T - slab_exact(x, t_end, p))));
try
    solve_explicit(p, 0.05, dt_big, t_end);
catch e
    fprintf('Explicit with dt = %d s: %s\n', dt_big, e.message);
end

%% 5. Plots
times = [600 3600 10800 21600 36000];
names = {'10 min', '1 h', '3 h', '6 h', '10 h'};
colors = [0.08 0.18 0.32; 0.11 0.31 0.49; 0.20 0.50 0.70; 0.85 0.55 0.20; 0.70 0.25 0.15];
xf = linspace(0, p.L, 200)';
figure('Color', 'w', 'Position', [100 100 800 520]); hold on;
hl = zeros(1, numel(times));
for i = 1:numel(times)
    hl(i) = plot(xf, slab_exact(xf, times(i), p), '-', 'Color', colors(i,:), 'LineWidth', 1.8);
    [x, T] = solve_explicit(p, 0.05, 1, times(i));
    plot(x, T, 'o', 'Color', colors(i,:), 'MarkerSize', 7);
    [x, T] = solve_implicit(p, 0.05, 1, times(i));
    plot(x, T, 'x', 'Color', colors(i,:), 'MarkerSize', 7);
end
grid on; box on; ylim([30 105]);
xlabel('Position x (m)'); ylabel('Temperature (deg C)');
title('Lines: exact.  Circles: explicit.  Crosses: implicit.');
legend(hl, names, 'Location', 'eastoutside');
print('figures/profiles.png', '-dpng', '-r150');

figure('Color', 'w', 'Position', [100 100 700 520]);
loglog(dxs, err(:,1), 'o-', 'Color', colors(2,:), 'LineWidth', 1.8); hold on;
loglog(dxs, err(:,2), 'x-', 'Color', colors(4,:), 'LineWidth', 1.8, 'MarkerSize', 9);
loglog(dxs, err(1,2) * 1.6 * (dxs/dxs(1)).^2, 'k--');
grid on; xlim([0.01 0.12]);
xlabel('Grid spacing dx (m)'); ylabel('Largest error (deg C)');
title('Error against the exact solution at 1 h');
legend('Explicit', 'Implicit', 'Second-order slope', 'Location', 'northwest');
print('figures/grid_refinement.png', '-dpng', '-r150');
