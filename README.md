# Transient heat conduction in a slab (MATLAB)

A 0.5 m thick aluminum slab starts at 100 °C and cools in 30 °C air. One side is insulated and the other loses heat by convection. The temperature is found with explicit and implicit finite differences, and both are checked against the exact series solution.

![Temperature profiles from 10 minutes to 10 hours](figures/profiles.svg)

## Results

Temperature after 10 hours, with dx = 0.05 m and dt = 1 s:

| x (m) | Exact (°C) | Explicit (°C) | Implicit (°C) |
|---|---|---|---|
| 0.1 | 43.599 | 43.598 | 43.599 |
| 0.2 | 43.446 | 43.445 | 43.446 |
| 0.3 | 43.193 | 43.191 | 43.192 |
| 0.4 | 42.840 | 42.838 | 42.839 |
| 0.5 | 42.392 | 42.390 | 42.391 |

Lumped capacitance gives 41.83 °C for the whole slab. The Biot number is 0.2, above the usual 0.1 limit for that method, so the temperature differences inside the slab matter.

**Grid refinement.** Largest error at 1 hour, with dt scaled by dx²:

| dx (m) | dt (s) | Explicit (°C) | Implicit (°C) |
|---|---|---|---|
| 0.1 | 60 | 0.01590 | 0.04366 |
| 0.05 | 15 | 0.00397 | 0.01092 |
| 0.025 | 3.75 | 0.00099 | 0.00273 |
| 0.0125 | 0.9375 | 0.00025 | 0.00068 |

Halving dx cuts the error by a factor of four, as expected for a second-order scheme.

**Time step.** With dt = 600 s and dx = 0.05 m, the implicit solver stays stable with a largest error of 0.31 °C at 10 hours. The explicit solver is unstable at that step.

## Method

Heat equation and boundary conditions:

$$\frac{\partial T}{\partial t} = \alpha \frac{\partial^2 T}{\partial x^2}, \quad \frac{\partial T}{\partial x}(0,t) = 0, \quad -k\frac{\partial T}{\partial x}(L,t) = h(T - T_{air})$$

- **Boundary nodes** are half-size cells with their own energy balance, so no heat capacity is lost at the edges.
- **Explicit solver** is stable when Fo(1 + Bi) ≤ 0.5, where Fo = α dt/dx² and Bi = h dx/k. The code checks this before it runs.
- **Implicit solver** solves a tridiagonal system at each step with the Thomas algorithm (TDMA).
- **Exact solution** is the series for a plane wall, with the roots of ζ tan ζ = hL/k.

## Files

| File | Purpose |
|---|---|
| `main.m` | Runs every check and makes the plots |
| `solve_explicit.m` | Explicit finite differences |
| `solve_implicit.m` | Implicit finite differences |
| `tdma.m` | Tridiagonal solver |
| `slab_exact.m` | Exact series solution |

## Run it

Put the files in one folder and run `main` in MATLAB. No toolboxes are needed. The results above were produced with GNU Octave 8.4.

## Background

This began as a heat transfer course project. The solvers were later rewritten with corrected boundary conditions, and the grid and time step checks were added.

## License

[MIT](LICENSE)
