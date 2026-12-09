# Convergence Order and Numerical stability of ODE solvers (MATLAB)

MATLAB implementation and comparison of six numerical methods for IVP's, with two experiments:

1. **Convergence order** of every method on a standard IVP.
2. **Absolute stability** on the Dahlquist test equation `y' = λy` with `Re(λ) << 0`, showing that explicit methods fail on stiff problems and implicit A-stable methods do not.

No toolboxes are required and no built-in ODE solver is used.

## Methods

| File | Method | Type | Order |
|------|--------|------|:-----:|
| `euler_e.m` | Explicit Euler | one-step, explicit | 1 |
| `euler_i.m` | Implicit Euler | one-step, implicit | 1 |
| `trapz_new.m` | Trapezoidal rule | one-step, implicit | 2 |
| `ab2_new.m` | Adams-Bashforth 2 | multistep, explicit | 2 |
| `bdf2_new.m` | BDF2 | multistep, implicit | 2 |
| `rk4.m` | Classical Runge-Kutta | one-step, explicit | 4 |

Implicit methods solve their nonlinear equation at each step with Newton's method, using the Jacobian provided by the user (`jac`). We also have implemented a fixed point iteration for solving such equation in the trapezoidal rule. However, we do not use it for the experimental purposes, due to its limitations to the step size (in order for the iteration to converge). All methods return `[y, evalfun]`, where `evalfun` counts the evaluations of `fun`.

Notes:
- `ab2_new` and `bdf2_new` assume a **uniform grid**.
- Multistep methods need two starting values: `ab2_new` uses one explicit Euler step and `bdf2_new` uses one step of the trapezoidal rule.

## Repository structure

```
.
├── euler_e.m, euler_i.m, trapz_new.m   % one-step methods
├── ab2_new.m, bdf2_new.m               % multistep methods
├── rk4.m
├── Order_comparaison.m                 % experiment 1: convergence order
├── Stability_stiff.m                   % experiment 2: stability on y' = lam*y
├── figures/                            % generated figures
└── README.md
```

## Usage

Clone the repository, open MATLAB in its folder and run:

```matlab
Order_comparaison    % convergence order table + 2 figures
Stability_stiff      % stability table + 3 figures
```

Every method has the same interface:

```matlab
% explicit methods
[y, evalfun] = euler_e(fun, x, y0);
[y, evalfun] = ab2_new(fun, x, y0);
[y, evalfun] = rk4(fun, x, y0);

% implicit methods (Jacobian, max Newton iterations, tolerance)
[y, evalfun] = euler_i(fun, jac, x, y0, itmax, tol);
[y, evalfun] = trapz_new(fun, jac, x, y0, itmax, tol);
[y, evalfun] = bdf2_new(fun, jac, x, y0, itmax, tol);
```

where `fun = @(x,y)(...)`, `x` is the grid and `y0` the initial condition (column vector).

## Experiment 1: convergence order

IVP: `y' = -2xy²`, `x ∈ [0,2]`, `y(0) = 1`, exact solution `y(x) = 1/(1+x²)`.

The maximum error at the nodes is computed for `h = 0.2, 0.1, 0.05, 0.025, 0.0125` and the order is the slope of a least-squares line (`polyfit`) in log-log scale.

| Method | Observed order |
|--------|:--------------:|
| Explicit Euler | 1.06 |
| Implicit Euler | 0.94 |
| Trapezoidal | 2.00 |
| AB2 | 1.99 |
| BDF2 | 1.93 |
| RK4 | 4.03 |

![Convergence order](figures/convergence_order.png)

![Numerical solutions](figures/solutions.png)

## Experiment 2: stability on the test equation

Problem: `y' = λy`, `y(0) = 1`, `λ = -1000`, `x ∈ [0, 0.1]`, exact solution `exp(λx)`. With step `h`, every method depends only on `z = hλ`.

### Absolute stability regions

The stable region (blue) is `|Re(z)| < 1` for one-step methods and the set where all roots of the characteristic polynomial lie inside the unit disc for AB2 and BDF2.

![Stability regions](figures/stability_regions.png)

| Method | Real stability interval | A-stable |
|--------|:-----------------------:|:--------:|
| Explicit Euler | `(-2, 0)` | no |
| RK4 | `(-2.785, 0)` | no |
| AB2 | `(-1, 0)` | no |
| Implicit Euler | `(-∞, 0)` | yes |
| Trapezoidal | `(-∞, 0)` | yes |
| BDF2 | `(-∞, 0)` | yes |

### Numerical results

Value of `|y(T)|` at `T = 0.1` (the exact value is `e^{-100} ≈ 3.7·10⁻⁴⁴`); `unstable` means that the solution blew up.

| h | Explicit Euler | Implicit Euler | Trapezoidal | AB2 | BDF2 | RK4 |
|---|:--:|:--:|:--:|:--:|:--:|:--:|
| 0.01 | unstable | 3.9e-11 | 1.7e-02 | unstable | 6.3e-07 | unstable |
| 0.005 | unstable | 2.7e-16 | 4.4e-08 | unstable | 8.2e-12 | unstable |
| 0.0025 | unstable | 1.7e-22 | 6.8e-39 | unstable | 8.7e-19 | 3.0e-08 |
| 0.00125 | 6.8e-49 | 6.7e-29 | 1.1e-51 | unstable | 2.5e-30 | 1.1e-41 |
| 0.0008 | 4.3e-88 | 1.2e-32 | 1.0e-46 | 1.3e-17 | 2.4e-42 | 7.2e-44 |

![Solutions with a large and a moderate step](figures/stiff_solutions.png)

![Growth / decay of |y_n|](figures/stiff_decay.png)

### Conclusions

- The explicit methods are stable only if `h|λ|` is inside their real stability interval: `h < 2/|λ| = 0.002` for explicit Euler, `h < 1/|λ| = 0.001` for AB2 and `h < 2.785/|λ| ≈ 0.00279` for RK4. This is a condition on `h` imposed by stability, not by accuracy, since the solution is smooth.
- The implicit A-stable methods (implicit Euler, trapezoidal rule and BDF2) are stable for every `h` tested.
- The trapezoidal rule is A-stable but not L-stable (`R(∞) = -1`): with `h = 0.01` the numerical solution oscillates and decays very slowly, while implicit Euler and BDF2 decay to zero.

## Limitations

- Fixed-step integration only; AB2 and BDF2 require a uniform grid.
- Newton's method uses a fixed tolerance and iteration limit, with no step-size control.
- Stability regions are computed on a finite window of the complex plane.

## Author

David Garcia Castro, Mathematics, Universidad Autónoma de Madrid.
