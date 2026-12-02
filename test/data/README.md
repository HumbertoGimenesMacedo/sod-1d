# Reference data of the tests

Exact solutions of Riemann problems computed by independent programs, read by
`test/test_exact_riemann.f90`. Every file is a CSV table with the columns
`x,rho,u,p` (point values of density, velocity and pressure), written with 17
significant digits. In all of them the domain is $[0, 1]$, the initial
discontinuity is at $x_0 = 0.5$ and $\gamma = 1.4$. No sample point lies
within $1.6 \times 10^{-4}$ of a wave front, so the side of a discontinuity
is never ambiguous.

| File | Problem | Time | Points | Program |
|---|---|---|---|---|
| `sod_sodshock.csv` | Sod: left $[1, 0, 1]$, right $[0.125, 0, 0.1]$ | 0.2 | 201, $x = 0, 0.005, \dots, 1$ | `sodshock` 0.1.9 |
| `toro_test_1_python.csv` | Toro's test 1: $[1, 0, 1]$, $[0.125, 0, 0.1]$ | 0.25 | 100 cell centres | `scripts/exact_riemann.py` |
| `toro_test_2_python.csv` | Toro's test 2: $[1, -2, 0.4]$, $[1, 2, 0.4]$ | 0.15 | 100 cell centres | `scripts/exact_riemann.py` |
| `toro_test_3_python.csv` | Toro's test 3: $[1, 0, 1000]$, $[1, 0, 0.01]$ | 0.012 | 100 cell centres | `scripts/exact_riemann.py` |
| `toro_test_4_python.csv` | Toro's test 4: $[1, 0, 0.01]$, $[1, 0, 100]$ | 0.035 | 100 cell centres | `scripts/exact_riemann.py` |
| `toro_test_5_python.csv` | Toro's test 5: $[5.99924, 19.5975, 460.894]$, $[5.99242, -6.19633, 46.0950]$ | 0.035 | 100 cell centres | `scripts/exact_riemann.py` |

States are written $[\rho, u, p]$. The tests are those of Toro, *Riemann
Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., Table 4.1.

`sodshock` (https://github.com/ibackus/sod-shocktube) is an independent
implementation of the exact solution of Sod's problem. The file was produced
with

```python
import sodshock
positions, regions, values = sodshock.solve(left_state=(1.0, 1.0, 0.0),
                                            right_state=(0.1, 0.125, 0.0),
                                            geometry=(0.0, 1.0, 0.5), t=0.2,
                                            gamma=1.4, npts=201)
```

(states as `(p, rho, u)`). It agrees with `scripts/exact_riemann.py` to
$1.2 \times 10^{-15}$ on these points. The files of Toro's tests were produced
by the function `solution` of `scripts/exact_riemann.py` at the cell centres
$x_j = (j - 1/2)/100$, $j = 1, \dots, 100$.
