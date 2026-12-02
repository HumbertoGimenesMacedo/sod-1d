| integrator | steps | Newton per step | most | halvings | ‖e_ρ‖₁ | ‖e_u‖₁ | ‖e_p‖₁ | CPU (s) |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| forward Euler, CFL 0.8 | 217 | — | — | 0 | 1.02e-2 | 1.24e-2 | 7.36e-3 | 8.54e-3 |
| backward Euler, CFL 1 | 171 | 3.01 | 4 | 0 | 1.38e-2 | 2.31e-2 | 1.14e-2 | 1.10e-1 |
| backward Euler, CFL 2 | 85 | 3.01 | 4 | 0 | 1.57e-2 | 2.89e-2 | 1.35e-2 | 5.91e-2 |
| backward Euler, CFL 5 | 33 | 3.12 | 5 | 0 | 2.09e-2 | 4.53e-2 | 1.95e-2 | 2.46e-2 |
| backward Euler, CFL 10 | 16 | 3.44 | 5 | 0 | 2.80e-2 | 6.88e-2 | 2.81e-2 | 1.47e-2 |
| backward Euler, CFL 20 | 8 | 4.00 | 5 | 0 | 3.86e-2 | 1.05e-1 | 4.17e-2 | 9.37e-3 |
