# One update law, fourteen reference computations (scipy and closed forms)

One explicit update law, time-stepped in plain numpy, is compared with 14 reference computations
(7 scipy routines or uses, 7 closed forms). 9 of them are reproduced with measured order-2 convergence; 4 are
limits it is only compared with (measured gaps); 1 (the quad integral) is an illustration. Numerical benchmark
only; no physical claim. Paper: `one_update_law.pdf`.

```
(1 + lam dt) P+ = 2 P - (1 - lam dt) P- - dt^2 r(x)^2 A P ,   A = Omega^2 - v^2 Delta_graph
```
Frequencies are read from our own time series (matrix pencil). scipy is used only as reference.

| reference compared | count | outcome | test in run_all.py |
|---|---|---|---|
| closed forms: under / critical / over damping | 3 | reproduced, order 2 | damping |
| `integrate.solve_ivp` | 1 | reproduced, order 2 | damping, damped ring |
| `linalg.eigh` | 1 | reproduced, order 2 | chain of 5 |
| `linalg.eigvalsh` | 1 | reproduced, order 2 | lattice dispersion |
| `linalg.eigh_tridiagonal` (same operator) | 1 | reproduced, order 2 | harmonic trap |
| exact per-mode telegraph solution | 1 | reproduced, order 2 | telegraph |
| closed lattice sum | 1 | reproduced, order 2 | zero-point sum |
| `fft` wave solution / heat solution | 2 | gap, reported | telegraph |
| `k^2/2m` and `v k` limit formulas | 2 | gap, reported | lattice dispersion limits |
| `integrate.quad` cutoff integral | 1 | illustration | zero-point |
| **total** | **14** | 9 reproduced, 4 gaps, 1 illustration | |

Run (about 20 s):
```
pip install -r requirements.txt
python run_all.py
```
Expected: a table of 29 rows, each run at dt, dt/2, dt/4, ending with
`20/20 PASS (order-2 tests); 9 gaps reported`. A row passes when the measured order is 2 (+/- 0.3);
it was 1.99-2.01 in our run. The 9 rows marked "measured gap (reported, not a pass/fail test)" compare the
update with a reference limit or another operator (Schroedinger form, flat solution x r(x0), wave and heat
limits, k^2/2m, vk); they are reported, not tests. Tested with numpy 2.4.6, scipy 1.17.1, Python 3.

Precision note: in the damping rows the closed form and `solve_ivp` give the same error to two digits,
so both are more precise than this update at these steps. The point is one update law across regimes,
with no branch at critical damping.

License MIT. Citation: see `CITATION.cff`.
