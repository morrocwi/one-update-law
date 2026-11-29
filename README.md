# One update law, thirteen reference computations (scipy and closed forms)

One explicit update law, time-stepped in plain numpy, is compared with 13 reference computations
(6 scipy routines or uses, 7 closed forms). 9 of them are reproduced with measured order-2 convergence; 4 are
limits it is only compared with (measured gaps). Numerical benchmark
only; no physical claim. Paper: `one_update_law.pdf`.

Technical supplement: [Appendix A — separation of finite-tick, operator and reference residuals](TECHNICAL_APPENDIX_A.md). It gives the exact finite-recurrence dispersion relation and signed residual accounting for all nine gap rows, including indexed trap-level and local-tick diagnostics. This is not experimental validation and does not change the original benchmark counts.

```
(1 + lam dt) P+ = 2 P - (1 - lam dt) P- - dt^2 r(x)^2 A P ,   A = Omega^2 - v^2 Delta_graph
```
Numerically this is the standard explicit central-difference (leapfrog, Newmark beta=0, gamma=1/2) scheme; nothing about
the scheme is new. Frequencies are read from our own time series (matrix pencil). scipy is used only as reference.
All order-2 tests measure time-step error only; except the three damped-oscillator closed forms, every reference
uses the same spatial operator A (agreement with a continuum equation is not claimed; those are the gap rows).

**Narrative proposal.** The author builds a new architecture from axioms; update (1) is read within it: the tick is
primary and discrete (not a discretisation of a continuum); a node's state is what can be read back from its record;
r(x) is the local readout tick rate; Omega is a memory term; a shared readout fixes only ratios to the tick (no global
clock). Usual reading: continuum first, then discretised. Same numbers, different meaning.

| reference compared | count | outcome | test in run_all.py |
|---|---|---|---|
| closed forms: under / critical / over damping | 3 | reproduced, order 2 | damping |
| `integrate.solve_ivp` | 1 | reproduced, order 2 | damping, damped ring |
| `linalg.eigh` | 1 | reproduced, order 2 | chain of 5 |
| `linalg.eigvalsh` | 1 | reproduced, order 2 | lattice dispersion |
| `linalg.eigh_tridiagonal` (same operator) | 1 | reproduced, order 2 | harmonic trap |
| exact per-mode telegraph solution | 1 | reproduced, order 2 | telegraph |
| closed lattice sum | 1 | reproduced, order 2 | sum of lattice mode frequencies |
| `fft` wave solution / heat solution | 2 | gap, reported | telegraph |
| `k^2/2m` and `v k` limit formulas | 2 | gap, reported | lattice dispersion limits |
| **total** | **13** | 9 reproduced, 4 gaps | |

Counts are references, not rows; `eigh_tridiagonal` also serves the Schroedinger-form and flat x r(x0) gap rows.

Run (about 40 s):
```
pip install -r requirements.txt
python run_all.py
```
Expected (see `expected_output.txt`): a table of 27 rows, each run at dt, dt/2, dt/4, ending with
`16/18 PASS, 2 FAIL (order-2 rows); 9 gaps reported`. A row passes when the measured order is 2 (+/- 0.3) and the error
meets the bound printed in the table; orders were 1.99-2.02. The 2 FAIL rows (centred trap start, nm=6 and 5) fail because
the mode extractor is given too few modes, not because of the update law. The 9 rows marked "measured gap"
(Schroedinger form, flat solution x r(x0), wave/heat limits, k^2/2m, vk) are reported, not tests. There are 18 order-2
rows and 14 distinct tests (the trap rows with fewer modes repeat nm=8 as extractor checks). The scheme is explicit;
stable for r_max*omega_max*dt < 2. Tests start from rest; r(x) is used only with lam = 0. Tested with numpy 2.4.6,
scipy 1.17.1, Python 3.

Precision note: in the damping rows the closed form and `solve_ivp` give the same error to two digits,
so both are more precise than this update at these steps. The point is one update law across regimes,
with no branch at critical damping.

Code: MIT (`LICENSE`). The paper `one_update_law.pdf` is licensed CC BY 4.0. Citation: see `CITATION.cff`.
