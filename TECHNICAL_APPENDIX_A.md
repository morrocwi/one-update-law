# Technical Appendix A — Separation of finite-tick, operator and reference residuals

Supplement to [One update law](one_update_law.pdf) and [run_all.py](run_all.py).  
Status: analytical/numerical diagnostic of the specified finite model; **not empirical validation**. The original benchmark results remain unchanged.

## A.1 Exact finite recurrence

Write $h=\Delta t$, $R=\operatorname{diag}(r_i)$, $B=R^2 A$, and $A=\Omega^2-v^2\Delta_G$. The law is

$$
(1+\lambda h)P_{n+1}=(2I-h^2 B)P_n-(1-\lambda h)P_{n-1}.
$$

For a mode with $Bu=b u$, $b\geq0$, the characteristic polynomial is

$$
(1+\lambda h)z^2-(2-h^2b)z+1-\lambda h=0.
$$

This is an exact statement about a finite recurrence; no continuum limit is needed. For $\lambda=0$ and $0<h\sqrt b<2$, its roots are $e^{\pm i\theta}$, where

$$
\theta=2\arcsin(h\sqrt b/2),\qquad
\omega_h=\theta/h.
$$

The phase per update $\theta$ is the primary dimensionless result; interpreting $h$ in physical seconds requires a measurement model. The exact phase-frequency shift relative to the same-operator spectral scale $\omega_G=\sqrt b$ is

$$
\delta_h=\omega_h-\omega_G,\qquad
\omega_h/\omega_G=2\arcsin(q/2)/q,\quad q=h\omega_G.
$$

The small-$q$ expansion $1+q^2/24+3q^4/640+O(q^6)$ is a convenience, not an axiom. The exact expression applies at finite $q$. For nonnegative damping and positive $b$, $h^2b<4$ gives bounded modal propagation (strict decay for $\lambda>0$); the zero mode and stability boundary require separate treatment. If $A$ is symmetric positive semidefinite and $r_i>0$, $B=R(RAR)R^{-1}$, so its eigenvalues are real and nonnegative; use the symmetric $RAR$ for the spectral reference. More general nonsymmetric operators require their own stability analysis.

## A.2 Residual accounting (signed quantities, common units)

For dispersion, define $Y_{\rm ext}$ (extracted frequency or energy), $Y_h$ (exact finite recurrence), $Y_G$ (same spatial operator spectral reference), $Y_C$ (alternative spatial/reference operator), $Y_L$ (limiting formula). At fixed parameters:

$$
Y_{\rm ext}-Y_L =
(Y_{\rm ext}-Y_h)+(Y_h-Y_G)+(Y_G-Y_C)+(Y_C-Y_L).
$$

| Term | Interpretation |
|---|---|
| $Y_{\rm ext}-Y_h$ | extraction, sampling, floating-point or implementation discrepancy |
| $Y_h-Y_G$ | finite-step shift relative to the specified spectral reference |
| $Y_G-Y_C$ | operator/geometry difference |
| $Y_C-Y_L$ | reference approximation |

These are algebraic differences, not independent random errors. Normalize every signed term by the same nonzero reference magnitude. For fields, telescope vectors first; individual norm magnitudes do **not** add. The distinction between a numerical step and a hypothesized physical tick must be declared before testing; reducing a physical tick changes the model rather than simply improving its integration.

## A.3 Dispersion: exact decomposition

Use the parameters from run_all.py, dispersion(): $N=256$, $a=0.08$, $m=v=1$, $h=0.001$, $k_j=2\pi j/(Na)$.

$$
\omega_G=\sqrt{m^2+(2v\sin(ka/2)/a)^2},\qquad
\omega_C=\sqrt{m^2+v^2k^2}.
$$

For $j=1,3$ use $Y=\omega-m$ and $Y_L=k^2/(2m)$ (units and $v=1$ as in the script). For $j=30$ use $Y=\omega$ and $Y_L=vk$. The continuum-form expression is a comparison function only.

Signed percentages relative to $Y_L$ (recomputed from the exact formulas, rounded):

| j | k/m | finite step | spatial operator | reference approximation | total (exact recurrence vs limit) |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.306796 | +0.000101 | -0.004799 | -2.248469 | -2.253167 |
| 3 | 0.920388 | +0.000025 | -0.033238 | -15.221406 | -15.254620 |
| 30 | 9.203885 | +0.000336 | -2.230288 | +0.588507 | -1.641445 |

The totals agree in magnitude with the rounded recorded gaps (2.3%, 15%, 1.6%). The finite-step shift is much smaller than the spatial/reference effects. No additional physical residual has been measured.

## A.4 Harmonic trap: compare indexed eigenvalues, not nearest levels

For the implemented $m=v=1$ and common finite grid/boundary conditions, define $H=-\Delta_G/(2m)+V$, so $A=m^2I+2mH$. If $H u_j=E_j u_j$, the same indexed mode has $\omega_{G,j}=\sqrt{m^2+2mE_j}$, and the reference difference is exactly

$$
(\omega_{G,j}-m)-E_j
=-\frac{2mE_j^2}{(\sqrt{m^2+2mE_j}+m)^2}.
$$

The following maxima are over all eight indexed levels (not the subset extracted by the original matrix pencil), with $a=0.1$, 500 points, $h=0.005$. Percentages use $E_j$ as denominator.

| trap w/m | max finite-step magnitude | max operator/reference magnitude | max total magnitude |
|---:|---:|---:|---:|
| 0.05 | 0.004483% | 13.897406% | 13.896763% |
| 0.20 | 0.001369% | 33.317618% | 33.317062% |

The original 9.3% and 17% rows use a detected subset and nearest-reference matching, not this eight-mode indexed diagnostic. They must not be silently replaced or treated as the same statistic. Future extractor tests should predeclare expected excited modes, assign one-to-one, report missing/extra modes and compare to $\omega_h$ before attributing a failure to the extractor.

## A.5 Position-dependent tick: separate the nonuniform operator

For the original trap centered at $x_0=5$ with $w=0.2$ and $r_i=1+gx_i$, use the lowest eigenvalue of $RAR$ (all $r_i>0$ on the tested grid). Define $\omega_G=\sqrt{\lambda_{\min}(RAR)}$ and $Y_L=r(x_0)\sqrt{\lambda_{\min}(A)}$. Use $h=0.005$.

| g | finite-step shift | nonuniform operator shift | total |
|---:|---:|---:|---:|
| 0.01 | +0.000137% | -0.170756% | -0.170619% |
| 0.03 | +0.000159% | -1.318016% | -1.317857% |

The results match the rounded recorded gaps in magnitude. A spatially varying coefficient is not by itself an asynchronous clock model; the implemented recurrence shares an update index. A physical local-clock interpretation requires an operational readout and synchronization rule.

## A.6 Telegraph: separate finite recurrence, regime approximation and spatial operator

For each Fourier mode with $b=v^2(2\sin(ka/2)/a)^2$, compute the finite recurrence with $p_0=1$, $p_1=1-h^2b/2$. The exact same-operator continuous-time reference transfer function (a diagnostic comparison, not an ontological premise) is

$$
T_G(t)=e^{-\lambda t}[\cosh(st)+\lambda\sinh(st)/s],
\quad s^2=\lambda^2-b
$$

with the continuous extension $\sinh(st)/s=t$ at $s=0$. Define $D$ as the finite-recurrence field, $E$ as the same-operator exact reference, $G$ as the wave/heat limit on the same lattice, and $C$ as the wave/heat limit with continuum-form Fourier wavenumber. Then $D-C=(D-E)+(E-G)+(G-C)$.

With the original Gaussian, $N=256$, $T=1$, 815 updates at the finest step, report each magnitude as $100\|\cdot\|_2/\|C\|_2$:

| damping | finite step D-E | regime E-G | spatial G-C | total D-C |
|---:|---:|---:|---:|---:|
| 0.001 (wave) | 0.000318% | 0.090512% | 0.127542% | 0.164782% |
| 300 (heat) | 0.000349% | 0.002461% | 0.002458% | 0.004369% |

The vector contributions can partially cancel; do not sum the norm percentages. This isolates both effects without extrapolation to an infinite lattice.

## A.7 Empirical gate

The nine recorded gap rows can be classified within the specified mathematical models. None includes an experimental observation. Agreement or disagreement with a continuum reference alone neither establishes nor falsifies a physical discrete ontology.

To test a physical tick, predeclare the graph/operator, tick or independent calibration, measurement map from $\theta$ to observables, uncertainty budget, competing model and rejection rule. In particular, the finite-tick dispersion relation is a conditional prediction, not evidence that nature adopts it. For observations $y$ and a prediction $\hat y$, evaluate $y-\hat y$ with observational/model uncertainty, separately from the decomposition above. Do not tune the tick on the test data or identify a remaining residual with the proposed ontology without ruling out alternatives.

## A.8 Reproducibility

The numerical diagnostics above were recomputed with NumPy/SciPy using exact modal frequencies, symmetric tridiagonal eigenvalues, and a per-mode finite recurrence. The original full benchmark was not independently rerun here. Source baseline: run_all.py blob 3e4883395b1498bbabd6dfb6e1682a28e4249d94 and expected_output.txt blob 01921549f1a84863d1f24efa37f96ce484bcac1f. This supplement does not change the benchmark counts or the published PDF.
