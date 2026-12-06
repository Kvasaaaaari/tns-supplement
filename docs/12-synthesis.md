---
title: "Synthesis: solver selection, cost models, error budget, and verification"
tags:
  - review/synthesis
  - concept/tolerance-hierarchy
  - concept/failure-modes
  - concept/error-budget
  - review/part-iii
source: "Chapters 1–11 of this review; imaginary_time_evo: src/trapezoid.jl, src/spectral.jl, docs/benchmarks_paper_L100.md"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "III"
chapters: "12"
---

*Part III, Chapter 12 — The synthesis. Chapters 1–5 supplied the matrix and Krylov foundations, Chapters 6–7 classified the source project's implicit step operators into two distinct Table 2.4 classes, and Chapters 8–11 traced how MPS/MPO geometry, two-site DMRG `linsolve`, Rayleigh–Ritz `dmrg`, and Krylov `tdvp` realise them. This chapter integrates all three propagation paths into one Table 2.4 decision table, explicit cost and error-budget models ($\Delta\tau = 0.1$ vs. $1.0$), a nine-mode failure matrix, a unified 6-site Heisenberg benchmark, and a three-pillar convergence protocol.*

# 12. Synthesis: solver selection, cost models, and verification

## 1. Three-path solver-selection decision table (Table 2.4)

| property | Trapezoid `[1/1]` Padé (`trapezoid_step`) | Gauss–Legendre `[p/p]` Padé (`spectral_step`) | Two-site TDVP (`tdvp`, `nsite=2`) |
|---|---|---|---|
| **Table 2.4 class** | Row 1: Hermitian positive definite (when $s < E_0 + 2/\Delta\tau$) | Row 2: Non-normal coupled $(L+1)$-site stage system | Row 1 generator $\hat A = -(\hat H - s\hat I)$ (Hermitian) |
| **Spectrum & normality** | Real spectrum in $[1, 1 + c\,\Delta E]$, normal | Complex spectrum, non-normal ($\tilde S = V^{-1}S$); indefinite symmetric part off $\lambda = s$ | Real spectrum on each local $H_{\mathrm{eff}}^{(k)}$, normal |
| **Admissible Krylov solver** | **CG** (`ishermitian=true, isposdef=true`) inside safe shift; GMRES fallback | **Unrestarted/restarted GMRES** only (CG invalid; BiCGStab non-monotone) | **Hermitian Lanczos** (`KrylovKit.exponentiate` or `applyexp`) |
| **Time order** | $O(\Delta\tau^2)$ | $O(h^{2p})$ (`:quadrature`); $O(h^{p-1})$ (`:modal`) | $O(\Delta\tau^2)$ Strang splitting (exact on full $\mathcal M_{\boldsymbol\chi}$) |
| **Stiff limit ($z = \Delta\tau\Delta E \to \infty$)** | $R_1(\infty) = -1$ (not $L$-stable; oscillates/sign-flips) | $R_p(\infty) = (-1)^p$ (`:quadrature`); $O(1/z)\to 0$ (`:modal`, implicit $L$-damping) | $e^{-z} \to 0$ per exact exponential, but requires $k = O(\sqrt{\Delta\tau\Delta E})$ |
| **Where truncation enters** | Pre-solve (`trapezoid_rhs`) + post-solve (`replacebond!`) | Stage sweep (`linsolve`) + post-solve endpoint (`:quadrature` scales by $h\Delta E$) | Between forward 2-site exp and backward 1-site exp $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}$ |
| **Shift & stability rule** | Safe window $E_0 \le s < E_0 + 2/\Delta\tau$; $s \ge E_0 + 2/\Delta\tau$ breaks HPD | Shift $s \approx E_0$ centres spectrum without changing stage stability | Shift $s$ scalar-scales norm only; `reverse_step = true` mandatory |
| **Binding error knob** | $\Delta\tau$ (time error) or `maxdim` / $\sqrt{\texttt{cutoff}}$ (spatial) | `maxdim` (stage bond saturation) + endpoint choice (`:quadrature` vs. `:modal`) | `maxdim` / `cutoff` (amplified by $e^{+\Delta\tau\lambda_{\max}}$) + small $\Delta\tau$ |

## 2. Failure-mode matrix

Each row is a way the stack can mislead the user without raising an error or warning:

| # | symptom | diagnostic | root cause | fix | where |
|---|---|---|---|---|---|
| 1 | Wrong state, no warning | Hook `updater` to log `info.converged` | `linsolve_updater` and `tdvp` discard `info` | Inspect `info.converged`; raise `krylovdim` or tighten `maxiter` | Ch. 9 §2, §6.1; Ch. 11 §1 |
| 2 | High-energy modes blow up or flip sign | Check $s$ vs. $E_0 + 2/\Delta\tau$ | Rayleigh quotient or stale $s \ge E_0 + 2/\Delta\tau$ leaves HPD window | Fix $s \le E_0$ (or $\min(E[\psi], E_0)$) inside safe window | Ch. 6 §3 |
| 3 | Wasted matvecs with zero gain | Sweep `gmres_tol` vs. `cutoff` | `tol = 1e-12` sits $10^7\times$ below $\sqrt{\texttt{cutoff}} = 10^{-5}$ | Calibrate `gmres_tol` $\sim \kappa_2\sqrt{\texttt{cutoff}}$ (e.g. `1e-6`–`1e-8`) | Ch. 9 §5; Ch. 8 §5 |
| 4 | Converged local solves, stalled energy | Rebuild environments from centre | Stale `ProjMPO` / `ProjMPS` cache after local tensor change | Invalidate $L_i, R_{i+1}$ on every modified side | Ch. 8 §7 |
| 5 | Inflated $\kappa_{\mathrm{loc}}$ ($85\times$ measured) | Measure $\|L^*L-I\|$, $\|RR^*-I\|$ | Non-orthonormal gauge turns Galerkin into raw matrix $P^*\hat A P$ | Maintain canonical form via `orthogonalize!` | Ch. 8 §2, §4 |
| 6 | Stage-bond `maxdim` lockup; peak error hump | Check $\chi_{\mathrm{stage}} / \texttt{maxdim}$ and `c\|s\|` | Star coupling + `:euler` init + `:quadrature` $h\Delta E$ amplification injects UV rank | Use `init_guess=:auto` + `endpoint=:modal` (`:auto`) | Ch. 8 §5.1; Ch. 9 §8 |
| 7 | `schur` solver fails worse than `coupled` | Compare `stage_res` and $\chi_{\mathrm{state}}$ | Upper-triangular $-c T_{12}\hat H_s|y_2\rangle$ RHS subtraction cancels $O(c\Delta E)$ | Keep `solver = :coupled` with Legendre $\tilde S = V^{-1}S$ | Ch. 7 §2.1; Ch. 9 §8 |
| 8 | GMRES plateau with small `krylovdim` | Inspect `info.normres` per cycle | Non-normal stage operator stagnates across short restarts | Keep `krylovdim = 20`–`30` (`maxiter = 1`), never `CG` on stage | Ch. 5 §5; Ch. 7 §3.1 |
| 9 | Norm $10^{10}$ blowup or `cutoff` instability | Check `reverse_step` and `cutoff` vs. $\Delta\tau$ | `reverse_step=false` integrates $N\Delta\tau$; `true` amplifies SVD error by $e^{+\Delta\tau\lambda_{\max}}$ | Keep `reverse_step=true`, tighten `cutoff`, cap $\Delta\tau$ | Ch. 11 §3–§4 |
| 10 | Variance prints `0.00` while residual is $10^{-11}$ | Compute $\|\hat H\psi - E\psi\|_2$ directly | $\langle\hat H^2\rangle - \langle\hat H\rangle^2$ cancels at $\sqrt{\varepsilon_{\mathrm{mach}}}\|\hat H\|_2$ | Replace variance with direct MPO residual (Ch. 10 Eq. (5)) | Ch. 3 §5; Ch. 10 §4 |

## 3. Tolerance hierarchy

| knob | meaning (exact semantics) | production default | measured safe range | binding? |
|---|---|---|---|---|
| `maxdim` | hard rank cap on `replacebond!` SVD | `200` | $32$–$52$ ($N\le 20$); $160$–$200$ ($L=100$) | yes, when saturated |
| `cutoff` | relative discarded squared weight $\sum_{j>\chi}\sigma_j^2/\sum_j\sigma_j^2$ | `1e-10` | `1e-10` to `1e-12` ($\sqrt{\cdot}=10^{-5}$ to $10^{-6}$) | yes, when `maxdim` free |
| `gmres_tol` | local absolute Krylov residual tolerance | `1e-12` | $\kappa_2\sqrt{\texttt{cutoff}}$ (`1e-6`–`1e-8`) | no (unless `krylovdim` tiny) |
| `eigsolve_tol` | local absolute Lanczos tolerance inside `dmrg` | `1e-14` | `1e-10`–`1e-12` | no |
| `normcutoff` | `applyexp` Lanczos invariant-subspace breakdown $\beta_j$ | `1e-7` | `1e-7` (or `1e-12` if tightening) | only near eigenstates |

## 4. Complete error budget ($\Delta\tau = 0.1$ versus $\Delta\tau = 1.0$)

Combining the discretisation, pre-solve, solve, post-solve, and retraction terms across Chapters 6–11 yields the per-step global error budget:

$$
\varepsilon_{\mathrm{step}} \;\lesssim\;
\underbrace{\varepsilon_{\mathrm{time}}(\Delta\tau, R_s)}_{\text{Padé / splitting}}
+\; \underbrace{\sqrt{N-1}\,\sqrt{\texttt{cutoff}}_{\mathrm{RHS}}}_{\text{pre-solve } (\texttt{trapezoid\_rhs})}
+\; \underbrace{c_{\mathrm{end}}\,\sqrt{N-1}\,\sqrt{\texttt{cutoff}}_{\mathrm{sweep}}}_{\text{sweep + endpoint } (c_{\mathrm{end}}\sim h\Delta E\text{ for :quad})}
+\; \underbrace{\varepsilon_{\mathrm{loc}}(\texttt{tol}, \texttt{krylovdim})}_{\text{local Krylov}},
\tag{1}
$$

where for TDVP the third term carries the backward amplification factor $e^{+\Delta\tau\lambda_{\max}}$ (Chapter 11, Eq. (6)). Measured scales from Chapters 6–12:

| component | mechanism | scaling | measured scale | chapter |
|---|---|---|---|---|
| time discretisation / stiff tail | $[1/1]$ vs. $[p/p]$ Padé $R_s(z)$ or TDVP splitting | $O(\Delta\tau^2)$ vs. $O(h^{2p})$ | `5.34e-4` ($\Delta\tau=0.1$) $\to$ `1.15e-1` ($\Delta\tau=1.0$) for `[1/1]` | Ch. 6; Ch. 12 §6 |
| pre-solve RHS truncation | `trapezoid_rhs` MPO apply + compressed sum | $\sqrt{\texttt{cutoff}}$ | $\sim 10^{-5}$ at `cutoff = 1e-10` (absent on stage RHS) | Ch. 8 §5 |
| post-solve endpoint amplification | `:quadrature` `apply(H, c0)` vs. `:modal` sum | $O(h\Delta E)\sqrt{\texttt{cutoff}}$ vs. $\sqrt{\texttt{cutoff}}$ | `2.83e-1` vs. `6.41e-2` ($N=6, \texttt{maxdim}=6, h=4$) | Ch. 7 §4.1; Ch. 9 §8 |
| sweep SVD truncation | `replacebond!` at `cutoff` / `maxdim` | $\sqrt{N-1}\sqrt{\texttt{cutoff}}$ or $\chi$ tail | `1.44e-4` ($\chi=16, N=12$); `1.78e-3` (`cutoff=1e-6`) | Ch. 8 §5; Ch. 9 §5 |
| local linear / eigen / exp solve | `tol`, `krylovdim`, `maxiter` | absolute `tol` (if converged) | $<1\%$ of total when `krylovdim` suffices; `1.33e-4` if stalled at `k=1` | Ch. 9 §5–§6; Ch. 10 §2 |
| TDVP reverse-step amplification | `reverse_step=false` or `true` with `cutoff` | $e^{+(N-1)\Delta\tau|E_0|}$ or $e^{+\Delta\tau\lambda_{\max}}\sqrt{\texttt{cutoff}}$ | `1.15e10` (`false`); `4.81e-4` $\to$ `9.31e-4` (`cutoff=1e-6`) | Ch. 11 §3–§4 |

The terms do not simply add: the largest one hides the others. **At small $\Delta\tau = 0.1$**, $[p/p]$ stage and TDVP time-discretisation errors sit far below $\sqrt{\texttt{cutoff}} = 10^{-5}$, so SVD truncation (`cutoff` / `maxdim`) controls the stage and TDVP error (`7.9e-6`–`1.6e-5`), whereas trapezoid already hits its $O(\Delta\tau^2)$ ceiling (`5.3e-4`). **At large $\Delta\tau = 1.0$**, trapezoid $O(\Delta\tau^2)$ / $R_1(z)$ error overtakes everything (`1.15e-1` even at a `5e-13` linear residual!), while the $p=4$ `:quadrature` stage step retains $5.0\times 10^{-5}$ accuracy (until `maxdim` saturates, where `:modal` suppresses $h\Delta E$ amplification).

## 5. Explicit cost models

- **Dense reference tier ($N \le 12$, Hilbert dimension $M = d^N$):** Householder QR takes $\frac{4}{3}M^3$ flops (Chapter 1), Cholesky on an HPD trapezoid matrix takes $\frac{1}{3}M^3$ flops, and dense eigendecomposition / matrix exponential takes $O(M^3)$ flops — feasible only up to $N \approx 12$ ($M = 4096$).
- **Two-site DMRG `linsolve`, trapezoid (`nsweeps = N_sw`, $N-1$ bonds, bond dim $\chi$, MPO dim $w$):** inheriting Chapter 8's environment and contraction costs,
  $$
  \mathrm{Cost}_{\mathrm{trap}} = N_{\mathrm{sw}}\,(N-1)\Bigl[k_{\mathrm{loc}}\,O(\chi^3 d^2 w + \chi^2 d^3 w^2) + O(k_{\mathrm{ort}}^2 \chi^2 d^2) + O(\chi^3 d^3)_{\mathrm{SVD}}\Bigr] + O(N w^3\chi^3 d)_{\mathrm{RHS}},
  \tag{2}
  $$
  where $k_{\mathrm{ort}} = k_{\mathrm{loc}}$ for GMRES and $k_{\mathrm{ort}} = 0$ (4-vector storage) for CG (`ishermitian=true, isposdef=true`).
- **Two-site DMRG `linsolve`, Gauss–Legendre stage ($p$ stages, $w = D_H + 1$, mode rank $r_{\mathrm{mode}}(\tau) \le p$):** inheriting Chapter 8 Eq. (11),
  $$
  \mathrm{Cost}_{\mathrm{stage}} = O\!\Bigl(N_{\mathrm{sw}}\, m_K\, (D_H + 1)\,(r_{\mathrm{mode}}\,\chi_{\mathrm{state}})^3\,\bigl(p^2 d^2 + (L - 1)d^4\bigr)\Bigr),
  \tag{3}
  $$
  costing up to $r_{\mathrm{mode}}^3$ more per sweep than trapezoid, offset by $O(h^{2p})$ high-order steps (with `nsweeps = 4, krylovdim = 20` current / `10, 30` snapshot).
- **Two-site TDVP (`nsite = 2, reverse_step = true`):** one sweep per step $\Delta\tau$,
  $$
  \mathrm{Cost}_{\mathrm{TDVP}} = (N - 1)\Bigl[\bigl(k_{\mathrm{fwd}} + k_{\mathrm{rev}}\bigr)\,O(\chi^3 d^2 w + \chi^2 d^3 w^2) + O(\chi^3 d^3)_{\mathrm{SVD}}\Bigr],
  \tag{4}
  $$
  with short 3-term Lanczos recurrences ($k_{\mathrm{fwd}}, k_{\mathrm{rev}} = O(\sqrt{\Delta\tau\Delta E})$).

## 6. Worked benchmark: one 6-site system through all three paths

Running the same $N=6$ open Heisenberg chain (starting from a $\tau = 0.25$ evolved Néel state of $\chi_{\mathrm{in}} = 4$, `maxdim = 16`, `cutoff = 1e-10`) through all three production paths at $\Delta\tau = 0.1$ and $\Delta\tau = 1.0$ (`checks/12-synthesis.jl` §1, §3):

| $\Delta\tau$ | path (`settings`) | state error | energy error $|\Delta E|$ | direct residual | local matvecs | $\chi_{\mathrm{stage}}$ / $\chi_{\mathrm{end}}$ | warmed wall time |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.1 | Trapezoid `[1/1]` GMRES (`ns=1, k=10`) | `5.338e-4` | `6.488e-4` | `5.837e-7` | 48 | — / 6 | `8.66 ms` |
| 0.1 | Trapezoid `[1/1]` CG (`ns=1, k=10`) | `5.338e-4` | `6.488e-4` | `5.837e-7` | **42** | — / 6 | **`2.39 ms`** |
| 0.1 | Stage $p=4$ `:quadrature` (`ns=4, k=20`) | **`7.915e-6`** | **`4.318e-8`** | `7.583e-6` | 232 | 10 / 9 | `25.33 ms` |
| 0.1 | Stage $p=4$ `:modal` (`ns=4, k=20`) | `8.467e-6` | `1.519e-6` | `7.583e-6` | 232 | 10 / 5 | `19.82 ms` |
| 0.1 | 2-site TDVP (`rev=true`) | `1.629e-5` | `1.806e-7` | n/a | 446 | — / 4 | `32.56 ms` |
| 1.0 | Trapezoid `[1/1]` GMRES (`ns=1, k=10`) | `1.149e-1` | `2.705e-3` | `5.032e-13` | 47 | — / 8 | `2.72 ms` |
| 1.0 | Trapezoid `[1/1]` CG (`ns=1, k=10`) | `1.149e-1` | `2.705e-3` | `4.699e-13` | **43** | — / 8 | **`2.17 ms`** |
| 1.0 | Stage $p=4$ `:quadrature` (`ns=4, k=20`) | `5.036e-5` | `2.435e-6` | `6.863e-7` | 272 | 13 / 11 | `110.76 ms` |
| 1.0 | Stage $p=4$ `:modal` (`ns=4, k=20`) | `5.490e-3` | `9.073e-4` | `6.863e-7` | 272 | 13 / 8 | `17.95 ms` |
| 1.0 | 2-site TDVP (`rev=true`) | **`7.935e-8`** | **`3.489e-8`** | n/a | 426 | — / 8 | `33.62 ms` |

Three readings emerge immediately from the unified benchmark:
1. **Energy error hides state error.** At $\Delta\tau = 1.0$, trapezoid `[1/1]` has $|\Delta E| = 2.71\times 10^{-3}$ and linear residual $5.03\times 10^{-13}$, while its actual state error is **$11.5\%$** (`1.149e-1`).
2. **CG wins cleanly on HPD trapezoid.** CG matches GMRES to every printed digit while reducing local matvecs (`48 -> 42` at $\Delta\tau=0.1$, `47 -> 43` at $\Delta\tau=1.0$) and cutting warmed wall time.
3. **TDVP vs. Stage depends on bond headroom.** At $N=6$ with `maxdim = 16`, TDVP reaches exact rank $\chi = 8$ and gives `7.94e-8` at $\Delta\tau = 1.0$ (using $426$ cheap local matvecs vs. $272$ stage matvecs at $\chi_{\mathrm{stage}} = 13$); on stiff large-$N$ logarithmic grids where `maxdim` truncates, TDVP suffers reverse-step amplification while `:auto`/`:modal` stage stepping stays stable (Chapter 9, §8; `benchmarks_paper_L100.md`).

## 7. Three-pillar convergence and falsification protocol

Never certify an imaginary-time MPS run from energy convergence $\Delta E$ alone. Certify every production trajectory against all three pillars (`checks/12-synthesis.jl` §2):

1. **Pillar 1 — Unsaturated bond headroom ($\chi_{\mathrm{stage}} < \texttt{maxdim}$).** Check that peak bond dimensions remain strictly below `maxdim`. On the 6-site stage step at $h = 1.0$, `maxdim = 6` saturates at $\chi_{\mathrm{stage}}/\texttt{maxdim} = 6/6$ (`state_err = 3.375e-2` for `:quadrature`, `2.519e-2` for `:modal`), whereas raising headroom to `maxdim = 16` gives $\chi_{\mathrm{stage}}/\texttt{maxdim} = 13/16$ and drops error $670\times$ to `5.036e-5`.
2. **Pillar 2 — Truncation-floor tightening (`cutoff` $10^{-10} \to 10^{-14}$).** Re-run critical panels at tighter `cutoff`. At `maxdim = 16`, tightening `cutoff` from `1e-10` to `1e-14` drives `stage_res` from `6.863e-7` to `8.298e-13` ($\chi_{\mathrm{stage}} = 14/16$) while `state_err` moves modestly from `5.036e-5` to `3.862e-5`, proving truncation is no longer binding.
3. **Pillar 3 — Direct residuals alongside $\sigma_H^2$ (never variance alone).** Record both local Krylov convergence (`info.converged`) and direct residuals $\|b - \hat A x\|_2 / \|b\|_2$ or $\|\hat H\psi - E\psi\|_2$. On converged $N=6$ DMRG (`maxdim=16, cutoff=1e-14`), $|E - E_0| = 3.109\times 10^{-15}$ and direct residual $= 9.705\times 10^{-15}$, whereas $\sqrt{\sigma_H^2} = 7.300\times 10^{-8}$ sits seven orders higher at its $\sqrt{\varepsilon_{\mathrm{mach}}}$ cancellation floor.

## 8. Evidence-anchored recommendations

In accordance with `PROJECT.md` §10 Decision 11, every recommendation below is strictly conditional on the measured results of Chapters 6–11:

| setting | current | recommended (conditional) | empirical basis |
|---|---|---|---|
| trapezoid Krylov solver | GMRES | **CG** (`ishermitian=true, isposdef=true`) *strictly when* $s < E_0 + 2/\Delta\tau$ | Matches GMRES accuracy while cutting matvecs 5%–15% and storing 4 vectors (Ch. 9 §6.2; Ch. 12 §6) |
| trapezoid shift $s$ | Rayleigh quotient | Fixed $E_0$ or $\min(E[\psi], E_0)$ | Guarantees safe HPD window $s < E_0 + 2/\Delta\tau$ (Ch. 6 §3) |
| stage `gmres_tol` | `1e-12` default | `1e-6`–`1e-8` calibrated via $\kappa_2\sqrt{\texttt{cutoff}}$ | Unchanged accuracy above `cutoff = 1e-10`, $\sim 1.35\times$ cluster speedup (Ch. 9 §5, §8) |
| stage `init_guess` & `endpoint` | `:auto` / `:quadrature` | Keep `:auto` init; `:auto`/`:modal` endpoint when `maxdim` binds | Cuts `maxdim`-saturated error $4.4\times$ at $N=6$ and removes $L=100$ hump (Ch. 9 §8) |
| convergence diagnostics | `info.converged` dropped; none | Log `info.converged`, `maxtruncerr`, direct residual $\|\hat H\psi - E\psi\|_2$ | Exposes silent `krylovdim` exhaustion and avoids $\sqrt{\varepsilon}$ variance trap (Ch. 9 §6.1; Ch. 10 §4) |
| one-site / two-site TDVP | `reverse_step = true` | Keep `true`; cap $\Delta\tau$ under active `cutoff` | `false` blows up ($1.15\times 10^{10}$); `true` amplifies SVD error by $e^{+\Delta\tau\lambda_{\max}}$ (Ch. 11 §3–§4) |

## 9. What the stack does well, and open questions

- **Strengths:** HPD trapezoid sweeps converge in 1 sweep at $c\Delta E \approx 41.5$ (Chapter 9, §4); `dmrg` reaches `3.2e-11` accuracy against $N=20$ $S^z=0$ Lanczos with 3-vector local Krylov (Chapter 10, §6); `spectral_step` uses Legendre $\tilde S = V^{-1}S$ preconditioning and `QN()` zero-charge stage pruning cleanly (Chapters 7–8); total error falls monotonically with `maxdim` in the truncated regime (`7.65e-2 -> 9.81e-7`, Chapter 9 §5).
- **Open questions:** (1) No built-in a posteriori global error estimator exists in `ITensorMPS`; (2) low-rank MPS preconditioners for the indefinite non-normal stage system remain uninvestigated; (3) reporting amplitude-scale $\sqrt{\texttt{cutoff}}$ alongside discarded weight would prevent factor-of-$10^5$ misreadings.

## 10. Checks

```bash
julia --project=checks checks/12-synthesis.jl > checks/output/12-synthesis.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script benchmarks the unified 6-site Heisenberg chain across all three paths at $\Delta\tau = 0.1$ (trapezoid state error $5.337872\times 10^{-4}$, stage `:quadrature` $7.914943\times 10^{-6}$, TDVP $1.628966\times 10^{-5}$; CG $42$ vs. GMRES $48$ matvecs) and $\Delta\tau = 1.0$ (trapezoid $1.149296\times 10^{-1}$, stage `:quadrature` $5.036345\times 10^{-5}$, stage `:modal` $5.490103\times 10^{-3}$, TDVP $7.935346\times 10^{-8}$; CG $43$ vs. GMRES $47$ matvecs), plus the three-pillar check ($3.375320\times 10^{-2}$ saturated `maxdim = 6` vs. $3.862084\times 10^{-5}$ at `maxdim = 16, cutoff = 1e-14`, and DMRG variance $\sqrt{\sigma_H^2} = 7.300048\times 10^{-8}$ vs. direct residual $9.705006\times 10^{-15}$). Transcript: `checks/output/12-synthesis.txt`.

## 11. Conclusion

> The operator class (Table 2.4) determines which Krylov method is admissible, the spectral shift determines whether the trapezoid operator stays HPD, the bond dimension and `cutoff` (amplified by $h\Delta E$ in `:quadrature` stage endpoints or $e^{+\Delta\tau\lambda_{\max}}$ in 2-site TDVP) determine the accuracy, and inner tolerances below $\kappa_2\sqrt{\texttt{cutoff}}$ determine nothing.

Chapters 1–5 built the matrix and Krylov toolkit, Chapters 6–7 separated the HPD trapezoid and non-normal stage generators, Chapters 8–11 grounded MPS/MPO geometry, sweeps, eigensolvers, and TDVP in pinned source anchors, and every numerical claim in the monograph is reproduced in `checks/`.

---

**Links:** [[docs/01-qr-householder.md]] · [[docs/02-svd.md]] · [[docs/03-conditioning.md]] · [[docs/04-hermitian.md]] · [[docs/05-krylov.md]] · [[docs/06-time-stepping.md]] · [[docs/07-stage-systems.md]] · [[docs/08-mps-geometry.md]] · [[docs/09-dmrg-linsolve.md]] · [[docs/10-eigensolvers.md]] · [[docs/11-krylov-exponentiation.md]]
