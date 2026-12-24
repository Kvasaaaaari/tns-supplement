---
title: "Synthesis: solver selection, cost models, error budget, and verification"
tags:
  - review/synthesis
  - concept/tolerance-hierarchy
  - concept/failure-modes
  - concept/error-budget
  - track/case-a
source: "Core tracks (nla, tn, sym-03, alg) and case-a-01, case-a-02 of this supplement; imaginary_time_evo: src/trapezoid.jl, src/spectral.jl, docs/benchmarks_paper_L100.md"
status: final
sr: passed
sr_basis: "6735e42@docs/A3-synthesis.md"
series: "TNs supplement"
track: "cases"
id: "case-a-03"
aliases: ["case-a-03"]
requires: ["nla-01", "nla-02", "nla-03", "nla-04", "nla-05", "tn-01", "tn-02", "sym-03", "alg-01", "alg-02", "alg-03", "case-a-01", "case-a-02"]
---

*Case A, case-a-03 — Synthesis across the monograph. This chapter integrates all three imaginary-time propagation paths (HPD trapezoid, non-normal Gauss–Legendre collocation, and two-site TDVP) together with Track TN and Sym's symmetry and MPO-compression layers into a unified solver-selection table, a fourteen-mode silent-failure matrix, explicit cost and error-budget models ($\Delta\tau = 0.1$ vs. $1.0$), a 6-site Heisenberg benchmark, and a three-pillar convergence protocol.*

> [!note] Where this chapter sits
> case-a-01–case-a-02 set up the step operators of Case A. This chapter puts the three production paths (trapezoid, Gauss–Legendre stages, two-site TDVP) on one footing, using the classes, tolerance order and failure modes of syn-01 and filling in its error-budget template (syn-01, §4) for this project.

# Synthesis: solver selection, cost models, and verification

## 1. Which path for which step?

Choosing a propagator depends on three constraints established in tn-01–tn-02, sym-03, alg-01–alg-03, case-a-01, and case-a-02: the spectral class of the step operator (Hermitian positive definite vs. non-normal), the step stiffness $z = \Delta\tau\Delta E$, and whether `maxdim` leaves bond headroom above the physical or stage rank. The table below aligns all three production paths across these axes:

| property | Trapezoid `[1/1]` Padé (`trapezoid_step`) | Gauss–Legendre `[p/p]` Padé (`spectral_step`) | Two-site TDVP (`tdvp`, `nsite=2`) |
|---|---|---|---|
| **Operator class** | Hermitian positive definite (when $s < E_0 + 2/\Delta\tau$) | Non-normal coupled $(L+1)$-site stage system | Hermitian generator $\hat A = -(\hat H - s\hat I)$ |
| **Spectrum & normality** | Real spectrum in $[1, 1 + c\,\Delta E]$, normal | Complex spectrum, non-normal ($\tilde S = V^{-1}S$); indefinite symmetric part off $\lambda = s$ | Real spectrum on each local $H_{\mathrm{eff}}^{(k)}$, normal |
| **Admissible Krylov solver** | **CG** (`ishermitian=true, isposdef=true`) inside safe shift; GMRES fallback | **Unrestarted/restarted GMRES** only (CG invalid; BiCGStab non-monotone) | **Hermitian Lanczos** (`KrylovKit.exponentiate` or `applyexp`) |
| **Time order** | $O(\Delta\tau^2)$ | $O(h^{2p})$ (`:quadrature`, `:hw`); $O(h^{p-1})$ (`:modal`); $O(h^{2p-1})$ (`Radau IIA`) | $O(\Delta\tau^2)$ Strang splitting (exact on full $\mathcal M_{\boldsymbol\chi}$) |
| **Stiff limit ($z = \Delta\tau\Delta E \to \infty$)** | $R_1(\infty) = -1$ (not $L$-stable; oscillates/sign-flips) | $R_p(\infty) = (-1)^p$ (`:quadrature`, `:hw`); $O(1/z)\to 0$ (`:modal`, `Radau IIA`, $L$-damped) | $e^{-z} \to 0$ per exact exponential, but requires $k = O(\sqrt{\Delta\tau\Delta E})$ |
| **Where truncation enters** | Pre-solve (`trapezoid_rhs`) + post-solve (`replacebond!`) | Stage sweep (`linsolve`) + post-solve endpoint (`:quadrature` scales by $h\Delta E$; `:hw`, `:modal`, `Radau IIA` omit $\hat H$) | Between forward 2-site exp and backward 1-site exp $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}$ |
| **Shift & stability rule** | Safe window $E_0 \le s < E_0 + 2/\Delta\tau$; $s \ge E_0 + 2/\Delta\tau$ breaks HPD | Shift $s \approx E_0$ centres spectrum without changing stage stability | Shift $s$ scalar-scales norm only; `reverse_step = true` mandatory |
| **Binding error knob** | $\Delta\tau$ (time error) or `maxdim` / $\sqrt{\texttt{cutoff}}$ (spatial) | `maxdim` (stage bond saturation) + endpoint/node choice (`:hw_auto`, `:modal`, `Radau IIA`) | `maxdim` / `cutoff` (amplified by $e^{+\Delta\tau\lambda_{\max}}$) + small $\Delta\tau$ |

## 2. Which failures are silent in the production stack?

Each row is a way the stack can mislead the user without raising an error or warning:

| # | symptom | diagnostic | root cause | fix | where |
|---|---|---|---|---|---|
| 1 | Wrong state, no warning | Hook `updater` to log `info.converged` | `linsolve_updater` and `tdvp` discard `info` | Inspect `info.converged`; raise `krylovdim` or tighten `maxiter` | alg-02 §2, §6.1; alg-03 §1 |
| 2 | Low-lying modes blow up or flip sign (or ground-state dominance silently fails for $s < E_0$) | Check $s$ against $[E_0,\; E_0 + 2/\Delta\tau)$ | $s \ge E_0 + 2/\Delta\tau$ leaves the HPD window (pole at $\lambda = s - 2/\Delta\tau$ hits low-lying modes); $s < E_0$ stays HPD but can violate ground-state dominance | Keep $s \in [E_0,\; E_0 + 2/\Delta\tau)$ (ideally $s = E_0$ via distributed pre-shift) | case-a-01 §3 |
| 3 | Wasted matvecs with zero gain, or solver error exceeding truncation floor | Sweep `gmres_tol` against $\lVert b\rVert_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$ | `tol = 1e-12` sits far below the safe floor, while $\kappa_2\sqrt{\texttt{cutoff}}$ is too loose | Calibrate `gmres_tol` $\lesssim \lVert b\rVert_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$ (e.g. `1e-6`–`1e-8`) | alg-02 §5; tn-01 §5 |
| 4 | Converged local solves, stalled energy | Rebuild environments from centre | Stale `ProjMPO` / `ProjMPS` cache after local tensor change | Invalidate $L_i, R_{i+1}$ on every modified side | tn-01 §7 |
| 5 | Inflated $\kappa_{\mathrm{loc}}$ ($85\times$ measured) | Measure $\lVert L^*L-I\rVert$, $\lVert RR^*-I\rVert$ | Non-orthonormal gauge turns Galerkin into raw matrix $P^*\hat A P$ | Maintain canonical form via `orthogonalize!` | tn-01 §2, §4 |
| 6 | Stage-bond `maxdim` lockup; peak error hump | Check $\chi_{\mathrm{stage}} / \texttt{maxdim}$ and `c\|s\|` | Star coupling + `:euler` init + `:quadrature` $h\Delta E$ amplification injects UV rank | Use `init_guess=:auto` + `endpoint=:hw_auto` (or `:modal` / `Radau IIA`) | case-a-02 §1.2, §4.4 |
| 7 | `schur` solver fails worse than `coupled` | Compare `stage_res` and $\chi_{\mathrm{state}}$ | Upper-triangular $-c T_{12}\hat H_s\lvert y_2\rangle$ RHS subtraction cancels $O(c\Delta E)$ | Keep `solver = :coupled` with Legendre $\tilde S = V^{-1}S$ | case-a-02 §2.1, §4.4 |
| 8 | GMRES plateau with small `krylovdim` | Inspect `info.normres` per cycle | Non-normal stage operator stagnates across short restarts | Keep `krylovdim = 20`–`30` (`maxiter = 1`), never `CG` on stage | nla-05 §5; case-a-02 §3.1 |
| 9 | Norm $10^{10}$ blowup or `cutoff` instability | Check `reverse_step` and `cutoff` vs. $\Delta\tau$ | `reverse_step=false` integrates $N\Delta\tau$; `true` amplifies SVD error by $e^{+\Delta\tau\lambda_{\max}}$ | Keep `reverse_step=true`, tighten `cutoff`, cap $\Delta\tau$ | alg-03 §3–§4 |
| 10 | Variance prints `0.00` while residual is $10^{-11}$ | Compute $\lVert\hat H\psi - E\psi\rVert_2$ directly | $\langle\hat H^2\rangle - \langle\hat H\rangle^2$ cancels at $\sqrt{\varepsilon_{\mathrm{mach}}}\lVert\hat H\rVert_2$ | Replace variance with direct MPO residual (alg-01 Eq. (5)) | nla-03 §5; alg-01 §4 |
| 11 | $O(\sqrt{\texttt{cutoff}})$ state jump at $\lvert\Delta E\rvert=0$ | Compare dense vs. QN SVD or tighten `cutoff` | Dense SVD slices inside degenerate $SU(2)$ multiplet ($\delta=0$, Wedin) | Enforce QN / $SU(2)$ symmetry blocking or tighten `cutoff` past multiplet gap | nla-02 §5.1; sym-03 §3; case-a-03 §8.2 |
| 12 | `n=16 > n=8 > n=4` trapezoid error inversion in QN | Check $\operatorname{Tr}(\rho) \approx 1 + 2(c\lvert E_0\rvert)^2$ | Incoherent QN `densitymatrix` sum cancels $c^2$ against cooling weight $c^2\sigma_H^2$ | Use distributed pre-shifted MPO $\hat H_s = \hat H - \sum_n \frac{E_0}{L}\hat I_n$ (`shift=0`) | case-a-01 §3.1; sym-03 §5.2; tn-02 §5 |
| 13 | QN runs `12–31×` slower than sequential; `removeqns` crashes | Inspect block dims $\chi_b$ and threading flags | Fragmented $\chi \le 200$ blocks hit task overhead; v0.4.2 `removeqns` namespace bug | Keep `threaded_blocksparse` off for $\chi \le 200$ (`BLAS=1`, `Strided` off); use `MPS([dense(T)...])` | sym-03 §5.3; case-a-03 §8.1 |
| 14 | Silent uncontracted leg / wrong `cutoff` / crash on `Telum.jl` | Audit contraction legs, `get_lists`, `VectorInterface` | `Base.:*` skips space-mismatched legs; CGTSVD `cutoff` is amplitude ratio; `AbstractTLArray <: AbstractArray` | Use `contract(...; verify_legs=true)`, `get_lists=true` weight formula, and dedicated `VectorInterface` | `../imaginary_time_evo/ref/telum_symmetry_comparison.md` §2.5, §2.7, §4 |

## 3. In which order do the production tolerances bind?

The five accuracy knobs below are ordered top-down by binding priority: `maxdim` and `cutoff` fix the state-truncation floor, so tightening inner Krylov tolerances (`gmres_tol`, `eigsolve_tol`) below that floor adds matvecs without improving global accuracy.

| knob | meaning (exact semantics) | production default | measured safe range | binding? |
|---|---|---|---|---|
| `maxdim` | hard rank cap on `replacebond!` SVD | `200` | $32$–$52$ ($N\le 20$); $160$–$200$ ($L=100$) | yes, when saturated |
| `cutoff` | relative discarded squared weight $\sum_{j>\chi}\sigma_j^2/\sum_j\sigma_j^2$ | `1e-10` | `1e-10` to `1e-12` ($\sqrt{\cdot}=10^{-5}$ to $10^{-6}$) | yes, when `maxdim` free |
| `gmres_tol` | local absolute Krylov residual tolerance | `1e-12` | $\lesssim \lVert b\rVert_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$ (`1e-6`–`1e-8`) | binds if looser than alg-02 Eq. (4) or if `krylovdim` tiny |
| `eigsolve_tol` | local absolute Lanczos tolerance inside `dmrg` | `1e-14` | `1e-10`–`1e-12` | no |
| `normcutoff` | `applyexp` Lanczos invariant-subspace breakdown $\beta_j$ | `1e-7` | `1e-7` (or `1e-12` if tightening) | only near eigenstates |

## 4. What does the full error budget look like at $\Delta\tau = 0.1$ and $1.0$?

Combining the discretisation, pre-solve, outer-sweep, post-solve/retraction, and inner-Krylov terms across tn-01–tn-02, sym-03, alg-01–alg-03, case-a-01, and case-a-02 (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §1.1) yields the per-step global error budget:

$$
\varepsilon_{\mathrm{step}} \;\lesssim\;
\underbrace{\varepsilon_{\mathrm{time}}(\Delta\tau, R_s)}_{\text{Padé / splitting}}
+\; \underbrace{\sqrt{N-1}\,\sqrt{\texttt{cutoff}}_{\mathrm{RHS}}}_{\text{pre-solve } (\texttt{trapezoid\_rhs})}
+\; \underbrace{c_{\mathrm{end}}\,\sqrt{N-1}\,\sqrt{\texttt{cutoff}}_{\mathrm{sweep}}}_{\text{sweep SVD + endpoint } (c_{\mathrm{end}}\sim h\Delta E\text{ for :quad})}
+\; \underbrace{\varepsilon_{\mathrm{sweep}}(\texttt{nsweeps}, x_0)}_{\text{outer alternating lag}}
+\; \underbrace{\varepsilon_{\mathrm{loc}}(\texttt{tol}, \texttt{krylovdim})}_{\text{inner local Krylov}},
\tag{1}
$$

Sizing `nsweeps` and `krylovdim` properly targets $\varepsilon_{\mathrm{loc}} \ll \varepsilon_{\mathrm{sweep}} \lesssim \min(\varepsilon_{\mathrm{time}}, \varepsilon_{\mathrm{trunc}})$ (alg-02, §4.1 and §6.3; case-a-02, §4.3): `krylovdim = 10` (`nsweeps = 1–2`) on HPD trapezoid versus `krylovdim = 15–25` (`nsweeps = 3–4`, or hybrid `2×2s + 1×1s` with `tol_sweep1 = 1e-4`) on coupled non-normal stage systems. For TDVP, the third term carries the backward amplification factor $e^{+\Delta\tau\lambda_{\max}}$ (alg-03, Eq. (6)). Measured scales from tn-01–tn-02, sym-03, alg-01–alg-03, and case-a-01–case-a-03:

| component | mechanism | scaling | measured scale | chapter |
|---|---|---|---|---|
| time discretisation / stiff tail | $[1/1]$ vs. $[p/p]$ Padé $R_s(z)$ or TDVP splitting | $O(\Delta\tau^2)$ vs. $O(h^{2p})$ | `5.34e-4` ($\Delta\tau=0.1$) $\to$ `1.15e-1` ($\Delta\tau=1.0$) for `[1/1]` | case-a-01; case-a-03 §6 |
| pre-solve RHS truncation | `trapezoid_rhs` MPO apply + compressed sum | $\sqrt{\texttt{cutoff}}$ | $\sim 10^{-5}$ at `cutoff = 1e-10` (absent on stage RHS) | case-a-02 §4.2; tn-01 §5 |
| post-solve endpoint amplification | `:quadrature` `apply(H, c0)` vs. `:hw` / `:modal` / `Radau` | $O(h\Delta E)\sqrt{\texttt{cutoff}}$ vs. $O(1)\sqrt{\texttt{cutoff}}$ | `2.83e-1` (`:quad`) vs. `3.47e-2` (`:hw`), `3.72e-2` (`Radau`), `6.41e-2` (`:modal`) ($N=6, \texttt{maxdim}=6, h=4$) | case-a-02 §4.1, §4.4 |
| sweep SVD truncation | `replacebond!` at `cutoff` / `maxdim` | $\sqrt{N-1}\sqrt{\texttt{cutoff}}$ or $\chi$ tail | `3.03e-4` ($\chi=16, N=12$); `2.11e-3` (`cutoff=1e-6`) | tn-01 §5; alg-02 §5 |
| local linear / eigen / exp solve | `tol`, `krylovdim`, `maxiter` | absolute `tol` (if converged) | $<1\%$ of total when `krylovdim` suffices; `1.33e-4` if stalled at `k=1` | alg-02 §5–§6; alg-01 §2 |
| TDVP reverse-step amplification | `reverse_step=false` or `true` with `cutoff` | $e^{+(N-1)\Delta\tau\lvert E_0\rvert}$ or $e^{+\Delta\tau\lambda_{\max}}\sqrt{\texttt{cutoff}}$ | `1.15e10` (`false`); non-monotone `2.06e-3` / `4.81e-4` / `9.31e-4` at `cutoff=1e-6`, $N=6$ (vs. `6.87e-15` at `1e-10`) | alg-03 §3–§4 |

Two effects govern how (1) behaves in practice: the largest additive term masks smaller ones, while the third term multiplies sweep truncation by $h\Delta E$ (`:quadrature`) or $e^{+\Delta\tau\lambda_{\max}}$ (TDVP). At small $\Delta\tau = 0.1$, $[p/p]$ stage and TDVP time-discretisation errors sit far below $\sqrt{\texttt{cutoff}} = 10^{-5}$, so SVD truncation (`cutoff` / `maxdim`) sets their accuracy (`7.9e-6`–`1.6e-5`), whereas trapezoid already hits its $O(\Delta\tau^2)$ ceiling (`5.3e-4`). At large $\Delta\tau = 1.0$, trapezoid $O(\Delta\tau^2)$ and $R_1(z)$ errors dominate (`1.15e-1` even at a `5e-13` linear residual), while the $p=4$ `:quadrature` stage step holds $5.0\times 10^{-5}$ accuracy until `maxdim` saturates (where `:modal` suppresses $h\Delta E$ amplification).

## 5. What does each path cost?

Dense factorisations scale as $O(d^{3N})$ and cap exact references near $N = 12$; the three MPS production paths replace exponential scaling with $O(\chi^3)$ local sweeps, trading per-sweep rank factors ($r_{\mathrm{mode}}^3$ in stage solves) against step order ($O(h^{2p})$) and Krylov recurrence length:

- **Dense reference tier ($N \le 12$, Hilbert dimension $M = d^N$):** Householder QR takes $\frac{4}{3}M^3$ flops (nla-01), Cholesky on an HPD trapezoid matrix takes $\frac{1}{3}M^3$ flops, and dense eigendecomposition or matrix exponential takes $O(M^3)$ flops, limiting dense references to $N \approx 12$ ($M = 4096$).
- **Two-site DMRG `linsolve`, trapezoid (`nsweeps = N_sw`, $N-1$ bonds, bond dim $\chi$, MPO dim $w$):** inheriting tn-01's environment and contraction costs,
  $$
  \mathrm{Cost}_{\mathrm{trap}} = N_{\mathrm{sw}}\,(N-1)\Bigl[k_{\mathrm{loc}}\,O(\chi^3 d^2 w + \chi^2 d^3 w^2) + O(k_{\mathrm{ort}}^2 \chi^2 d^2) + O(\chi^3 d^3)_{\mathrm{SVD}}\Bigr] + O(N w^3\chi^3 d)_{\mathrm{RHS}},
  \tag{2}
  $$
  where $k_{\mathrm{ort}} = k_{\mathrm{loc}}$ for GMRES and $k_{\mathrm{ort}} = 0$ (4-vector storage) for CG (`ishermitian=true, isposdef=true`).
- **Two-site DMRG `linsolve`, Gauss–Legendre / Radau IIA stage ($p$ stages, $D_{\mathcal M} = D_H + 1$, $\chi_{\mathrm{stage}} \le r_{\mathrm{mode}}\chi_{\mathrm{state}}$):** inheriting tn-01 Eq. (11),
  $$
  \mathrm{Cost}_{\mathrm{stage}} = O\!\Bigl(N_{\mathrm{sw}}\, m_K\, L\bigl(D_{\mathcal M}\,\chi_{\mathrm{stage}}^3 d^2 + D_{\mathcal M}^2\,\chi_{\mathrm{stage}}^2 d^3\bigr) + N_{\mathrm{sw}}\, L\,\chi_{\mathrm{stage}}^3 d^3\Bigr) + O\!\Bigl(N_{\mathrm{sw}}\, m_K\, D_{\mathcal M}\bigl(p d \chi_{\mathrm{stage}}^2 + p d^2 \chi_{\mathrm{stage}} + p^2 d \chi_{\mathrm{stage}}\bigr)\Bigr),
  \tag{3}
  $$
  costing up to $r_{\mathrm{mode}}^3$ more per sweep than trapezoid in the bulk (with no $p^2 \chi_{\mathrm{stage}}^3$ bulk term because $\chi_{-1} = 1$ on the left boundary), offset by $O(h^{2p})$ / $O(h^{2p-1})$ high-order panels and optional trailing 1-site polishing (`nsweeps_1site`).
- **Two-site TDVP (`nsite = 2, reverse_step = true`):** one sweep per step $\Delta\tau$,
  $$
  \mathrm{Cost}_{\mathrm{TDVP}} = (N - 1)\Bigl[\bigl(k_{\mathrm{fwd}} + k_{\mathrm{rev}}\bigr)\,O(\chi^3 d^2 w + \chi^2 d^3 w^2) + O(\chi^3 d^3)_{\mathrm{SVD}}\Bigr],
  \tag{4}
  $$
  with short 3-term Lanczos recurrences ($k_{\mathrm{fwd}}, k_{\mathrm{rev}} = O(\sqrt{\Delta\tau\Delta E})$).

## 6. How do the three paths compare on one 6-site system?

Running the same $N=6$ open Heisenberg chain (starting from a $\tau = 0.25$ evolved Néel state of $\chi_{\mathrm{in}} = 4$, `maxdim = 16`, `cutoff = 1e-10`) through all three production paths at $\Delta\tau = 0.1$ and $\Delta\tau = 1.0$ (`checks/cases/case-a-implicit-ite/03-synthesis.jl` §1, §3):

| $\Delta\tau$ | path (`settings`) | state error | energy error $\lvert\Delta E\rvert$ | direct residual | local matvecs | $\chi_{\mathrm{stage}}$ / $\chi_{\mathrm{end}}$ | warmed wall time |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.1 | Trapezoid `[1/1]` GMRES (`ns=1, k=10`) | `5.338e-4` | `6.488e-4` | `5.837e-7` | 48 | — / 6 | `8.30 ms` |
| 0.1 | Trapezoid `[1/1]` CG (`ns=1, k=10`) | `5.338e-4` | `6.488e-4` | `5.837e-7` | **42** | — / 6 | **`2.48 ms`** |
| 0.1 | Stage $p=4$ `:quadrature` (`ns=4, k=20`) | **`7.915e-6`** | **`4.318e-8`** | `7.583e-6` | 232 | 10 / 9 | `25.59 ms` |
| 0.1 | Stage $p=4$ `:hw` (`ns=4, k=20`) | `1.728e-5` | `6.054e-8` | `7.583e-6` | 232 | 10 / 8 | `16.35 ms` |
| 0.1 | Stage $p=4$ `:modal` (`ns=4, k=20`) | `8.467e-6` | `1.519e-6` | `7.583e-6` | 232 | 10 / 5 | `16.98 ms` |
| 0.1 | Stage $p=4$ `Radau IIA` (`ns=4, k=20`) | `8.321e-6` | `4.475e-8` | `7.329e-6` | 233 | 10 / 5 | `12.83 ms` |
| 0.1 | 2-site TDVP (`rev=true`) | `1.629e-5` | `1.806e-7` | n/a | 446 | — / 4 | `34.86 ms` |
| 1.0 | Trapezoid `[1/1]` GMRES (`ns=1, k=10`) | `1.149e-1` | `2.705e-3` | `5.032e-13` | 47 | — / 8 | `3.51 ms` |
| 1.0 | Trapezoid `[1/1]` CG (`ns=1, k=10`) | `1.149e-1` | `2.705e-3` | `4.699e-13` | **43** | — / 8 | **`1.91 ms`** |
| 1.0 | Stage $p=4$ `:quadrature` (`ns=4, k=20`) | `5.036e-5` | `2.435e-6` | `6.863e-7` | 272 | 13 / 11 | `110.34 ms` |
| 1.0 | Stage $p=4$ `:hw` (`ns=4, k=20`) | `3.865e-5` | `2.383e-6` | `6.863e-7` | 272 | 13 / 8 | `20.06 ms` |
| 1.0 | Stage $p=4$ `:modal` (`ns=4, k=20`) | `5.490e-3` | `9.073e-4` | `6.863e-7` | 272 | 13 / 8 | `20.04 ms` |
| 1.0 | Stage $p=4$ `Radau IIA` (`ns=4, k=20`) | `1.288e-4` | `9.987e-6` | `1.130e-6` | 285 | 13 / 8 | `20.81 ms` |
| 1.0 | 2-site TDVP (`rev=true`) | **`7.935e-8`** | **`3.489e-8`** | n/a | 426 | — / 8 | `32.29 ms` |

The unified benchmark highlights four operational trade-offs:
1. **Energy error hides state error.** At $\Delta\tau = 1.0$, trapezoid `[1/1]` gives $|\Delta E| = 2.71\times 10^{-3}$ and a linear residual of $5.03\times 10^{-13}$, while its state error reaches $11.5\%$ (`1.149e-1`).
2. **CG outperforms GMRES on HPD trapezoid.** CG matches GMRES to every printed digit while cutting local matvecs (`48 -> 42` at $\Delta\tau=0.1$, `47 -> 43` at $\Delta\tau=1.0$) and lowering warmed wall time (`3.51 -> 1.91 ms` at $\Delta\tau=1.0$, `8.30 -> 2.48 ms` at $\Delta\tau=0.1$).
3. **`:hw` and `Radau IIA` remove `:quadrature`'s post-solve overhead.** At $\Delta\tau = 1.0$, `:hw` drops both state error (`5.036e-5 -> 3.865e-5`, matching the `cutoff = 1e-14` limit) and warmed wall time $5.5\times$ (`110.34 -> 20.06 ms`) by eliminating `apply(H, c0)` and keeping $\chi_{\mathrm{end}} = 8$ instead of $11$; `Radau IIA` improves on GL `:modal` by $42\times$ (`5.490e-3 -> 1.288e-4`) at identical cost (`20.81 ms`).
4. **TDVP vs. Stage depends on bond headroom.** At $N=6$ with `maxdim = 16`, TDVP reaches exact rank $\chi = 8$ and achieves `7.94e-8` at $\Delta\tau = 1.0$ ($426$ local matvecs vs. $272$ stage matvecs at $\chi_{\mathrm{stage}} = 13$). On stiff large-$N$ logarithmic grids where `maxdim` truncates, TDVP suffers reverse-step amplification while `:hw_auto` / `Radau IIA` stage stepping stays stable (case-a-02, §4.4; `../imaginary_time_evo/docs/benchmarks_paper_L100.md`).

## 7. How is a production run certified?

Energy convergence $\Delta E$ alone cannot certify an imaginary-time MPS run. Production trajectories should be verified against all three checks (`checks/cases/case-a-implicit-ite/03-synthesis.jl` §2):

1. **Unsaturated bond headroom ($\chi_{\mathrm{stage}} < \texttt{maxdim}$).** Confirm that peak bond dimensions stay strictly below `maxdim`. On the 6-site stage step at $h = 1.0$, `maxdim = 6` saturates at $\chi_{\mathrm{stage}}/\texttt{maxdim} = 6/6$ (`state_err = 3.375e-2` for `:quadrature`, `2.519e-2` for `:modal`), whereas `maxdim = 16` leaves headroom ($\chi_{\mathrm{stage}}/\texttt{maxdim} = 13/16$) and drops error $670\times$ to `5.036e-5`.
2. **Truncation-floor tightening (`cutoff` $10^{-10} \to 10^{-14}$).** Re-run critical panels at tighter `cutoff`. At `maxdim = 16`, tightening `cutoff` from `1e-10` to `1e-14` drives `stage_res` down six orders of magnitude (`6.863e-7` to `8.298e-13`, $\chi_{\mathrm{stage}} = 14/16$) while `state_err` drops by only 23% (`5.036e-5` to `3.862e-5`), confirming that time-discretisation error rather than SVD truncation now dominates.
3. **Direct residuals alongside $\sigma_H^2$.** Record local Krylov convergence (`info.converged`) and direct residuals $\|b - \hat A x\|_2 / \|b\|_2$ or $\|\hat H\psi - E\psi\|_2$ instead of relying on variance alone. On converged $N=6$ DMRG (`maxdim=16, cutoff=1e-14`), $|E - E_0| = 3.109\times 10^{-15}$ and the direct residual is $9.705\times 10^{-15}$, whereas $\sqrt{\sigma_H^2} = 7.300\times 10^{-8}$ stalls seven orders higher at its $\sqrt{\varepsilon_{\mathrm{mach}}}$ cancellation floor.

## 8. Which settings should change?

Every recommendation below is strictly conditional on the measured results of tn-01–tn-02, sym-03, alg-01–alg-03, case-a-01, and case-a-02:

| setting | current | recommended (conditional) | empirical basis |
|---|---|---|---|
| trapezoid Krylov solver | GMRES | **CG** (`ishermitian=true, isposdef=true`) *strictly when* $s < E_0 + 2/\Delta\tau$ | Matches GMRES accuracy while cutting matvecs 4%–15% and storing 4 vectors (alg-02 §6.2; case-a-03 §6) |
| trapezoid shift $s$ | Rayleigh quotient / scalar shift | Distributed pre-shifted MPO $\hat H_s = \hat H - \sum_n \frac{E_0}{L}\hat I_n$ (keeping $s \in [E_0,\; E_0 + 2/\Delta\tau)$) | Guarantees both HPD ($s < E_0 + 2/\Delta\tau$) and ground-state dominance ($s \ge E_0$), and eliminates $O(c\lvert E_0\rvert)$ `densitymatrix` trace inflation (case-a-01 §3.1; sym-03 §5.2) |
| stage `gmres_tol` | `1e-12` default | `1e-6`–`1e-8` calibrated via $\lVert b\rVert_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$ (with optional `nsweeps_1site` polish) | Keeps solver state error below the `cutoff = 1e-10` floor without wasted matvecs; `2+2` 1-site polish matches full 2-site accuracy when unsaturated (alg-02 §5, §8; case-a-02 §4.4) |
| stage `init_guess` & `endpoint` | `:auto` / `:quadrature` | Keep `:auto` init; use `:hw_auto` at $p=6$ (or `Radau IIA` at $p=4$ / heuristic-free pure `:modal`) | `:hw` cuts `maxdim`-saturated error $8.2\times$ at $N=6$ and `GL p=6 hw_auto` achieves `6.93e-4` peak error at $L=100$ (case-a-02 §4.1, §4.4) |
| convergence diagnostics | `info.converged` dropped; none | Log `info.converged`, `maxtruncerr`, direct residual $\lVert\hat H\psi - E\psi\rVert_2$ | Exposes silent `krylovdim` exhaustion and avoids $\sqrt{\varepsilon}$ variance trap (alg-02 §6.1; alg-01 §4) |
| one-site / two-site TDVP | `reverse_step = true` | Keep `true`; cap $\Delta\tau$ under active `cutoff` and $\Delta\tau\Lambda \lesssim O(10)$ | `false` blows up ($1.15\times 10^{10}$); `true` amplifies SVD error by $e^{+\Delta\tau\lambda_{\max}}$ and hits tangent-splitting stiffness at $\Delta\tau\Lambda \gg 1$ (alg-03 §3–§4, §6) |
| QN threading & conversion | default / `removeqns` | Sequential QN (`BLAS=1`, `Strided` off) for $\chi \le 200$; convert via `MPS([dense(T)...])` | Threaded QN is `12–31×` slower at $\chi \le 200$ while sequential QN is `4.5×` faster than dense; v0.4.2 `removeqns(::MPS)` throws `MethodError` (sym-03 §5.3; §8.1) |

### 8.1 What do the call sites use today?

| setting | trapezoid (`src/trapezoid.jl:201-278`) | stage (`src/spectral.jl:700-725`) |
|---|---|---|
| `collocation` | `[1/1]` Padé | `:gauss_legendre` (default) or `:radau_iia` |
| `nsweeps` (+ `1site`) | `1` | `4` (+ `nsweeps_1site = 0`) |
| `maxdim` / `cutoff` | `200` / `1e-10` | `200` / `1e-10` |
| `krylovdim` / `maxiter` | `10` / `1` | `20` / `1` |
| local `tol` | `1e-12` (keyword) | `gmres_tol = 1e-12` (keyword; optional `tol_sweep1`) |
| `init_guess` / `endpoint` / `solver` | `:auto` / — / GMRES | `:auto` / `:quadrature` (`:hw`, `:modal`, `:auto`, `:hw_auto`) / `:coupled` |

In `src/spectral.jl:708`, `gmres_tol` is exposed as a keyword argument, though its default remains `1e-12` rather than `1e-6`–`1e-8` calibrated to (4).

### 8.2 Does the library match the white-box reference solver?

Before delegation to `ITensorMPS.linsolve`, `src/trapezoid.jl` ran a from-scratch two-site/one-site DMRG-GMRES engine now preserved as a white-box reference in `../imaginary_time_evo/ref/custom_linsolver.md`. Both implementations solve the identical problem $(a_0\hat I + a_1\hat H)|x\rangle = |b\rangle$, mapping one-to-one across every algorithmic stage:

| sweep stage | white-box reference (`ref/custom_linsolver.jl`) | production library (`ITensorMPS.linsolve`) |
|---|---|---|
| canonical state & gauge | single initial `orthogonalize!(x, 1)`; incremental reuse of `L`/`R` & `Lb`/`Rb` across half-sweeps (`setleftlim!`/`setrightlim!` restored at exit) | `state[b] * state[b+1]` managed via `position!(ProjMPO, …)` |
| projected operator | explicit `L`, `R` environments; `a0*Θ + a1*mapprime(L*H[j]*Θ*H[j+1]*R, 1=>0)` | `ProjMPO` + `contract(ProjMPO, Θ)` inside `ReducedLinearProblem` |
| projected RHS | `Lb`, `Rb` built with `dag(prime(b[j], "Link"))` + outer `dag(...)` for QN arrow parity (sym-03, §2) | `ReducedConstantTerm.makeL!/makeR!` |
| local linear solve | Givens-QR `gmres_solve` (MGS + 1 reorthogonalisation pass, dynamic complex promotion, `b=0` with `x0≠0` guard, nla-05 §5.1) | `KrylovKit.linsolve` with `GMRES()` (or `CG()` when `ishermitian & isposdef`) |
| split & truncation | `svd(Θ; maxdim, mindim, cutoff)` (`nsite=2`) or `factorize` (`nsite=1`) | `replacebond!(…; maxdim, cutoff)` / `orthogonalize!` |
| returned diagnostics | `maxlocalres`, `maxdiscarded`, `nmatvec`, `nsweeps`, `nsite`, `maxlinkdim` | final `MPS` only |

Across 8 verification groups (`../imaginary_time_evo/ref/custom_linsolver.md`, §9: dense & QN single steps, stiff $\Delta\tau \in \{0.1, 2, 16, 128\}$, schedules, `nsite = 1`, complex `(a0, a1)`, and $p = 4$ stage MPOs), the reference and delegated solvers agree to `2.7e-16`–`1.4e-11`. The sole exception—Test 4 on a dense $SU(2)$-singlet dimer state at `cutoff = 1e-10` (`rel_diff = 9.97e-6` at $|\Delta E| = 0$)—traces directly to dense SVD multiplet slicing across degenerate spin multiplets (nla-02, §5.1), disappearing at `cutoff = 1e-14` (`1.34e-12`) or under QN symmetry blocking (sym-03, §3).

The generic call chain and its silent-failure points are in alg-02, §2.

**QN threading on the production steppers.** Measured on $N = 20$ with `BLAS = 1` and `Strided` disabled (`../imaginary_time_evo/ref/itensor_symmetry.md`, §8.3), block-sparse threading (sym-03, §5.3) slows both steppers down:

- `spectral_step` ($\chi = 51$): sequential QN `0.808 s` vs. threaded QN `9.848 s` (12.2× slower);
- `trapezoid_step` ($\chi = 150$): sequential QN `0.423 s` vs. threaded QN `13.141 s` (31.1× slower), whereas sequential QN already runs `4.5×` faster than single-threaded dense (`1.915 s`).

Production runs therefore disable block-sparse threading by default (`BLAS.set_num_threads(1)`, `NDTensors.Strided.disable_threads()`, `ITE_THREADED_BLOCKSPARSE = 0`).

**TDVP splitting stiffness on the production chain.** On the $L = 100$ Heisenberg chain ($\Lambda \approx 68.9$), two-site TDVP error jumps from $\sim 10^{-3}$ at $\Delta\tau = 1.0$ to $0.27\text{–}0.64$ at $\Delta\tau = 2.0$ ($\Delta\tau\,\Lambda \approx 138$; `../imaginary_time_evo/docs/benchmarks_paper_L100.md`, §3.2; mechanism in `../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §3.1, and alg-03, §6), which is why the logarithmic grid hands stiff panels to the Padé / Radau IIA steppers. The benchmark scripts run the merged `ITensorMPS.tdvp` with `nsite = 2`, `reverse_step = true`, `maxdim = 200`, `cutoff = 1e-10`.

## 9. What works well, and what is open?

**Strengths:**
- HPD trapezoid sweeps converge in 3–5 sweeps from an unentangled Néel product state at $c\Delta E = 39.5$ ($\kappa_2 = 40.46$), and in 1 sweep from step 2 onward once $x_0$ already carries the evolved bond profile—even while still far from an eigenstate (alg-02, §4).
- `dmrg` reaches `3.2e-11` accuracy against $N=20$ $S^z=0$ Lanczos using a 3-vector local Krylov basis (alg-01, §6).
- `spectral_step` pairs Legendre $\tilde S = V^{-1}S$ preconditioning with zero-charge `QN()` stage pruning (tn-01 and case-a-02).
- Total error falls monotonically with `maxdim` in the truncated regime (`1.61e-1 -> 8.64e-8` on non-eigenstate $b = B|\text{Néel}\rangle$, alg-02 §5).

**Open questions & architectural outlook:**
- `ITensorMPS` provides no built-in a posteriori global error estimator across sweeps.
- Reconciling strict Euclidean coercivity ($\tilde S_{\mathrm{ortho}} = W^{1/2}\tilde S W^{-1/2}$, case-a-02 §1.1) with unweighted MPS SVD truncation (where $1/\sqrt{2\mu+1}$ mode scaling currently degrades trajectory accuracy) remains open, as do low-rank MPS preconditioners for the non-normal stage system.
- Reporting amplitude-scale $\sqrt{\texttt{cutoff}}$ alongside discarded weight would prevent factor-of-$10^5$ misreadings.
- **Scaling beyond Abelian $U(1)$ symmetry:** On long critical chains and vectorized operator extensions (`tanTRG`, $d \mapsto d^2$), runtime hits the bulk $\chi^3$ ceiling of (3). The source-verified non-Abelian $SU(2)$ `Telum.jl` symmetry comparison and porting architecture are maintained in the source project (`../imaginary_time_evo/ref/telum_symmetry_comparison.md`, `../imaginary_time_evo/docs/telum_migration.md`), and the non-Abelian MPO / `OpSum` feasibility assessment (Tier A `build_mpo` vs. Tier B `PairOpSum` vs. Tier C general $k$-body obstructions) in `../imaginary_time_evo/ref/opsum_mpo_design.md`; the library-agnostic theory is sym-04.

## 10. Checks

```bash
julia --project=checks checks/cases/case-a-implicit-ite/03-synthesis.jl > checks/output/cases/case-a-implicit-ite/03-synthesis.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script benchmarks the unified 6-site Heisenberg chain across all three paths at $\Delta\tau = 0.1$ (trapezoid state error $5.337872\times 10^{-4}$, stage `:quadrature` $7.914943\times 10^{-6}$, `:hw` $1.728203\times 10^{-5}$, `Radau IIA` $8.321162\times 10^{-6}$, TDVP $1.628966\times 10^{-5}$; CG $42$ vs. GMRES $48$ matvecs) and $\Delta\tau = 1.0$ (trapezoid $1.149296\times 10^{-1}$, stage `:quadrature` $5.036345\times 10^{-5}$, `:hw` $3.864898\times 10^{-5}$, `:modal` $5.490103\times 10^{-3}$, `Radau IIA` $1.287562\times 10^{-4}$, TDVP $7.935346\times 10^{-8}$; CG $43$ vs. GMRES $47$ matvecs), plus the three-pillar check ($3.375320\times 10^{-2}$ saturated `maxdim = 6` vs. $3.862084\times 10^{-5}$ at `maxdim = 16, cutoff = 1e-14`, and DMRG variance $\sqrt{\sigma_H^2} = 7.300048\times 10^{-8}$ vs. direct residual $9.705006\times 10^{-15}$). Transcript: `checks/output/cases/case-a-implicit-ite/03-synthesis.txt`.

## 11. Conclusion

In production MPS imaginary-time evolution, accuracy and solver stability follow a strict causal chain: the spectral class of the step operator selects the admissible Krylov method (CG inside $s < E_0 + 2/\Delta\tau$ for HPD trapezoid, GMRES for non-normal stage solves, Lanczos for TDVP), the shift determines whether trapezoid stays HPD and ground-state dominant ($E_0 \le s < E_0 + 2/\Delta\tau$), and `maxdim` / `cutoff`—amplified by $h\Delta E$ in `:quadrature` endpoints or $e^{+\Delta\tau\lambda_{\max}}$ in 2-site TDVP, and decoupled via `:hw` / `:hw_auto` or `Radau IIA`—cap final accuracy once inner Krylov tolerances satisfy $\texttt{tol}_{\mathrm{abs}} \lesssim \|b\|_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$ (alg-02, Eq. (4)). Every numerical claim and failure mode across nla-01–nla-05, tn-01–tn-02, sym-03, alg-01–alg-03, and case-a-01–case-a-03 is backed by reproducible scripts in `checks/`.

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §8.2: `ref/custom_linsolver.jl`
- §8.2: `../imaginary_time_evo/scripts/compare_heisenberg.jl:20-29`

---

**Links:** [[docs/nla/01-qr-householder.md]] · [[docs/nla/02-svd.md]] · [[docs/nla/03-conditioning.md]] · [[docs/nla/04-hermitian.md]] · [[docs/nla/05-krylov.md]] · [[docs/cases/case-a-implicit-ite/01-time-stepping.md]] · [[docs/cases/case-a-implicit-ite/02-stage-systems.md]] · [[docs/tn/01-mps-geometry.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/tn/02-mpo-compression.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/alg/01-dmrg-eigensolvers.md]] · [[docs/alg/03-krylov-tdvp.md]]
