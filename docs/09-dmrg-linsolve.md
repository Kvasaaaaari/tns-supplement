---
title: "The two-site DMRG linear solver: sweeps, local GMRES, truncation"
tags:
  - method/dmrg
  - method/linsolve
  - concept/gauss-seidel
  - concept/truncation
  - review/part-iii
source: "imaginary_time_evo: src/trapezoid.jl:150-251, src/spectral.jl:303-637, ref/custom_linsolver.md, docs/benchmarks_paper_L100.md; ITensorMPS 0.4.2; KrylovKit 0.10.4"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "III"
chapters: "9"
---

*Part III, Chapter 9 — The solver that actually runs. Global linear systems of both Table 2.4 operator classes (the HPD trapezoid system of Chapter 6 and the non-normal Gauss–Legendre stage system of Chapter 7) are solved by two-site alternating sweeps (`ITensorMPS.linsolve`), solving a small dense system at each bond with KrylovKit and retracting via truncated SVD. This chapter traces the call chain, separates HPD variational guarantees from non-normal Petrov–Galerkin sweeps, exposes silent `info.converged == 0` stagnation, benchmarks CG against GMRES on the HPD trapezoid path, and diagnoses truncation-driven artificial UV entanglement in stage sweeps.*

# 9. The two-site DMRG linear solver

## 1. The global problem across both operator classes

The production steppers solve one global linear system per step in MPO/MPS form:

$$
\hat A\,|x\rangle = |b\rangle,
\qquad
\text{Trapezoid (Table 2.4 row 1, HPD): }\hat A = \hat I + c(\hat H - s),\quad |b\rangle = \bigl[\hat I - c(\hat H - s)\bigr]|\psi\rangle,
\tag{1}
$$

with $c = \Delta\tau/2$, shift $s$, physical site dimension $d$, MPO bond dimension $w$, and MPS bond dimensions $\chi_b$ for $|b\rangle$ and $\chi_x$ for $|x\rangle$ (measured in §7; Chapters 6 and 8). On the non-normal Gauss–Legendre stage path (Table 2.4 row 2, Chapter 7 Eq. (10)), $\hat A = \hat M$ is the coupled $(L+1)$-site Kronecker-sum MPO of dimension $w = D_H + 1$ acting on the extended stage MPS $|\Psi\rangle$ with $|b\rangle = \mathbf e_1\otimes|\psi_a\rangle$ (Chapter 8, §5.1).

Because no global matrix is ever assembled, the solver executes an alternating two-site sweep over the enriched subspace $V_{i,i+1} = \operatorname{range}(P_i)$ (Chapter 8, §2–§3). At bond $(i, i+1)$ with $P_i = P_{i,i+1}^{(2)}$, the outer tensors are held fixed and the two-site tensor $\theta \in \mathbb C^{\chi_{i-1} d^2 \chi_{i+1}}$ satisfies the projected local problem (Chapter 8, Eq. (6)):

$$
(P_i^*\hat A P_i)\,\theta = P_i^*|b\rangle,
\tag{2}
$$

followed by truncated SVD retraction (`replacebond!`) back onto the fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$. One forward–backward pass over $i = 1,\dots,N-1$ is one sweep (`nsweeps`).

## 2. The call chain, and where information is lost

In `ITensorMPS 0.4.2`, `ITensorMPS.linsolve` hooks into `KrylovKit.linsolve` through `ReducedLinearProblem` (`src/solvers/linsolve.jl:3-59`, `src/solvers/reducedlinearproblem.jl:3-63`) and `alternating_update` (`src/solvers/alternating_update.jl:23-44`):

```
KrylovKit.linsolve(A::MPO, b::MPS, x0::MPS, a0, a1; nsweeps, maxdim, cutoff, updater_kwargs)
  └─ ReducedLinearProblem(A, b)              # ProjMPO(A) + ReducedConstantTerm(b)
       └─ alternating_update(reduced_problem, x0; updater = linsolve_updater, ...)
            └─ sweep_update → sub_sweep_update → region_update!(Val{2})
                 └─ linsolve_updater(reduced_operator, reduced_state; ...)
                      └─ KrylovKit.linsolve on local tensor θ (GMRES by default; CG if ishermitian & isposdef)
```

For full visibility into environments, local residuals, and discarded weights, the source project also maintains a standalone reference solver in `../imaginary_time_evo/ref/custom_linsolver.md` (`ref/custom_linsolver.jl`). Four architectural facts in the production `ITensorMPS` chain govern diagnostics:

1. **The default local solver is unrestarted GMRES.** Because `ReducedLinearProblem` is passed as an operator without `ishermitian = true, isposdef = true`, `KrylovKit.linselector` (`KrylovKit 0.10.4`, `src/linsolve/linsolve.jl:123-151`) selects `GMRES` (`krylovdim = 10`, `maxiter = 1` for trapezoid; `krylovdim = 20` current / `30` snapshot, `maxiter = 1` for stage). Here `maxiter` counts restart cycles (Chapter 5, Algorithm 5.2), so `maxiter = 1` runs at most `krylovdim` Arnoldi steps per bond.
2. **Local `tol` is an absolute residual tolerance.** `tol` is forwarded directly to `KrylovKit.linsolve` (`tol = max(atol, rtol * norm(b))` when `tol` is unset, or exact absolute `tol` when specified, `linsolve.jl:51-57`). With `tol = 1e-12` and a local RHS $\|b_{\mathrm{loc}}\|_2 = O(1)$, local solves target machine precision; if $\|b_{\mathrm{loc}}\|_2 \ll 1$, an absolute `tol` becomes looser in relative terms.
3. **`info.converged` is never inspected.** `linsolve_updater` (`ITensorMPS/src/solvers/linsolve.jl:3-13`) executes `x, info = linsolve(...)` and returns `x, (; info)`. Nothing in `sweep_update.jl` checks `info.converged`: a local Krylov solve that exhausts `maxiter` without reaching `tol` fails **silently** with zero warning and zero error.
4. **The public call discards all diagnostics.** `KrylovKit.linsolve` on `(A::MPO, b::MPS)` returns the final `MPS` only — neither `maxtruncerr` nor `info.converged` is returned unless the caller injects a custom `observer!` or `updater` wrapper (`sweep_update.jl:154-170`).

## 3. Variationality by operator class

Whether the alternating sweep minimises a global functional depends strictly on the Table 2.4 operator class:

- **Table 2.4 row 1 (HPD trapezoid $\hat A = \hat I + c(\hat H - s)$, $s < E_0 + 1/c$).** Define the quadratic energy $J(x) = \tfrac{1}{2}\langle x|\hat A|x\rangle - \operatorname{Re}\langle b|x\rangle$. Its gradient is $\hat A|x\rangle - |b\rangle$, and at exact solution $|x_*\rangle = \hat A^{-1}|b\rangle$,
  $$
  \|x - x_*\|_A^2 = 2\bigl(J(x) - J(x_*)\bigr).
  \tag{3}
  $$
  With exact local solves, canonical isometric bases ($P_i^*P_i = I$), and **no truncation**, each bond update minimises $\|x - x_*\|_A$ over $V_{i,i+1}$, so $\|x - x_*\|_A$ is monotone non-increasing across updates. However, **SVD retraction (`replacebond!`), inexact local solves, and GMRES restarts all break global monotonicity**, causing iterates to plateau at the truncation floor.
- **Table 2.4 row 2 (non-normal stage operator $\hat M$).** Because $\hat M$ is neither Hermitian nor definite (Chapter 7, §1), no energy functional (3) exists. Each local GMRES solve is a Petrov–Galerkin projection on $V_{i,i+1}$ with no global variational principle and no monotonicity guarantee; convergence relies on the fixed point of the sweep map and is sensitive to stage-bond truncation (§8).

## 4. How many sweeps are needed?

Measured on the 12-site spin-$1/2$ Heisenberg chain, $\Delta\tau = 10$ ($c=5$, $\kappa_2(\hat A) \approx 1 + c\Delta E \approx 42.5$), HPD trapezoid $\hat A = \hat I + c(\hat H - E_0)$, `maxdim = 16`, starting from $|b\rangle$ (`checks/09-dmrg-linsolve.jl` §4):

| sweeps | 1 | 2 | 3 | 5 | 8 | 12 | 20 |
|---|---|---|---|---|---|---|---|
| relative error vs. reference | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` |

The alternating update reaches its fixed point in **one sweep**, and additional sweeps change nothing to all digits shown (`1.44e-4`). On the HPD trapezoid with $c\Delta E \approx 41.5$ and a smooth near-eigenstate RHS, inter-bond coupling in the two-site sweep is weak enough that one forward–backward pass settles the truncated solution. Consequently, `nsweeps = 1` on the trapezoid path (`src/trapezoid.jl:197`) is not a bug; by contrast, multi-mode stage solves with non-normal coupling require multiple sweeps (`nsweeps = 4`–`10`, Chapter 7 §4.2).

## 5. What decides the accuracy: the measured $(\text{tol},\text{cutoff})$ map

Same 12-site HPD trapezoid system, `maxdim = 16`, ten sweeps, error measured against a reference computed at `maxdim = 64`, `cutoff = 1e-14`, `tol = 1e-14` (`checks/09-dmrg-linsolve.jl` §§3, 5):

| `tol` \ `cutoff` | 1e-6 ($\sqrt{\cdot}=10^{-3}$) | 1e-10 ($\sqrt{\cdot}=10^{-5}$) |
|---|---|---|
| 1e-4 | 1.77e-3 | 1.44e-4 |
| 1e-6 | 1.78e-3 | 1.44e-4 |
| 1e-8 | 1.78e-3 | 1.44e-4 |
| 1e-12 | 1.78e-3 | 1.44e-4 |

Three readings:
1. **Local tolerance is irrelevant below the truncation floor.** Varying `tol` across eight orders of magnitude changes the error only in the seventh digit (`1.4395e-4` to `1.4414e-4`). Balancing backward-error amplification (Chapter 3) against Oseledets truncation (Chapter 8 Eq. (9)) gives the natural tuning rule
   $$
   \texttt{gmres\_tol} \sim \kappa_2(\hat A)\,\sqrt{\texttt{cutoff}} \quad\text{or smaller (with }10^{-2}\text{ safety margin)},
   \tag{4}
   $$
   so at `cutoff = 1e-10` ($\sqrt{\texttt{cutoff}} = 10^{-5}$) and $\kappa_2 \approx 40$, setting `tol = 1e-12` is roughly six orders tighter than needed.
2. **`cutoff` sets the error scale only when `maxdim` is unsaturated.** At `cutoff = 1e-6` the error is $1.78\times 10^{-3} \approx 1.8\sqrt{\texttt{cutoff}}$; at `cutoff = 1e-10` it stalls at $1.44\times 10^{-4}$ rather than $10^{-5}$ because `maxdim = 16` is binding.
3. **The bond-dimension cap binds at small `maxdim`.** Same settings at `cutoff = 0`:

| `maxdim` | 4 | 8 | 16 | 32 |
|---|---|---|---|---|
| error | 7.65e-2 | 4.03e-3 | 1.44e-4 | 9.81e-7 |

Each doubling of $\chi$ gains one to two digits here due to rapid Schmidt decay on a finite $N=12$ chain — where the exact maximal Hilbert-space rank across the centre cut is $2^{N/2} = 64$, so $\chi = 32$ already retains half of the full exact basis (for asymptotic $N$-scaling of this gapless $c=1$ chain, see Chapter 8, §6).

## 6. Local Krylov budget, silent non-convergence, and CG vs. GMRES

### 6.1 Silent non-convergence (`krylovdim = 1, 2`) and direct residuals

Following `PROJECT.md` §5.5, global linear residuals are computed **directly** as $\|b - \hat A x\|_2 / \|b\|_2$ via exact MPO application (`apply(..., alg="naive", truncate=false)`) and `directsum` subtraction orthogonalised before taking the norm — never via the cancelled quadratic form $\langle x|\hat A^2|x\rangle - 2\operatorname{Re}\langle b|\hat A x\rangle + \|b\|^2$. Tracking `info.converged` and `info.numops` via a wrapper around `ITensorMPS.linsolve_updater` alongside `maxtruncerr` (`checks/09-dmrg-linsolve.jl` §6) exposes silent budget exhaustion:

| test system | `krylovdim, maxiter` | state error | direct $\|b-\hat A x\|_2/\|b\|_2$ | `maxtruncerr` | `unconv` / solves | total matvecs |
|---|---|---:|---:|---:|---:|---:|
| $N=12, \Delta\tau=10, \chi=16$ | `1, 1` | `1.4477e-4` | `2.2346e-3` | `1.60e-8` | `108 / 220` | 454 |
| $N=12, \Delta\tau=10, \chi=16$ | `2, 1` | `1.4415e-4` | `2.2571e-3` | `1.60e-8` | `201 / 220` | 863 |
| $N=12, \Delta\tau=10, \chi=16$ | `5, 1` | `1.4414e-4` | `2.2589e-3` | `1.60e-8` | `143 / 220` | 1196 |
| $N=12, \Delta\tau=10, \chi=16$ | `10, 1` | `1.4414e-4` | `2.2589e-3` | `1.60e-8` | `83 / 220` | 1570 |
| $N=12, \Delta\tau=10, \chi=16$ | `30, 1` | `1.4414e-4` | `2.2589e-3` | `1.60e-8` | `0 / 220` | 2097 |
| $N=6$ Néel, $\Delta\tau=1, \chi=8$ | `1, 1` | `1.3323e-4` | `1.3905e-4` | `0.00` | `20 / 20` | 60 |
| $N=6$ Néel, $\Delta\tau=1, \chi=8$ | `2, 1` | `7.6306e-8` | `1.0908e-7` | `0.00` | `19 / 20` | 80 |
| $N=6$ Néel, $\Delta\tau=1, \chi=8$ | `5, 1` | `4.2990e-13` | `5.6835e-13` | `0.00` | `8 / 20` | 100 |
| $N=6$ Néel, $\Delta\tau=1, \chi=8$ | `10, 1` | `1.2296e-12` | `1.3379e-12` | `0.00` | `1 / 20` | 85 |

Two traps stand out cleanly:
1. **Zero warnings on failure:** At `krylovdim = 1` and `2`, `20/20` ($N=6$ Néel) and `201/220` ($N=12$) local solves fail to reach `tol = 1e-12`, and even at the trapezoid default `krylovdim = 10`, **83 out of 220** local solves remain unconverged — yet `ITensorMPS.linsolve` prints nothing and returns no flag.
2. **Reported vs. recomputed mismatch:** On $N=12$, `maxtruncerr = 1.60e-8` while the true state error is $1.44\times 10^{-4}$ and the direct global residual is $2.26\times 10^{-3}$; on $N=6$ Néel at `krylovdim = 1`, `maxtruncerr = 0.00` while the true state error and direct residual are both $1.3\times 10^{-4}$ purely from unconverged local solves.

### 6.2 CG versus GMRES on the HPD trapezoid path

When the trapezoid shift lies inside the safe HPD window $s < E_0 + 2/\Delta\tau$ (Chapter 6), $\hat A = \hat I + c(\hat H - s)$ is Hermitian positive definite, and in mixed-canonical gauge $P_i^* \hat A P_i$ inherits HPD structure (Chapter 8, Eq. (8)). Passing `ishermitian = true, isposdef = true` in `updater_kwargs` causes `KrylovKit.linselector` (`linsolve.jl:136-138`) to dispatch to **`CG{Float64}`** with iteration budget `krylovdim * maxiter`, storing **4 local vectors** (`x, r, p, q`, `cg.jl:1-40`) instead of GMRES's $k$ Arnoldi vectors and $O(k^2)$ Modified Gram–Schmidt orthogonalisation. Measured side by side (`checks/09-dmrg-linsolve.jl` §7):

| system | solver (`k`) | state error | direct $\|b-\hat A x\|_2/\|b\|_2$ | total matvecs | `unconv` / solves |
|---|---|---:|---:|---:|---:|
| $N=6, \Delta\tau=0.1, \chi=8$ | GMRES (`10`) | `5.4153e-8` | `5.7272e-8` | 79 | `0 / 20` |
| $N=6, \Delta\tau=0.1, \chi=8$ | CG (`10`) | `5.4153e-8` | `5.7272e-8` | **67** | `0 / 20` |
| $N=6, \Delta\tau=1.0, \chi=8$ | GMRES (`10`) | `1.2296e-12` | `1.3379e-12` | 85 | `1 / 20` |
| $N=6, \Delta\tau=1.0, \chi=8$ | CG (`10`) | `7.9064e-13` | `1.0048e-12` | **75** | `1 / 20` |
| $N=6, \Delta\tau=10.0, \chi=8$ | GMRES (`10`) | `2.2438e-13` | `6.2922e-14` | 112 | `3 / 20` |
| $N=6, \Delta\tau=10.0, \chi=8$ | CG (`10`) | `7.9479e-14` | `7.3241e-14` | **98** | `3 / 20` |
| $N=12, \Delta\tau=10, \chi=16$ | GMRES (`10`) | `1.4414e-4` | `2.2589e-3` | 1570 | `83 / 220` |
| $N=12, \Delta\tau=10, \chi=16$ | CG (`10`) | `1.4414e-4` | `2.2589e-3` | **1485** | `102 / 220` |
| $N=12, \Delta\tau=10, \chi=16$ | GMRES (`30`) | `1.4414e-4` | `2.2589e-3` | 2097 | `0 / 220` |
| $N=12, \Delta\tau=10, \chi=16$ | CG (`30`) | `1.4414e-4` | `2.2589e-3` | **1995** | `0 / 220` |

CG matches GMRES in accuracy across every tested regime while cutting local matvecs by **5%–15%** and eliminating $O(k^2)$ orthogonalisation memory. This empirically supports enabling `ishermitian = true, isposdef = true` on the HPD trapezoid path *provided* the shift is strictly inside the HPD window $s < E_0 + 2/\Delta\tau$ (Chapter 6, §3; Chapter 12, §8).

## 7. How large is the solution's bond dimension?

By the Krylov picture of Chapter 5, if $\hat A^{-1}|b\rangle$ is approximated on $\mathcal K_k(\hat A, b)$ with $k \approx \tfrac{1}{2}\sqrt{\kappa_2}\ln(1/\varepsilon)$ steps and each MPO application increases rank by at most $w$, a heuristic worst-case bound is

$$
\chi_x \lesssim w^k \chi_b, \qquad k \approx \tfrac{1}{2}\sqrt{\kappa_2}\ln\frac{1}{\varepsilon}.
\tag{5}
$$

For the HPD trapezoid solve this bound is vastly pessimistic: on $N=12$ (`checks/09-dmrg-linsolve.jl` §§1–2), $\chi_b = 32$ and $\chi_{x_{\mathrm{ref}}} = 40$ (growth factor $1.25$, far below `maxdim = 200`). Imaginary-time damping suppresses high-energy entangled components rather than building them up.

## 8. Step-truncation coupling and artificial UV entanglement on stage sweeps

On the non-normal Gauss–Legendre stage system (Table 2.4 row 2, `src/spectral.jl:303-637`), local solve tolerance, bond truncation, initial guess, and endpoint reconstruction couple strongly under stiff panels $c\Delta E \gg 1$ ($c = h/2$). Because the $p$-stage Gauss–Legendre Padé propagator has $R_p(\infty) = (-1)^p$ (not $L$-stable, Chapter 6), high-energy truncation or initial-guess errors are *reflected* rather than damped across panels:

1. **Unguarded `:euler` initial guess.** Forming the first-order Legendre–Euler guess via `apply(H, ψ)` at $c\Delta E \gg 1$ scales high-energy components by $c\Delta E$ and injects artificial ultraviolet (UV) rank into $|\Psi_{\mathrm{init}}\rangle$ before the sweep starts. `init_guess = :auto` (`src/spectral.jl:344-360`) switches to `:rhs` ($\mathbf e_1 \otimes |\psi_a\rangle$) when $c\Lambda > 1$ and $\chi > 1$, or `:damped` ($c_{\mathrm{eff}} = c / (1 + c\Lambda)$) on rank-1 product states.
2. **`:quadrature` vs. `:modal` endpoint amplification.** Reconstructing $|\psi_b\rangle = |\psi_a\rangle - h(\hat H - s)|c_0\rangle$ (`:quadrature`) multiplies any `maxdim`-truncated error in $|c_0\rangle$ by $h\Delta E$, feeding UV errors into the next panel that saturate `maxdim`. Evaluating $|\psi_b\rangle = \sum_{\mu=0}^{p-1}|c_\mu\rangle$ (`:modal`, `src/spectral.jl:303-318`) removes the $\hat H$-multiply and adds $O(1/z)$ implicit $L$-damping at the cost of classical order reduction ($2p \to p - 1$, Chapter 7 Eq. (10)).
3. **`:coupled` vs. `:schur` solver.** Real Schur block back-substitution (`:schur`) re-introduces $O(c\Delta E)$ RHS cancellation via $-c T_{12}\hat H_s|y_2\rangle$ (`src/spectral.jl:602-617`), falsifying `:schur` in stiff regimes (Chapter 7, §2.1).

Measured on small-$N$ stage sweeps (`N = 4, 6`, $p=4$, stiff panel $h=4.0$, starting from an evolved $\tau=0.5$ Néel state against exact dense $e^{-h(\hat H-E_0)}|\psi\rangle$, `checks/09-dmrg-linsolve.jl` §8):

| setup | `solver / init / endpoint` | state error | direct stage residual | peak $\chi_{\mathrm{stage}}$ | $\chi_{\mathrm{state}}$ |
|---|---|---:|---:|---:|---:|
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / euler / quadrature` | `2.8347e-1` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / quadrature` | `2.8347e-1` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / modal` | **`6.4147e-2`** | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `schur / auto / modal` | `5.8809e-2` | `6.1827e-2` | 6 | 6 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / quadrature` | **`9.0139e-3`** | `5.7520e-13` | 14 | 12 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / modal` | `5.7399e-2` | `5.7520e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `schur / auto / modal` | `5.7399e-2` | `2.5326e-12` | 8 | 13 |

Notice the clean dichotomy: when `maxdim = 6` saturates ($\chi_{\mathrm{stage}} = 6$), both `:quadrature` runs share the identical stage residual (`1.558e-1`) yet suffer a **$4.4\times$** error explosion (`2.83e-1` vs. `6.41e-2`) from $h\Delta E$ endpoint amplification; once `maxdim = 64` removes bond saturation, `:quadrature` recovers its higher classical order (`9.01e-3` vs. `5.74e-2`).

External production cluster trajectories at $L = 100$ (`maxdim = 200, cutoff = 1e-10`, `../imaginary_time_evo/docs/benchmarks_paper_L100.md` §2.4) exhibit the same mechanism at scale: baseline $p=4$ (`coupled / euler / quad`) saturates $\chi_{\mathrm{stage}} = 200$ across $\tau \in [4, 64]$ with a `2.16e-2` transient error hump, whereas `modal-tol6` ($p=6$, `coupled / auto / modal`, `gmres_tol = 1e-6`) avoids `maxdim = 200` saturation (`peak χ_stage = 161`), halves peak transient error (`4.58e-3`), and cuts runtime (`309.27 s` vs. `569–641 s`), while `:schur` is falsified by `6.80e-2` early error and `χ_state = 200` blowup.

## 9. What the source project does

| setting | trapezoid (`src/trapezoid.jl:192-254`) | stage snapshot | stage current (`src/spectral.jl:510-528`) |
|---|---|---|---|
| `nsweeps` (+ `1site`) | `1` | `10` | `4` (+ `nsweeps_1site = 0`) |
| `maxdim` / `cutoff` | `200` / `1e-10` | `200` / `1e-10` | `200` / `1e-10` |
| `krylovdim` / `maxiter` | `10` / `1` | `30` / `1` | `20` / `1` |
| local `tol` | `1e-12` (keyword) | `1e-12` (hard-coded) | `gmres_tol = 1e-12` (keyword; optional `tol_sweep1`) |
| `init_guess` / `endpoint` / `solver` | `:auto` / — / GMRES | `:euler` / `:quadrature` / `:coupled` | `:auto` / `:quadrature` (or `:modal`/`:auto`) / `:coupled` |

In the current source, `gmres_tol` is exposed as a keyword (`src/spectral.jl:520`), though its default remains `1e-12` rather than `1e-6`–`1e-8` calibrated to (4).

## 10. Checks

```bash
julia --project=checks checks/09-dmrg-linsolve.jl > checks/output/09-dmrg-linsolve.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script reproduces the $N=12$ HPD trapezoid `(tol, cutoff)` map ($1.775165\times 10^{-3}$ at `cutoff = 1e-6` vs. $1.441440\times 10^{-4}$ at `cutoff = 1e-10`), measures silent `info.converged == 0` counts ($201/220$ at `krylovdim = 2`, $83/220$ at `krylovdim = 10`) alongside direct residual $2.258865\times 10^{-3}$ and `maxtruncerr` $1.600888\times 10^{-8}$, benchmarks CG ($1995$ matvecs) vs. GMRES ($2097$ matvecs) at $N=12$, and tests $N=4, 6$ stage MPS sweeps ($2.834701\times 10^{-1}$ `:quadrature` vs. $6.414655\times 10^{-2}$ `:modal` at `maxdim = 6`; $9.013937\times 10^{-3}$ `:quadrature` at `maxdim = 64`). Transcript: `checks/output/09-dmrg-linsolve.txt`.

## 11. Summary

- `ITensorMPS.linsolve` runs two-site sweeps (`ReducedLinearProblem` + `alternating_update`) with local KrylovKit GMRES by default, never inspects `info.converged`, and returns only the final `MPS`.
- On HPD trapezoid operators (Table 2.4 row 1), exact canonical block updates minimise $\|x - x_*\|_A$, broken only by SVD retraction and inexact solves; on non-normal stage operators (Table 2.4 row 2), no global variational functional exists.
- At $N=12$, one trapezoid sweep suffices and `cutoff`/`maxdim` dominate local `tol` across eight orders of magnitude ($\texttt{gmres\_tol}\sim\kappa_2\sqrt{\texttt{cutoff}}$).
- Passing `ishermitian = true, isposdef = true` dispatches KrylovKit to `CG{Float64}`, matching GMRES accuracy while cutting matvecs by 5%–15% and memory to 4 vectors — valid strictly inside the safe-shift HPD window.
- Under `maxdim` saturation on stiff stage panels, `:quadrature` endpoints amplify truncated $|c_0\rangle$ errors by $h\Delta E$ ($4.4\times$ larger error at $N=6, \texttt{maxdim}=6$), whereas `:auto` initial guesses + `:modal` endpoints suppress artificial UV entanglement feedback.

---

**Links:** [[docs/08-mps-geometry.md]] · [[docs/06-time-stepping.md]] · [[docs/07-stage-systems.md]] · [[docs/05-krylov.md]] · [[docs/03-conditioning.md]] · [[docs/10-eigensolvers.md]]
