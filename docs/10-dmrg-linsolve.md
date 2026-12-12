---
title: "The two-site DMRG linear solver: sweeps, local GMRES, truncation"
tags:
  - method/dmrg
  - method/linsolve
  - concept/gauss-seidel
  - concept/truncation
  - review/part-iii
source: "imaginary_time_evo: src/trapezoid.jl:201-278, src/spectral.jl:419-903, ref/custom_linsolver.md, ref/mps_solvers_and_stiffness.md, docs/benchmarks_paper_L100.md; ITensorMPS 0.4.2; KrylovKit 0.10.4"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "III"
chapters: "10"
---

*Part III, Chapter 10 — Two-site alternating linear solver for MPS/MPO imaginary-time steps. Both the HPD trapezoid system (Chapter A1) and the non-normal Gauss–Legendre stage system (Chapter A2) are solved by two-site alternating sweeps (`ITensorMPS.linsolve`), running a small Krylov solve at each bond and retracting via truncated SVD. This chapter traces the call chain, separates HPD variational guarantees from non-normal Petrov–Galerkin sweeps, exposes silent `info.converged == 0` stagnation, benchmarks CG against GMRES on the HPD trapezoid path, and diagnoses truncation-driven artificial UV entanglement in stage sweeps.*

# 10. The two-site DMRG linear solver

## 1. The global problem across both operator classes

Running a global Krylov method directly on an MPO–MPS system multiplies the MPS bond dimension by $w$ on every operator application ($w^k \chi_b$ after $k$ steps, §7) and requires repeated global SVD compression. To keep bond dimensions bounded without forming a global matrix, the production steppers solve one linear system per step via local two-site sweeps:

$$
\hat A\,|x\rangle = |b\rangle,
\qquad
\text{Trapezoid (HPD): }\hat A = \hat I + c(\hat H - s),\quad |b\rangle = \bigl[\hat I - c(\hat H - s)\bigr]|\psi\rangle,
\tag{1}
$$

with $c = \Delta\tau/2$, shift $s$, physical site dimension $d$, MPO bond dimension $w$, and MPS bond dimensions $\chi_b$ for $|b\rangle$ and $\chi_x$ for $|x\rangle$ (§7; Chapters 6 and A1). On the non-normal Gauss–Legendre stage path (Chapter A2 Eq. (4)), $\hat A = \hat M \equiv K_{\mathrm{leg}}$ is the modal-preconditioned $(L+1)$-site Kronecker-sum MPO of dimension $w = D_H + 1$ acting on the extended stage MPS $|\Psi\rangle$ with $|b\rangle = \mathbf e_1\otimes|\psi_a\rangle$ (Chapter 6, §5.1).

At bond $(i, i+1)$, the solver restricts updates to the two-site enriched subspace $V_{i,i+1} = \operatorname{range}(P_i)$ with $P_i = P_{i,i+1}^{(2)}$ (Chapter 6, §2–§3). Holding the outer tensors fixed reduces (1) to the local projected problem on $\theta \in \mathbb C^{\chi_{i-1} d^2 \chi_{i+1}}$ (Chapter 6, Eq. (6)):

$$
(P_i^*\hat A P_i)\,\theta = P_i^*|b\rangle,
\tag{2}
$$

followed by truncated SVD retraction (`replacebond!`) back onto the fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$. One forward–backward pass over $i = 1,\dots,N-1$ constitutes one sweep (`nsweeps`).

## 2. The call chain, and where information is lost

In `ITensorMPS 0.4.2`, `ITensorMPS.linsolve` wraps `KrylovKit.linsolve` inside `alternating_update` (`src/solvers/linsolve.jl:3-59`, `src/solvers/reducedlinearproblem.jl:3-63`, `src/solvers/alternating_update.jl:23-44`), decoupling outer SVD truncation from inner Krylov convergence diagnostics:

```
KrylovKit.linsolve(A::MPO, b::MPS, x0::MPS, a0, a1; nsweeps, maxdim, cutoff, updater_kwargs)
  └─ ReducedLinearProblem(A, b)              # ProjMPO(A) + ReducedConstantTerm(b)
       └─ alternating_update(reduced_problem, x0; updater = linsolve_updater, ...)
            └─ sweep_update → sub_sweep_update → region_update!(Val{2})
                 └─ linsolve_updater(reduced_operator, reduced_state; ...)
                      └─ KrylovKit.linsolve on local tensor θ (GMRES by default; CG if ishermitian & isposdef)
```

For full visibility into environments, local residuals, and discarded weights, the source project also maintains a standalone reference solver in `../imaginary_time_evo/ref/custom_linsolver.md` (`ref/custom_linsolver.jl`). Four details of the `ITensorMPS` wrapper determine what fails silently:

1. **Unrestarted GMRES is the default local solver.** Because `ReducedLinearProblem` is passed without `ishermitian = true, isposdef = true`, `KrylovKit.linselector` (`KrylovKit 0.10.4`, `src/linsolve/linsolve.jl:123-151`) dispatches to `GMRES` with `maxiter = 1` (`krylovdim = 10` for trapezoid; `krylovdim = 20` for stage). Since `maxiter` counts restart cycles (Chapter 5, Algorithm 5.2), each local solve runs at most `krylovdim` Arnoldi steps.
2. **Local `tol` is an absolute residual bound.** `tol` is forwarded directly to `KrylovKit.linsolve` (`tol = max(atol, rtol * norm(b))` when unset, or exact absolute `tol` when specified, `linsolve.jl:51-57`). When $\|b_{\mathrm{loc}}\|_2 = O(1)$, `tol = 1e-12` targets near-machine precision; when $\|b_{\mathrm{loc}}\|_2 \ll 1$, an absolute `tol` relaxes the relative accuracy accordingly.
3. **`info.converged` is discarded inside the sweep.** `linsolve_updater` (`ITensorMPS/src/solvers/linsolve.jl:3-13`) runs `x, info = linsolve(...)` and returns `x, (; info)`, while `sweep_update.jl` never inspects `info.converged`. A local solve that exhausts `krylovdim` without reaching `tol` exits silently.
4. **The public API returns only the final `MPS`.** Neither `maxtruncerr` nor `info.converged` is surfaced unless the caller attaches a custom `observer!` or `updater` wrapper (`sweep_update.jl:154-170`).

### 2.1 White-box reference solver and delegation equivalence

Before delegation to `ITensorMPS.linsolve`, `src/trapezoid.jl` ran a from-scratch two-site/one-site DMRG-GMRES engine now preserved as a white-box reference in `../imaginary_time_evo/ref/custom_linsolver.md` (`ref/custom_linsolver.jl`). Both implementations solve the identical problem $(a_0\hat I + a_1\hat H)|x\rangle = |b\rangle$, mapping one-to-one across every algorithmic stage:

| sweep stage | white-box reference (`ref/custom_linsolver.jl`) | production library (`ITensorMPS.linsolve`) |
|---|---|---|
| canonical state & gauge | single initial `orthogonalize!(x, 1)`; incremental reuse of `L`/`R` & `Lb`/`Rb` across half-sweeps (`setleftlim!`/`setrightlim!` restored at exit) | `state[b] * state[b+1]` managed via `position!(ProjMPO, …)` |
| projected operator | explicit `L`, `R` environments; `a0*Θ + a1*mapprime(L*H[j]*Θ*H[j+1]*R, 1=>0)` | `ProjMPO` + `contract(ProjMPO, Θ)` inside `ReducedLinearProblem` |
| projected RHS | `Lb`, `Rb` built with `dag(prime(b[j], "Link"))` + outer `dag(...)` for QN arrow parity (Chapter 8, §2) | `ReducedConstantTerm.makeL!/makeR!` |
| local linear solve | Givens-QR `gmres_solve` (MGS + 1 reorthogonalisation pass, dynamic complex promotion, `b=0` with `x0≠0` guard, Chapter 5 §5.1) | `KrylovKit.linsolve` with `GMRES()` (or `CG()` when `ishermitian & isposdef`) |
| split & truncation | `svd(Θ; maxdim, mindim, cutoff)` (`nsite=2`) or `factorize` (`nsite=1`) | `replacebond!(…; maxdim, cutoff)` / `orthogonalize!` |
| returned diagnostics | `maxlocalres`, `maxdiscarded`, `nmatvec`, `nsweeps`, `nsite`, `maxlinkdim` | final `MPS` only |

Across 8 verification groups (`../imaginary_time_evo/ref/custom_linsolver.md`, §9: dense & QN single steps, stiff $\Delta\tau \in \{0.1, 2, 16, 128\}$, schedules, `nsite = 1`, complex `(a0, a1)`, and $p = 4$ stage MPOs), the reference and delegated solvers agree to `2.7e-16`–`1.4e-11`. The sole exception—Test 4 on a **dense** $SU(2)$-singlet dimer state at `cutoff = 1e-10` (`rel_diff = 9.97e-6` at $|\Delta E| = 0$)—traces directly to dense SVD **multiplet slicing** across degenerate spin multiplets (Chapter 2, §5.1), disappearing at `cutoff = 1e-14` (`1.34e-12`) or under QN symmetry blocking (Chapter 8, §3).

## 3. Variationality by operator class

Whether the alternating sweep minimises a global objective depends on the operator class (summarised in Chapter A3, §1):

- **HPD trapezoid ($\hat A = \hat I + c(\hat H - s)$, $s < E_0 + 1/c$).** Define the quadratic energy $J(x) = \tfrac{1}{2}\langle x|\hat A|x\rangle - \operatorname{Re}\langle b|x\rangle$, whose gradient is $\hat A|x\rangle - |b\rangle$. At the exact solution $|x_*\rangle = \hat A^{-1}|b\rangle$,
  $$
  \|x - x_*\|_A^2 = 2\bigl(J(x) - J(x_*)\bigr).
  \tag{3}
  $$
  With exact local solves, canonical isometric bases ($P_i^*P_i = I$), and no truncation, each bond update minimises $\|x - x_*\|_A$ over $V_{i,i+1}$, making $\|x - x_*\|_A$ monotone non-increasing. **SVD retraction (`replacebond!`), inexact local solves, and GMRES restarts break global monotonicity**, so iterates plateau at the truncation floor.
- **Non-normal stage operator ($\hat M = K_{\mathrm{leg}}$).** Because $\hat M$ is neither Hermitian nor definite (Chapter A2, §1), no energy functional (3) exists. Each local GMRES solve performs a Petrov–Galerkin projection on $V_{i,i+1}$ with no global variational principle or monotonicity guarantee; convergence depends on the fixed point of the sweep map and is sensitive to stage-bond truncation (§8).

## 4. How many sweeps are needed?

Because alternating bond updates couple neighbouring sites only through the moving environments, the required sweep count depends on the initial guess and operator conditioning. Measured on the 12-site spin-$1/2$ Heisenberg chain, $\Delta\tau = 10$ ($c=5$, $\kappa_2(\hat A) \approx 1 + c\Delta E \approx 42.5$), HPD trapezoid $\hat A = \hat I + c(\hat H - E_0)$, `maxdim = 16`, starting from $|b\rangle$ (`checks/10-dmrg-linsolve.jl` §4):

| sweeps | 1 | 2 | 3 | 5 | 8 | 12 | 20 |
|---|---|---|---|---|---|---|---|
| relative error vs. reference | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` |

The sweep reaches its truncated fixed point in **one pass**, with further sweeps unchanged to all reported digits (`1.44e-4`). Starting from $|b\rangle$ on a smooth near-eigenstate trapezoid step ($c\Delta E \approx 41.5$), one forward–backward pass settles the two-site approximation, explaining why `nsweeps = 1` suffices on the trapezoid path (`src/trapezoid.jl:206`).

### 4.1 Sweep-1 environment lag, stage propagation, and `nsweeps` sizing

Why can `nsweeps = 1` fail badly even when every local GMRES solve reaches `1e-12` (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §1.3)? At bond $(j, j+1)$, the projected equation $A_{\mathrm{loc}}\Theta = b_{\mathrm{loc}}$ is exact only relative to the *current* left and right environment bases $X_L^{[1..j-1]}(x)$ and $X_R^{[j+2..L]}(x)$:

- **Sweep-1 lag and `init_guess` contamination:** throughout the first forward pass ($j = 1 \to L-1$), all right environments $R^{[j+2]}, R_b^{[j+2]}$ belong to the initial guess $x_0$. When $x_0$ is uncontaminated (`copy(ψ)` on stiff trapezoid steps), tangent-space rotation per step stays bounded, so `nsweeps = 1–2` reaches the truncation floor (`max_chi = 108`, `err = 7.6e-5` on $L=100$). When an unguarded `x0` multiplies $\hat H_s|\psi\rangle$ by $c = h/2$ in the stiff regime ($c|E_0| \gg 1$), it injects an $O(c\Lambda)$ ultraviolet entanglement cloud across the entire chain that one sweep cannot clear.
- **Why coupled `Spectral` requires `nsweeps >= 3–4` (and at least two 2-site sweeps before 1-site polishing):** in the $(L+1)$-site stage MPS, the `Stage` site sits at position `1` while the uncontaminated `:rhs` initial guess $\mathbf e_1\otimes|\psi_a\rangle$ has **rank 1** on bond `(Stage, Site 1)`. Discovering the remaining $p - 1$ Legendre mode states $|c_1\rangle,\dots,|c_{p-1}\rangle$ and propagating their spatial entanglement across all $L$ physical bonds via two-site sweeps requires multiple full passes. Locking bond dimensions after only one two-site sweep (`1×2s + 2×1s`) freezes an under-expanded stage bond profile.

Measured on $N = 6, p = 6, h = 4.0$ starting from the rank-1 Néel state (`:coupled / :rhs / :hw`, `maxdim = 64, cutoff = 1e-10, tol = 1e-8`, `checks/10-dmrg-linsolve.jl` §9):

| sweep schedule | state error | direct stage residual | $\chi_{\mathrm{stage}}$ | $\chi_{\mathrm{state}}$ |
|---|---:|---:|---:|---:|
| `1×2s + 0×1s` | `8.057e-2` | `5.582e-2` | 10 | 8 |
| `1×2s + 2×1s` (premature lock) | `7.296e-2` | `2.925e-2` | 10 | 8 |
| `2×2s + 0×1s` | **`2.828e-3`** | **`6.736e-9`** | **14** | 8 |
| `2×2s + 1×1s` (hybrid polish) | **`2.828e-3`** | **`6.736e-9`** | **14** | 8 |
| `3×2s + 0×1s` / `4×2s + 0×1s` | `2.828e-3` | `6.735e-9` | 14 | 8 |

Prematurely locking bond ranks after one 2-site sweep traps `χ_stage = 10` (instead of `14`) and leaves a **`25.8×` larger error** (`7.30e-2` vs. `2.83e-3`), matching the $L = 16$ prototype (`1×2s + 2×1s` failing at `1.96e-2` vs. `2×2s + 1×1s` holding `1.71e-4`) and $L = 100$ cluster run (`2×2s + 1×1s` with loose first-sweep `tol_sweep1 = 1e-4` and `gmres_tol = 1e-6` reaching `220.96 s`, `peak χ_stage = 145`, `1.05e-4` final; `../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §3.2 Trap 4).

## 5. What decides the accuracy: the measured $(\text{tol},\text{cutoff})$ map

Because each bond update combines a local Krylov solve (`tol`) with SVD retraction (`cutoff`, `maxdim`), the tightest active truncation knob caps global accuracy regardless of `tol`. Measured on the same 12-site HPD trapezoid system (`maxdim = 16`, ten sweeps, reference at `maxdim = 64, cutoff = 1e-14, tol = 1e-14`, `checks/10-dmrg-linsolve.jl` §§3, 5):

| `tol` \ `cutoff` | 1e-6 ($\sqrt{\cdot}=10^{-3}$) | 1e-10 ($\sqrt{\cdot}=10^{-5}$) |
|---|---|---|
| 1e-4 | 1.77e-3 | 1.44e-4 |
| 1e-6 | 1.78e-3 | 1.44e-4 |
| 1e-8 | 1.78e-3 | 1.44e-4 |
| 1e-12 | 1.78e-3 | 1.44e-4 |

Sweeping `tol` across eight orders of magnitude shifts the state error only in the seventh digit (`1.4395e-4` to `1.4414e-4`). An Oseledets truncation error of order $\sqrt{\texttt{cutoff}}$ in $\tilde x$ (Chapter 6 Eq. (9)) induces an irreducible linear residual floor $\|b - \hat A\tilde x\|_2 / \|b\|_2 \lesssim \kappa_2(\hat A)\sqrt{\texttt{cutoff}}$ (measured directly as $2.26\times 10^{-3}$ in §6.1). Setting `gmres_tol` far below that residual floor spends matvecs refining digits erased immediately at `replacebond!`, yielding the practical calibration

$$
\texttt{gmres\_tol} \sim \kappa_2(\hat A)\,\sqrt{\texttt{cutoff}} \quad\text{(with a }10^{-2}\text{ safety margin)}.
\tag{4}
$$

At `cutoff = 1e-10` ($\sqrt{\texttt{cutoff}} = 10^{-5}$) and $\kappa_2 \approx 40$, the default `tol = 1e-12` sits roughly six orders tighter than needed.

Moreover, `cutoff` sets the error scale only while `maxdim` remains unsaturated: at `cutoff = 1e-6` the error is $1.78\times 10^{-3} \approx 1.8\sqrt{\texttt{cutoff}}$, whereas at `cutoff = 1e-10` it stalls at $1.44\times 10^{-4}$ because `maxdim = 16` binds first. Varying `maxdim` at `cutoff = 0` confirms this cap:

| `maxdim` | 4 | 8 | 16 | 32 |
|---|---|---|---|---|
| error | 7.65e-2 | 4.03e-3 | 1.44e-4 | 9.81e-7 |

Doubling $\chi$ gains one to two digits here because Schmidt values decay rapidly on $N=12$, where the exact full-Hilbert midpoint rank is $2^{N/2} = 64$, so $\chi = 32$ already covers half the exact basis (see Chapter 6, §6 for asymptotic $N$-scaling of this gapless $c=1$ chain).

## 6. Local Krylov budget, silent non-convergence, and CG vs. GMRES

### 6.1 Silent non-convergence (`krylovdim = 1, 2`) and direct residuals

With `maxiter = 1` and small `krylovdim`, local solves routinely exhaust their Krylov budget without converging, while `ITensorMPS.linsolve` prints no warning and `maxtruncerr` reports only discarded singular-value weights. To expose this hidden failure without quadratic cancellation (Chapter 3, §5), we compute global residuals directly as $\|b - \hat A x\|_2 / \|b\|_2$ via exact MPO application (`apply(..., alg="naive", truncate=false)`) and orthogonalised `directsum` subtraction, while wrapping `ITensorMPS.linsolve_updater` to log `info.converged`, `info.numops`, and `maxtruncerr` (`checks/10-dmrg-linsolve.jl` §6):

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

Two failure modes appear in these logs. First, at `krylovdim = 1` and `2`, `20/20` ($N=6$ Néel) and `201/220` ($N=12$) local solves miss `tol = 1e-12`, and even at the trapezoid default `krylovdim = 10`, **83 of 220** solves fail to converge with zero diagnostic output. Second, `maxtruncerr` severely under-reports true error: on $N=12$, `maxtruncerr = 1.60e-8` masks a state error of $1.44\times 10^{-4}$ and direct residual of $2.26\times 10^{-3}$; on $N=6$ Néel at `krylovdim = 1`, `maxtruncerr = 0.00` while unconverged local solves leave both state error and residual at $1.3\times 10^{-4}$.

### 6.2 CG versus GMRES on the HPD trapezoid path

When the trapezoid shift stays inside the safe HPD window $s < E_0 + 2/\Delta\tau$ (Chapter A1), $\hat A = \hat I + c(\hat H - s)$ is Hermitian positive definite, and mixed-canonical projection preserves HPD structure on every bond (Chapter 6, Eq. (8)). Passing `ishermitian = true, isposdef = true` in `updater_kwargs` makes `KrylovKit.linselector` (`linsolve.jl:136-138`) dispatch to **`CG{Float64}`** with budget `krylovdim * maxiter`, storing **4 local vectors** (`x, r, p, q`, `cg.jl:1-40`) instead of GMRES's $k$ Arnoldi vectors and $O(k^2)$ orthogonalisation. Measured side by side (`checks/10-dmrg-linsolve.jl` §7):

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

CG matches GMRES in accuracy across every tested regime while cutting local matvecs by **5%–15%** and removing $O(k^2)$ orthogonalisation memory. Enabling `ishermitian = true, isposdef = true` on the HPD trapezoid path is therefore safe and cheaper whenever $s < E_0 + 2/\Delta\tau$ is enforced (Chapter A1, §3; Chapter A3, §8).

### 6.3 Quantitative `krylovdim` sizing by operator class

Sizing the inner local Krylov budget `krylovdim` ($m_K$, `maxiter = 1`) follows different spectral laws on the two operator classes (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §1.2):

- **HPD trapezoid (`A_loc` SPD):** by subspace interlacing in canonical gauge (Chapter 6, Eq. (8)), $\kappa_{\mathrm{loc}}^{\mathrm{trap}} \le 1 + \frac{\Delta\tau}{2}\Lambda_{\mathrm{loc}}$, where $\Lambda_{\mathrm{loc}} = \lambda_{\max,\mathrm{eff}} - \lambda_{\min,\mathrm{eff}} \le \Lambda$ is the excitation width visible inside the *local* environment subspace $X_L \otimes \mathbb C^{d^2} \otimes X_R$. Applying the Chebyshev SPD residual bound (Chapter 5, §4) to target local residual reduction $\eta_{\mathrm{loc}}$ gives

$$
m_K^{\mathrm{trap}} \;\gtrsim\; \frac{1}{2}\sqrt{\kappa_{\mathrm{loc}}^{\mathrm{trap}}}\,\ln\!\left(\frac{2}{\eta_{\mathrm{loc}}}\right).
\tag{5}
$$

  At small steps ($\frac{\Delta\tau}{2}\Lambda_{\mathrm{loc}} \lesssim 3$, $\kappa_{\mathrm{loc}} \lesssim 4$), $m_K \approx 7\text{–}10$ reaches $\eta_{\mathrm{loc}} \sim 10^{-6}\text{–}10^{-8}$ in one cycle; at large late-time steps ($\Delta\tau \gg 1$), once $|\psi\rangle$ sits near $|E_0\rangle$ and `init_guess` is uncontaminated, $b_{\mathrm{loc}}$ is supported mainly on low eigenvalues where $A_{\mathrm{loc}} \approx 1$, so `krylovdim = 10` remains effective.
- **Non-normal coupled stage (`A_loc = I_p ⊗ I_loc + (h/2) S̃ ⊗ H_{s,eff}`):** under the non-normal GMRES bound (Chapter 5, §8),

$$
\frac{\|r_k\|_2}{\|r_0\|_2} \;\le\; \kappa_2(X_{\mathrm{loc}}) \cdot \min_{\substack{q_k \in \mathcal P_k \\ q_k(0) = 1}} \max_{z \in \sigma(A_{\mathrm{loc}}^{\mathrm{spec}})} |q_k(z)|,
\tag{6}
$$

  two penalties act simultaneously: (i) the eigenvalues $1 + \frac{h}{2}\lambda_k^{\mathrm{RK}}\lambda_{\mathrm{eff}}$ fan out into a **2D complex wedge** in the right half-plane (destroying real-interval $\sqrt{\kappa}$ Chebyshev scaling and pushing worst-case convergence closer to $O(\kappa)$ while eigenvector ill-conditioning $\kappa_2(X_{\mathrm{loc}})$ delays initial decay), and (ii) on the same panel of width $h = n\Delta\tau$, `Spectral` faces a temporal multiplier $n\times$ larger than `Trapezoid` ($4\times$–$16\times$ larger $h\Lambda_{\mathrm{loc}}$). Consequently, coupled stage solves require `krylovdim` roughly **$1.5\times\text{–}2.5\times$ larger than `Trapezoid`** (`15–25` vs. `10` for $p = 4\text{–}6$, growing with $p$).

## 7. How large is the solution's bond dimension?

Approximating $\hat A^{-1}|b\rangle$ in $\mathcal K_k(\hat A, b)$ with Chebyshev step estimate $k \approx \tfrac{1}{2}\sqrt{\kappa_2}\ln(1/\varepsilon)$ (Chapter 5), where each MPO application increases rank by at most $w$, gives the worst-case rank envelope

$$
\chi_x \lesssim w^k \chi_b, \qquad k \approx \tfrac{1}{2}\sqrt{\kappa_2}\ln\frac{1}{\varepsilon}.
\tag{7}
$$

In practice, imaginary-time damping suppresses high-energy entangled components, so actual rank growth stays far below (7): on $N=12$ (`checks/10-dmrg-linsolve.jl` §§1–2), $\chi_b = 32$ grows only to $\chi_{x_{\mathrm{ref}}} = 40$ (a factor of $1.25$, well below `maxdim = 200`).

## 8. Step-truncation coupling, stiffness-free endpoints, and hybrid 1-site polishing

On the non-normal Gauss–Legendre stage system (`src/spectral.jl:419-895`), Chapter A2 analysed why unguarded `:euler` initial guesses, `:quadrature` endpoints, and Real Schur back-substitution inject $O(h\Delta E)$ perturbations. Inside a two-site sweep with active `maxdim` saturation on stiff panels ($c\Delta E \gg 1$, $c = h/2$), those perturbations couple into a feedback loop because diagonal Padé reflects stiff modes ($R_p(\infty) = (-1)^p$, Chapter A1). Four production controls govern this regime:

1. **Initial guess (`init_guess = :auto`, `src/spectral.jl:495-518`):** `:euler` scales high-energy components by $c\Delta E$ and injects artificial ultraviolet (UV) rank into $|\Psi_{\mathrm{init}}\rangle$ before sweeps begin; `:auto` switches to `:rhs` ($\mathbf e_1 \otimes |\psi_a\rangle$) when $c\Lambda > 1$ and $\chi > 1$, or `:damped` ($c_{\mathrm{eff}} = c / (1 + c\Lambda)$) on rank-1 product states.
2. **Endpoint hierarchy (`:quadrature` vs. `:hw` vs. `:modal` and `Radau IIA`, `src/spectral.jl:419-544`):** under `maxdim` truncation, `:quadrature` multiplies error in $|c_0\rangle$ by $h\Delta E$; Hairer–Wanner (`:hw`, Chapter A2 Eq. (11)) eliminates the post-solve $\hat H$ application at full order $2p$ while keeping $|R_p(\infty)|=1$; `:modal` adds $O(1/z)$ $L$-damping at order $p-1$ (combined adaptively in `:hw_auto`); and opt-in `collocation = :radau_iia` makes `:modal` exact at order $2p-1$ with stronger $L$-damping.
3. **Hybrid two-site expansion plus one-site polishing (`nsweeps_1site`, `src/spectral.jl:573-615`):** running a small number of two-site sweeps establishes the optimal bond-rank profile organically, after which fixed-rank one-site Galerkin sweeps (`nsite = 1`, QR gauge shift without $O(\chi^3 d^3)$ two-site SVDs) polish the tensor coefficients at reduced contraction cost.
4. **Solver choice (`:coupled` vs. `:schur`, `src/spectral.jl:815-895`):** `:schur` back-substitution re-introduces explicit $-c T_{12}\hat H_s|y_2\rangle$ cancellation inside block right-hand sides (Chapter A2, §2.1).

To isolate how `maxdim` saturation separates `:quadrature`, `:hw`, `:modal`, Radau IIA, and hybrid `2+2` polishing, we run small-$N$ stage sweeps (`N = 4, 6`, $p=4$, stiff panel $h=4.0$, starting from a $\tau=0.5$ Néel state against exact dense $e^{-h(\hat H-E_0)}|\psi\rangle$, `checks/10-dmrg-linsolve.jl` §8):

| setup | `solver / init / endpoint` | state error | direct stage residual | peak $\chi_{\mathrm{stage}}$ | $\chi_{\mathrm{state}}$ |
|---|---|---:|---:|---:|---:|
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / euler / quadrature` | `2.8347e-1` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / quadrature` | `2.8347e-1` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / hw` | **`3.4655e-2`** | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / modal` | `6.4147e-2` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `radau / auto / modal` | `3.7230e-2` | `1.4396e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / hw (2+2)` | `4.7254e-2` | `8.7124e-2` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `schur / auto / modal` | `5.8809e-2` | `6.1827e-2` | 6 | 6 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / quadrature` | `9.0139e-3` | `5.7520e-13` | 14 | 12 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / hw` | `9.0139e-3` | `5.7520e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / hw (2+2)` | `9.0139e-3` | `5.7188e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / modal` | `5.7399e-2` | `5.7520e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `radau / auto / modal` | **`5.9663e-3`** | `7.6057e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `schur / auto / modal` | `5.7399e-2` | `2.5326e-12` | 8 | 13 |

Three clean separations emerge. First, when `maxdim = 6` binds ($\chi_{\mathrm{stage}} = 6$), `:quadrature`, `:hw`, and `:modal` share the identical stage residual (`1.558e-1`), yet `:hw` drops error **$8.2\times$** below `:quadrature` (`3.47e-2` vs. `2.83e-1`) and $1.85\times$ below `:modal` (`6.41e-2`) by eliminating $h\Delta E$ post-solve amplification without forfeiting order $2p$. Second, once `maxdim = 64` removes saturation, `:hw` and hybrid `2+2` polishing (`nsweeps = 2, nsweeps_1site = 2`) match `:quadrature` to all five digits (`9.0139e-3`) while reducing final state bond dimension from $12$ to $8$ by avoiding `apply(H, c0)`. Third, stiffly accurate `radau / auto / modal` reaches `5.97e-3` at `maxdim = 64` (outperforming order-$2p$ GL on this single stiff $h=4$ panel through $L$-damping) and `3.72e-2` when saturated.

Same-node cluster trajectories at $L = 100$ (`maxdim = 200, cutoff = 1e-10`, `../imaginary_time_evo/docs/benchmarks_paper_L100.md` §2.1–§2.4) confirm this structure at scale. With pre-shifted $\hat H_s$ and `gmres_tol = 1e-6`, `GL (p=6, hw_auto)` (`3+0` sweeps, `krylovdim = 15`) keeps `peak χ_stage = 161` below `maxdim`, achieves the lowest peak error (**`6.93e-4`**, `6.7×` below pure `p=6 modal`'s `4.64e-3` and `3.4×` below `Trap n=16`'s `2.39e-3`), and finishes in `299.58 s` (`3.14×` faster than `Trap n=16`). In the dedicated Radau IIA comparison (§2.4), `Radau IIA (p=6, sw=3)` cuts pure-`:modal` peak error `3.7×` (`4.64e-3 -> 1.25e-3`) and beats `GL (p=4, hw_auto)` at $p=4$ (`4.12e-3` in `182.88 s` vs. `5.79e-3` in `197.74 s`), whereas `GL (p=6, hw_auto)` retains the lowest overall peak error (`6.93e-4` vs. `1.25e-3`) because even-$p$ `:hw` anchors directly to uncorrupted $|\psi_a\rangle$ on early high-decay panels while switching to `:modal` once $c\Lambda > 100$.

## 9. What the source project does

| setting | trapezoid (`src/trapezoid.jl:201-278`) | stage (`src/spectral.jl:700-725`) |
|---|---|---|
| `collocation` | `[1/1]` Padé | `:gauss_legendre` (default) or `:radau_iia` |
| `nsweeps` (+ `1site`) | `1` | `4` (+ `nsweeps_1site = 0`) |
| `maxdim` / `cutoff` | `200` / `1e-10` | `200` / `1e-10` |
| `krylovdim` / `maxiter` | `10` / `1` | `20` / `1` |
| local `tol` | `1e-12` (keyword) | `gmres_tol = 1e-12` (keyword; optional `tol_sweep1`) |
| `init_guess` / `endpoint` / `solver` | `:auto` / — / GMRES | `:auto` / `:quadrature` (`:hw`, `:modal`, `:auto`, `:hw_auto`) / `:coupled` |

In `src/spectral.jl:708`, `gmres_tol` is exposed as a keyword argument, though its default remains `1e-12` rather than `1e-6`–`1e-8` calibrated to (4).

## 10. Checks

```bash
julia --project=checks checks/10-dmrg-linsolve.jl > checks/output/10-dmrg-linsolve.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script reproduces the $N=12$ HPD trapezoid `(tol, cutoff)` map ($1.775165\times 10^{-3}$ at `cutoff = 1e-6` vs. $1.441440\times 10^{-4}$ at `cutoff = 1e-10`), measures silent `info.converged == 0` counts ($201/220$ at `krylovdim = 2`, $83/220$ at `krylovdim = 10`) alongside direct residual $2.258865\times 10^{-3}$ and `maxtruncerr` $1.600888\times 10^{-8}$, benchmarks CG ($1995$ matvecs) vs. GMRES ($2097$ matvecs) at $N=12$, tests $N=4, 6$ stage MPS sweeps ($2.834701\times 10^{-1}$ `:quadrature`, $3.465521\times 10^{-2}$ `:hw`, $6.414655\times 10^{-2}$ `:modal`, and $3.723003\times 10^{-2}$ Radau IIA at `maxdim = 6`; $9.013937\times 10^{-3}$ for `:quadrature`, `:hw`, and hybrid `2+2` polishing vs. $5.966313\times 10^{-3}$ for Radau IIA at `maxdim = 64`), and verifies the $N=6, p=6, h=4.0$ stage sweep propagation threshold (`8.057080e-2` for `1×2s`, `7.295658e-2` for premature-lock `1×2s + 2×1s`, and `2.827792e-3` with stage residual `6.735514e-9` for `2×2s + 1×1s`). Transcript: `checks/output/10-dmrg-linsolve.txt`.

## 11. Summary

- `ITensorMPS.linsolve` runs two-site sweeps (`ReducedLinearProblem` + `alternating_update`) with local KrylovKit GMRES by default, never inspects `info.converged`, and returns only the final `MPS`.
- On HPD trapezoid operators, exact canonical block updates minimise $\|x - x_*\|_A$, broken only by SVD retraction and inexact solves; on non-normal stage operators, no global variational functional exists.
- At $N=12$, one trapezoid sweep suffices and `cutoff`/`maxdim` dominate local `tol` across eight orders of magnitude (with the truncation-induced residual floor $\sim \kappa_2\sqrt{\texttt{cutoff}}$).
- Passing `ishermitian = true, isposdef = true` dispatches KrylovKit to `CG{Float64}`, matching GMRES accuracy while cutting matvecs by 5%–15% and memory to 4 vectors whenever the shift stays strictly inside the safe HPD window.
- Under `maxdim` saturation on stiff stage panels, `:quadrature` amplifies truncated $|c_0\rangle$ errors by $h\Delta E$, whereas `:hw` removes post-solve $\hat H$ amplification ($8.2\times$ lower error at $N=6, \texttt{maxdim}=6$), hybrid `2+2` 1-site polishing matches full 2-site accuracy when unsaturated, and `:hw_auto` / Radau IIA control late-panel UV feedback.

---

**Links:** [[docs/06-mps-geometry.md]] · [[docs/08-abelian-symmetry.md]] · [[docs/07-mpo-compression.md]] · [[docs/A1-time-stepping.md]] · [[docs/A2-stage-systems.md]] · [[docs/05-krylov.md]] · [[docs/03-conditioning.md]] · [[docs/09-eigensolvers.md]]
