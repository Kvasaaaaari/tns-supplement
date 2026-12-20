---
title: "The two-site DMRG linear solver: sweeps, local GMRES, truncation"
tags:
  - method/dmrg
  - method/linsolve
  - concept/gauss-seidel
  - concept/truncation
  - track/alg
source: "ITensorMPS 0.4.2; KrylovKit 0.10.4"
status: final
sr: passed
sr_basis: "6735e42@docs/10-dmrg-linsolve.md"
series: "TNs supplement"
track: "alg"
id: "alg-02"
aliases: ["alg-02"]
requires: ["nla-03", "nla-05", "tn-01", "tn-02", "sym-03", "alg-01"]
---

*Track Alg, alg-02 — Two-site alternating linear solver for MPS/MPO linear systems. Shifted Hermitian systems (classes L+ and L±) and non-normal auxiliary-leg Kronecker sums (class L~, nla-01, §5) are solved by two-site alternating sweeps (`ITensorMPS.linsolve`), running a small Krylov solve at each bond and retracting via truncated SVD. This chapter traces the call chain, separates HPD variational guarantees from non-normal Petrov–Galerkin sweeps, exposes silent `info.converged == 0` stagnation, benchmarks CG against GMRES on class L+, and sizes the local Krylov budget by class.*

> [!note] Where this chapter sits
> Same sweep as alg-01, different local problem: a linear system of class L+, L± or L~ (nla-01, §5). The variational picture survives only for L+ (§3). The chapter then shows where the library hides failures (§2), how many sweeps and Krylov vectors are needed (§4, §6), and why truncation, not `tol`, sets the accuracy (§5).

# The two-site DMRG linear solver

## 1. Which global problems does a sweep linear solver handle?

Running a global Krylov method directly on an MPO–MPS system multiplies the MPS bond dimension by $w$ on every operator application ($w^k \chi_b$ after $k$ steps, §7) and requires repeated global SVD compression. To keep bond dimensions bounded without forming a global matrix, each linear system is solved by local two-site sweeps:

$$
\hat A\,|x\rangle = |b\rangle,
\qquad
\text{class L+ / L}\pm\text{: }\hat A = \hat I + c(\hat H - s),\quad \text{e.g. } |b\rangle = \bigl[\hat I - c(\hat H - s)\bigr]|\psi\rangle,
\tag{1}
$$

with $c = \Delta\tau/2$, shift $s$, physical site dimension $d$, MPO bond dimension $w$, and MPS bond dimensions $\chi_b$ for $|b\rangle$ and $\chi_x$ for $|x\rangle$ (§7; tn-01). The example right-hand side is that of an implicit trapezoid step. For class L~, the operator is the auxiliary-leg Kronecker-sum MPO $\hat M = A\otimes\hat I + B\otimes\hat H_s$ of dimension $w = D_H + 1$ acting on the extended $(L+1)$-site MPS $|\Psi\rangle$ of tn-01, §5.1, typically with a rank-1 right-hand side $|b\rangle = \mathbf e_1\otimes|\psi\rangle$.

At bond $(i, i+1)$, the solver restricts updates to the two-site enriched subspace $V_{i,i+1} = \operatorname{range}(P_i)$ with $P_i = P_{i,i+1}^{(2)}$ (tn-01, §2–§3). Holding the outer tensors fixed reduces (1) to the local projected problem on $\theta \in \mathbb C^{\chi_{i-1} d^2 \chi_{i+1}}$ (tn-01, Eq. (6)):

$$
(P_i^*\hat A P_i)\,\theta = P_i^*|b\rangle,
\tag{2}
$$

followed by truncated SVD retraction (`replacebond!`) back onto the fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$. One forward–backward pass over $i = 1,\dots,N-1$ constitutes one sweep (`nsweeps`).

## 2. Where does the call chain lose information?

In `ITensorMPS 0.4.2`, `ITensorMPS.linsolve` wraps `KrylovKit.linsolve` inside `alternating_update`, decoupling outer SVD truncation from inner Krylov convergence diagnostics:

```
KrylovKit.linsolve(A::MPO, b::MPS, x0::MPS, a0, a1; nsweeps, maxdim, cutoff, updater_kwargs)
  └─ ReducedLinearProblem(A, b)              # ProjMPO(A) + ReducedConstantTerm(b)
       └─ alternating_update(reduced_problem, x0; updater = linsolve_updater, ...)
            └─ sweep_update → sub_sweep_update → region_update!(Val{2})
                 └─ linsolve_updater(reduced_operator, reduced_state; ...)
                      └─ KrylovKit.linsolve on local tensor θ (GMRES by default; CG if ishermitian & isposdef)
```

A hand-written reference solver that exposes environments, local residuals, and discarded weights is the simplest way to audit this chain. Four details of the `ITensorMPS` wrapper determine what fails silently:

1. **Unrestarted GMRES is the default local solver.** Because `ReducedLinearProblem` is passed without `ishermitian = true, isposdef = true`, `KrylovKit.linselector` dispatches to `GMRES` with `maxiter = 1` (callers typically choose `krylovdim` between 10 and 20). Since `maxiter` counts restart cycles (nla-05, Algorithm nla-05.2), each local solve runs at most `krylovdim` Arnoldi steps.
2. **Local `tol` is an absolute residual bound.** `tol` is forwarded directly to `KrylovKit.linsolve` (`tol = max(atol, rtol * norm(b))` when unset, or exact absolute `tol` when specified, `linsolve.jl:51-57`). When $\|b_{\mathrm{loc}}\|_2 = O(1)$, `tol = 1e-12` targets near-machine precision; when $\|b_{\mathrm{loc}}\|_2 \ll 1$, an absolute `tol` relaxes the relative accuracy accordingly.
3. **`info.converged` is discarded inside the sweep.** `linsolve_updater` runs `x, info = linsolve(...)` and returns `x, (; info)`, while `sweep_update.jl` never inspects `info.converged`. A local solve that exhausts `krylovdim` without reaching `tol` exits silently.
4. **The public API returns only the final `MPS`.** Neither `maxtruncerr` nor `info.converged` is surfaced unless the caller attaches a custom `observer!` or `updater` wrapper.

## 3. When is the sweep variational?

Whether the alternating sweep minimises a global objective depends on the operator class (nla-01, §5):

- **Class L+ ($\hat A = \hat I + c(\hat H - s)$, $s < E_0 + 1/c$).** Define the quadratic energy $J(x) = \tfrac{1}{2}\langle x|\hat A|x\rangle - \operatorname{Re}\langle b|x\rangle$, whose gradient is $\hat A|x\rangle - |b\rangle$. At the exact solution $|x_*\rangle = \hat A^{-1}|b\rangle$,
  $$
  \|x - x_*\|_A^2 = 2\bigl(J(x) - J(x_*)\bigr).
  \tag{3}
  $$
  With exact local solves, canonical isometric bases ($P_i^*P_i = I$), and no truncation, each bond update minimises $\|x - x_*\|_A$ over $V_{i,i+1}$, making $\|x - x_*\|_A$ monotone non-increasing. SVD retraction (`replacebond!`), inexact local solves, and GMRES restarts break global monotonicity, so iterates plateau at the truncation floor.
- **Class L~ (non-normal Kronecker sum $\hat M$).** Because $\hat M$ is neither Hermitian nor definite (nla-01, §5; nla-04, §6), no energy functional (3) exists. Each local GMRES solve performs a Petrov–Galerkin projection on $V_{i,i+1}$ with no global variational principle or monotonicity guarantee; convergence depends on the fixed point of the sweep map and is sensitive to truncation of the auxiliary bond (tn-01, §5.1).

## 4. How many sweeps are needed?

Because alternating bond updates couple neighbouring sites only through the moving environments, the required sweep count depends on the initial guess and operator conditioning. Measured on the 12-site spin-$1/2$ Heisenberg chain, $\Delta\tau = 10$ ($c=5$, $\kappa_2(\hat A) \approx 1 + c\Delta E \approx 42.5$), class-L+ operator $\hat A = \hat I + c(\hat H - E_0)$, `maxdim = 16`, starting from $|b\rangle$ (`checks/alg/02-dmrg-linsolve.jl` §4):

| sweeps | 1 | 2 | 3 | 5 | 8 | 12 | 20 |
|---|---|---|---|---|---|---|---|
| relative error vs. reference | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` | `1.44e-4` |

The sweep reaches its truncated fixed point in one pass, with further sweeps unchanged to all reported digits (`1.44e-4`). Starting from $|b\rangle$ when the right-hand side is a smooth near-eigenstate ($c\Delta E \approx 41.5$), one forward–backward pass settles the two-site approximation, so one sweep suffices for such steps.

### 4.1 Sweep-1 environment lag and initial-guess contamination

Why can `nsweeps = 1` fail badly even when every local GMRES solve reaches `1e-12`? At bond $(j, j+1)$, the projected equation $A_{\mathrm{loc}}\Theta = b_{\mathrm{loc}}$ is exact only relative to the *current* left and right environment bases $X_L^{[1..j-1]}(x)$ and $X_R^{[j+2..L]}(x)$:

- **Sweep-1 lag and `init_guess` contamination:** throughout the first forward pass ($j = 1 \to L-1$), all right environments $R^{[j+2]}, R_b^{[j+2]}$ belong to the initial guess $x_0$. When $x_0$ is uncontaminated (for example the previous state on a stiff step), tangent-space rotation per step stays bounded, so `nsweeps = 1–2` reaches the truncation floor. When an explicit-predictor initial guess multiplies $\hat H_s|\psi\rangle$ by a step factor $c$ in the stiff regime ($c|E_0| \gg 1$), it injects an $O(c\Lambda)$ ultraviolet entanglement cloud across the entire chain that one sweep cannot clear.

## 5. What decides the accuracy: the measured $(\text{tol},\text{cutoff})$ map

Because each bond update combines a local Krylov solve (`tol`) with SVD retraction (`cutoff`, `maxdim`), the tightest active truncation knob caps global accuracy regardless of `tol`. Measured on the same 12-site class-L+ system (`maxdim = 16`, ten sweeps, reference at `maxdim = 64, cutoff = 1e-14, tol = 1e-14`, `checks/alg/02-dmrg-linsolve.jl` §§3, 5):

| `tol` \ `cutoff` | 1e-6 ($\sqrt{\cdot}=10^{-3}$) | 1e-10 ($\sqrt{\cdot}=10^{-5}$) |
|---|---|---|
| 1e-4 | 1.77e-3 | 1.44e-4 |
| 1e-6 | 1.78e-3 | 1.44e-4 |
| 1e-8 | 1.78e-3 | 1.44e-4 |
| 1e-12 | 1.78e-3 | 1.44e-4 |

Sweeping `tol` across eight orders of magnitude shifts the state error only in the seventh digit (`1.4395e-4` to `1.4414e-4`). An Oseledets truncation error of order $\sqrt{\texttt{cutoff}}$ in $\tilde x$ (tn-01 Eq. (9)) induces an irreducible linear residual floor $\|b - \hat A\tilde x\|_2 / \|b\|_2 \lesssim \kappa_2(\hat A)\sqrt{\texttt{cutoff}}$ (measured directly as $2.26\times 10^{-3}$ in §6.1). Setting `gmres_tol` far below that residual floor spends matvecs refining digits erased immediately at `replacebond!`, yielding the practical calibration

$$
\texttt{gmres\_tol} \sim \kappa_2(\hat A)\,\sqrt{\texttt{cutoff}} \quad\text{(with a }10^{-2}\text{ safety margin)}.
\tag{4}
$$

At `cutoff = 1e-10` ($\sqrt{\texttt{cutoff}} = 10^{-5}$) and $\kappa_2 \approx 40$, the default `tol = 1e-12` sits roughly six orders tighter than needed.

Moreover, `cutoff` sets the error scale only while `maxdim` remains unsaturated: at `cutoff = 1e-6` the error is $1.78\times 10^{-3} \approx 1.8\sqrt{\texttt{cutoff}}$, whereas at `cutoff = 1e-10` it stalls at $1.44\times 10^{-4}$ because `maxdim = 16` binds first. Varying `maxdim` at `cutoff = 0` confirms this cap:

| `maxdim` | 4 | 8 | 16 | 32 |
|---|---|---|---|---|
| error | 7.65e-2 | 4.03e-3 | 1.44e-4 | 9.81e-7 |

Doubling $\chi$ gains one to two digits here because Schmidt values decay rapidly on $N=12$, where the exact full-Hilbert midpoint rank is $2^{N/2} = 64$, so $\chi = 32$ already covers half the exact basis (see tn-01, §6 for asymptotic $N$-scaling of this gapless $c=1$ chain).

## 6. How large must the local Krylov budget be?

### 6.1 What happens when the budget is too small?

> [!question] Predict before reading on
> On $N=12$, $\Delta\tau=10$, $\chi=16$ with `maxiter = 1`, raising `krylovdim` from 1 to 30 cuts the unconverged local solves from 108 of 220 to none. How much does the global relative residual $\|b-\hat Ax\|_2/\|b\|_2$ improve?
>
> > [!success]- Answer
> > It does not improve: it stays near $2.2\times10^{-3}$ at every `krylovdim`. With $\chi=16$ the error is set by the bond dimension, not by the local solver, while `maxtruncerr = 1.6e-8` hides that error entirely. On the small $N=6$ Néel case, where $\chi=8$ is exact, the Krylov budget does control the residual: it falls from $1.4\times10^{-4}$ to $10^{-12}$.

With `maxiter = 1` and small `krylovdim`, local solves routinely exhaust their Krylov budget without converging, while `ITensorMPS.linsolve` prints no warning and `maxtruncerr` reports only discarded singular-value weights. To expose this hidden failure without quadratic cancellation (nla-03, §5), we compute global residuals directly as $\|b - \hat A x\|_2 / \|b\|_2$ via exact MPO application (`apply(..., alg="naive", truncate=false)`) and orthogonalised `directsum` subtraction, while wrapping `ITensorMPS.linsolve_updater` to log `info.converged`, `info.numops`, and `maxtruncerr` (`checks/alg/02-dmrg-linsolve.jl` §6):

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

Two failure modes appear in these logs. First, at `krylovdim = 1` and `2`, `20/20` ($N=6$ Néel) and `201/220` ($N=12$) local solves miss `tol = 1e-12`, and even at a typical `krylovdim = 10`, 83 of 220 solves fail to converge with zero diagnostic output. Second, `maxtruncerr` severely under-reports true error: on $N=12$, `maxtruncerr = 1.60e-8` masks a state error of $1.44\times 10^{-4}$ and direct residual of $2.26\times 10^{-3}$; on $N=6$ Néel at `krylovdim = 1`, `maxtruncerr = 0.00` while unconverged local solves leave both state error and residual at $1.3\times 10^{-4}$.

### 6.2 Is CG worth enabling on class L+?

When the shift stays inside the HPD window $s < E_0 + 1/c$ (nla-01, Eq. (35)), $\hat A = \hat I + c(\hat H - s)$ is Hermitian positive definite, and mixed-canonical projection preserves HPD structure on every bond (tn-01, Eq. (8)). Passing `ishermitian = true, isposdef = true` in `updater_kwargs` makes `KrylovKit.linselector` dispatch to `CG{Float64}` with budget `krylovdim * maxiter`, storing 4 local vectors instead of GMRES's $k$ Arnoldi vectors and $O(k^2)$ orthogonalisation. Measured side by side (`checks/alg/02-dmrg-linsolve.jl` §7):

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

CG matches GMRES in accuracy across every tested regime while cutting local matvecs by 5%–15% and removing $O(k^2)$ orthogonalisation memory. Enabling `ishermitian = true, isposdef = true` on class L+ is therefore safe and cheaper whenever $s < E_0 + 1/c$ is enforced (nla-01, Eq. (35)).

### 6.3 How does the budget scale with the local spectrum?

Sizing the inner local Krylov budget `krylovdim` ($m_K$, `maxiter = 1`) follows different spectral laws on the two linear-system classes:

- **Class L+ (`A_loc` HPD):** by subspace interlacing in canonical gauge (tn-01, Eq. (8)), $\kappa_{\mathrm{loc}}^{+} \le 1 + \frac{\Delta\tau}{2}\Lambda_{\mathrm{loc}}$, where $\Lambda_{\mathrm{loc}} = \lambda_{\max,\mathrm{eff}} - \lambda_{\min,\mathrm{eff}} \le \Lambda$ is the excitation width visible inside the *local* environment subspace $X_L \otimes \mathbb C^{d^2} \otimes X_R$. Applying the Chebyshev SPD residual bound (nla-05, §4) to target local residual reduction $\eta_{\mathrm{loc}}$ gives

$$
m_K^{+} \;\gtrsim\; \frac{1}{2}\sqrt{\kappa_{\mathrm{loc}}^{+}}\,\ln\!\left(\frac{2}{\eta_{\mathrm{loc}}}\right).
\tag{5}
$$

  At small steps ($\frac{\Delta\tau}{2}\Lambda_{\mathrm{loc}} \lesssim 3$, $\kappa_{\mathrm{loc}} \lesssim 4$), $m_K \approx 7\text{–}10$ reaches $\eta_{\mathrm{loc}} \sim 10^{-6}\text{–}10^{-8}$ in one cycle; at large late-time steps ($\Delta\tau \gg 1$), once $|\psi\rangle$ sits near $|E_0\rangle$ and `init_guess` is uncontaminated, $b_{\mathrm{loc}}$ is supported mainly on low eigenvalues where $A_{\mathrm{loc}} \approx 1$, so `krylovdim = 10` remains effective.
- **Class L~ (`A_loc = A ⊗ I_loc + B ⊗ H_{s,eff}`, e.g. the Gauss–Legendre pair `A = I_p`, `B = (h/2) S̃`):** under the non-normal GMRES bound (nla-05, §8),

$$
\frac{\|r_k\|_2}{\|r_0\|_2} \;\le\; \kappa_2(X_{\mathrm{loc}}) \cdot \min_{\substack{q_k \in \mathcal P_k \\ q_k(0) = 1}} \max_{z \in \sigma(A_{\mathrm{loc}}^{\mathrm{spec}})} |q_k(z)|,
\tag{6}
$$

  two penalties act simultaneously: (i) the eigenvalues $1 + \frac{h}{2}\lambda_k^{\mathrm{RK}}\lambda_{\mathrm{eff}}$ fan out into a 2D complex wedge in the right half-plane, destroying real-interval $\sqrt{\kappa}$ Chebyshev scaling and pushing worst-case convergence closer to $O(\kappa)$; and (ii) eigenvector ill-conditioning $\kappa_2(X_{\mathrm{loc}})$ delays the initial decay. A class-L~ solve therefore needs a larger local budget than a class-L+ solve at the same spectral scale $h\Lambda_{\mathrm{loc}}$, growing with the number of stages $p$.

## 7. How large is the solution's bond dimension?

Approximating $\hat A^{-1}|b\rangle$ in $\mathcal K_k(\hat A, b)$ with Chebyshev step estimate $k \approx \tfrac{1}{2}\sqrt{\kappa_2}\ln(1/\varepsilon)$ (nla-05), where each MPO application increases rank by at most $w$, gives the worst-case rank envelope

$$
\chi_x \lesssim w^k \chi_b, \qquad k \approx \tfrac{1}{2}\sqrt{\kappa_2}\ln\frac{1}{\varepsilon}.
\tag{7}
$$

In practice, when $|b\rangle$ is a smooth low-energy state the solution's high-energy components are suppressed, so actual rank growth stays far below (7): on $N=12$ (`checks/alg/02-dmrg-linsolve.jl` §§1–2), $\chi_b = 32$ grows only to $\chi_{x_{\mathrm{ref}}} = 40$ (a factor of $1.25$, well below `maxdim = 200`).

## 8. When is it safe to switch from two-site to one-site sweeps?

Two-site sweeps adapt the bond dimensions but pay an $O(\chi^3 d^3)$ SVD per bond; one-site sweeps (`nsite = 1`) keep the bond profile fixed and replace the SVD by a QR gauge shift. A hybrid schedule runs a few two-site sweeps until the bond-rank profile stops growing, then switches to fixed-rank one-site Galerkin sweeps that polish the tensor coefficients at lower contraction cost. The switch is safe only after the two-site phase has populated every bond to its converged rank: one-site updates stay in the tangent space of the fixed-rank manifold (tn-01, §2) and cannot add Schmidt directions, so a premature switch freezes an under-expanded profile, after which further sweeps no longer reduce the error. The check is the same headroom test used for truncation: the bond dimensions must be unchanged between the last two two-site sweeps and must stay below `maxdim`.

## 9. Checks

```bash
julia --project=checks checks/alg/02-dmrg-linsolve.jl > checks/output/alg/02-dmrg-linsolve.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script reproduces the $N=12$ class-L+ `(tol, cutoff)` map ($1.775165\times 10^{-3}$ at `cutoff = 1e-6` vs. $1.441440\times 10^{-4}$ at `cutoff = 1e-10`), measures silent `info.converged == 0` counts ($201/220$ at `krylovdim = 2`, $83/220$ at `krylovdim = 10`) alongside direct residual $2.258865\times 10^{-3}$ and `maxtruncerr` $1.600888\times 10^{-8}$, benchmarks CG ($1995$ matvecs) vs. GMRES ($2097$ matvecs) at $N=12$, tests $N=4, 6$ Gauss–Legendre class-L~ stage sweeps (reported with the case module) ($2.834701\times 10^{-1}$ `:quadrature`, $3.465521\times 10^{-2}$ `:hw`, $6.414655\times 10^{-2}$ `:modal`, and $3.723003\times 10^{-2}$ Radau IIA at `maxdim = 6`; $9.013937\times 10^{-3}$ for `:quadrature`, `:hw`, and hybrid `2+2` polishing vs. $5.966313\times 10^{-3}$ for Radau IIA at `maxdim = 64`), and verifies the $N=6, p=6, h=4.0$ stage sweep propagation threshold (`8.057080e-2` for `1×2s`, `7.295658e-2` for premature-lock `1×2s + 2×1s`, and `2.827792e-3` with stage residual `6.735514e-9` for `2×2s + 1×1s`). Transcript: `checks/output/alg/02-dmrg-linsolve.txt`.

## 10. Summary

- `ITensorMPS.linsolve` runs two-site sweeps (`ReducedLinearProblem` + `alternating_update`) with local KrylovKit GMRES by default, never inspects `info.converged`, and returns only the final `MPS`.
- On class L+, exact canonical block updates minimise $\|x - x_*\|_A$, broken only by SVD retraction and inexact solves; on class L~, no global variational functional exists.
- At $N=12$, one class-L+ sweep suffices and `cutoff`/`maxdim` dominate local `tol` across eight orders of magnitude (with the truncation-induced residual floor $\sim \kappa_2\sqrt{\texttt{cutoff}}$).
- Passing `ishermitian = true, isposdef = true` dispatches KrylovKit to `CG{Float64}`, matching GMRES accuracy while cutting matvecs by 5%–15% and memory to 4 vectors whenever the shift stays strictly inside the HPD window $s<E_0+1/c$.
- A hybrid schedule of two-site expansion followed by one-site polishing is safe only after the two-site phase has stopped changing the bond profile.

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §2: `src/solvers/linsolve.jl:3-59`, `src/solvers/reducedlinearproblem.jl:3-63`, `src/solvers/alternating_update.jl:23-44`
- §2: `KrylovKit 0.10.4`, `src/linsolve/linsolve.jl:123-151`
- §2: `ITensorMPS/src/solvers/linsolve.jl:3-13`
- §2: `sweep_update.jl:154-170`
- §6.2: `linsolve.jl:136-138`
- §6.2: `x, r, p, q`, `cg.jl:1-40`

---

**Links:** [[docs/tn/01-mps-geometry.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/tn/02-mpo-compression.md]] · [[docs/nla/05-krylov.md]] · [[docs/nla/03-conditioning.md]] · [[docs/alg/01-dmrg-eigensolvers.md]]
