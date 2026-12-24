---
title: "Krylov exponentiation and TDVP: the exponential as the primitive"
tags:
  - method/exponentiate
  - method/tdvp
  - concept/projector-splitting
  - concept/truncation
  - track/alg
source: "ITensorMPS 0.4.2 src/solvers/tdvp.jl, sweep_update.jl:263-330, applyexp.jl; KrylovKit 0.10.4 src/matrixfun/exponentiate.jl"
status: final
sr: passed
sr_basis: "6735e42@docs/11-krylov-exponentiation.md"
series: "TNs supplement"
track: "alg"
id: "alg-03"
aliases: ["alg-03"]
requires: ["nla-05", "tn-01", "alg-01"]
---

*Track Alg, alg-03 — Class X: applying $e^{-\Delta\tau(\hat H - s)}$ via Krylov projection and projector-splitting sweeps rather than solving an implicit linear system. Building on tn-01's geometric separation of the one-site tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$ and the two-site enriched subspace $V_{i,i+1}$, this chapter states the Hermitian Lanczos quadrature bound, separates 1-site (QR) from 2-site (SVD) TDVP, explains both over-integration without `reverse_step` and forward-truncation amplification through $e^{+\Delta\tau H_{\mathrm{eff}}}$, and documents `normcutoff` in `applyexp`.*

> [!note] Where this chapter sits
> The third local problem, class X: apply $e^{-\Delta\tau(\hat H-s)}$ instead of solving a system. Krylov approximation of $f(A)b$ comes from nla-05, §3, and the one-site tangent space and two-site subspace from tn-01, §2. The new ingredient is the backward step of projector splitting, which can amplify truncation error (§3–§4).

# Krylov exponentiation and TDVP

## 1. How accurate is a Krylov exponential?

Implicit rational propagators turn every step into class-L+ or class-L~ sweep solves (alg-02), and high-order collocation additionally pays the auxiliary-leg cost of tn-01, §5.1. Krylov exponentiation avoids linear solves altogether by applying the matrix exponential directly to $|x(t)\rangle \in \mathbb C^{d^N}$ under the shifted Hermitian generator $\hat A = -(\hat H - s\hat I)$:

$$
|x(t + \Delta\tau)\rangle = e^{\Delta\tau\hat A}|x(t)\rangle = e^{-\Delta\tau(\hat H - s\hat I)}|x(t)\rangle.
\tag{1}
$$

On a vector $b$ (globally in dense checks, or locally on a one- or two-site block inside TDVP), Hermitian Lanczos (nla-05, Algorithm nla-05.1) constructs an orthonormal Krylov basis $V_k \in \mathbb C^{m\times k}$ and symmetric tridiagonal projection $T_k = V_k^*\hat H V_k \in \mathbb R^{k\times k}$ (equivalently $H_k = V_k^*\hat A V_k$), approximating (1) by

$$
e^{-\Delta\tau\hat H} b \;\approx\; V_k\,e^{-\Delta\tau T_k}\,V_k^* b \quad (\text{or } V_k\,e^{\Delta\tau H_k}\,V_k^* b),
\tag{2}
$$

which is the $f(z) = e^{-\Delta\tau z}$ specialisation of nla-05, §3: a polynomial approximation of degree $k-1$ selected implicitly by Gauss–Christoffel quadrature on $\sigma(\hat H)$. For a Hermitian operator with spectrum in $[\lambda_{\min}, \lambda_{\max}]$ and spectral width $\Delta E = \lambda_{\max} - \lambda_{\min}$, shifting $\hat H_0 = \hat H - \lambda_{\min}\hat I$ ($\sigma(\hat H_0) \subset [0, \Delta E]$) pulls out the exact shift-covariance factor $e^{-\Delta\tau\lambda_{\min}}$. Applying nla-05 Eq. (7) to the degree-$(k-1)$ truncated Chebyshev–Bessel expansion of $e^{-\Delta\tau z}$ on $[0, \Delta E]$ gives superlinear convergence once $k \ge \frac{1}{2}\Delta\tau\Delta E$ (matching Hochbruck & Lubich 1997, Theorem 2, which also supplies the square-root regime $10\,e^{-\Delta\tau\lambda_{\min}} e^{-k^2/(5\rho\tau)}$ for $\sqrt{4\rho\tau} \le k \le 2\rho\tau$, $\rho = \Delta E/4$):

$$
\frac{\bigl\|e^{-\Delta\tau\hat H} b - V_k\,e^{-\Delta\tau T_k}\,V_k^* b\bigr\|_2}{\|b\|_2}
\;\le\;
2\,e^{-\Delta\tau\lambda_{\min}}\,e^{-(\Delta\tau\Delta E)/4}\left(\frac{e\,\Delta\tau\Delta E}{4k}\right)^k
\qquad \text{for } k \ge \frac{1}{2}\,\Delta\tau\Delta E.
\tag{3}
$$

Three small-scale tests confirm (2)–(3) (`checks/alg/03-krylov-tdvp.jl` §§5–6):

- **Two-level model ($2\times 2$, $\tau = 1.0$, $H_2 = [\begin{smallmatrix} 0 & 0.5 \\ 0.5 & 1 \end{smallmatrix}]$):** at $k=1$, `KrylovKit.exponentiate` returns `info.converged = 0` with relative error `1.6301e-1`; at $k=2$, the Krylov subspace spans $\mathbb C^2$ and the error drops to `0.0000e0` (`converged = 1`).
- **4-site Heisenberg chain ($16\times 16$, $\Delta E = 2.366$, $\lambda_{\min} = -1.616$, $\tau = 0.5$, $\frac{1}{2}\tau\Delta E = 0.59$):** measured errors $\|e^{-\tau\hat H}b - w_k\|_2 / \|b\|_2$ decay faster than the shift-covariant bound (3) across every $k$:

| $k$ | 2 | 3 | 5 | 8 |
|---|---:|---:|---:|---:|
| measured $\lVert e^{-\tau\hat H}b - w_k\rVert_2/\lVert b\rVert_2$ | `2.43e-2` | `1.57e-3` | `5.45e-7` | `1.81e-15` |
| shift-covariant bound (3) | `5.39e-1` | `6.42e-2` | `3.59e-4` | `3.47e-8` |

- **6-site dense Heisenberg ($64\times 64$, $\Delta\tau = 0.125$):**

| `krylovdim` | 5 | 10 | 20 | 30 | 40 |
|---|---|---|---|---|---|
| `info.converged` | 0 | 1 | 1 | 1 | 1 |
| relative error | `3.52e-8` | `1.10e-15` | `1.10e-15` | `1.10e-15` | `1.10e-15` |

Five vectors fail to converge (`info.converged = 0`), yet `exponentiate` still returns silently; ten vectors reach machine precision. Just as in `linsolve` (alg-02), `ITensorMPS.tdvp` discards `info`.

## 2. How do one-site and two-site TDVP differ?

Applying $e^{-\Delta\tau\hat H}$ directly to an MPO/MPS is infeasible at large $N$ because the exponential of a local Hamiltonian is dense in bond dimension. The time-dependent variational principle (TDVP; Haegeman et al. 2016) projects the imaginary-time ODE onto the 1-site tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$ of tn-01 Eq. (4):

$$
\frac{d}{d\tau}|\psi\rangle = -\hat P_T \hat H_s |\psi\rangle = \hat P_T \hat A |\psi\rangle, \qquad \hat P_T = \sum_{i=1}^N P_i^{(1)} - \sum_{i=1}^{N-1} P_i^{(0)},
\tag{4}
$$

where $\hat H_s = \hat H - s\hat I = -\hat A$. Lie–Trotter / Strang splitting across the $2N-1$ non-commuting terms of (4) yields a sweep of local Krylov exponentials. 1-site TDVP (`nsite = 1`) and 2-site TDVP (`nsite = 2`) operate on different geometric spaces (tn-01, §2) and use different factorisations and backward steps:

- **One-site TDVP (`nsite = 1`):** integrates strictly on the fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$ using `QR` factorisation (zero SVD truncation, fixed $\chi$), pairing a 1-site forward step $e^{-\Delta\tau H_{\mathrm{eff}}^{(1)}(i)}$ with a 0-site backward bond step $e^{+\Delta\tau H_{\mathrm{eff}}^{(0)}(i)}$.
- **Two-site TDVP (`nsite = 2`):** steps into the enriched two-site subspace $V_{i,i+1}$, pairs a 2-site forward step $e^{-\Delta\tau H_{\mathrm{eff}}^{(2)}(i,i+1)}$ with a truncated SVD retraction back onto $\mathcal M_{\boldsymbol\chi}$ (adapting $\chi$ up to `maxdim` at `cutoff`), and at interior bonds runs a 1-site backward site step $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}(i+1)}$.

Here $H_{\mathrm{eff}}^{(k)} = (P^{(k)})^* \hat H_s P^{(k)}$ (so $A_{\mathrm{eff}}^{(k)} = -H_{\mathrm{eff}}^{(k)}$). Whenever the shift satisfies $s \le E_0$ (making $H_{\mathrm{eff}}^{(k)} \succeq 0$), the forward step $e^{-\Delta\tau H_{\mathrm{eff}}}$ is a contraction (decay), whereas the backward step (`time_step = -time_step = +Δτ` in `sweep_update.jl:263-330`) is $e^{+\Delta\tau H_{\mathrm{eff}}}$, an amplifying map (for unshifted $s = 0$ with $E_0 < 0$, low-energy modes grow under the forward step as well).

**Algorithm alg-03.1 (half-sweep step at site/bond $i$ in imaginary time, $\Delta\tau > 0$).**

*One-site TDVP (`nsite = 1`, `QR`, fixed $\boldsymbol\chi$):*
1. Evolve the 1-site tensor $A_i$ forward in imaginary time: $A_i \leftarrow \exp\!\bigl(-\Delta\tau H_{\mathrm{eff}}^{(1)}(i)\bigr) A_i$.
2. Factorise by QR (no truncation): $A_i = Q_i C_i$, setting site $i$ to left-isometric $Q_i$.
3. If $i < N$ and `reverse_step = true`, evolve the 0-site bond matrix $C_i$ backwards: $C_i \leftarrow \exp\!\bigl(+\Delta\tau H_{\mathrm{eff}}^{(0)}(i)\bigr) C_i$, and absorb $C_i$ into $A_{i+1}$.

*Two-site TDVP (`nsite = 2`, `SVD` retraction, adaptive $\boldsymbol\chi$):*
1. Evolve the 2-site tensor $\theta_{i,i+1} = A_i A_{i+1}$ forward: $\theta_{i,i+1} \leftarrow \exp\!\bigl(-\Delta\tau H_{\mathrm{eff}}^{(2)}(i,i+1)\bigr)\theta_{i,i+1}$.
2. Split and truncate by SVD (`replacebond!` at `maxdim`, `cutoff`): $\theta_{i,i+1} \approx U_i (S V_{i+1}^*)$, setting $A_i = U_i$ and $A_{i+1} = S V_{i+1}^*$.
3. If $i < N - 1$ and `reverse_step = true`, evolve the 1-site tensor $A_{i+1}$ backwards: $A_{i+1} \leftarrow \exp\!\bigl(+\Delta\tau H_{\mathrm{eff}}^{(1)}(i+1)\bigr) A_{i+1}$.

A symmetric forward–backward sweep with half-steps $\Delta\tau/2$ yields second-order Strang splitting $O(\Delta\tau^2)$ (or exact evolution whenever $\mathcal M_{\boldsymbol\chi}$ contains the trajectory).

## 3. What does the backward step do in imaginary time?

In imaginary time, the backward step $e^{+\Delta\tau H_{\mathrm{eff}}}$ behaves like inverse diffusion, which can make disabling `reverse_step` look attractive. Testing on the 6-site Heisenberg chain at $\chi = 8$ (exact full Hilbert space, isolating splitting and reverse-step effects with zero spatial projection error; `checks/alg/03-krylov-tdvp.jl` §1) shows why `reverse_step = true` is mandatory:

| $\tau$ | two-site (`nsite=2`) | one-site (`nsite=1, reverse_step=true`) | one-site (`nsite=1, reverse_step=false`) |
|---|---|---|---|
| 2.0 | `2.09e-14` | `8.22e-15` | `1.15e10` |
| 1.0 | `3.84e-15` | `5.03e-15` | `4.40e4` |
| 0.8 | `4.22e-15` | `3.67e-15` | `3.36e3` |
| 0.4 | `3.53e-15` | `2.76e-15` | `1.77e1` |
| 0.2 | `2.23e-15` | `2.34e-15` | `1.57e0` |
| 0.1 | `2.93e-15` | `4.03e-15` | `4.06e-1` |
| 0.05 | `2.85e-15` | `2.64e-15` | `1.54e-1` |

This produces a tight constraint on imaginary-time TDVP:

1. **Disabling `reverse_step` over-integrates by $(N-1)\Delta\tau$ (total $\approx N\Delta\tau$ per sweep).** Omitting the $-(N-1)$ backward bond/site subtractions in $\hat P_T$ (4) integrates roughly $N\Delta\tau$ of forward time per sweep instead of $\Delta\tau$ (an excess of $(N-1)\Delta\tau$). Because unshifted $\hat H$ has $E_0 = -2.494 < 0$ at $N=6$, the missing backward factors leave an uncancelled norm growth $e^{+(N-1)\Delta\tau|E_0|} \approx e^{5\cdot 2\cdot 2.494} \approx 6.8\times 10^{10}$ at $\tau = 2.0$, matching the measured `1.15e10` blowup.
2. **Enabling `reverse_step` amplifies forward SVD truncation errors in 2-site TDVP.** Under active truncation (`cutoff > 0` or saturated `maxdim`), `replacebond!` commits a residual $\delta\psi_{\mathrm{trunc}}$ *between* the forward step $e^{-\Delta\tau H_{\mathrm{eff}}^{(2)}}$ and the backward step $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}$ (Algorithm alg-03.1). Because $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}$ amplifies high-energy eigenmodes exponentially,
   $$
   \bigl\|e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}\,\delta\psi_{\mathrm{trunc}}\bigr\|_2 \;\le\; e^{+\Delta\tau\lambda_{\max}}\,\|\delta\psi_{\mathrm{trunc}}\|_2.
   \tag{5}
   $$
   Once $\Delta\tau\lambda_{\max} \gtrsim \tfrac{1}{2}|\ln\texttt{cutoff}|$, the amplified product $e^{+\Delta\tau\lambda_{\max}}\sqrt{\texttt{cutoff}}$ reaches $O(1)$ and destabilises 2-site imaginary-time TDVP (§4).

## 4. How much can the backward step amplify truncation error?

We isolate rank saturation first on the $N=6$ chain evolved to $\tau = 2.0$ at $\Delta\tau = 0.125$ ($16$ steps; `checks/alg/03-krylov-tdvp.jl` §3):

| $\chi$ (`maxdim`, `cutoff=0`) | 2 | 4 | 8 |
|---|---|---|---|
| relative error at $\tau = 2$ | `9.36e-1` | `3.14e-1` | `7.54e-15` |

At $\chi = 8$ (exact space), step-size refinement $\Delta\tau \in \{0.5, 0.25, 0.125, 0.0625\}$ holds error at $10^{-14}$ (`checks/alg/03-krylov-tdvp.jl` §2). To expose reverse-step amplification under finite rank and active `cutoff`, we start from a $\tau = 0.25$ evolved Néel state of initial bond dimension $\chi = 4$ (`checks/alg/03-krylov-tdvp.jl` §7):

| $N$ | $\Delta\tau$ | 1-site QR (`χ=4` fixed) | 2-site (`cutoff=0`) | 2-site (`cutoff=1e-10`) | 2-site (`cutoff=1e-6`) |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.1 | `1.30e-15` | `1.42e-15` | `1.74e-15` | `1.40e-3` ($\chi=3$) |
| 4 | 0.5 | `2.39e-15` | `1.42e-15` | `2.20e-15` | `2.20e-15` ($\chi=4$) |
| 6 | 0.1 | `1.14e-5` | `1.08e-14` | `1.14e-5` | `2.06e-3` ($\chi=3$) |
| 6 | 0.5 | `4.95e-4` | `4.60e-15` | `2.86e-6` | `4.81e-4` ($\chi=4$) |
| 6 | 1.0 | `3.47e-3` | `1.05e-14` | `6.87e-15` | **`9.31e-4`** ($\chi=5$) |

At $N=6$, 1-site QR cannot expand $\chi$ beyond $4$, so its projection error grows smoothly (`1.14e-5 -> 3.47e-3`). Meanwhile, under active truncation (`cutoff = 1e-6`) in 2-site TDVP, the single-step errors are non-monotone across $(\Delta\tau, \chi)$ (`2.06e-3` at $\chi=3$, `4.81e-4` at $\chi=4$, rising to `9.31e-4` at $\Delta\tau = 1.0$ even though $\chi$ grows to $5$), whereas at `cutoff = 1e-10` they drop to `6.87e-15` once $\chi$ is unconstrained—illustrating how finite-`cutoff` residuals interact with the backward step (5) rather than decaying monotonically with $\chi$.

## 5. Which backend, and which `normcutoff`?

`ITensorMPS.tdvp` supports two local exponential backends:

- **`"exponentiate"` (default):** `KrylovKit.exponentiate` runs Lanczos for Hermitian operators and Arnoldi for non-Hermitian ones, achieving error `7.54e-15` on $N=6, \Delta\tau=0.125$ (`checks/alg/03-krylov-tdvp.jl` §4).
- **`"applyexp"`:** `ITensorMPS.applyexp` (`src/solvers/applyexp.jl:27-129`, defaults `maxiter = 30, tol = 1.0e-12, normcutoff = 1.0e-7`) gives error `7.98e-12` on the same test. Unlike `KrylovKit.exponentiate`, `applyexp` prints a stdout warning if `iter == maxiter` without convergence and returns `ApplyExpInfo(nmatvec, converged)`. Its `normcutoff = 1e-7` parameter is the Lanczos happy-breakdown threshold on the orthogonalised direction norm $\beta_j = \|w_j\|_2$: whenever $|\beta_j| < \texttt{normcutoff}$, `applyexp` terminates early on the invariant subspace (`checks/alg/03-krylov-tdvp.jl` §6 verifies `numops = 1, converged = 1` on a 4-site ground eigenstate).

For version provenance, standalone `ITensorTDVP` releases targeted `ITensors 0.6.23`, whereas this review runs the merged `ITensorMPS.tdvp` in `ITensorMPS 0.4.2` / `ITensors 0.9.32`.

## 6. How does the TDVP error decompose?

Combining the local Krylov error (3), projector-splitting error, and SVD truncation (tn-01, Eq. (9)) gives the per-step TDVP error decomposition:

$$
\varepsilon_{\mathrm{step}} \;\le\; C_1\,\Delta\tau^3\;\text{(splitting)} + C_2\,\varepsilon_{\mathrm{Krylov}}(\Delta\tau, k)\;\text{(local exp)} + \sqrt{N-1}\,e^{+\Delta\tau\lambda_{\max}}\sqrt{\texttt{cutoff}}\;\text{(amplified SVD)},
\tag{6}
$$

with global error at fixed $\tau$ accumulating as

$$
\varepsilon_{\mathrm{global}}(\tau) = O(\Delta\tau^2) + O\!\left(\frac{\tau}{\Delta\tau}\,e^{+\Delta\tau\lambda_{\max}}\sqrt{\texttt{cutoff}}\right) + \text{Krylov}.
\tag{7}
$$

Relative to implicit rational propagators (nla-05, §3.1), TDVP needs no linear solves and avoids the auxiliary-leg overhead of high-order collocation (tn-01, §5.1). However, in addition to the polynomial Krylov cost—$k = O(\sqrt{\Delta\tau\Delta E})$ in the square-root onset regime before superlinear decay at $k \ge \frac{1}{2}\Delta\tau\Delta E$ (Eq. (3); nla-05, §3.1)—and the backward-step truncation amplifier $e^{+\Delta\tau\lambda_{\max}}$ (5), two-site TDVP suffers a distinct tangent-space projector-splitting stiffness: even when $|\psi(\tau)\rangle$ has already relaxed into a smooth low-energy state, splitting $\hat H$ across non-commuting curved-manifold projectors breaks down abruptly once $\Delta\tau\,\Lambda \gg 1$, where $\Lambda$ is the spectral width of $\hat H_s$. TDVP therefore excels at moderate steps ($\Delta\tau\,\Lambda \lesssim O(10)$), while stiff steps favour $A$-stable (or $L$-stable) rational propagators whose stability does not depend on $\Delta\tau\,\Lambda$.

## 7. What `ITensorMPS.tdvp` does by default

| setting | `ITensorMPS.tdvp` (`src/solvers/tdvp.jl:55-100`) |
|---|---|
| `nsite` / `reverse_step` | `2` / `true` |
| `updater_backend` | `"exponentiate"` |
| `time_step` | `-Δτ` (imaginary time) |
| `maxdim` / `cutoff` | caller-set |

## 8. Checks

```bash
julia --project=checks checks/alg/03-krylov-tdvp.jl > checks/output/alg/03-krylov-tdvp.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script reproduces the $N=6, \chi=8$ one-step table (`2.089270e-14` two-site, `8.221946e-15` one-site `reverse_step=true`, `1.150618e10` `reverse_step=false` at $\tau=2.0$), global $\tau=2.0$ step-size sweep, $\chi \in \{2,4,8\}$ truncation table, `"exponentiate"` (`7.542666e-15`) vs. `"applyexp"` (`7.978759e-12`), $64\times 64$ Krylov sweep, two-level and $N=4$ Hochbruck–Lubich checks (`2.019471e-2` vs. `2.404218e-1` at $k=2$), `applyexp` `normcutoff = 1e-7` happy breakdown (`numops = 1`), and $N=4, 6$ 1-site QR (`3.473819e-3` at $\Delta\tau=1.0$) vs. 2-site SVD amplification (`4.812432e-4` $\to$ `9.311302e-4` at `cutoff = 1e-6`). Transcript: `checks/output/alg/03-krylov-tdvp.txt`.

## 9. Summary

- TDVP integrates $\frac{d}{d\tau}|\psi\rangle = -\hat P_T \hat H_s |\psi\rangle$ via local Lanczos exponentials governed by the Hochbruck–Lubich superlinear bound (3).
- 1-site TDVP (`nsite=1`) uses QR on $\mathcal M_{\boldsymbol\chi}$ (fixed $\chi$, zero SVD truncation) with a 0-site backward bond evolution; 2-site TDVP (`nsite=2`) uses SVD retraction from $V_{i,i+1}$ (adaptive $\chi$) with a 1-site backward site evolution.
- Disabling `reverse_step` in imaginary time omits the $(N-1)$ backward bond/site subtractions, over-integrating by $(N-1)\Delta\tau$ (total $\approx N\Delta\tau$) and blowing up as $e^{+(N-1)\Delta\tau|E_0|}$ (`1.15e10` at $\tau=2, N=6$).
- Enabling `reverse_step` applies $e^{+\Delta\tau H_{\mathrm{eff}}}$, which exponentially amplifies any forward SVD truncation residual by up to $e^{+\Delta\tau\lambda_{\max}}$.
- `applyexp`'s `normcutoff = 1e-7` is the Lanczos invariant-subspace breakdown threshold (`ApplyExpInfo`).

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §2: `ITensorMPS 0.4.2`, `src/solvers/tdvp.jl:55-100`, `src/solvers/sweep_update.jl:263-330`
- §5: `tdvp.jl:55-100`
- §5: `KrylovKit 0.10.4`, `src/matrixfun/exponentiate.jl`
- §5: `applyexp.jl:116-117`
- §5: `applyexp.jl:34, 71-77`

---

**Links:** [[docs/tn/01-mps-geometry.md]] · [[docs/alg/01-dmrg-eigensolvers.md]] · [[docs/nla/05-krylov.md]] · [[docs/sym/04-nonabelian-sweep-stack.md]] · [[docs/synthesis/01-error-budgets-and-failures.md]]
