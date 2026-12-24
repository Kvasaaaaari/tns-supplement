---
title: "Eigensolvers in the stack: DMRG as alternating Rayleigh–Ritz"
tags:
  - method/dmrg
  - method/lanczos
  - concept/variational-principle
  - concept/gap
  - track/alg
source: "ITensorMPS 0.4.2 src/dmrg.jl:166-172,236-250; KrylovKit 0.10.4 src/eigsolve/lanczos.jl"
status: final
sr: passed
sr_basis: "6735e42@docs/09-eigensolvers.md"
series: "TNs supplement"
track: "alg"
id: "alg-01"
aliases: ["alg-01"]
requires: ["nla-03", "nla-04", "nla-05", "tn-01"]
---

*Track Alg, alg-01 — The ground-state solver. `ITensorMPS.dmrg` applies alternating Rayleigh–Ritz projection on the two-site subspace $V_{i,i+1}$ (tn-01) using a three-vector Hermitian Lanczos eigensolver (`KrylovKit.eigsolve`) per bond. This chapter states the stationarity condition, explains why `eigsolve_krylovdim = 3` suffices, tracks global Lanczos convergence via the spectral gap ratio $\gamma$, contrasts the $\sqrt{\varepsilon}$-floored variance diagnostic against the direct residual $\|\hat H\psi - E\psi\|_2$, explains why Davidson is absent, and benchmarks $N=16, 20$ against a matrix-free $S^z=0$ Lanczos reference.*

> [!note] Where this chapter sits
> Track Alg runs the sweep solvers in increasing generality. The eigensolver comes first because it is the cleanest case: each bond update is a Rayleigh–Ritz step (nla-04, §4) on the two-site space of tn-01, §3, solved with Lanczos (nla-05, §1). alg-02 replaces the eigenproblem by a linear system, alg-03 by an exponential.

# Eigensolvers: DMRG as alternating Rayleigh–Ritz

## 1. What does a DMRG sweep solve at each bond?

Ground states of the Hermitian Hamiltonian $\hat H = \hat H^*$ serve three purposes in a tensor-network workflow: they fix spectral shifts for other solvers (with $s = E_0$ the shifted operator $\hat I + c(\hat H - s)$ is HPD for every $c > 0$, nla-03, §1.2), they normalise projected trajectories, and they provide reference energies for benchmarks. Because exact diagonalisation in $\mathbb C^{2^N}$ becomes infeasible beyond $N \approx 12$ (and matrix-free sector Lanczos beyond $N \approx 24$), practical calculations delegate ground-state extraction to alternating two-site Rayleigh–Ritz sweeps via `ITensorMPS.dmrg`:

```
dmrg(H, ψ0; nsweeps, maxdim, cutoff, eigsolve_tol = 1e-14,
     eigsolve_krylovdim = 3, eigsolve_maxiter = 1,
     eigsolve_which_eigenvalue = :SR, ishermitian = true, ...)
  └─ per bond (i, i+1): eigsolve(Pᵢ* H Pᵢ, θᵢ; ishermitian, tol, krylovdim, maxiter)
```

where `H` is an MPO of bond dimension $w$, $\psi_0$ is an MPS of bond dimension $\chi$, and $d=2$ is the local spin dimension. Structurally, this is Algorithm tn-01.1 (tn-01, §3.1) on the two-site enriched subspace $V_{i,i+1} = \operatorname{range}(P_i)$ followed by truncated SVD retraction (`replacebond!`), with Step 3 changed from the linear solve $(P_i^*\hat A P_i)\theta = P_i^*|b\rangle$ of alg-02 to minimising the Rayleigh quotient $R(\psi) = \langle\psi|\hat H|\psi\rangle / \langle\psi|\psi\rangle$.

By nla-04 (§4–§5), each local step in canonical gauge ($P_i^* P_i = I$) is a Rayleigh–Ritz projection: the local Ritz values interlace $\sigma(\hat H)$ (nla-04, Eq. (7)), and the Ritz vectors are the $R$-optimal approximations in $V_{i,i+1}$ (minimising the Rayleigh quotient over that block). Assuming stationarity is reached across all bonds without bond-truncation drift, a fixed point is a stationary point of $R(\psi)$ on the MPS manifold where the projected residual vanishes on every two-site block:

$$
\bigl\langle (\hat H - E\hat I)\psi\,\big|\,P_i\,\delta\theta\bigr\rangle = 0
\quad\Longleftrightarrow\quad
(P_i^*\hat H P_i)\,\theta_i = E\,\theta_i
\qquad (i = 1, \dots, N - 1),
\tag{1}
$$

with $E = R(\psi)$. Equation (1) is the eigenvalue analogue of the projected linear system in tn-01, Eq. (6), with the source term $P_i^*|b\rangle$ replaced by $E\,\theta_i$.

## 2. Does the local Krylov budget matter?

At first sight, the `ITensorMPS.dmrg` defaults look mismatched: `eigsolve_tol = 1e-14` asks for near-machine accuracy while `eigsolve_krylovdim = 3, eigsolve_maxiter = 1` caps each bond solve at three unrestarted Lanczos vectors. Measured on the 10-site open Heisenberg chain (`maxdim = 64`, `nsweeps = 8`, `cutoff = 1e-12`) against a dense `KrylovKit.eigsolve` reference at `tol = 1e-13` (`checks/alg/01-dmrg-eigensolvers.jl` §2):

| `eigsolve_krylovdim` | `eigsolve_maxiter` | energy | error $\lvert E - E_{\mathrm{exact}}\rvert$ |
|---:|---:|---:|---:|
| 3 | 1 | $-4.258035207$ | `5.63e-12` |
| 3 | 2 | $-4.258035207$ | `5.63e-12` |
| 6 | 1 | $-4.258035207$ | `5.62e-12` |
| 10 | 2 | $-4.258035207$ | `5.60e-12` |

Three Lanczos vectors in a single cycle match ten vectors in two cycles (twenty products) to eleven significant digits. As in alg-02, `eigsolve_tol` is a local absolute residual tolerance on the two-site block rather than a global energy tolerance, and three Lanczos vectors already push the local Rayleigh–Ritz residual below the sweep truncation floor while outer sweeps propagate corrections across bonds.

## 3. What does decide convergence: the spectral gap

Whereas two-site DMRG amortises Krylov work across sweeps, a single global Lanczos run (used as our exact reference solver at $N=16, 20$ in §6) converges strictly at the rate set by the spectral gap. Specialising Hermitian Lanczos (nla-05, Eq. (2)) and gap-ratio theory (nla-04, §4) to ground-state extraction gives the worst-case Kaniel–Paige–Saad bound after $k$ steps (polynomial degree $k - 1$) from starting vector $v$:

$$
\lambda_1^{(k)} - \lambda_1 \;\le\; 4(\lambda_{\max} - \lambda_1)\,\tan^2\!\theta(v, u_1)\left(\frac{\sqrt{\gamma} + 1}{\sqrt{\gamma} - 1}\right)^{-2(k-1)},
\qquad
\gamma = \frac{\lambda_{\max} - \lambda_1}{\lambda_2 - \lambda_1},
\tag{2}
$$

where $\gamma$ is the spectral gap ratio and $\theta(v, u_1)$ is the angle between $v$ and the ground eigenvector $u_1$. Measured with dense Lanczos (`KrylovKit.eigsolve` with `maxiter = 1`, fixed random start) on $N=8$ and $N=10$ (`checks/alg/01-dmrg-eigensolvers.jl` §4):

| $N$ | gap $\lambda_2 - \lambda_1$ | gap ratio $\gamma$ | $k=8$ | $k=12$ | $k=16$ | $k=24$ | $k=32$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.392692 | 13.051 | `0.39` | `2.5e-2` | `1.3e-5` | `8.7e-13` | `3.6e-15` |
| 10 | 0.327362 | 19.880 | `0.40` | `0.31` | `7.0e-3` | `2.5e-8` | `3.3e-14` |

The smaller finite-size gap at $N=10$ raises $\gamma$ from $13.05$ to $19.88$, shifting convergence below $10^{-13}$ from the $k=24$ sample to $k=32$. Because the spin-$1/2$ Heisenberg chain is gapless in the thermodynamic limit, $\lambda_2 - \lambda_1 \sim \pi^2 J / (2N)$ closes algebraically rather than exponentially, keeping matrix-free Lanczos extraction feasible at $N=16, 20$ (§6).

## 4. The variance diagnostic, and why it reports zero

The traditional a posteriori check for an approximate eigenpair $(E, |\psi\rangle)$ is the energy variance

$$
\sigma_H^2(\psi) = \langle\psi|\hat H^2|\psi\rangle - \langle\psi|\hat H|\psi\rangle^2 = \bigl\|(\hat H - E[\psi]\hat I)|\psi\rangle\bigr\|_2^2,
\tag{3}
$$

with $E[\psi] = \langle\psi|\hat H|\psi\rangle$ ($\|\psi\|_2 = 1$). In exact arithmetic $\sigma_H^2 \ge 0$ vanishes only on eigenstates. In IEEE 754 floating-point arithmetic, however, evaluating $\langle\hat H^2\rangle - \langle\hat H\rangle^2$ subtracts two numbers of size $\|\hat H\psi\|_2^2$, hitting the catastrophic cancellation floor (nla-03, §5):

$$
\sigma_{H,\mathrm{floor}}^2 \approx \varepsilon_{\mathrm{mach}}\,\|\hat H\psi\|_2^2,
\qquad
\sqrt{\sigma_{H,\mathrm{floor}}^2} \approx \sqrt{\varepsilon_{\mathrm{mach}}}\,\|\hat H\|_2 \approx 1.5\times 10^{-8}\|\hat H\|_2.
\tag{4}
$$

> [!question] Predict before reading on
> DMRG on the $N=8$ Heisenberg chain at `maxdim = 64, cutoff = 1e-14` matches the exact energy to $4\times10^{-15}$. What does $\langle\hat H^2\rangle-\langle\hat H\rangle^2$ return, and how large is the true residual $\|\hat H\psi-E\psi\|_2$?
>
> > [!success]- Answer
> > The variance returns `0.00`, while the direct residual is $3.21\times10^{-11}$. That residual is below the variance floor (4) of about $10^{-8}\|\hat H\|_2$, so the subtraction cannot see it. A zero variance therefore means only that the residual is below roughly $10^{-8}$, not that $\psi$ is an eigenstate.

The remedy is to evaluate the residual norm directly without squaring or subtracting scalars,

$$
r = \bigl\|\hat H|\psi\rangle - E|\psi\rangle\bigr\|_2,
\tag{5}
$$

computed by exact MPO apply (`apply(H, ψ; alg="naive", truncate=false)`), `directsum` subtraction, and orthogonalisation before taking the Frobenius norm (`checks/alg/01-dmrg-eigensolvers.jl` §3). Its roundoff floor is $O(\varepsilon_{\mathrm{mach}}\|\hat H\|_2)$, lower than (4) by $1/\sqrt{\varepsilon_{\mathrm{mach}}} \approx 6.7\times 10^7$:

| $N$ | `maxdim, cutoff` | $E$ | $\lvert E - E_{\mathrm{exact}}\rvert$ | variance $\sigma_H^2$ | $\sqrt{\sigma_H^2}$ | direct residual $\lVert\hat H\psi - E\psi\rVert_2$ |
|---:|---|---:|---:|---:|---:|---:|
| 8 | `8, 1e-6` | $-3.37492983$ | `2.77e-6` | `1.07e-5` | `3.27e-3` | `3.27e-3` |
| 8 | `32, 1e-10` | $-3.37493260$ | `6.22e-15` | `1.78e-15` | `4.21e-8` | `2.16e-8` |
| 8 | `64, 1e-14` | $-3.37493260$ | `4.44e-15` | **`0.00`** | **`0.00`** | **`3.21e-11`** |
| 10 | `8, 1e-6` | $-4.25802039$ | `1.48e-5` | `5.02e-5` | `7.09e-3` | `7.09e-3` |
| 10 | `32, 1e-10` | $-4.25803521$ | `4.78e-10` | `2.49e-9` | `4.99e-5` | `4.99e-5` |
| 10 | `64, 1e-14` | $-4.25803521$ | `7.99e-15` | `4.62e-14` | `2.15e-7` | **`4.75e-11`** |

At `N = 8, maxdim = 64, cutoff = 1e-14`, the variance cancels completely to `0.00` while the true direct residual is $3.21\times 10^{-11}$ (energy error $4.44\times 10^{-15}$); at `N = 10, maxdim = 64`, $\sqrt{\sigma_H^2} = 2.15\times 10^{-7}$ overstates the true direct residual $4.75\times 10^{-11}$ by more than $4500\times$.

## 5. Why is Davidson not needed at the bond level?

DMRG is often compared to Davidson's method on the MPS manifold because both solve projected eigenproblems sequentially. Neither `ITensorMPS 0.4.2` nor `KrylovKit 0.10.4` implements a Davidson solver: `ITensorMPS.dmrg` calls `KrylovKit.eigsolve` (`KrylovKit/src/eigsolve/lanczos.jl`, plain Hermitian Lanczos). Davidson replaces Lanczos's unpreconditioned Krylov subspace with diagonal preconditioning $(D_{\mathrm{loc}} - \theta I)^{-1} r$, which pays off for global sparse-matrix diagonalisation where matrix-vector products are expensive and dozens of vectors would otherwise be needed. Inside a two-site DMRG sweep, three unpreconditioned Lanczos vectors already converge below the sweep truncation floor (§2), so adding a preconditioner has nothing to accelerate.

## 6. Does the picture hold at $N = 16, 20$?

Beyond exact dense checks at $N \le 12$, scaling at $N=16$ and $N=20$ can be verified against a matrix-free Lanczos solver in the $S^z = 0$ symmetry sector ($\dim = \binom{N}{N/2} = 12\,870$ at $N=16$ and $184\,756$ at $N=20$). Using bit-packed `UInt32` basis states and `KrylovKit.eigsolve(..., 2, :SR; tol=1e-12)` (`checks/alg/01-dmrg-eigensolvers.jl` §5) yields both $E_0$ and the triplet-sector first excitation $E_1$, hence the exact spectral gap $\lambda_2 - \lambda_1$, the spectral width $\Delta E = (N - 1)/4 - E_0$ (using the exact ferromagnetic top eigenvalue $E_{\max} = (N-1)/4$), and the condition numbers of the shifted operator (nla-01, Eq. (34)):

$$
\kappa_2(\Delta\tau) = 1 + \frac{\Delta\tau}{2}\,\Delta E.
\tag{6}
$$

| $N$ | $\dim(S^z=0)$ | $E_{\mathrm{ref}}$ (Lanczos) | $E_{\mathrm{DMRG}}$ (`maxdim=64`) | $\lvert E_{\mathrm{DMRG}} - E_{\mathrm{ref}}\rvert$ | $E_{\mathrm{DMRG}}/N$ | gap $\lambda_2-\lambda_1$ | $\Delta E$ | $\kappa_2(\Delta\tau=1)$ | $\kappa_2(\Delta\tau=10)$ | final $\chi$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | $12\,870$ | $-6.91173715$ | $-6.91173715$ | `1.69e-11` | $-0.431984$ | `0.219277` | `10.6617` | `6.33` | `54.31` | 43 |
| 20 | $184\,756$ | $-8.68247333$ | $-8.68247333$ | `3.20e-11` | $-0.434124$ | `0.180095` | `13.4325` | `7.72` | `68.16` | 52 |

Although the spin-$1/2$ Heisenberg chain is a gapless $c=1$ critical system ($E/N \to -0.443147$, with logarithmic open-boundary entanglement growth $S_1(N) \sim \tfrac{1}{6}\ln N$; tn-01, §6), at $N=16$–$20$ the leading log term stays around $\tfrac{1}{6}\ln 20 \approx 0.50$. Consequently, bond dimensions $\chi = 43$ and $52$ suffice at `cutoff = 1e-12` to match exact $S^z=0$ Lanczos to $3.2\times 10^{-11}$.

At the same time, the spectral bandwidth $\Delta E$ grows linearly ($10.66 \to 13.43$), pushing $\kappa_2(\Delta\tau=10)$ from $54.31$ to $68.16$ and confirming the extensive conditioning law of nla-03, §1.2.

## 7. What `ITensorMPS.dmrg` does by default

| setting | value | note |
|---|---|---|
| `eigsolve_tol` | `1e-14` | local absolute residual tolerance (`dmrg.jl:168`) |
| `eigsolve_krylovdim` | `3` | three Lanczos vectors per two-site update |
| `eigsolve_maxiter` | `1` | single Lanczos cycle (no restart) |
| `eigsolve_which_eigenvalue` | `:SR` | smallest real eigenvalue |
| `ishermitian` | `true` | Hermitian Lanczos (`KrylovKit/src/eigsolve/lanczos.jl`) |
| `nsweeps` / `maxdim` / `cutoff` | caller-set | typically `8`–`12` sweeps, `64`–`200`, `1e-12` |

## 8. Checks

```bash
julia --project=checks checks/alg/01-dmrg-eigensolvers.jl > checks/output/alg/01-dmrg-eigensolvers.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script compares `dmrg` against dense Lanczos at $N=8,10,12$ (errors $4.440892\times 10^{-15}$, $5.630163\times 10^{-12}$, $4.052758\times 10^{-12}$), sweeps `eigsolve_krylovdim` and `eigsolve_maxiter`, contrasts variance $\sigma_H^2$ ($0.000000$ at $N=8, \texttt{maxdim}=64$; $4.618528\times 10^{-14}$ at $N=10$) against direct residual $\|\hat H\psi - E\psi\|_2$ ($3.209055\times 10^{-11}$ and $4.745056\times 10^{-11}$), tabulates gap-controlled Lanczos convergence ($\gamma = 13.051$ and $19.88$), and verifies $N=16, 20$ against matrix-free $S^z=0$ Lanczos ($1.689404\times 10^{-11}$ and $3.198686\times 10^{-11}$ energy error, $\kappa_2(\Delta\tau=10) = 54.31$ and $68.16$). Transcript: `checks/output/alg/01-dmrg-eigensolvers.txt`.

## 9. Summary

- `ITensorMPS.dmrg` solves the stationary Rayleigh-quotient condition $\langle(\hat H - E\hat I)\psi|P_i\delta\theta\rangle = 0$ via alternating two-site Rayleigh–Ritz steps and SVD retraction.
- The local three-vector Lanczos budget (`eigsolve_krylovdim = 3, maxiter = 1`) suffices because outer sweeps carry inter-bond convergence; global Lanczos convergence rate scales with the spectral gap ratio $\gamma$.
- Variance $\langle\hat H^2\rangle - \langle\hat H\rangle^2$ cancels at $\sqrt{\varepsilon_{\mathrm{mach}}}\|\hat H\|_2$ (printing exact zero at $N=8, \chi=64$); direct residual $\|\hat H\psi - E\psi\|_2$ stays reliable down to $O(\varepsilon_{\mathrm{mach}}\|\hat H\|_2)$.
- Davidson is absent from both `ITensorMPS` and `KrylovKit` and unnecessary at the bond level.
- At $N=16, 20$ in the $S^z=0$ sector, logarithmic $c=1$ entanglement growth keeps $\chi = 43$–$52$ small, matching matrix-free Lanczos to $\sim 3\times 10^{-11}$ while confirming linear $\Delta E$ and $\kappa_2(\Delta\tau)$ growth.

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §1: `ITensorMPS 0.4.2`, `src/dmrg.jl:160-255`
- §2: `src/dmrg.jl:168-172, 238-248`

---

**Links:** [[docs/alg/02-dmrg-linsolve.md]] · [[docs/tn/01-mps-geometry.md]] · [[docs/nla/04-hermitian.md]] · [[docs/nla/05-krylov.md]] · [[docs/alg/03-krylov-tdvp.md]]
