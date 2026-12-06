---
title: "MPS/MPO geometry: gauge, subspaces, and entanglement"
tags:
  - method/mps
  - method/mpo
  - concept/gauge
  - concept/galerkin
  - concept/entanglement
  - review/part-iii
source: "imaginary_time_evo: src/trapezoid.jl, src/spectral.jl; ITensorMPS 0.4.2; ITensors 0.9.32; Schollwöck 2011; Oseledets 2011; Holtz–Rohwedder–Schneider 2013; Haegeman et al. 2016"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "III"
chapters: "8"
---

*Part III, Chapter 8 — Shared geometric hub for Chapters 9–11. A global matrix of size $d^N\times d^N$ is never formed; instead, both operator classes of Table 2.4 (Chapter 6's HPD trapezoid operator and Chapter 7's non-normal Gauss–Legendre stage operator) are projected onto local two-site or one-site subspaces along an MPS chain. This chapter separates the fixed-rank manifold, the exact one-site tangent space, and the two-site enriched subspace, derives the exact local projected problem and environment contraction cost, establishes the Calabrese–Cardy $c=1$ physical entanglement scaling of the gapless Heisenberg chain, and analyses stage-space rank inflation and zero-charge symmetry pruning.*

# 8. MPS/MPO geometry: gauge, subspaces, and entanglement

## 1. MPS/MPO representation and baseline costs

A chain of $N$ sites with local physical dimension $d$ ($d=2$ for spin-$1/2$) spans a Hilbert space $\mathbb C^{d^N}$ whose direct representation scales exponentially in $N$. A matrix product state (MPS) parameterises a vector $|\psi\rangle \in \mathbb C^{d^N}$ as a contraction of $N$ order-three (boundary order-two) site tensors $A_k^{s_k}\in\mathbb C^{\chi_{k-1}\times \chi_k}$ with $\chi_0=\chi_N=1$ and bond dimensions $\chi_k\le\chi$:

$$
|\psi\rangle=\sum_{s_1\dots s_N} A_1^{s_1} A_2^{s_2}\cdots A_N^{s_N}\,|s_1\dots s_N\rangle,
\tag{1}
$$

storing $O(N d\chi^2)$ parameters instead of $d^N$. Across bond $k$ (separating sites $1\dots k$ from $k+1\dots N$), $\chi_k$ equals the Schmidt rank of $|\psi\rangle$. Unlike a gapped system whose entanglement entropy saturates to an area law ($\chi=O(1)$), the spin-$1/2$ antiferromagnetic Heisenberg chain studied in this review is **gapless** ($c=1$ Luttinger liquid, §6), so its ground-state entanglement grows logarithmically with $N$ and $\chi_{\mathrm{gs}}$ grows polynomially in $N$.

Linear operators $\hat H : \mathbb C^{d^N}\to\mathbb C^{d^N}$ of both Table 2.4 operator classes (Chapter 6–7) are stored as matrix product operators (MPOs),

$$
\hat H=\sum_{\alpha_1\dots\alpha_{N-1}} W_1^{\alpha_1}\otimes W_2^{\alpha_1,\alpha_2}\otimes\cdots\otimes W_N^{\alpha_{N-1}},
\tag{2}
$$

with local MPO tensors $W_k\in\mathbb C^{w_{k-1}\times d\times d\times w_k}$ and MPO bond dimension $w = \max_k w_k$ ($w_0=w_N=1$). For the nearest-neighbour spin-$1/2$ Heisenberg chain, $w=5$ independent of $N$; for the shifted trapezoid operator $\hat A = (1-c s)\hat I + c\hat H$ (with $c=\Delta\tau/2$, shift $s$, Chapter 6 Eq. (1)), $w=5$ as well, while for the coupled stage MPO $\hat M$ of Chapter 7 Eq. (10), $w = D_H + 1 = 6$ on the physical bonds. Applying an MPO of bond dimension $w$ to an MPS of bond dimension $\chi$ produces an unrounded MPS of bond dimension $w\chi$ in $O(N w\chi^2 d^2)$ flops, and compressing it back to $\chi$ by sequential SVD truncation (`apply(..., alg="densitymatrix")`) costs $O(N w^3\chi^3 d)$ flops.

## 2. Gauge freedom and the three geometric spaces

The representation (1) is redundant: for any invertible $\chi_k\times\chi_k$ gauge matrix $X_k$ on bond $k$,

$$
A_k^{s_k} \mapsto A_k^{s_k} X_k, \qquad A_{k+1}^{s_{k+1}} \mapsto X_k^{-1} A_{k+1}^{s_{k+1}}
\tag{3}
$$

leaves $|\psi\rangle$ invariant. Choosing an orthogonality centre at site $c$ puts every tensor $k < c$ in left-isometric form $\sum_{s_k} (A_k^{s_k})^* A_k^{s_k} = I_{\chi_k}$ and every tensor $k > c$ in right-isometric form $\sum_{s_k} A_k^{s_k} (A_k^{s_k})^* = I_{\chi_{k-1}}$. In `ITensorMPS 0.4.2`, `orthogonalize!` (`src/abstractmps.jl:1609-1659`) restores this mixed-canonical gauge using QR or SVD factorisations (`ITensors 0.9.32`, `src/tensor_operations/matrix_decomposition.jl:572-589,761-877`). On the 8-site Heisenberg test at $\chi=4$ centred at site 4 (`checks/08-mps-geometry.jl` §2), the measured gauge deviations are $\max_{k<4}\|L_k^*L_k - I\|_F = 1.63\times 10^{-15}$ and $\max_{k>4}\|R_k R_k^* - I\|_F = 1.28\times 10^{-15}$.

Canonical gauge matters for three distinct reasons:
1. **What the matrix means.** Only when the left and right environments are orthonormal is the local block operator $P^*\hat A P$ a true Rayleigh–Ritz or Galerkin projection with $P^*P = I$. In an arbitrary gauge, $P^*P \ne I$ and the projected problem is a generalised pencil $(P^*\hat A P, P^*P)$ whose raw matrix $P^*\hat A P$ can be far worse conditioned than $\hat A$ (§4).
2. **SVD optimality.** Truncating the orthogonality centre tensor in mixed-canonical gauge is an Eckart–Young projection of the global state across that single bond (Chapter 2, §4); in a non-canonical gauge it is not.
3. **Numerical stability.** Gauge transforms with large $\kappa_2(X_k)$ amplify roundoff in the site tensors even though the global state is unchanged.

To describe the solvers in Chapters 9–11 without conflating them, three geometric spaces around $|\psi\rangle$ must be strictly separated (Holtz, Rohwedder & Schneider 2013; Haegeman et al. 2016):

1. **The fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$.** The smooth manifold of all MPS with prescribed bond-dimension tuple $\boldsymbol\chi = (\chi_1,\dots,\chi_{N-1})$ (up to global scale/gauge equivalence). Every 1-site update stays inside $\mathcal M_{\boldsymbol\chi}$ without changing $\boldsymbol\chi$.
2. **The exact 1-site tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$.** The linear subspace of first-order variations of (1) with respect to single-site tensors while holding all bonds fixed. Its orthogonal projector onto $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$ decomposes via the mixed-canonical gauge into the projector-splitting sum
   $$
   \hat P_T = \sum_{i=1}^{N} P_i^{(1)} - \sum_{i=1}^{N-1} P_i^{(0)},
   \tag{4}
   $$
   where $P_i^{(1)}$ projects onto variations of the single-site tensor at site $i$ ($\dim = \chi_{i-1} d \chi_i$) and $P_i^{(0)}$ projects onto the gauge-redundant zero-site bond space at bond $i$ ($\dim = \chi_i^2$). This tangent space governs 1-site alternating least squares and 1-site TDVP (Chapter 11).
3. **The two-site enriched subspace $V_{i,i+1} = \operatorname{range}(P_{i,i+1}^{(2)})$.** Holding sites $1\dots i-1$ and $i+2\dots N$ fixed and varying the joint two-site tensor $\theta \in \mathbb C^{\chi_{i-1}\times d\times d\times \chi_{i+1}}$ spans a linear space of dimension $\chi_{i-1} d^2 \chi_{i+1} > \dim T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$. Because $V_{i,i+1}$ reaches outside $\mathcal M_{\boldsymbol\chi}$ (adding directions of bond rank up to $\min(\chi_{i-1}d, d\chi_{i+1})$), solving on $V_{i,i+1}$ must be followed by a truncated SVD **retraction** back onto $\mathcal M_{\boldsymbol\chi}$. This two-site subspace plus SVD retraction drives `linsolve` (Chapter 9), `dmrg` (Chapter 10), and 2-site TDVP (Chapter 11).

## 3. The projected local problem (`ProjMPO` and `ProjMPS`)

At bond $(i, i+1)$ in mixed-canonical gauge with orthogonality centre on sites $(i, i+1)$, the two-site trial state is linear in $\theta \in \mathbb C^{\chi_{i-1} d^2 \chi_{i+1}}$:

$$
|\psi(\theta)\rangle = P\,\theta = \sum_{a_{i-1}, s_i, s_{i+1}, a_{i+1}} \theta^{a_{i-1} a_{i+1}}_{s_i s_{i+1}}\, |\Phi^{a_{i-1}}_{1..i-1}\rangle \otimes |s_i s_{i+1}\rangle \otimes |\Phi^{a_{i+1}}_{i+2..N}\rangle,
\tag{5}
$$

where $P = P_{i,i+1}^{(2)} \in \mathbb C^{d^N \times (\chi_{i-1} d^2 \chi_{i+1})}$ has orthonormal columns ($P^* P = I$) whenever sites $1..i-1$ are left-isometric and sites $i+2..N$ are right-isometric.

For the global linear system $\hat A |x\rangle = |b\rangle$ of Chapters 6–7 — written in `ReducedLinearProblem` (`ITensorMPS 0.4.2`, `src/solvers/reducedlinearproblem.jl:3-63`) as $\hat A = a_0 \hat I + a_1 \hat H$ — Galerkin projection onto $V_{i,i+1} = \operatorname{range}(P)$ requires the residual $\hat A P \theta_{\mathrm{new}} - |b\rangle$ to be orthogonal to $\operatorname{range}(P)$, yielding

$$
A_{\mathrm{loc}}\,\theta_{\mathrm{new}} = b_{\mathrm{loc}}, \qquad A_{\mathrm{loc}} = P^*\hat A P = a_0 I + a_1 P^*\hat H P, \qquad b_{\mathrm{loc}} = P^*|b\rangle.
\tag{6}
$$

Notice what appears on the right-hand side: $b_{\mathrm{loc}} = P^*|b\rangle$ is the projection of the **constant target MPS** $|b\rangle$, never $P^*\hat H|\psi\rangle$ (which would merely return $A_{\mathrm{loc}}\theta_{\mathrm{old}}$ when $a_0=0, a_1=1$). Moreover, neither $P$ nor the dense $(\chi_{i-1} d^2 \chi_{i+1})\times(\chi_{i-1} d^2 \chi_{i+1})$ matrix $A_{\mathrm{loc}}$ is ever assembled. Instead, `ProjMPO` (`ITensorMPS 0.4.2`, `src/abstractprojmpo/projmpo.jl:20-34`, `abstractprojmpo.jl:26-87`) caches the left environment $L_i$ (contracting sites $1\dots i-1$ of $\langle x|\hat H|x\rangle$) and right environment $R_{i+1}$ (sites $i+2\dots N$), and applies $H_{\mathrm{eff}}\theta = (P^*\hat H P)\theta$ matrix-free on each Krylov matvec by contracting $(L_i, W_i, W_{i+1}, R_{i+1})$ with $\theta$:

$$
(H_{\mathrm{eff}}\theta)^{a_{i-1} a_{i+1}}_{s_i s_{i+1}} = \sum_{a'_{i-1} a'_{i+1}}\sum_{s'_i s'_{i+1}}\sum_{\alpha_{i-1}\alpha_i\alpha_{i+1}} L^{a_{i-1}\alpha_{i-1} a'_{i-1}}_i\, W^{\alpha_{i-1}\alpha_i}_{s_i s'_i}\, W^{\alpha_i\alpha_{i+1}}_{s_{i+1} s'_{i+1}}\, R^{a_{i+1}\alpha_{i+1} a'_{i+1}}_{i+1}\, \theta^{a'_{i-1} a'_{i+1}}_{s'_i s'_{i+1}}.
\tag{7}
$$

Contracted sequentially from left to right (or right to left), each local Krylov matvec and each two-site environment update ($L_i \to L_{i+1}$ or $R_{i+1}\to R_i$) costs

$$
O(\chi^3 d^2 w + \chi^2 d^3 w^2)\ \text{per matvec}, \qquad O(\chi^3 d w + \chi^2 d^2 w^2)\ \text{per environment shift}.
$$

Meanwhile, the projected right-hand side $b_{\mathrm{loc}} = P^*|b\rangle$ is assembled once per bond by `ReducedConstantTerm` / `ProjMPS` (`reducedconstantterm.jl`, `projmps.jl:1-53,85-100`) by contracting the site tensors $b_i, b_{i+1}$ of $|b\rangle$ with the cached left and right MPS overlap environments of $\langle x|b\rangle$ in $O(\chi^3 d)$ flops — with **no MPO application involved**.

### 3.1 The sweep, and where its error enters

Chapters 9–11 share the same five-step two-site sweep loop (`ITensorMPS 0.4.2`, `src/solvers/sweep_update.jl:61-175,330-390`), differing only in Step 3.

**Algorithm 8.1 (one sweep, two-site update).**

1. Move the orthogonality centre to bond $(i, i+1)$ (`orthogonalize!`), keeping tensors $1..i-1$ left-isometric and $i+2..N$ right-isometric.
2. Shift the cached environments $L_i, R_{i+1}$ in `ProjMPO` (and overlap environments in `ProjMPS` for `linsolve`) to bond $(i, i+1)$.
3. Solve the local problem (6) on the two-site tensor $\theta$: a linear solve (Chapter 9), a Rayleigh–Ritz eigensolve (Chapter 10), or a local exponential (Chapter 11).
4. Split $\theta_{\mathrm{new}}$ by SVD (`replacebond!`), truncating at `maxdim` and discarded-weight `cutoff` (retraction back to $\mathcal M_{\boldsymbol\chi}$).
5. Record the discarded weight (`maxtruncerr`), advance the centre, and repeat across all $N-1$ bonds; `nsweeps` repeats the full forward–backward pass.

Four error sources enter along this loop:

| # | step | source | scale | measured |
|---|---|---|---|---|
| 1 | 2 | environment update / cache | $\varepsilon\|\hat H\|$ roundoff (stale cache is a logic error) | §7 |
| 2 | 3 | local Krylov solve stopped at `tol` after `krylovdim` | absolute `tol` | Ch. 9 §5: buried below `cutoff` |
| 3 | 4 | SVD bond retraction (`cutoff`, `maxdim`) | amplitude $\sqrt{\texttt{cutoff}}$, or $\chi$ tail | Ch. 2 §7; Ch. 9 §5 |
| 4 | 1 | gauge drift over sweeps | grows with non-isometry $\|L^*L-I\|, \|RR^*-I\|$ | §2 ($\sim 10^{-15}$ per centre move) |

## 4. Conditioning of the projected problem

Let $\hat A$ be Hermitian with eigenvalues $\lambda_1 \le \cdots \le \lambda_M$ (Table 2.4 row 1, e.g. the HPD trapezoid operator $\hat A = \hat I + c(\hat H - E_0)$), and let $Q\in\mathbb C^{M\times n}$ be an orthonormal basis for the local subspace ($Q^*Q = I_n$). By Cauchy–Poincaré subspace interlacing (Chapter 4, Eq. (6)–(8)), the Ritz values $\theta_j$ of $A_{\mathrm{loc}} = Q^*\hat A Q$ lie inside $[\lambda_1, \lambda_M]$, so

$$
\lambda_1 \le \theta_1 \le \cdots \le \theta_n \le \lambda_M, \qquad \kappa_2(Q^*\hat A Q) \le \kappa_2(\hat A).
\tag{8}
$$

For an HPD global operator in canonical gauge, the local projected problem can never have a larger condition number than the global one.

That guarantee hinges strictly on canonical orthonormality ($P^*P = I$). Out of canonical gauge, the raw projection $P^*\hat A P$ corresponds to the generalised matrix pencil $(P^*\hat A P, P^*P)$, and $\kappa_2(P^*\hat A P)$ is inflated by $\kappa_2(P^*P) = \kappa_2(P)^2$. Measured on the 8-site Heisenberg chain with $\hat A = \hat I + (\hat H - E_0)$ ($\kappa_2(\hat A) = 6.125$) and ground-state MPS approximations at $\chi=2, 4$ (`checks/08-mps-geometry.jl` §§2–3):

| $\chi$ | bond | dim | $\kappa_{\mathrm{orth}}$ | $\kappa_{\mathrm{raw}}$ | $\kappa_{\mathrm{orth}}/\kappa_2(\hat A)$ |
|-------:|-----:|----:|-------------------------:|------------------------:|------------------------------------------:|
| 2 | 1 | 8 | 2.70 | 2.70 | 0.441 |
| 2 | 3 | 16 | 3.55 | 49.5 | 0.580 |
| 2 | 7 | 8 | 2.70 | 35.0 | 0.441 |
| 4 | 1 | 16 | 3.13 | 3.13 | 0.511 |
| 4 | 3 | 64 | 4.55 | 55.3 | 0.744 |
| 4 | 4 | 64 | 4.77 | 522.5 | 0.780 |
| 4 | 7 | 16 | 3.13 | 39.3 | 0.511 |

Two conclusions follow. First, the isometric projection is always better conditioned than $\hat A$, rising from $0.44\kappa_2(\hat A)$ to $0.78\kappa_2(\hat A)$ as $\chi$ captures more of the extreme spectrum. Second, the un-orthogonalised raw matrix can be **$85.3\times$ worse conditioned** ($522.5$ vs. $6.125$ at bond 4, $\chi=4$) — a pure gauge artefact.

By contrast, for the **non-normal stage operator** of Table 2.4 row 2 (Chapter 7), the interlacing bound (8) has **no analogue**: non-normal Galerkin projections $Q^*\hat M Q$ need not preserve spectral radius, field-of-values positivity, or $\kappa_2$ monotonicity, and can exhibit local pseudospectral inflation when $\chi$ is truncated.

## 5. Sweep truncation mechanics and stage-space topology

In `ITensorMPS`, `replacebond!` (`src/solvers/sweep_update.jl:330-390`) splits $\theta_{\mathrm{new}}$ by `svd` (LAPACK `gesdd` by default, fallback `gesvd` at `NDTensors/src/linearalgebra/linearalgebra.jl:91-100`), retains at most `maxdim` singular values, and drops the tail whose squared weight sum satisfies $\sum_{j>\chi}\sigma_j^2 \le \texttt{cutoff}\sum_j \sigma_j^2$. As derived in Chapter 2 Eq. (7) and §7, sequential sweep truncation over $N-1$ bonds obeys Oseledets' quasi-optimality bound rather than single-bond Eckart–Young:

$$
\|\psi_{\mathrm{new}} - \psi_{\mathrm{exact}}\|_2 \;\lesssim\; \|\theta_{\mathrm{new}} - \theta_{\mathrm{exact}}\|_2 + \sqrt{N-1}\,\sqrt{\texttt{cutoff}}\,\|\psi_{\mathrm{new}}\|_2,
\tag{9}
$$

where `maxtruncerr` returned by `sweep_update` reports only the largest discarded squared-weight ratio across bonds — a local proxy, not the global state error (which is why reported `maxtruncerr` and recomputed state error must never be conflated).

Equally important is **where truncation enters relative to operator application** in the two production steppers:
- **Trapezoid path (`src/trapezoid.jl:54-144`):** `trapezoid_rhs` first applies $(\hat I - c\hat H_s)|\psi\rangle$ via `apply(..., alg="densitymatrix", maxdim, cutoff)` and compresses the sum (`add_cutoff` tightened inversely with $(1+c s)^2\|\psi\|^2$ when `shift != 0`). This introduces **pre-solve** RHS truncation error *before* `linsolve` runs, followed by **post-solve** sweep truncation inside `linsolve`.
- **Stage path (`src/spectral.jl:330-340, 581-583`):** The RHS $\mathbf e_1\otimes|\psi_a\rangle$ is exact (bond dimension $\chi_a$, no MPO apply). Truncation occurs during the stage sweep (`linsolve`) and then **post-solve** at endpoint reconstruction: `:quadrature` computes $|\psi_b\rangle = |\psi_a\rangle - h(\hat H - s)|c_0\rangle$ (amplifying any `maxdim`-truncated $|c_0\rangle$ error by $O(h\Delta E)$ before compressing the sum), whereas `:modal` evaluates $\sum_{\mu=0}^{p-1}|c_\mu\rangle$ directly without multiplying by $\hat H$ or $h$ (Chapter 7, §4.1).

### 5.1 Stage-site star topology, $r_{\mathrm{mode}}$ rank, and `QN()` symmetry pruning

In `spectral_step` (`src/spectral.jl:182-262, 560-578`), the $p$ Legendre modes are represented not as $p$ separate MPSs, but as a single extended $(L+1)$-site MPS with the $p$-dimensional stage index prepended at position 0 (`[Stage, Site 1, ..., Site L]`):

$$
|\Psi\rangle = \sum_{\mu=0}^{p-1} |\mu\rangle \otimes |c_\mu\rangle, \qquad \chi_{\mathrm{stage}}(\tau) \le r_{\mathrm{mode}}(\tau)\,\chi_{\mathrm{state}}(\tau), \qquad \Delta S_{\mathrm{stage}} \le \ln r_{\mathrm{mode}}(\tau),
\tag{10}
$$

where $r_{\mathrm{mode}}(\tau) \le p$ is the effective number of linearly independent Legendre mode states $\{|c_\mu\rangle\}$ active on the panel. Because the stage tensor couples identically to *every* physical site through the Kronecker-sum MPO $\hat M = \tilde A\otimes \hat I + \frac{h}{2}\tilde S\otimes(\hat H - s)$ (`combined_mpo`, `src/spectral.jl:182-262`), the physical interaction across bond $j$ must pass through the stage-to-site chain in a **star-like** coupling pattern, carrying up to $r_{\mathrm{mode}}$ correlated mode branches across every physical bond. Substituting $\chi_{\mathrm{stage}} \le r_{\mathrm{mode}}\chi_{\mathrm{state}}$ and MPO bond dimension $w = D_H + 1$ into §3's two-site cost yields the full per-panel stage-sweep time complexity:

$$
\text{Cost}_{\mathrm{panel}} = O\!\Bigl(N_{\mathrm{sw}}\, m_K\, (D_H + 1)\,(r_{\mathrm{mode}}\,\chi_{\mathrm{state}})^3\,\bigl(p^2 d^2 + (L - 1)d^4\bigr)\Bigr),
\tag{11}
$$

where $N_{\mathrm{sw}}$ is the sweep count, $m_K$ is the local GMRES Krylov dimension, and the $r_{\mathrm{mode}}^3$ factor explains why reducing $r_{\mathrm{mode}}$ dominates stage-solver efficiency.

Three structural mechanisms govern this extended chain (`checks/08-mps-geometry.jl` §5):

1. **`(Stage, Site 1)` cutoff misalignment.** The stage bond `(Stage, Site 1)` sits at one end of the chain and has rank $\le p$, whereas physical bonds inside the bulk carry physical entanglement rank $\chi_{\mathrm{stage}}$. Applying one uniform relative `cutoff` across both the stage bond and physical bonds is unweighted toward the first Legendre coefficient $|c_0\rangle$ — yet in `:quadrature` mode, $|c_0\rangle$ alone drives the endpoint reconstruction $|\psi_b\rangle = |\psi_a\rangle - h(\hat H-s)|c_0\rangle$ (Chapter 7, Eq. (9)).
2. **Legendre mode-basis collapse ($r_{\mathrm{mode}} \to 1$).** Preconditioning the stage operator by $V^{-1}$ ($\tilde S = V^{-1} S$, Chapter 7 Eq. (4)) places both ket and bra stage legs in the orthogonal Legendre polynomial basis $\{P_\mu\}$. As $|\psi(\tau)\rangle$ relaxes toward an eigenstate at late $\tau$, $|c_{\mu \ge 1}\rangle \to 0$ and the stage-cut singular values collapse onto $|c_0\rangle$. Measured on $N=8, p=4, h=1.0$ (`cutoff = 1e-12`):

| regime | $S_{\mathrm{stage}}$ | $r_{\mathrm{mode}}$ ($\sigma_\mu/\sigma_1 > 10^{-3}$) | $\sigma_\mu / \sigma_1$ on `(Stage, Site 1)` |
|---|---:|---:|---|
| early (Néel, $\tau=0$) | $4.00\times 10^{-1}$ | 4 | $[1.00,\; 3.76\times 10^{-1},\; 6.76\times 10^{-2},\; 9.19\times 10^{-3}]$ |
| mid ($\tau=1.0$) | $9.26\times 10^{-2}$ | 4 | $[1.00,\; 1.36\times 10^{-1},\; 1.51\times 10^{-2},\; 1.21\times 10^{-3}]$ |
| late ($\tau=16.0$) | $3.00\times 10^{-6}$ | 1 | $[1.00,\; 4.26\times 10^{-4}]$ |

3. **Zero-charge $U(1)$ symmetry pruning (`QN()`).** When $\hat H$ conserves $S^z_{\mathrm{tot}}$, `combined_mpo` and `spectral_step` (`src/spectral.jl:199-205, 563`) assign zero $U(1)$ charge to every stage basis state: `t = Index([QN() => p], "Stage"; dir = ITensors.Out)`. Because all $p$ stage states carry `QN(0)`, block-sparse SVD enforces exact $S^z_{\mathrm{tot}} = 0$ across every physical bond and eliminates $S^z_{\mathrm{tot}}\ne 0$ floating-point roundoff singular-value tails. Measured on $N=8, p=4, \tau=1.0$ with `cutoff = 0.0`: dense stage `linsolve` fills the centre bond to the full unpruned product rank $4\times 2^3 = 32$ (`[4, 8, 16, 32, 16, 8, 4, 2]`), whereas zero-charge `QN()` pruning caps the exact symmetry-allowed centre rank at **28** (`[4, 8, 16, 28, 16, 8, 4, 2]`).

## 6. Physical entanglement evolution $S_{\mathrm{phys}}(\tau)$

This section is the review's single owner of physical entanglement scaling on the open spin-$1/2$ Heisenberg chain (replacing earlier drafts' erroneous "gapped chain" statements). The spin-$1/2$ Heisenberg chain is a critical $c=1$ $SU(2)_1$ Luttinger liquid with spinon velocity $v = \pi J / 2$ ($J=1$). Starting from the unentangled $S^z=0$ Néel product state ($\chi = 1$, $S_1(0) = 0$), imaginary-time evolution $e^{-\tau(\hat H - E_0)}|\psi_{\text{Néel}}\rangle$ passes through **three physical entanglement regimes**:

1. **Quasi-local singlet dressing ($\tau \lesssim 1$).** Nearest-neighbour spin-flip terms create local singlet correlations over range $O(v\tau)$, raising $S_1$ and $\chi$ smoothly from zero.
2. **Critical logarithmic growth ($1 \lesssim \tau \lesssim L/v$).** By conformal field theory (Calabrese & Cardy 2004, 2009), the half-chain von Neumann entropy grows logarithmically within the causal light cone of width $\min(v\tau, L)$:
   $$
   S_1(\tau) \sim \frac{c}{6}\ln\min(v\tau, L) + \text{const}\quad (\text{OBC}), \qquad S_1(\tau) \sim \frac{c}{3}\ln\min(v\tau, L) + \text{const}\quad (\text{PBC}),
   \tag{12}
   $$
   with $c=1$ for open boundary conditions (plus a well-known alternating bond-dimerisation term between even and odd cuts $N/2$). **Crucially, the limits $L\to\infty$ and $\tau\to\infty$ do not commute:** taking $L\to\infty$ at fixed $\tau$ yields unbounded $\frac{1}{6}\ln(v\tau)$ growth, whereas taking $\tau\to\infty$ at finite $L$ saturates at the finite-size ground-state value $S_1(L) \sim \frac{1}{6}\ln L$. By the $\alpha < 1$ Rényi bound of Chapter 2 (Verstraete & Cirac 2006), controlling the truncation tail requires $\chi \gtrsim \exp(S_\alpha)$ for $\alpha < 1$; since $S_{1/2}(N)$ also scales as $\frac{c_{\mathrm{eff}}}{6}\ln N$, the ground-state bond dimension scales polynomially, $\chi_{\mathrm{gs}} \sim \mathrm{poly}(N)$, rather than exponentially.
3. **Transient superposition overshoot and ground-state relaxation ($\tau \gtrsim L/v$).** Low-lying excitations interfere before decaying as $e^{-\tau(\lambda_2-\lambda_1)}$, relaxing $S_1(\tau)$ and $\chi(\tau)$ onto the ground-state curve.

Measured ground-state midpoint entropies at `cutoff = 1e-12` (`checks/08-mps-geometry.jl` §4, noting even-$N/2$ cuts $N=4,8,12,16,20$ lie on weak inter-dimer bonds while $N=6,10$ lie on strong dimer bonds) and $N=12$ exact $S^z=0$ Néel trajectory:

| $N$ (gs) | $S_1(N)$ | $S_{1/2}(N)$ | $\tfrac{1}{6}\ln N$ | $\chi_{\mathrm{mid}}$ | | $\tau$ ($N=12$) | $S_1(\tau)$ | $S_{1/2}(\tau)$ | $\chi_{\max}$ | $1-|\langle\psi|\psi_0\rangle|$ |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|
| 4 | 0.319 | 0.693 | 0.231 | 4 | | 0.25 | 0.0630 | 0.196 | 5 | $6.14\times 10^{-1}$ |
| 6 | 0.711 | 0.830 | 0.299 | 8 | | 0.50 | 0.1451 | 0.320 | 8 | $5.02\times 10^{-1}$ |
| 8 | 0.457 | 0.847 | 0.347 | 16 | | 1.00 | 0.2608 | 0.469 | 10 | $3.58\times 10^{-1}$ |
| 10 | 0.738 | 0.921 | 0.384 | 28 | | 2.00 | 0.3741 | 0.634 | 18 | $2.12\times 10^{-1}$ |
| 12 | 0.537 | 0.937 | 0.414 | 29 | | 4.00 | 0.4616 | 0.809 | 25 | $8.06\times 10^{-2}$ |
| 16 | 0.592 | 1.001 | 0.462 | 43 | | 8.00 | 0.5251 | 0.920 | 31 | $9.47\times 10^{-3}$ |
| 20 | 0.635 | 1.052 | 0.499 | 52 | | 16.00 | 0.5367 | 0.937 | 32 | $1.07\times 10^{-4}$ |

Across the even-$N/2$ sequence ($N=4,8,12,16,20$), $S_1(N) - \tfrac{1}{6}\ln N$ converges smoothly to $0.088, 0.110, 0.123, 0.130, 0.135$, and along the $N=12$ trajectory $S_{1/2}$ grows monotonically alongside $\chi_{\max} = 5 \to 32$, confirming polynomial bond growth and critical $c=1$ scaling.

## 7. Stale projection caches

`ProjMPO` and `ReducedConstantTerm` / `ProjMPS` cache the left and right environments $L_i, R_{i+1}$. A cache is valid *only* for the MPS state and centre position at which it was built. If a site tensor changes without invalidating the environment on that side (`makeL!`/`makeR!`, `reducedlinearproblem.jl:45-59`), then $P^*\hat H P$ corresponds to a stale state rather than the current iterate: the local Krylov solve still converges to `tol`, so local residual diagnostics report success while the global energy stalls. Correctness requires invalidating or rebuilding the environment on every modified side immediately after `replacebond!`.

## 8. Source-project anchors and scope boundary

- **Gauge and decomposition:** `ITensorMPS 0.4.2`, `src/abstractmps.jl:1609-1659` (`orthogonalize!`); `ITensors 0.9.32`, `src/tensor_operations/matrix_decomposition.jl:572-589, 761-877` (`factorize`, `svd`).
- **Projected operators and sweeps:** `ITensorMPS 0.4.2`, `src/solvers/reducedlinearproblem.jl:3-63`, `src/abstractprojmpo/projmpo.jl:20-34`, `src/abstractprojmpo/projmps.jl:1-53, 85-100`, `src/solvers/sweep_update.jl:61-175, 330-390` (`region_update!`, `replacebond!`).
- **Production steppers:** `../imaginary_time_evo/src/trapezoid.jl:54-144` (`trapezoid_rhs` pre-solve truncation); `../imaginary_time_evo/src/spectral.jl:182-262, 545-584` (`combined_mpo`, `QN()` stage index, `:quadrature` vs. `:modal` endpoint).
- **Explicitly out of scope:** Single-site subspace expansion (`3S`, Hubig et al. 2015) and global MPO/MPS preconditioners (e.g. inverse MPO approximations) are outside the production `ITensorMPS 0.4.2` stack and are named out of scope for this review.

## 9. Checks

```bash
julia --project=checks checks/08-mps-geometry.jl > checks/output/08-mps-geometry.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script verifies mixed-canonical gauge errors ($1.630296\times 10^{-15}$ left, $1.278663\times 10^{-15}$ right), confirms $\kappa_{\mathrm{orth}} \le \kappa_2(\hat A) = 6.124933$ vs. raw pencil inflation ($522.4877$ at bond 4, $\chi=4$) and tangent-space containment ($\|v - QQ^*v\| \le 5.622850\times 10^{-16}$), measures $c=1$ ground-state entanglement ($S_1 = 0.6345731$, $S_{1/2} = 1.051992$ at $N=20$) and the $N=12$ Néel ITE trajectory, and verifies `QN()` stage bond pruning (`32 -> 28`) plus late-time $r_{\mathrm{mode}} \to 1$ collapse ($S_{\mathrm{stage}} = 2.998215\times 10^{-6}$ at $\tau=16.0$). Transcript: `checks/output/08-mps-geometry.txt`.

## 10. Summary

- Three distinct spaces govern Part III solvers: the fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$, the 1-site tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$ (1-site TDVP), and the two-site enriched subspace $V_{i,i+1}$ followed by truncated SVD retraction (`linsolve`, `dmrg`, 2-site TDVP).
- The correct local linear problem is $A_{\mathrm{loc}}\theta_{\mathrm{new}} = b_{\mathrm{loc}}$ with $A_{\mathrm{loc}} = P^*\hat A P$ and $b_{\mathrm{loc}} = P^*|b\rangle$ (never $P^*\hat H|\psi\rangle$), contracted matrix-free via `ProjMPO` and `ProjMPS` at $O(\chi^3 d^2 w + \chi^2 d^3 w^2)$ per matvec and $O(\chi^3 d w + \chi^2 d^2 w^2)$ per environment shift.
- In mixed-canonical gauge, HPD problems obey $\kappa_2(Q^*\hat A Q)\le\kappa_2(\hat A)$ ($0.44$–$0.78\times$ measured), whereas non-isometric gauge inflates the raw matrix up to $85.3\times$; non-normal stage operators lack interlacing.
- Stage-space star coupling scales per-panel complexity as $r_{\mathrm{mode}}^3$; Legendre mode preconditioning collapses $r_{\mathrm{mode}}\to 1$ at late time, and zero-charge `QN()` pruning eliminates non-zero-$S^z$ roundoff singular-value tails ($32\to 28$ on $N=8$).
- The spin-$1/2$ Heisenberg chain is a gapless $c=1$ Luttinger liquid ($S_1 \sim \tfrac{1}{6}\ln\min(v\tau, L)$, $\chi_{\mathrm{gs}} \sim \mathrm{poly}(N)$), not a gapped area-law chain.

---

**Links:** [[docs/06-time-stepping.md]] · [[docs/07-stage-systems.md]] · [[docs/09-dmrg-linsolve.md]] · [[docs/02-svd.md]] · [[docs/04-hermitian.md]] · [[docs/05-krylov.md]]
