---
title: "MPS/MPO geometry: gauge, subspaces, and entanglement"
tags:
  - method/mps
  - method/mpo
  - concept/gauge
  - concept/galerkin
  - concept/entanglement
  - track/tn
source: "ITensorMPS 0.4.2; ITensors 0.9.32; Schollwöck 2011; Oseledets 2011; Holtz–Rohwedder–Schneider 2013; Haegeman et al. 2016"
status: final
sr: passed
sr_basis: "6735e42@docs/06-mps-geometry.md"
series: "TNs supplement"
track: "tn"
id: "tn-01"
aliases: ["tn-01"]
requires: ["nla-01", "nla-02", "nla-04", "nla-05"]
---

*Track TN, tn-01 — Shared geometric foundation for alg-01–alg-03. Because forming a global $d^N\times d^N$ matrix is infeasible, every local-problem class of nla-01, §5 is projected onto local one-site or two-site subspaces along an MPS chain. This chapter separates the fixed-rank manifold, the exact one-site tangent space, and the two-site enriched subspace, derives the local projected problem and environment contraction cost, establishes the Calabrese–Cardy $c=1$ physical entanglement scaling of the gapless Heisenberg chain, and analyses the rank and cost of auxiliary-leg Kronecker-sum operators.*

> [!note] Where this chapter sits
> Track NLA treated fixed matrices. From here on the operators of nla-01, §5 act on $\mathbb C^{d^N}$ and are never formed: states are MPS and operators are MPO. This chapter supplies the geometry every sweep uses: gauge and the three spaces (§2), the projected local problem (§3), its conditioning (§4, building on nla-04, §3), truncation (§5, building on nla-02, §4 and §7), and auxiliary-leg operators (§5.1). tn-02 and sym-03 refine the operator and symmetry layers; alg-01–alg-03 run the solvers on top of §3.

# MPS/MPO geometry: gauge, subspaces, and entanglement

## 1. What does an MPS store, and what does applying an MPO cost?

A chain of $N$ sites with local physical dimension $d$ ($d=2$ for spin-$1/2$) spans a Hilbert space $\mathbb C^{d^N}$ whose direct representation scales exponentially in $N$. A matrix product state (MPS) parameterises a vector $|\psi\rangle \in \mathbb C^{d^N}$ as a contraction of $N$ order-three (boundary order-two) site tensors $A_k^{s_k}\in\mathbb C^{\chi_{k-1}\times \chi_k}$ with $\chi_0=\chi_N=1$ and bond dimensions $\chi_k\le\chi$:

$$
|\psi\rangle=\sum_{s_1\dots s_N} A_1^{s_1} A_2^{s_2}\cdots A_N^{s_N}\,|s_1\dots s_N\rangle,
\tag{1}
$$

storing $O(N d\chi^2)$ parameters instead of $d^N$. Across bond $k$ (separating sites $1\dots k$ from $k+1\dots N$), $\chi_k$ equals the Schmidt rank of $|\psi\rangle$. Unlike a gapped system whose entanglement entropy saturates to an area law ($\chi=O(1)$), the spin-$1/2$ antiferromagnetic Heisenberg chain studied in this review is gapless ($c=1$ Luttinger liquid, §6), so its ground-state entanglement grows logarithmically with $N$ and $\chi_{\mathrm{gs}}$ grows polynomially in $N$.

Linear operators $\hat H : \mathbb C^{d^N}\to\mathbb C^{d^N}$ of every class (nla-01, §5) are stored as matrix product operators (MPOs),

$$
\hat H=\sum_{\alpha_1\dots\alpha_{N-1}} W_1^{\alpha_1}\otimes W_2^{\alpha_1,\alpha_2}\otimes\cdots\otimes W_N^{\alpha_{N-1}},
\tag{2}
$$

with local MPO tensors $W_k\in\mathbb C^{w_{k-1}\times d\times d\times w_k}$ and MPO bond dimension $w = \max_k w_k$ ($w_0=w_N=1$). For the nearest-neighbour spin-$1/2$ Heisenberg chain and the shifted operator $\hat A = (1-c s)\hat I + c\hat H$ (nla-01, Eq. (33)), $w=5$ independent of $N$; for an auxiliary-leg Kronecker sum built on it (§5.1), $w = D_H + 1 = 6$ on the physical bonds.

Applying an MPO of bond dimension $w$ directly to an MPS of bond dimension $\chi$ produces an unrounded MPS of bond dimension $w\chi$ in $O(N w^2\chi^2 d^2)$ flops; compressing it back to $\chi$ via `apply(..., alg="densitymatrix")` forms reduced density matrices in $O(N w^2\chi^3 d + N w\chi^3 d^2)$ (or $O(N w^3\chi^3 d)$ for naive-apply + sequential SVD) while adding rounding error on every operator application. Avoiding repeated global MPO-MPS compression is why alg-01–alg-03 project the global problem onto local one- or two-site subspaces and sweep bond by bond.

## 2. Why fix the gauge, and which three spaces does a sweep move in?

An MPS tensor chain (1) is only defined up to invertible $\chi_k\times\chi_k$ gauge matrices $X_k$ inserted on each bond,

$$
A_k^{s_k} \mapsto A_k^{s_k} X_k, \qquad A_{k+1}^{s_{k+1}} \mapsto X_k^{-1} A_{k+1}^{s_{k+1}},
\tag{3}
$$

which leave $|\psi\rangle$ unchanged. Left unfixed, this gauge freedom undermines local sweeps in three ways:
1. **Orthonormal Galerkin basis.** When the left and right environments are orthonormal ($P^*P = I$), the local operator $P^*\hat A P$ is a true Rayleigh–Ritz or Galerkin projection. In an arbitrary gauge, $P^*P \ne I$, turning the local problem into a generalised pencil $(P^*\hat A P, P^*P)$ whose raw matrix $P^*\hat A P$ can be far worse conditioned than $\hat A$ (§4).
2. **Global SVD optimality.** Truncating the orthogonality centre tensor in mixed-canonical gauge gives an Eckart–Young optimal projection of the global state across that bond (nla-02, §4); in a non-canonical gauge, local singular values do not match the global Schmidt spectrum.
3. **Roundoff amplification.** Gauge transforms with large $\kappa_2(X_k)$ amplify floating-point roundoff in the site tensors even though the global state is unchanged.

Mixed-canonical gauge removes this redundancy around an orthogonality centre at site $c$ by putting every tensor $k < c$ in left-isometric form $\sum_{s_k} (A_k^{s_k})^* A_k^{s_k} = I_{\chi_k}$ and every tensor $k > c$ in right-isometric form $\sum_{s_k} A_k^{s_k} (A_k^{s_k})^* = I_{\chi_{k-1}}$. In `ITensorMPS 0.4.2`, `orthogonalize!` restores this gauge via QR or SVD factorisations. On the 8-site Heisenberg test at $\chi=4$ centred at site 4 (`checks/tn/01-mps-geometry.jl` §2), the measured gauge deviations are $\max_{k<4}\|L_k^*L_k - I\|_F = 1.63\times 10^{-15}$ and $\max_{k>4}\|R_k R_k^* - I\|_F = 1.28\times 10^{-15}$.

Track Alg solvers differ in which local search directions they explore and whether they can adapt bond dimensions $\boldsymbol\chi = (\chi_1,\dots,\chi_{N-1})$. Separating three geometric spaces around $|\psi\rangle$ makes those differences explicit (Holtz, Rohwedder & Schneider 2013; Haegeman et al. 2016):

1. **The fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$.** The smooth manifold of all MPS with prescribed bond-dimension tuple $\boldsymbol\chi = (\chi_1,\dots,\chi_{N-1})$ (up to global scale/gauge equivalence). Every 1-site update stays inside $\mathcal M_{\boldsymbol\chi}$ without changing $\boldsymbol\chi$.
2. **The exact 1-site tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$.** The linear subspace of first-order variations of (1) with respect to single-site tensors while holding all bonds fixed. Its orthogonal projector onto $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$ decomposes via the mixed-canonical gauge into the projector-splitting sum
   $$
   \hat P_T = \sum_{i=1}^{N} P_i^{(1)} - \sum_{i=1}^{N-1} P_i^{(0)},
   \tag{4}
   $$
   where $P_i^{(1)}$ projects onto variations of the single-site tensor at site $i$ ($\dim = \chi_{i-1} d \chi_i$) and $P_i^{(0)}$ projects onto the gauge-redundant zero-site bond space at bond $i$ ($\dim = \chi_i^2$). This tangent space governs 1-site alternating least squares and 1-site TDVP (alg-03).
3. **The two-site enriched subspace $V_{i,i+1} = \operatorname{range}(P_{i,i+1}^{(2)})$.** Holding sites $1\dots i-1$ and $i+2\dots N$ fixed and varying the joint two-site tensor $\theta \in \mathbb C^{\chi_{i-1}\times d\times d\times \chi_{i+1}}$ spans a linear space of dimension $\chi_{i-1} d^2 \chi_{i+1}$. $V_{i,i+1}$ contains the local one-site tangent variations at sites $i$ and $i+1$ (not the global tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$, whose dimension $\sum_k \chi_{k-1} d \chi_k - \sum_k \chi_k^2$ grows linearly with $N$), together with normal directions outside $\mathcal M_{\boldsymbol\chi}$ of bond rank up to $\min(\chi_{i-1}d, d\chi_{i+1})$. Solving on $V_{i,i+1}$ must therefore be followed by a truncated SVD retraction back onto $\mathcal M_{\boldsymbol\chi}$. This two-site subspace plus SVD retraction drives `linsolve` (alg-02), `dmrg` (alg-01), and 2-site TDVP (alg-03).

## 3. What local problem does each bond solve?

Holding the orthonormal left and right blocks fixed reduces a $d^N$-dimensional global equation to a local problem on bond $(i, i+1)$ of dimension $\chi_{i-1} d^2 \chi_{i+1}$. In mixed-canonical gauge with orthogonality centre on sites $(i, i+1)$, the two-site trial state is linear in $\theta \in \mathbb C^{\chi_{i-1} d^2 \chi_{i+1}}$:

$$
|\psi(\theta)\rangle = P\,\theta = \sum_{a_{i-1}, s_i, s_{i+1}, a_{i+1}} \theta^{a_{i-1} a_{i+1}}_{s_i s_{i+1}}\, |\Phi^{a_{i-1}}_{1..i-1}\rangle \otimes |s_i s_{i+1}\rangle \otimes |\Phi^{a_{i+1}}_{i+2..N}\rangle,
\tag{5}
$$

where $P = P_{i,i+1}^{(2)} \in \mathbb C^{d^N \times (\chi_{i-1} d^2 \chi_{i+1})}$ has orthonormal columns ($P^* P = I$) because sites $1..i-1$ are left-isometric and sites $i+2..N$ are right-isometric.

![Figure 1|982](../figures/projected-local-problem.png)

*Figure 1. The two-site local problem. The left and right environments are contracted from isometric tensors, so the map $P$ that inserts $\theta$ into the chain has orthonormal columns and the Galerkin condition on the bra side reduces to Eq. (6).*

For a global linear system $\hat A |x\rangle = |b\rangle$ of class L+, L± or L~, parameterised in `ReducedLinearProblem` as $\hat A = a_0 \hat I + a_1 \hat H$, Galerkin projection onto $V_{i,i+1} = \operatorname{range}(P)$ requires the residual $\hat A P \theta_{\mathrm{new}} - |b\rangle$ to be orthogonal to $\operatorname{range}(P)$. This yields the local linear system

$$
A_{\mathrm{loc}}\,\theta_{\mathrm{new}} = b_{\mathrm{loc}}, \qquad A_{\mathrm{loc}} = P^*\hat A P = a_0 I + a_1 P^*\hat H P, \qquad b_{\mathrm{loc}} = P^*|b\rangle.
\tag{6}
$$

The two sides of (6) are built by separate mechanisms, without forming $P$ or the dense $(\chi_{i-1} d^2 \chi_{i+1})\times(\chi_{i-1} d^2 \chi_{i+1})$ matrix $A_{\mathrm{loc}}$. On the left-hand side, `ProjMPO` caches the left environment $L_i$ (contracting sites $1\dots i-1$ of $\langle x|\hat H|x\rangle$) and right environment $R_{i+1}$ (sites $i+2\dots N$), and applies $H_{\mathrm{eff}}\theta = (P^*\hat H P)\theta$ matrix-free on each Krylov matvec by contracting $(L_i, W_i, W_{i+1}, R_{i+1})$ with $\theta$:

$$
(H_{\mathrm{eff}}\theta)^{a_{i-1} a_{i+1}}_{s_i s_{i+1}} = \sum_{a'_{i-1} a'_{i+1}}\sum_{s'_i s'_{i+1}}\sum_{\alpha_{i-1}\alpha_i\alpha_{i+1}} L^{a_{i-1}\alpha_{i-1} a'_{i-1}}_i\, W^{\alpha_{i-1}\alpha_i}_{s_i s'_i}\, W^{\alpha_i\alpha_{i+1}}_{s_{i+1} s'_{i+1}}\, R^{a_{i+1}\alpha_{i+1} a'_{i+1}}_{i+1}\, \theta^{a'_{i-1} a'_{i+1}}_{s'_i s'_{i+1}}.
\tag{7}
$$

As the orthogonality centre moves forward or backward across site $i$, the cached operator environments advance recursively by single-site contractions:

$$
L^{a_i \alpha_i a'_i}_{i+1} = \sum_{a_{i-1}, a'_{i-1}, \alpha_{i-1}, s_i, s'_i} L^{a_{i-1}\alpha_{i-1} a'_{i-1}}_i\, (A^{s_i}_{i,\,a_{i-1} a_i})^*\, W^{\alpha_{i-1}\alpha_i}_{s_i s'_i}\, A^{s'_i}_{i,\,a'_{i-1} a'_i},
$$

$$
R^{a'_{i-1} \alpha_{i-1} a_{i-1}}_{i-1} = \sum_{a_i, a'_i, \alpha_i, s_i, s'_i} (A^{s_i}_{i,\,a_{i-1} a_i})^*\, W^{\alpha_{i-1}\alpha_i}_{s_i s'_i}\, A^{s'_i}_{i,\,a'_{i-1} a'_i}\, R^{a'_i \alpha_i a_i}_{i}.
$$

Contracted sequentially from left to right (or right to left), each local Krylov matvec and each two-site environment update ($L_i \to L_{i+1}$ or $R_{i+1}\to R_i$) costs

$$
O(\chi^3 d^2 w + \chi^2 d^3 w^2)\ \text{per matvec}, \qquad O(\chi^3 d w + \chi^2 d^2 w^2)\ \text{per environment shift}.
$$

On the right-hand side, `ReducedConstantTerm` / `ProjMPS` maintains a second family of moving-basis overlap environments $(L_b^{[i]}, R_b^{[i+1]})$ that continuously re-project the *fixed* target MPS $|b\rangle$ (whose own virtual bond indices $\bar a_{i-1}, \tilde\beta, \bar a_{i+1}$ generally have different dimensions from $|x\rangle$) onto $|x\rangle$'s evolving canonical basis (distinct from $P^*\hat H|\psi\rangle$, which would merely return $A_{\mathrm{loc}}\theta_{\mathrm{old}}$ when $a_0=0, a_1=1$):

$$
b_{\mathrm{loc},\,a_{i-1} a_{i+1}}^{s_i s_{i+1}} = \sum_{\bar a_{i-1}, \tilde\beta, \bar a_{i+1}} L_{b,\,a_{i-1}\bar a_{i-1}}^{[i]}\, b_{\bar a_{i-1}\tilde\beta}^{[i]\,s_i}\, b_{\tilde\beta\bar a_{i+1}}^{[i+1]\,s_{i+1}}\, R_{b,\,a_{i+1}\bar a_{i+1}}^{[i+1]},
$$

updated recursively via

$$
L_{b,\,a_i\bar a_i}^{[i+1]} = \sum_{a_{i-1}, \bar a_{i-1}, s_i} L_{b,\,a_{i-1}\bar a_{i-1}}^{[i]}\, (A^{s_i}_{i,\,a_{i-1} a_i})^*\, b_{\bar a_{i-1}\bar a_i}^{[i]\,s_i},
\qquad
R_{b,\,a_{i-1}\bar a_{i-1}}^{[i-1]} = \sum_{a_i, \bar a_i, s_i} b_{\bar a_{i-1}\bar a_i}^{[i]\,s_i}\, (A^{s_i}_{i,\,a_{i-1} a_i})^*\, R_{b,\,a_i\bar a_i}^{[i]}.
$$

Assembling $b_{\mathrm{loc}}$ once per bond costs $O(\chi^3 d^2)$ flops with no MPO contraction involved. Keeping the virtual bond spaces of $|x\rangle$ and $|b\rangle$ strictly distinct inside $(L_b, R_b)$ is handled automatically by unique runtime IDs in `ITensors.jl` (with arrow-consistent `dag(prime(b[k], "Link"))` contractions audited in sym-03, §2), and becomes an explicit requirement in tensor libraries without unique index identities (sym-04).

### 3.1 The sweep, and where its error enters

alg-01–alg-03 share the same five-step two-site sweep loop, differing only in Step 3.

**Algorithm tn-01.1 (one sweep, two-site update).**

1. Move the orthogonality centre to bond $(i, i+1)$ (`orthogonalize!`), keeping tensors $1..i-1$ left-isometric and $i+2..N$ right-isometric.
2. Shift the cached environments $L_i, R_{i+1}$ in `ProjMPO` (and overlap environments in `ProjMPS` for `linsolve`) to bond $(i, i+1)$.
3. Solve the local problem (6) on the two-site tensor $\theta$: a linear solve (alg-02), a Rayleigh–Ritz eigensolve (alg-01), or a local exponential (alg-03).
4. Split $\theta_{\mathrm{new}}$ by SVD (`replacebond!`), truncating at `maxdim` and discarded-weight `cutoff` (retraction back to $\mathcal M_{\boldsymbol\chi}$).
5. Record the discarded weight (`maxtruncerr`), advance the centre, and repeat across all $N-1$ bonds; `nsweeps` repeats the full forward–backward pass.

Four error sources enter along this loop:

| # | step | source | scale | measured |
|---|---|---|---|---|
| 1 | 2 | environment update / cache | $\varepsilon\lVert\hat H\rVert$ roundoff (stale cache is a logic error) | §7 |
| 2 | 3 | local Krylov solve stopped at `tol` after `krylovdim` | absolute `tol` | alg-02 §5: buried below `cutoff` |
| 3 | 4 | SVD bond retraction (`cutoff`, `maxdim`) | amplitude $\sqrt{\texttt{cutoff}}$, or $\chi$ tail | nla-02 §7; alg-02 §5 |
| 4 | 1 | gauge drift over sweeps | grows with non-isometry $\lVert L^*L-I\rVert, \lVert RR^*-I\rVert$ | §2 ($\sim 10^{-15}$ per centre move) |

## 4. Is the local problem better or worse conditioned than the global one?

Local Krylov convergence on each bond depends on whether projecting $\hat A$ onto $V_{i,i+1}$ worsens its condition number. When $\hat A$ is Hermitian with eigenvalues $\lambda_1 \le \cdots \le \lambda_M$ (e.g. the class-L+ operator $\hat A = \hat I + c(\hat H - E_0)$ of nla-01, Eq. (33)) and $Q\in\mathbb C^{M\times n}$ is an orthonormal basis for the local subspace ($Q^*Q = I_n$), Cauchy–Poincaré subspace interlacing (nla-04, Eq. (6)–(8)) confines the Ritz values $\theta_j$ of $A_{\mathrm{loc}} = Q^*\hat A Q$ to $[\lambda_1, \lambda_M]$:

$$
\lambda_1 \le \theta_1 \le \cdots \le \theta_n \le \lambda_M, \qquad \kappa_2(Q^*\hat A Q) \le \kappa_2(\hat A).
\tag{8}
$$

For an HPD global operator in canonical gauge, the local projected problem can never have a larger condition number than the global one.

That guarantee hinges strictly on canonical orthonormality ($P^*P = I$). Out of canonical gauge, the raw projection $P^*\hat A P$ corresponds to the generalised matrix pencil $(P^*\hat A P, P^*P)$, and $\kappa_2(P^*\hat A P)$ is inflated by $\kappa_2(P^*P) = \kappa_2(P)^2$. Measured on the 8-site Heisenberg chain with $\hat A = \hat I + (\hat H - E_0)$ ($\kappa_2(\hat A) = 6.125$) and ground-state MPS approximations at $\chi=2, 4$ (`checks/tn/01-mps-geometry.jl` §§2–3):

| $\chi$ | bond | dim | $\kappa_{\mathrm{orth}}$ | $\kappa_{\mathrm{raw}}$ | $\kappa_{\mathrm{orth}}/\kappa_2(\hat A)$ |
|-------:|-----:|----:|-------------------------:|------------------------:|------------------------------------------:|
| 2 | 1 | 8 | 2.70 | 2.70 | 0.441 |
| 2 | 3 | 16 | 3.55 | 49.5 | 0.580 |
| 2 | 7 | 8 | 2.70 | 35.0 | 0.441 |
| 4 | 1 | 16 | 3.13 | 3.13 | 0.511 |
| 4 | 3 | 64 | 4.55 | 55.3 | 0.744 |
| 4 | 4 | 64 | 4.77 | 522.5 | 0.780 |
| 4 | 7 | 16 | 3.13 | 39.3 | 0.511 |

The isometric projection stays better conditioned than $\hat A$ on every bond, rising from $0.44\kappa_2(\hat A)$ to $0.78\kappa_2(\hat A)$ as larger $\chi$ resolves more of the extreme spectrum. Dropping canonical gauge inflates the raw matrix to $522.5$ at bond 4 ($\chi=4$), an $85.3\times$ jump over $\kappa_2(\hat A) = 6.125$ caused solely by the non-isometric basis.

By contrast, a non-normal class-L~ operator has no interlacing guarantee: because its eigenvectors are non-orthogonal, a Galerkin projection $Q^*\hat M Q$ need not preserve spectral radius, field-of-values positivity, or $\kappa_2$ monotonicity, and truncating $\chi$ can push local pseudospectral sensitivity above that of the global operator.

## 5. How does truncation accumulate over a sweep?

Although an SVD at the orthogonality centre is Eckart–Young optimal for a single bond, a full sweep truncates $N-1$ bonds sequentially and obeys Oseledets' quasi-optimality bound rather than single-bond optimality (nla-02, Eq. (7) and §7). In `ITensorMPS`, `replacebond!` splits $\theta_{\mathrm{new}}$ by `svd` (LAPACK `gesdd` by default, falling back to `gesvd` at `NDTensors/src/linearalgebra/linearalgebra.jl:91-100`), keeps at most `maxdim` singular values, and drops the tail whose squared weight satisfies $\sum_{j>\chi}\sigma_j^2 \le \texttt{cutoff}\sum_j \sigma_j^2$, yielding

$$
\|\psi_{\mathrm{new}} - \psi_{\mathrm{exact}}\|_2 \;\lesssim\; \|\theta_{\mathrm{new}} - \theta_{\mathrm{exact}}\|_2 + \sqrt{N-1}\,\sqrt{\texttt{cutoff}}\,\|\psi_{\mathrm{new}}\|_2.
\tag{9}
$$

Here `maxtruncerr` returned by `sweep_update` records only the largest discarded squared-weight ratio on a single bond. Because it omits the $\sqrt{N-1}$ accumulation and square-root amplitude scaling, `maxtruncerr` can sit orders of magnitude below the recomputed global state error $\|\psi_{\mathrm{new}} - \psi_{\mathrm{exact}}\|_2$.

### 5.1 How is a block operator $A\otimes I+B\otimes H$ stored, and what does it cost?

Several client problems couple a small dense $p\times p$ structure to the many-body operator: block systems $\hat M=\hat A\otimes\hat I+\hat B\otimes\hat H_s$ with $\hat A,\hat B\in\mathbb C^{p\times p}$, which arise from implicit Runge–Kutta stage systems, multi-target or multi-frequency correction vectors, and block right-hand sides. A standard 1D two-site sweep solves such a system unchanged if the $p$ components are packed into one extended $(L+1)$-site MPS with a $p$-dimensional auxiliary index at position 0 (`[Aux, Site 1, ..., Site L]`):

$$
|\Psi\rangle = \sum_{\mu=0}^{p-1} |\mu\rangle \otimes |c_\mu\rangle, \qquad \chi_{\mathrm{ext}} \le r\,\chi_{\mathrm{state}}, \qquad \Delta S_{\mathrm{ext}} \le \ln r,
\tag{10}
$$

where $r \le p$ is the number of linearly independent component states $\{|c_\mu\rangle\}$ and $\chi_{\mathrm{state}}$ is the bond dimension of a single component. Given the $L$-site MPO $\hat H_s = W^{[1]} W^{[2]} \cdots W^{[L]}$ (of virtual dimensions $1 \times D_1$, $D_{n-1} \times D_n$, and $D_{L-1} \times 1$), the Kronecker-sum operator $\hat M$ is represented *exactly* on sites $0, 1, \dots, L$ by prepending a single rank-$1$ identity channel:

$$
M^{[0]} = \begin{pmatrix} \hat A & \hat B \end{pmatrix}_{1\times 2},
\qquad
M^{[1]} = \begin{pmatrix} \hat I_1 & 0_{1\times D_1} \\ 0 & W^{[1]}_{1\times D_1} \end{pmatrix}_{2\times(1+D_1)},
$$

$$
M^{[n]} = \begin{pmatrix} \hat I_n & 0_{1\times D_n} \\ 0_{D_{n-1}\times 1} & W^{[n]}_{D_{n-1}\times D_n} \end{pmatrix}_{(1+D_{n-1})\times(1+D_n)}\ (2\le n\le L-1),
\qquad
M^{[L]} = \begin{pmatrix} \hat I_L \\ W^{[L]}_{D_{L-1}\times 1} \end{pmatrix}_{(1+D_{L-1})\times 1}.
$$

Direct block multiplication yields $M^{[0]} M^{[1]} \cdots M^{[L]} = \hat A\otimes\hat I + \hat B\otimes\hat H_s$ with bulk MPO bond dimension raised by only $+1$ ($w = D_H + 1$ rather than $p D_H$). Because site 0 couples identically to every physical site $1\dots L$, every physical bond sits on the path between the auxiliary site and the rest of the chain; this star-like coupling carries up to $r$ correlated component branches across every physical bond. Substituting $\chi_{\mathrm{ext}} \le r\,\chi_{\mathrm{state}}$ and $D_{\mathcal M} = D_H + 1$ into §3's two-site matvec and SVD costs yields the per-solve complexity:

$$
\text{Cost}_{\mathrm{solve}} = O\!\Bigl(N_{\mathrm{sw}}\, m_K\, L\bigl(D_{\mathcal M}\,\chi_{\mathrm{ext}}^3 d^2 + D_{\mathcal M}^2\,\chi_{\mathrm{ext}}^2 d^3\bigr) + N_{\mathrm{sw}}\, L\,\chi_{\mathrm{ext}}^3 d^3\Bigr) + O\!\Bigl(N_{\mathrm{sw}}\, m_K\, D_{\mathcal M}\bigl(p d \chi_{\mathrm{ext}}^2 + p d^2 \chi_{\mathrm{ext}} + p^2 d \chi_{\mathrm{ext}}\bigr)\Bigr),
\tag{11}
$$

where $N_{\mathrm{sw}}$ is the sweep count and $m_K$ is the local GMRES Krylov dimension. The second term is the subleading boundary cost on `(Aux, Site 1)`: because the outer left virtual dimension is $\chi_{-1} = 1$ and the auxiliary-to-site-1 MPO link has dimension $2$, there is no $p^2 \chi_{\mathrm{ext}}^3$ bulk term, while the bulk $\chi_{\mathrm{ext}}^3 \propto (r\,\chi_{\mathrm{state}})^3$ term explains why a small effective component rank $r$ dominates efficiency.

Two generic consequences follow for truncation on the extended chain. First, one uniform relative `cutoff` treats the rank-$\le p$ boundary bond `(Aux, Site 1)` like every interior bond, so the component a client reads out afterwards receives no extra protection. Second, when $\hat H_s$ conserves an Abelian charge, the auxiliary index and the prepended identity channel carry the trivial charge (sym-03, §5.1), so block-sparse SVD keeps exact charge structure across every physical bond and removes roundoff tails in forbidden sectors.



## 6. How much entanglement does a projection build up?

The open spin-$1/2$ antiferromagnetic Heisenberg chain is a critical $c=1$ $SU(2)_1$ Luttinger liquid with spinon velocity $v = \pi J / 2$ ($J=1$). Starting from the unentangled $S^z=0$ Néel product state ($\chi = 1$, $S_1(0) = 0$), imaginary-time evolution $e^{-\tau(\hat H - E_0)}|\psi_{\text{Néel}}\rangle$ crosses three entanglement regimes:

1. **Quasi-local singlet dressing ($\tau \lesssim 1$).** Nearest-neighbour spin-flip terms create local singlet correlations over range $O(v\tau)$, raising $S_1$ and $\chi$ smoothly from zero.
2. **Critical logarithmic growth ($1 \lesssim \tau \lesssim L/v$).** By conformal field theory (Calabrese & Cardy 2004, 2009), the half-chain von Neumann entropy grows logarithmically within the causal light cone of width $\min(v\tau, L)$:
   $$
   S_1(\tau) \sim \frac{c}{6}\ln\min(v\tau, L) + \text{const}\quad (\text{OBC}), \qquad S_1(\tau) \sim \frac{c}{3}\ln\min(v\tau, L) + \text{const}\quad (\text{PBC}),
   \tag{12}
   $$
   with $c=1$ for open boundary conditions (plus an open-boundary alternating dimerisation oscillation between even and odd cuts $N/2$). The limits $L\to\infty$ and $\tau\to\infty$ do not commute: taking $L\to\infty$ at fixed $\tau$ yields unbounded $\frac{1}{6}\ln(v\tau)$ growth, whereas taking $\tau\to\infty$ at finite $L$ saturates at the finite-size ground-state value $S_1(L) \sim \frac{1}{6}\ln L$. By the $\alpha < 1$ Rényi bound of nla-02 (Verstraete & Cirac 2006), choosing $\chi \gtrsim \exp(S_\alpha)\,\epsilon^{-2\alpha/(1-\alpha)}$ is *sufficient* to cap truncation error at $\epsilon^2$; since $S_{1/2}(N)$ also grows logarithmically ($\sim \frac{c}{12}(1 + 1/\alpha)\ln N = \frac{1}{4}\ln N$ for $c = 1$ OBC CFT), the ground-state bond dimension grows polynomially, $\chi_{\mathrm{gs}} \sim \mathrm{poly}(N)$, rather than exponentially.
3. **Transient superposition overshoot and ground-state relaxation ($\tau \gtrsim L/v$).** At intermediate imaginary times, $|\psi(\tau)\rangle = \alpha_0|E_0\rangle + \sum_{k\ge 1}\alpha_k e^{-\tau\lambda_k}|E_k\rangle$ is a coherent superposition of the ground state and low-lying collective excitations. Because the Schmidt rank of a coherent superposition scales additively across distinct eigenstates, $\chi(\tau)$ typically overshoots $\chi_{\mathrm{gs}}$ in this crossover window before relaxing back onto the ground-state curve once $e^{-\tau\lambda_1} \ll 1$ filters out the lowest excitations.

Measured ground-state midpoint entropies at `cutoff = 1e-12` (`checks/tn/01-mps-geometry.jl` §4, noting even-$N/2$ cuts $N=4,8,12,16,20$ lie on weak inter-dimer bonds while $N=6,10$ lie on strong dimer bonds) and $N=12$ exact $S^z=0$ Néel trajectory:

| $N$ (gs) | $S_1(N)$ | $S_{1/2}(N)$ | $\tfrac{1}{6}\ln N$ | $\chi_{\mathrm{mid}}$ | | $\tau$ ($N=12$) | $S_1(\tau)$ | $S_{1/2}(\tau)$ | $\chi_{\max}$ | $1-\lvert\langle\psi\vert\psi_0\rangle\rvert$ |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|
| 4 | 0.319 | 0.693 | 0.231 | 4 | | 0.25 | 0.0630 | 0.196 | 5 | $6.14\times 10^{-1}$ |
| 6 | 0.711 | 0.830 | 0.299 | 8 | | 0.50 | 0.1451 | 0.320 | 8 | $5.02\times 10^{-1}$ |
| 8 | 0.457 | 0.847 | 0.347 | 16 | | 1.00 | 0.2608 | 0.469 | 10 | $3.58\times 10^{-1}$ |
| 10 | 0.738 | 0.921 | 0.384 | 28 | | 2.00 | 0.3741 | 0.634 | 18 | $2.12\times 10^{-1}$ |
| 12 | 0.537 | 0.937 | 0.414 | 29 | | 4.00 | 0.4616 | 0.809 | 25 | $8.06\times 10^{-2}$ |
| 16 | 0.592 | 1.001 | 0.462 | 43 | | 8.00 | 0.5251 | 0.920 | 31 | $9.47\times 10^{-3}$ |
| 20 | 0.635 | 1.052 | 0.499 | 52 | | 16.00 | 0.5367 | 0.937 | 32 | $1.07\times 10^{-4}$ |

Across the even-$N/2$ sequence ($N=4,8,12,16,20$), $S_1(N) - \tfrac{1}{6}\ln N$ drifts smoothly across $0.088, 0.110, 0.123, 0.130, 0.135$, and along the $N=12$ trajectory $S_{1/2}$ grows monotonically alongside $\chi_{\max} = 5 \to 32$ (no transient overshoot occurs on this small $N=12$ trajectory; seven finite sizes are consistent with critical $c=1$ logarithmic entropy and polynomial bond growth).

## 7. When do cached environments go stale?

`ProjMPO` and `ReducedConstantTerm` / `ProjMPS` cache the left and right environments $L_i, R_{i+1}$. A cache is valid *only* for the MPS state and centre position at which it was built. If a site tensor changes without invalidating the environment on that side (`makeL!`/`makeR!`, `reducedlinearproblem.jl:45-59`), then $P^*\hat H P$ corresponds to a stale state rather than the current iterate: the local Krylov solve still converges to `tol`, so local residual diagnostics report success while the global energy stalls. Correctness requires invalidating or rebuilding the environment on every modified side immediately after `replacebond!`.

## 8. Library anchors and scope boundary

- **Gauge and decomposition:** `ITensorMPS 0.4.2`, `src/abstractmps.jl:1609-1659` (`orthogonalize!`); `ITensors 0.9.32`, `src/tensor_operations/matrix_decomposition.jl:572-589, 761-877` (`factorize`, `svd`).
- **Projected operators and sweeps:** `ITensorMPS 0.4.2`, `src/solvers/reducedlinearproblem.jl:3-63`, `src/abstractprojmpo/projmpo.jl:20-34`, `src/abstractprojmpo/projmps.jl:1-53, 85-100`, `src/solvers/sweep_update.jl:61-175, 330-390` (`region_update!`, `replacebond!`).
- **Explicitly out of scope for the Abelian `ITensorMPS` audit:** Single-site subspace expansion (`3S`, Hubig et al. 2015) and global MPO/MPS preconditioners (e.g. inverse MPO approximations) are outside the production `ITensorMPS 0.4.2` stack; non-Abelian symmetry is treated in sym-04.

## 9. Checks

```bash
julia --project=checks checks/tn/01-mps-geometry.jl > checks/output/tn/01-mps-geometry.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script verifies mixed-canonical gauge errors ($1.630296\times 10^{-15}$ left, $1.278663\times 10^{-15}$ right), confirms $\kappa_{\mathrm{orth}} \le \kappa_2(\hat A) = 6.124933$ vs. raw pencil inflation ($522.4877$ at bond 4, $\chi=4$) and tangent-space containment ($\|v - QQ^*v\| \le 5.622850\times 10^{-16}$), measures $c=1$ ground-state entanglement ($S_1 = 0.6345731$, $S_{1/2} = 1.051992$ at $N=20$) and the $N=12$ Néel imaginary-time projection trajectory, and verifies trivial-sector auxiliary-leg bond pruning (`32 -> 28`) plus late-time collapse of the component rank to $r = 1$ (auxiliary-cut entropy $2.998215\times 10^{-6}$ at $\tau=16.0$). Transcript: `checks/output/tn/01-mps-geometry.txt`.

## 10. Summary

- Three distinct spaces govern Track Alg solvers: the fixed-rank manifold $\mathcal M_{\boldsymbol\chi}$, the 1-site tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$ (1-site TDVP), and the two-site enriched subspace $V_{i,i+1}$ followed by truncated SVD retraction (`linsolve`, `dmrg`, 2-site TDVP).
- The local linear problem is $A_{\mathrm{loc}}\theta_{\mathrm{new}} = b_{\mathrm{loc}}$ with $A_{\mathrm{loc}} = P^*\hat A P$ and $b_{\mathrm{loc}} = P^*|b\rangle$ (the projected target state, distinct from $P^*\hat H|\psi\rangle$), contracted matrix-free via `ProjMPO` and `ProjMPS` at $O(\chi^3 d^2 w + \chi^2 d^3 w^2)$ per matvec and $O(\chi^3 d w + \chi^2 d^2 w^2)$ per environment shift.
- In mixed-canonical gauge, HPD problems obey $\kappa_2(Q^*\hat A Q)\le\kappa_2(\hat A)$ ($0.44$–$0.78\times$ measured), whereas non-isometric gauge inflates the raw matrix up to $85.3\times$; non-normal class-L~ operators lack interlacing.
- An auxiliary-leg Kronecker sum $\hat A\otimes\hat I+\hat B\otimes\hat H_s$ costs one extra MPO channel ($w=D_H+1$), while its star coupling scales the sweep cost with the cube of the effective component rank $r$; a trivial-charge auxiliary index keeps block-sparse structure exact.
- The spin-$1/2$ Heisenberg chain is a gapless $c=1$ Luttinger liquid ($S_1 \sim \tfrac{1}{6}\ln\min(v\tau, L)$, $\chi_{\mathrm{gs}} \sim \mathrm{poly}(N)$).

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §2: `src/abstractmps.jl:1609-1659`
- §2: `ITensors 0.9.32`, `src/tensor_operations/matrix_decomposition.jl:572-589,761-877`
- §3: `ITensorMPS 0.4.2`, `src/solvers/reducedlinearproblem.jl:3-63`
- §3: `ITensorMPS 0.4.2`, `src/abstractprojmpo/projmpo.jl:20-34`, `abstractprojmpo.jl:26-87`
- §3: `reducedconstantterm.jl`, `projmps.jl:1-53,85-100`
- §3.1: `ITensorMPS 0.4.2`, `src/solvers/sweep_update.jl:61-175,330-390`
- §5: `src/solvers/sweep_update.jl:330-390`

---

**Links:** [[docs/nla/01-qr-householder.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/tn/02-mpo-compression.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/nla/02-svd.md]] · [[docs/nla/04-hermitian.md]] · [[docs/nla/05-krylov.md]]
