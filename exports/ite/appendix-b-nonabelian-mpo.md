---
title: "Appendix B: Non-Abelian MPO Construction and OpSum Porting Assessment"
tags:
  - method/mpo
  - concept/symmetry
  - concept/compression
  - review/outlook
source: "imaginary_time_evo: ref/opsum_mpo_design.md, ref/telum_symmetry_comparison.md, docs/telum_migration.md"
series: "Numerical linear algebra review"
---

# Appendix B: Non-Abelian MPO Construction and `OpSum` Porting Assessment

> [!warning] Scope & Verification Boundary
> Like [[docs/appendix-a-telum-symmetry.md]], this appendix records a source-verified static architectural feasibility assessment for `Telum.jl 0.2.0` (commit `1e3109c`, `../imaginary_time_evo/ref/opsum_mpo_design.md`) rather than a runtime-benchmarked component of the pinned Abelian `ITensorMPS` core (Chapters 1–11 and A1–A3).

## 1. Tiered Feasibility Verdict

Chapter 7 established how `ITensorMPS.jl` compiles symbolic Hamiltonians into minimal-rank MPOs via bipartite-cut SVD (`svdMPO` / `qn_svdMPO`). Porting a general-purpose `OpSum` symbolic compiler into non-Abelian `Telum.jl` does not scale uniformly across Hamiltonian classes; feasibility separates cleanly into three tiers:

| tier | target Hamiltonians | recommended architecture | verdict | quantified boundary |
|---|---|---|---|---|
| **Tier A (immediate)** | 1D nearest-neighbour / short-range models (`heisenberg`, `tfim`, `hubbard`) and single-impurity Wilson-chain or star-geometry `anderson` | Site-heterogeneous transfer-matrix factory on `Telum.oplus` (~30–60 LOC/model) | **Viable (Recommended)** | Exact minimal bond dimension ($D = 3$ for $SU(2)$ Heisenberg and TFIM; $D = 4$ for $U(1)_Q \times SU(2)_S$ Hubbard and both Wilson and star single-orbital AIM); zero compiler overhead |
| **Tier B (conditional)** | 2D cylinders/ladders or long-range **two-body** couplings $\sum_{i<j} C_{ij}^{(\alpha)}\,\mathbf A_i^{(\alpha)} \cdot \mathbf B_j^{(\alpha)}$ (power-law Heisenberg, general quadratic baths) | Scalar-matrix SVD `PairOpSum` builder (~200–400 LOC) | **Conditionally Viable** | Trigger only when spatial dimension $> 1$ or long-range $C_{ij}$ has $K \gtrsim 50$ distinct bonds; avoids all non-Abelian fusion trees because every crossing bond carries a single irreducible tensor operator (IROP) irrep $q_\alpha$ |
| **Tier C (general $k$-body)** | Arbitrary $k \ge 3$-body non-local non-Abelian products (4-fermion $V_{ijkl} c_i^\dagger c_j^\dagger c_k c_l$, chiral 3-spin $(\mathbf S_i \times \mathbf S_j) \cdot \mathbf S_k$) | Full non-Abelian FSM + Clebsch–Gordan recoupling compiler | **Practically Infeasible (in-project)** | Requires symbolic coupling-tree disambiguation, $6j$/$9j$/X-symbol recoupling on MPO bonds, outer-multiplicity compression, and automatic `q.Z` parity string insertion—an independent package-scale effort |

## 2. Four Structural Obstructions Breaking Abelian `qn_svdMPO`

Directly transplanting Chapter 7's `qn_svdMPO` algorithm (Chapter 7, §2–§3) onto `Telum.jl` encounters four structural obstructions rooted in non-Abelian representation theory:

1. **Rank-3 irreducible tensor operators (IROPs) instead of rank-2 charge-shifting matrices.** In Abelian `ITensorMPS`, $\hat S^+$ is a rank-2 matrix carrying an additive flux shift $+2$. Under `SU{2}` in `Telum.jl`, the spin operator `q.S` is a **rank-3 IROP** with legs `(site_in, site_out, op)` where the `"op"` leg transforms in the $j = 1$ triplet irrep. An isotropic Heisenberg bond $\mathbf S_i \cdot \mathbf S_j$ is not a sum of three separate scalar channels ($\hat S^z \hat S^z$, $\hat S^+ \hat S^-$, $\hat S^- \hat S^+$); it is a **single contraction** across the $j = 1$ `"op"` leg (`q.S'` with `q.S`).
2. **Non-additive tensor-product decomposition ($j_1 \otimes j_2 = \bigoplus_J J$).** Abelian `qn_svdMPO` computes the bond charge uniquely by addition, $q_{\mathrm{right}} = q_{\mathrm{left}} + \mathrm{flux}(O_n)$ (Chapter 7, Eq. (3)). Under $SU(2)$, multiplying two $j = 1$ spin operators splits into **three** distinct irrep channels ($1 \otimes 1 = 0 \oplus 1 \oplus 2$). Any $k \ge 3$-site non-local term such as $(\mathbf S_i \times \mathbf S_j) \cdot \mathbf S_k$ or $c_i^\dagger c_j^\dagger c_k c_l$ is ill-defined without specifying an explicit **coupling tree** (intermediate total irrep $J$), and reordering sites during symbolic sorting (`sorteachterm`) demands $6j$/$9j$/X-symbol recoupling coefficients rather than scalar $\pm 1$ signs.
3. **No element-wise `setindex!`; algebraic block assembly via `oplus`.** `qn_svdMPO` writes dense `M * op` contributions into `H[n]` via `Index` block offsets. Because `TLArray` omits `setindex!` to preserve Wigner–Eckart algebraic closure ([[docs/appendix-a-telum-symmetry.md]], §3), each MPO site tensor must be assembled algebraically via `oplus(qss, (3, 4))` over leg-tagged, locked `TLArray` blocks—including explicit identity pass-through blocks `q.I ⊗ opid` carrying the non-trivial operator irrep $q_{\mathrm{op}}$ on every continuing bond channel (as in `Telum.jl`'s `MajumdarGhoshMPO`, `test/support/dmrg.jl:56`).
4. **Explicit Jordan–Wigner `q.Z` parity strings.** Because `Telum.jl` has no automatic fermionic sign layer ([[docs/appendix-a-telum-symmetry.md]], §4), every fermionic crossing channel must explicitly insert `q.Z ⊗ opid` on pass-through sites and match `legflip` / `q.Z * q.F` sign conventions to the site ordering (`HubbardMPO`, `test/support/dmrg.jl:70-85`).

## 3. Tier A: Site-Heterogeneous `build_mpo` Factory

`Telum.jl`'s built-in helper `build_MPO(qss, N)` (`test/support/dmrg.jl:21-39`) replicates a single homogeneous transfer matrix `qss` across sites `1..N`. A ~20-line generalisation accepting a per-site vector `qss_sites::Vector{Matrix{Any}}` covers every short-range and single-impurity model in the source roadmap at exact minimal non-Abelian bond dimension:

- **1D Heisenberg / XXZ / Majumdar–Ghosh** (homogeneous or site-dependent $J_i, h_i$): exact $D = 3$ under $SU(2)$ (vs. $D = 5$ under Abelian $U(1)$, Chapter 7 §5).
- **1D TFIM** (no spin symmetry or $\mathbb Z_2$): exact $D = 3$.
- **1D Hubbard** ($U(1)_Q \times SU(2)_S$): exact $D = 4$ (vs. $D = 6$ Abelian).
- **Single-orbital Anderson Impurity Model (AIM):**
  - *Wilson chain geometry* (nearest-neighbour inhomogeneous $t_n, \epsilon_n$): exact $D = 4$.
  - *Star geometry* ($\hat H = \hat H_{\mathrm{imp}} + \sum_{k=1}^{L-1} \epsilon_k \hat n_k + \sum_{k=1}^{L-1} V_k (\hat c_0^\dagger \hat c_k + \hat c_k^\dagger \hat c_0)$): placing the impurity at site 1 (or chain centre) lets the two spin-doublet channels $\hat c_0^\dagger$ and $\hat c_0$ propagate across the bath via `q.Z ⊗ opid` and terminate at bath site $k$ with amplitude $V_k$—maintaining **exact $D = 4$** independent of bath length $L$.
- **Distributed spectral shift and coupled Stage-MPO (`src/spectral.jl`):** shifting $\hat H \mapsto \hat H - s\hat I$ adds $-(s/L)\,\texttt{i4d}$ strictly inside the onsite corner `(D, 1)` of each site without changing $D$; the coupled stage operator $\hat A\otimes\hat I + \hat B\otimes\hat H_s$ prepends one trivial-sector ($j = 0$) identity channel via `oplus`, raising bulk bond dimension only from $D$ to $D + 1$ (Chapter 6, §5.1).

## 4. Tier B: Two-Body Non-Abelian `PairOpSum` Without Recoupling

If 2D cylinders/ladders or long-range two-body interactions of the form

$$
\hat H = \sum_{i=1}^{L} \hat h_i + \sum_{\alpha} \sum_{1 \le i < j \le L} C^{(\alpha)}_{ij}\, \mathbf A^{(\alpha)}_i \cdot \mathbf B^{(\alpha)}_j
\tag{1}
$$

enter the project later, a compact (~200–400 LOC) non-Abelian MPO compiler recovers ITensor-equivalent optimal bipartite compression **without any $6j$/$9j$ recoupling**:

1. **Single-irrep crossing invariant:** every crossing term of interaction species $\alpha$ carries the **same single IROP irrep** $q_\alpha$ across bond $(n, n+1)$ (e.g. $j = 1$ for $\mathbf S_i^\dagger \cdot \mathbf S_j$, or $(Q = +1, S = 1/2)$ for $\mathbf c_i^\dagger \cdot \mathbf c_j$). No two non-trivial IROPs ever fuse across a bond.
2. **Purely scalar bipartite SVD per species $\alpha$:** at each bond $(n, n+1)$, assemble the scalar coupling submatrix $M^{(\alpha, n)}_{i \le n,\, j > n} = C^{(\alpha)}_{ij}$ and compress it via truncated SVD $M^{(\alpha, n)} \approx U^{(\alpha, n)} \Sigma^{(\alpha, n)} V^{(\alpha, n)*}$ of rank $r_{\alpha, n}$ (or exact Hubig deparallelisation / exponential-sum fitting for power-law tails, Chapter 7 §2 and §4).
3. **Algebraic lifting to `Telum.oplus`:** each compressed channel $c \in \{1, \dots, r_{\alpha, n}\}$ maps directly to a `TLArray` transfer-matrix block:
   - spawn at site $i$: $\mathbf A^{(\alpha)}_i$ weighted by the left factor;
   - pass-through at site $k$: `q.I ⊗ opid_α` (bosonic) or `q.Z ⊗ opid_α` (fermionic), where `opid_α = TLArray(getIdentity((A_α, 3)), ("left", "right"))`;
   - terminate at site $j$: $\mathbf B^{(\alpha)}_j$ weighted by the right factor.
4. **Site-by-site assembly:** combine blocks via `oplus(qss_n, (3, 4))` and close chain boundaries with trivial `zero_qlabels` legs.

Tier B captures all 1D/2D two-body spin and quadratic-fermion models while maintaining exact $SU(2)/SU(N)$ Wigner–Eckart closure and staying strictly below the Tier C recoupling complexity cliff.

---

**Links:** [[docs/07-mpo-compression.md]] · [[docs/appendix-a-telum-symmetry.md]] · [[docs/06-mps-geometry.md]] · [[docs/A3-synthesis.md]] · [[000_Index_MOC.md]]
