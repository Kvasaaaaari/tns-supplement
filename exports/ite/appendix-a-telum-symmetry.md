---
title: "Appendix A: Non-Abelian SU(2) Symmetry Protection and Telum.jl Architecture"
tags:
  - method/mps
  - concept/symmetry
  - review/outlook
source: "imaginary_time_evo: ref/telum_symmetry_comparison.md, docs/telum_migration.md, ref/algorithm_tutorial.md"
series: "Numerical linear algebra review"
---

# Appendix A: Non-Abelian $SU(2)$ Symmetry Protection and `Telum.jl` Architecture

> [!warning] Scope & Verification Boundary
> Unlike Chapters 1–11 and A1–A3—where every numerical claim is empirically audited against pinned `ITensors 0.9.32` / `ITensorMPS 0.4.2` / `KrylovKit 0.10.4` code and reproduced in `checks/`—this appendix records the **source-verified static audit** of `Telum.jl 0.2.0` (commit `1e3109c`, `../imaginary_time_evo/ref/telum_symmetry_comparison.md`) and the **target architectural specification** for porting the implicit logarithmic-grid solver to non-Abelian $SU(2)$ symmetry (`../imaginary_time_evo/docs/telum_migration.md`). No production `Telum.jl` implementation or cluster benchmark exists yet in the source repository.

## 1. Motivation: The Remaining $\chi^3$ Wall and $SU(2)$ Selection Rules

With logarithmic panel grids compressing step counts to $P = O(\log(\Lambda\beta))$ (Chapter A1, §1), Gauss–Legendre or Radau IIA collocation reaching high accuracy in $p \sim 4\text{–}6$ stages per panel (Chapter A2), and hybrid two-site / one-site sweeps converging in $N_{\mathrm{sw}} \sim 1\text{–}4$ passes of $m_K$ local Krylov steps (Chapter 10), per-panel runtime is governed by the bulk two-site sweep contraction and SVD scaling derived in Chapter 6, Eq. (11):

$$
\mathcal C_{\mathrm{panel}} = O\!\Bigl(N_{\mathrm{sw}}\, m_K\, L\bigl(D_{\mathcal M}\,\chi^3 d^2 + D_{\mathcal M}^2\,\chi^2 d^3\bigr) + N_{\mathrm{sw}}\, L\,\chi^3 d^3\Bigr),
\tag{1}
$$

plus the subleading left-boundary cost $O(N_{\mathrm{sw}} m_K D_{\mathcal M}(p d\chi^2 + p d^2\chi + p^2 d\chi))$ on `(Stage, Site 1)`. On large critical chains ($L \ge 100$) at intermediate-$\tau$ entanglement peaks—and in vectorised operator extensions such as purified finite-temperature evolution (`tanTRG`) where $d \mapsto d^2$—runtime runs directly into the **cubic bond-dimension wall $\chi^3$**.

Abelian block-sparse engines (`ITensors.jl`, Chapter 8) enforce conservation only for commuting charges ($U(1)$, $\mathbb Z_n$) and must retain all $2j_q + 1$ magnetic sublevels $m \in \{-j_q, \dots, +j_q\}$ of every virtual spin-$j_q$ multiplet separately:

$$
\chi_{U(1)} = \sum_q (2j_q + 1)\,m_q
\qquad \xrightarrow{\text{Wigner–Eckart}} \qquad
\chi_{SU(2)} = \sum_q m_q.
\tag{2}
$$

By the Wigner–Eckart theorem, any $SU(2)$-invariant tensor decomposes over total-spin fusion channels $q$ into reduced matrix tensors $T_q^{\mathrm{red}}$ (dimensioned solely by multiplet multiplicities $m_q$) tensored with universal Clebsch–Gordan fusion trees $C_q$:

$$
T = \bigoplus_q T_q^{\mathrm{red}} \otimes C_q.
\tag{3}
$$

At a typical multiplet-to-state compression ratio $\bar d_{\mathrm{mult}} = \chi_{U(1)}/\chi_{SU(2)} \sim 2.5\text{–}4$, asymptotic $\chi^3$ contraction work drops by $\bar d_{\mathrm{mult}}^3 \sim 15\text{–}60\times$, offset at small $\chi$ by fusion-tree metadata overhead (requiring empirical crossover benchmarks once implemented). Enforcing exact non-Abelian $SU(2)$ symmetry imposes three physical constraints absent in Abelian $U(1)$ runs:

1. **Isotropic Hamiltonian requirement:** interactions must be rotationally invariant ($\mathbf S_i \cdot \mathbf S_j$, spin-symmetric hopping); magnetic fields or XXZ anisotropy break $SU(2)$ down to $U(1)$ or $\mathbb Z_2$.
2. **Singlet initial-state admissibility:** an $SU(2)$-symmetric MPS with trivial ($j = 0$) vacuum boundaries (`"SLeft"`, `"SRight"`) represents an exact $S_{\mathrm{tot}} = 0$ eigenstate. Product states in the $S^z$ basis—specifically the antiferromagnetic Néel state $|\uparrow\downarrow\uparrow\downarrow\dots\rangle$ used across Chapters 6–11 and A3—conserve $S^z_{\mathrm{tot}} = 0$ under $U(1)$ **but break $SU(2)$**, spanning $S_{\mathrm{tot}} = 0, 1, \dots, L/2$, and cannot be encoded as a single $S_{\mathrm{tot}} = 0$ MPS. Valid $SU(2)$ trajectories must start from genuine singlets such as a nearest-neighbour singlet-dimer product $\bigotimes_{k=1}^{L/2}\frac{|\uparrow\downarrow\rangle - |\downarrow\uparrow\rangle}{\sqrt 2}$ (inter-dimer $\chi_{SU(2)} = 1$ with $j=0$; intra-dimer $\chi_{SU(2)} = 1$ with $j = 1/2$, i.e. $\chi_{U(1)} = 2$).
3. **Sector-restricted spectral width and oracle parity:** restricting to $S_{\mathrm{tot}} = 0$ preserves the even-$L$ antiferromagnetic ground state $|E_0\rangle$ while excluding higher-spin extrema (such as the $S_{\mathrm{tot}} = L/2$ ferromagnetic state), narrowing the active bandwidth to $\Lambda_{S=0} < \Lambda_{\mathrm{full}}$. Exact step-by-step verification against the Abelian `ITensorMPS` oracle therefore requires initialising both engines in the exact same singlet initial state.

## 2. `Telum.jl` Symmetry Protection Internals (`1e3109c`)

Unlike `ITensors.jl`'s runtime `SymmetryStyle` and flat `BlockSparseTensor` storage (Chapter 8, §1), `Telum.jl` enforces product Abelian and non-Abelian representation theory (`Z`, `U1`, `SU`, `SO`, `Sp` coupled to `LurCGT.jl`) through a **Structure-of-Arrays (SoA)** container `TLArray <: AbstractArray{T, QD}` (`src/TLArray.jl:454-541`, superseding an older row-oriented layout still described in `Telum.jl`'s quick-reference doc):

```julia
struct TLArray{T, QD, N, RD, QT, PS<:ProductSymm, M, RMT<:AbstractArray{T, RD}} <:
       AbstractTLArray{T, QD, N, RD, QT, PS, M, RMT}
    qlabels::Vector{NTuple{QD, QT}}            # physical leg irrep labels per sector
    wmatdata::Vector{Float64}                  # flat arena of non-Abelian OM w-matrices
    wmatinfo::Vector{WMatInfo{M}}              # M = n_nonabelian_symmetries(PS) slices
    RMTs::Vector{RMT}                          # rank RD = QD + N reduced matrix tensors
    isdefined::BitVector
    iszero::BitVector
    inds::NTuple{QD, TLIndex}                  # leg metadata (no unique ID)
    spaces::NTuple{QD, Vector{Tuple{QT, Int}}} # cached sorted (qlabel, RMT_dim) per leg
end
```

Five architectural invariants govern numerical linear algebra on `TLArray`:

1. **Compile-time symmetry group safety:** `PS<:ProductSymm`, the factor count `N`, the sector tuple type `QT`, and the non-Abelian count `M` are **type parameters**. Contracting or adding tensors with incompatible symmetry groups fails immediately at Julia method dispatch or explicit symmetry-tuple checks (`sum_tlarray.jl:659-663`, `contract.jl:1646`).
2. **Zero w-matrix overhead for Abelian factors:** `M = n_nonabelian_symmetries(PS)` (`TLArray.jl:46-79, 484`). Abelian factors (`U1`, `Z`) allocate no arena slots in `wmatdata`; `sector_wmat` returns a trivial $1\times 1$ unit matrix on demand.
3. **Wigner–Eckart rank invariant (`RD = QD + N`):** every reduced matrix tensor (`RMT`) has rank `QD + N`—the first `QD` axes store reduced multiplet multiplicities (matching `spaces`), and the trailing `N` axes store **outer-multiplicity (OM)** dimensions ($1$ for Abelian factors, potentially $> 1$ for higher-rank groups such as $SU(3)$).
4. **Unit-Frobenius CGT normalisation (QSpace convention):** every Clebsch–Gordan tensor in `LurCGT` is normalised to $\|C\|_F = 1$ with orthonormal w-matrix columns. Consequently, for any rank-2 diagonal or identity sector on irrep $q$ of dimension $d_q = \prod_n \dim(S_n, q_n)$, `Telum.jl` scales the stored RMT by $\sqrt{d_q}$ (`get1jtensor.jl:66`, `svd.jl:1806-1808`), so `norm(q) = sqrt(sum(sum(abs2, rmt) for nonzero sectors))` (`TLArray.jl:2461`) equals the dense Frobenius norm identically without explicit $d_q$ reweighting.
5. **Lazy views (`TLArrayView`):** `conj(q)` / `q'`, `fac * q`, and `permutedims` return a single-layer `TLArrayView` storing `(arr, conj, scale, perm, wmatdata, wmatinfo)` (`TLArray.jl:532-541`), avoiding RMT copies while eagerly transforming the small w-matrix metadata.

## 3. Index Semantics, Algebraic Closure, and Arrow Flipping

`TLIndex` (`src/TLArray.jl:229-349`) stores `(itags::Itag, dir::Char, plev::Int, lock::Int, dual::Bool)` with `'+'` incoming and `'-'` outgoing, implementing an **exact inversion** of `ITensors.Index` equality (Chapter 8, §1):

- **`ITensors.Index`:** carries a random `UInt64` `id`; `==` compares `(id, plev, tags)` and **ignores `dir`**, so `i == dag(i)` is `true`.
- **`Telum.TLIndex`:** has **no unique `id`**; `==` compares `(itags, dir, plev, dual)` and **ignores `lock`**, so opposite arrows are **never equal** (`idx != change_dir(idx)`). Within a tensor, `_check_unique_inds` forbids duplicate tagged indices (`TLArray.jl:428-435`) and forces untagged legs to carry `lock == 0` (`TLArray.jl:418-424`).

**No `setindex!` — symmetry by algebraic closure.** `Telum.jl` defines **no `Base.setindex!` on `TLArray`** anywhere in `src/`. Individual tensor entries cannot be mutated: all user tensors descend by algebraic closure from validated generators (`getLocalSpace` via `LurCGT.decompose_space` / `decompose_irop`, `getvac`, `getIdentity` via `LurCGT.getNsave_validout`, `get1jtensor` via `LurCGT.get_dualq`, `empty_tlarray`).

**Single-leg arrow flipping requires 1j tensors (`legflip`).** In Abelian `ITensors`, `dag(i)` simply negates `dir`. In a non-Abelian library, reversing one leg replaces irrep $q$ by its **dual irrep** $q^*$ (`get_dualq`) and introduces Frobenius–Schur phases (e.g. the antisymmetric $2\times 2$ $\epsilon$-tensor for half-integer $SU(2)$ spins). Metadata replacement `TLArray(q, inds)` therefore asserts unchanged `dir` on every leg (`TLArray.jl:1113`). Reversing a single leg requires `legflip(q, leg)`, which contracts with the rank-2 **1j tensor** `get1jtensor(q, leg)` (`get1jtensor.jl:43-81`), mapping $q \mapsto q^*$, toggling `dual`, flipping `dir`, and scaling the diagonal RMT by $\sqrt{d_q}$. Flipping **all** legs simultaneously is handled lazily by `conj(q)` / `q'`, which transforms w-matrices via `LurCGT.getNsave_Conjperm`.

## 4. Contraction Guards, Algebraic Operations, and CGTSVD Semantics

**Contraction (`Base.:*` vs. `contract`) and X-symbol pruning.** `Telum.jl` exposes two contraction entry points with distinct guard profiles (`src/contract.jl:994-1035, 1645-1855`):
- **`Base.:*` silent space-mismatch hazard (`contract.jl:1011-1015`):** `q1 * q2` filters candidate leg pairs by `(idx1 == change_dir(idx2)) && lock == 0 && spaces1[i] == spaces2[j]`. Because space equality sits inside the *filter* rather than an assertion, two legs with identical `(itags, plev, dual)` and opposite `dir` but **unequal** sector spaces are **silently skipped** whenever any other leg pair matches. Explicit `contract(q1, legs1, q2, legs2; verify_legs = true)` asserts opposite `dir`, matching `itags`, `dual`, and `spaces` directly (note that `verify_legs` does not assert `plev` or `lock == 0`, permitting explicit contraction of locked legs).
- **Two-stage non-Abelian contraction:** matched sectors are paired (`_possible_pair_table`), then each non-Abelian factor queries `LurCGT.getNsave_Xsymbol` (`contract.jl:1431`), caches vanishing fusions in `impossible_sets` (`contract.jl:1340-1365, 1456`), and skips symmetry-forbidden output sectors before any RMT BLAS matmul executes.

**Addition (`+`) and sector-merging direct sum (`oplus`).**
- Binary addition (`src/sum_tlarray.jl:24-45, 650-699`) validates identical symmetry parameters, auto-permutes legs to match `(TLIndex, spaces)`, and merges w-matrices on shared sectors via **QR compression** (`_sum_prepare_wmat_slot`) so outer-multiplicity spaces never inflate redundantly. Scalar shift `q ± x` (`TLArray.jl:2431-2441`) is restricted to rank-2 operators with one `'+'` leg, one `'-'` leg, and identical `spaces`.
- Direct sum `oplus` (`TLArray.jl:2606-2715`) requires matching `(itags, dir, plev, lock)` while intentionally ignoring `dual` (`_qindex_match_for_oplus`), verifies equal `spaces` on non-oplus legs, and **merges equal qlabel sectors** by summing `RMT_dim` (`_sum_splists_many`)—avoiding `ITensors.directsum`'s raw `vcat` duplication (Chapter 8, §2).

**CGTSVD and truncation semantic mismatch (`src/svd.jl`).** `svd` splits legs via `LurCGT.getNsave_CGTSVD` into bond irrep classes $q$, runs dense `svd(mat; full = false)` on each reduced block, and rescales `F.U .* sqrt(dimq)`, `F.S ./ sqrt(dimq)`, `F.Vt .* sqrt(dimq)` (`svd.jl:1588-1595`). Thus `result.S[j]` is the **per-state** singular value $\sigma_j$ shared across all $d_q = \text{dimq}$ degenerate states of multiplet $q$, whereas `_build_svd_cgtsvd_S` multiplies back by $\sqrt{d_q}$ when building `S::TLArray` (`svd.jl:1806-1808`) to preserve the unit-Frobenius RMT norm. Three traps separate `Telum.svd` from `ITensors.svd`:

1. **Amplitude ratio vs. discarded squared weight (`svd.jl:1655-1750`):** `Telum.jl`'s native `cutoff` drops singular values with $\sigma \le \texttt{cutoff}\cdot\sigma_{\max}$ (a relative **amplitude ratio**), *not* `ITensors`' relative discarded squared weight (Chapter 2, Eq. (11)).
2. **Multiplet count vs. state count:** `Nkeep` caps kept **multiplets**, not total Hilbert-space states.
3. **Exact parity via `get_lists = true` and upstream caveat:** passing `get_lists = true` returns `kept_list` and `trunc_list` containing exact 4-tuples `(sv::Float64, degeneracy::Int, sector::QT, full_index::Int)` (`svd.jl:1738-1748`), allowing exact ITensor-equivalent discarded weight to be computed without modifying `Telum.jl`:
   $$
   \epsilon_{\mathrm{disc}} = \frac{\sum_{(s, d_q, \cdot, \cdot)\in\mathrm{trunc}} d_q\, s^2}{\sum_{(s, d_q, \cdot, \cdot)\in\mathrm{kept}\cup\mathrm{trunc}} d_q\, s^2}.
   \tag{4}
   $$
   Upstream `src/svd.jl:44` still flags truncation testing as incomplete (`not rigorous yet`), requiring local parity tests before production reliance. Bond arrows follow `U` outgoing `'-'`, `S` two incoming `'+'`, and `Vd` outgoing `'-'` with `dual_bond_splist` (`svd.jl:1992-2025`). Rank-2 `eigen` (`src/eig.jl:137-154`) similarly enforces opposite arrows, equal `spaces`, and sector-local `discard_eigen`.

**Fermionic statistics and multithreading.** `Telum.jl` has **no automatic fermionic sign layer** comparable to `ITensors.enable_auto_fermion()` (Chapter 8, §4); `Fermion.jl` and `FermionS.jl` export explicit Jordan–Wigner parity `q.Z` (`Fermion.jl:254`) attached manually in fermionic MPOs ([[docs/appendix-b-nonabelian-mpo.md]], §2). For parallelism, `Telum.jl` has no block-level Julia task scheduler; instead it passes `Threads.nthreads()` directly to `HPTT_jll` tensor transpositions (`contract.jl:15,45`, `svd.jl:1353,1370`) alongside BLAS/MKL (with `using MKL` falling back cleanly to OpenBLAS on Apple Silicon while `HPTT_jll` runs natively).

## 5. Side-by-Side Comparison Matrix (`ITensors.jl` vs. `Telum.jl`)

| dimension | `ITensors.jl 0.9.32` / `ITensorMPS 0.4.2` | `Telum.jl 0.2.0` (`1e3109c`) |
|---|---|---|
| **Symmetry class** | Abelian only ($U(1)$, $\mathbb Z_n$; $\le 4$ named charges) | Product Abelian + non-Abelian (`Z`, `U1`, `SU`, `SO`, `Sp` via `LurCGT.jl`) |
| **Mathematical core** | Additive flux $\sum_n \mathrm{dir}(i_n)q_n = \varphi$ | Wigner–Eckart: CGT fusion trees + OM `wmat` + `RMT` |
| **Storage layout** | `BlockSparseTensor` (flat data + `BlockOffsets`) | SoA `TLArray <: AbstractArray{T,QD}` (`wmat` for non-Abelian only) |
| **Symmetry checking** | Runtime `SymmetryStyle` (`HasQNs`/`NonQN`) | Compile-time `ProductSymm{Syms}` type parameter |
| **Index identity** | Unique `UInt64` `id`; `==` ignores `dir` | **No unique `id`**; `==` compares `(itags, dir, plev, dual)`, ignores `lock` |
| **Arrow convention** | `In = -1`, `Out = +1`, `Neither = 0` | `'+'` incoming, `'-'` outgoing (always directed) |
| **Single-leg flip** | Free metadata copy `dag(i)` | Forbidden in metadata; requires `legflip` with 1j tensor `get1jtensor` ($q\mapsto q^*$) |
| **Full conjugation** | `dag(T)` (flips arrows + optional auto-fermion signs) | Lazy `TLArrayView` `q'` (`getNsave_Conjperm` on w-matrices) |
| **Element mutation** | `setindex!` guarded by flux check | **Absent**; symmetry enforced by algebraic closure from generators |
| **Contraction guards** | Opposite `dir` on shared IDs; errors on mismatch | `A * B` **silently skips** space-mismatched legs; `contract(...; verify_legs=true)` asserts dir/itags/dual/spaces |
| **Addition (`A + B`)** | Same indices and same arrows (`_map!!`) | Auto-permutes to match `(TLIndex, spaces)`; QR-compresses OM w-matrices |
| **Direct sum** | `directsum` requires same `dir`; `vcat` without merging duplicate QNs | `oplus` matches `(itags, dir, plev, lock)` (ignores `dual`); **merges** equal qlabel sectors |
| **SVD & truncation** | Per-block SVD; global **discarded weight** (`cutoff`) & **state** `maxdim`; block QR/eigen | Per-class CGTSVD; **amplitude ratio** $\sigma > \texttt{cutoff}\cdot\sigma_{\max}$ & **multiplet** `Nkeep`; `get_lists=true` for (4) |
| **Fermions** | Opt-in `enable_auto_fermion()` (negative-modulus QNs) | Explicit Jordan–Wigner `q.Z` (no auto-fermion layer) |
| **MPS / MPO sector** | Built-in `MPS`/`MPO`; total charge sits on site `N` / ortho centre | `Vector{TLArray}`; sector fixed by trivial boundary leg (`getvac`/`zero_qlabels`) |
| **Multithreading** | Opt-in `enable_threaded_blocksparse()` (slow for $\chi \le 200$) + Strided + BLAS | `Threads.nthreads()` to `HPTT_jll` transpositions + BLAS/MKL |

## 6. Concrete Porting Architecture and Verification Gates

Mapping Chapters 6–8, 10, A1, and A2 onto `Telum.jl` imposes six concrete engineering requirements (`../imaginary_time_evo/ref/telum_symmetry_comparison.md`, §4):

1. **Strict tag/lock hygiene in `TelumLinsolver`:** because `TLIndex` has no unique IDs, $|x\rangle$ and $|b\rangle$ would collide inside moving-basis overlap environments $(L_b^{[i]}, R_b^{[i+1]})$ (Chapter 6, §3) if they shared `"SB,$k"` bond tags. Assign disjoint bond namespaces (e.g. `"BB,$k"` vs. `"SB,$k"`, or prime level `1` on $|b\rangle$'s bonds) and use explicit `contract(...; verify_legs = true)` so unequal intermediate bond spaces are never silently skipped by `Base.:*`.
2. **Exact discarded-weight parity wrapper:** implement a thin CGTSVD truncation helper using `get_lists = true` and (4) to match `ITensorMPS` `cutoff` semantics across Abelian-vs-non-Abelian oracle comparisons.
3. **Cleaner MPS addition via `oplus`:** once every MPS tensor follows a uniform arrow convention (`'+'` left, `'-'` right), `oplus` adds MPS states and merges equal qlabel sectors automatically—removing the opposing-arrow `directsum` obstruction of Chapter 8 (§2).
4. **Singlet boundaries and trivial-sector Stage-MPO:** enforce `zero_qlabels` ($S_{\mathrm{tot}} = 0$) boundaries with a singlet-dimer initial state; assign the Stage site the single trivial sector `[(zero_qlabels, p)]` ($d_0 = 1$) and build the $(D+1)$-bond Stage-MPO algebraically via `oplus` and outer products without `setindex!` ([[docs/appendix-b-nonabelian-mpo.md]], §3).
5. **`KrylovKit` / `VectorInterface.jl` `AbstractArray` dispatch hazard:** because `AbstractTLArray <: AbstractArray{T, QD}` (`TLArray.jl:454`), default `VectorInterface` fallbacks dispatch to element-wise `getindex` / `setindex!` / `similar`—which breaks silently or crashes because `q[i]` slices **sector `i`**, not dense tensor entry `i`. A dedicated `VectorInterface` implementation dispatching on `AbstractTLArray` (or porting `gmres_solve` from `../imaginary_time_evo/ref/custom_linsolver.jl`) is mandatory before calling `KrylovKit.linsolve`.
6. **Three promotion gates before moving into the verified monograph core:** (i) step-by-step fidelity parity against the Abelian `ITensorMPS` oracle from an identical singlet-dimer initial state at small $L$; (ii) empirical measurement of the crossover $\chi$ where $\bar d_{\mathrm{mult}}^3$ compression overcomes Clebsch–Gordan metadata overhead; and (iii) direct global residual checks matching Chapter A3's three-pillar protocol. Above the tensor layer, tridiagonal $\tilde S = V^{-1}S$, Radau IIA, `:auto` initial guesses, hybrid 2-site/1-site sweeps, and `:hw` / `:modal` endpoints (Chapters 10 and A2) carry over unchanged.

---

**Links:** [[docs/A3-synthesis.md]] · [[docs/06-mps-geometry.md]] · [[docs/08-abelian-symmetry.md]] · [[docs/10-dmrg-linsolve.md]] · [[docs/appendix-b-nonabelian-mpo.md]] · [[000_Index_MOC.md]]
