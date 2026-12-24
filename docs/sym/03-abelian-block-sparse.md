---
title: "Abelian symmetry protection and block-sparse tensor linear algebra"
tags:
  - method/mps
  - concept/symmetry
  - concept/block-sparse
  - concept/truncation
  - track/sym
source: "ITensors 0.9.32; ITensorMPS 0.4.2; NDTensors 0.4.32"
status: final
sr: passed
sr_basis: "6735e42@docs/08-abelian-symmetry.md"
series: "TNs supplement"
track: "sym"
id: "sym-03"
aliases: ["sym-03"]
requires: ["nla-02", "nla-04", "tn-01", "tn-02"]
---

*Track Sym, sym-03 — Structural Abelian symmetry enforcement in `ITensors.jl` and `ITensorMPS.jl`. nla-04 noted that commuting charges block-diagonalise Hermitian operators, and tn-01 introduced MPS/MPO gauge and dual environments. This chapter audits the block-sparse algebra underneath QN-conserving sweeps: directional flux conservation, arrow-guarded contractions and overlap environments, per-sector SVD and multiplet protection, MPS/MPO flux localisation and fermionic grading, trivial-charge auxiliary indices, cancellation in compressed MPS sums under a relative cutoff, and block-sparse multithreading overhead on fragmented small bonds and the `removeqns` defect.*

> [!note] Where this chapter sits
> nla-04, §3 showed that a conserved charge block-diagonalises a Hermitian operator. This chapter shows how a tensor library turns that into storage: block-sparse tensors whose blocks are ordinary dense matrices, so every result of Track NLA applies block by block. sym-04 generalises the construction to non-Abelian multiplets, where the blocks acquire weights.

# Abelian symmetry protection and block-sparse tensor linear algebra

## 1. How does a block-sparse tensor encode a conserved charge?

Symmetry protection in `ITensors 0.9.32` is structural, enforced by the block-sparse tensor type rather than by post-hoc numerical projection. It covers commuting Abelian symmetries ($U(1)$ integer charges and $\mathbb Z_m$ modular charges, up to `maxQNs = 4` named components per `QN`):

- **`QN` and `QNVal`:** each component carries `(name, val, modulus)`. Modulus `1` denotes an additive $U(1)$ charge (e.g. `QN("Sz", ±1)`), modulus $m > 1$ denotes $\mathbb Z_m$ arithmetic (`QN("SzParity", 1, 2)`), and a negative modulus marks a fermionic charge (`QN("Nf", n, -1)`).
- **`QNIndex` and direction-blind equality:** an `Index` carries `(id::UInt64, space, dir::Arrow, tags, plev)`, where `space` is `Vector{Pair{QN, Int}}` and `dir` is `In = -1`, `Out = +1`, or `Neither = 0`. Crucially, `Index` equality compares `(id, plev, tags)` and ignores `dir`: `s[1] == dag(s[1])` evaluates to `true` even though `dir(s[1]) = Out` and `dir(dag(s[1])) = In` (`checks/output/sym/03-abelian-block-sparse.txt`, §1). Direction is validated separately on every tensor operation.
- **Directional flux conservation:** the flux of block $b$ on index $i$ is $\varphi(i, b) = \mathrm{dir}(i)\,\mathrm{qn}(i, b)$, and the flux of a tensor block $\mathbf b = (b_1, \dots, b_N)$ is

$$
\varphi(\mathbf b) = \sum_{n=1}^{N} \mathrm{dir}(i_n)\,\mathrm{qn}(i_n, b_n).
\tag{1}
$$

Every non-zero block of a valid block-sparse `ITensor` shares one constant flux `flux(T)` (verified by `checkflux(T)`). Calling `ITensor(QN(), inds...)` pre-allocates all zero-flux blocks (and errors if none exist, `ITensors/src/qn/qnitensor.jl:158-166`), whereas `ITensor(inds::QNIndices)` returns an `emptyITensor` (`nnzblocks = 0`, `flux === nothing`) whose flux is fixed dynamically by its first `setindex!` write. All symmetry-forbidden blocks are structurally absent from storage (`nzblocks(T)`), so neither contractions nor decompositions ever touch forbidden amplitudes.

## 2. Which operations does the library guard, and how?

Five runtime checks enforce algebraic closure across tensor operations:

| operation | enforced rule | verified consequence (`checks/output/sym/03-abelian-block-sparse.txt`, §2) |
|---|---|---|
| contraction `A * B` | shared QN indices must have **opposite arrows** (`dir(i) == -dir(j)`) | `x[1] * conj(b[1])` rejected (same arrow) |
| binary `A + B`, `A - B`, `axpy!` | all matching indices must have **same arrows** (unary `α * A` has one tensor) | `Θ - b_eff_qn` succeeds iff arrows align |
| `directsum(i, j)` | both indices must have **same direction**; concatenates via `vcat` without merging duplicate QNs | `directsum(s1, dag(s1))` rejected; `+(ψ, ψ; alg="directsum")` succeeds, whereas `+(ψ, apply(H, ψ); alg="directsum")` fails when link arrows oppose (`In` vs. `Out`) |
| `setindex!` | target block flux must equal `flux(T)` | wrong-flux write throws hard error, never silent zero |
| `SymmetryStyle` trait | `HasQNs()` vs. `NonQN()` dispatches dense vs. block-sparse paths | `symmetrystyle(ψ) == HasQNs()` |

**Two immediate consequences for the source solvers:**

1. **Overlap-environment arrows.** Forming the projected right-hand side $b_{\mathrm{loc}} = P^*|b\rangle$ in tn-01 (§3) contracts ket tensors $x^{[j]}$ with conjugated fixed target tensors $b^{[j]}$. On dense tensors, plain `conj(b[j])` works; on QN tensors it leaves arrows unchanged and fails contraction immediately. Priming only the virtual link and applying `dag`—`Lb = Lb * x[j] * dag(prime(b[j], "Link"))`, followed by an outer `dag(...)` on the assembled two-site contraction—opposes every contracted arrow while returning $b_{\mathrm{eff}}$ with the identical open arrows as $\Theta$, allowing `Θ - b_eff` inside GMRES with exact overlap parity $|\langle x|b\rangle - \langle\Theta|b_{\mathrm{eff}}\rangle| = 0.00$ (`checks/output/sym/03-abelian-block-sparse.txt`, §2).
2. **Why shifted right-hand sides fall back to `alg = "densitymatrix"`.** Contrary to informal folklore, `+(ψ₁, ψ₂; alg = "directsum")` *does* work on QN MPSs whenever both inputs carry identical bond-arrow orientations (verified on `+(ψ, ψ; alg = "directsum")`). It fails for a right-hand side such as $(a\hat I - c\hat H)|\psi\rangle$ because `ψ` and `Hψ = apply(H, ψ; alg = "densitymatrix")` can carry opposite link directions (`In` vs. `Out` on bond 1), forcing the fallback to density-matrix addition (§5.2).

## 3. What do decompositions and truncation look like block by block?

Block-sparse factorisations operate strictly within non-zero symmetry blocks without dense expansion:

- **Block-sparse SVD (`svd(::BlockSparseTensor)`):** runs dense SVD $T_b = U_b S_b V_b^*$ on each non-zero block $b$, pools all squared singular values $\{s_{b,k}^2\}$ globally to determine the discarded-weight threshold `docut` (nla-02, Eq. (11)), and retains per-block rank

$$
r_b = \#\{k : s_{b,k}^2 > \texttt{docut}\},
\tag{2}
$$

dropping any block with $r_b = 0$ and building the new virtual bond index exclusively from the kept sectors. Consequently, truncation and gauge moves can remove whole sectors or shrink block ranks, but structurally cannot mix or leak amplitude across QN sectors.
- **`factorize` and `combiner`:** as audited in nla-02 (§6), untruncated `factorize` dispatches to block-sparse QR (`NDTensors.qx`), `cutoff <= 1e-12` dispatches to block-sparse `"svd"`, and `cutoff > 1e-12` dispatches to `"eigen"`. Index grouping via `combiner(inds::QNIndices)` forms the tensor product of QN spaces and merges equal-QN blocks (e.g. combining two $S = 1/2$ sites yields 3 merged blocks: `Sz = -2 => 1`, `Sz = 0 => 2`, `Sz = +2 => 1`).

**Multiplet slicing vs. sector protection.** nla-02 (§5.1) showed that slicing *inside* a degenerate multiplet ($\delta = \sigma_k - \sigma_{k+1} = 0$) amplifies $O(10^{-16})$ roundoff to $O(\sqrt{\texttt{cutoff}})$. On an $N = 8$ singlet-dimer state evolved by two steps of $(\hat I - 0.15\hat H)$ (`checks/output/sym/03-abelian-block-sparse.txt`, §3), perturbing the dense centre two-site tensor by two independent $O(10^{-15})$ perturbations and cutting inside an exact degenerate multiplet (`maxdim = 2`, $\sigma_2 = 4.706\times 10^{-2}$) yields $\|\Delta\Theta\|_F = 6.552\times 10^{-2}$ (a $13$-order jump!). By contrast, keeping complete symmetry blocks under QN block-sparse SVD at `cutoff = 1e-14` (without cutting inside the multiplet) holds $\|\Delta\Theta\|_F = 6.860\times 10^{-15}$ with exact `flux = QN("Sz", 0)`—note that this contrasts an intra-multiplet `maxdim = 2` cut against an unsplit QN run rather than a like-for-like `maxdim = 2` truncation (where QN avoids splitting a 3-way tied triplet only by dropping the entire triplet to $\chi = 1$). Abelian $U(1)$ still allows intra-$S^z$ multiplet slicing when multiple $SU(2)$ total-spin multiplets share the same $S^z$ sector; full multiplet indivisibility requires non-Abelian $SU(2)$ (sym-04).

## 4. Where does the total charge live in an MPS, and how are fermions handled?

In a QN MPS, virtual bond $j$ appears as `l[j]` in site $j$ and `dag(l[j])` in site $j + 1$, giving opposite arrows on every contraction. For a product state `MPS(sites, states)`, cumulative left charges fix each bond sector:

$$
Q_j = \sum_{k=1}^{j} q_k,
\qquad
\varphi(T_j) = \mathrm{dir}(a_{j-1})\,\mathrm{qn}(a_{j-1}) + \mathrm{dir}(s_j)\,\mathrm{qn}(s_j) + \mathrm{dir}(a_j)\,\mathrm{qn}(a_j) = 0 \quad (j < N).
\tag{3}
$$

Two properties follow directly (`checks/output/sym/03-abelian-block-sparse.txt`, §1–§2):
1. **Where total flux $Q_{\mathrm{tot}}$ resides.** Every site tensor has `flux(T_j) = QN()` *only* when $Q_{\mathrm{tot}} = 0$ (e.g. the even-$N$ Néel state). When $Q_{\mathrm{tot}} \ne 0$ (verified on `["Up","Up","Up","Dn"]`, $Q_{\mathrm{tot}} = \mathrm{QN}(\text{"Sz"}, 2)$), sites `1..N-1` have zero flux while site `N` holds $Q_{\mathrm{tot}}$; calling `orthogonalize!(ψ, c)` moves $Q_{\mathrm{tot}}$ strictly onto the orthogonality centre `ψ[c]`, and `flux(ψ)` sums over the orthogonality region.
2. **Fixed-sector states and `random_mps`.** Because each bond sector locks a definite charge partition, a single QN MPS cannot superpose different total-charge sectors. Consequently `random_mps(sites; linkdims = 3)` throws `"initial state required"` until a reference product state fixes $Q_{\mathrm{tot}}$, after which `randomizeMPS!` grows symmetry-allowed link sectors via zero-flux two-site unitaries (`randomU`).

For a QN MPO, site $j$ carries `(dag(l[j-1]), dag(s_j), s_j', l[j])`: the `In` unprimed ket leg `dag(s_j)` opposes the `Out` site leg of the MPS, and `s_j'` returns the `Out` bra leg.

**Fermionic grading.** Fermionic anticommutation signs are decoupled from the Abelian block structure via negative-modulus QNs (`Electron` sites carry `QN(("Nf", n, -1), ("Sz", ±1))`, verified in §6). `fparity(qn)` sums fermionic charges mod 2, and `NDTensors.permfactor` computes parity-odd permutation signs—but only when `ITensors.enable_auto_fermion()` or `with_auto_fermion()` is turned on; `using_auto_fermion()` defaults to `false`, leaving spin chains unaffected and requiring `Op("F", n)` Jordan–Wigner strings in standard fermionic MPOs (tn-02, §2).

## 5. Which runtime pitfalls remain?

### 5.1 How does an auxiliary index stay block-sparse?

Extending a block-sparse solver to an auxiliary-leg Kronecker-sum operator (tn-01, §5.1) without losing block sparsity relies on three low-level `ITensors` invariants:

1. **Trivial-charge auxiliary space:** the $p$ auxiliary components carry no physical symmetry charge, so the auxiliary index is built as `Index([QN() => p], "Aux"; dir = ITensors.Out)` and the boundary MPO link as `Index([QN() => 2], "Link,aux"; dir = ITensors.Out)`.
2. **Insertion-order preservation in the block MPO:** each physical link is built as `Index(vcat([QN() => 1], space(aH)), "Link,l=$j"; dir = dir(aH))`. Because `Index(::QNBlocks)` stores blocks in exact insertion order without merging duplicate QNs, the prepended identity channel remains permanently at index `1` and Hamiltonian channel `a` at `1 + a`.
3. **Zero-skipping `setindex!` and arrow-consistent slicing:** every assignment into `ITensor(QN(), inds...)` is guarded with `iszero(val) || ...` so forbidden blocks are never written; extracting component $m$ contracts `onehot(dag(t) => m)` to oppose the auxiliary index's `Out` arrow.

### 5.2 Why can a compressed MPS sum lose most of its signal?

Because opposing link arrows can force an MPS sum $|\psi_1\rangle+|\psi_2\rangle$ onto `alg = "densitymatrix"` (§2), `ITensorMPS` builds each bond reduced density matrix as an incoherent sum $\rho = \operatorname{Tr}_L(\rho_1)+\operatorname{Tr}_L(\rho_2)$, without the cross terms that encode cancellation between the summands. Its trace is $\|\psi_1\|^2+\|\psi_2\|^2$, not $\|\psi_1+\psi_2\|^2$. A relative discarded-weight threshold $\epsilon_{\mathrm{disc}} = \texttt{cutoff}$ is applied to that inflated trace, so the fraction of the true sum that truncation may discard is

$$
\frac{\epsilon_{\mathrm{disc}}\bigl(\|\psi_1\|^2+\|\psi_2\|^2\bigr)}{\|\psi_1+\psi_2\|^2}.
\tag{4}
$$

When the summands are large and nearly cancel, (4) can approach or exceed one even at a tight `cutoff`, and the lost fraction does not shrink with the size of the summands. Tightening `cutoff` by the trace ratio only treats the symptom; the cure is to avoid forming the cancelling pair at all, for example by absorbing a large scalar offset into the operator's MPO instead of adding it as a separate term (tn-02, §5).

### 5.3 Why can block-sparse threading slow small bonds down?

Three operational pitfalls govern QN performance and interoperability in `ITensors 0.9.32` / `ITensorMPS 0.4.2`:

1. **Block-sparse multithreading overhead on fragmented small bonds:** on a 1D $U(1)$ chain, a moderate bond dimension fragments into small per-sector blocks—for example, the $N = 12$ centre bond of total dimension `29` splits into 5 $S^z$ sectors with dimensions `[2, 7, 11, 7, 2]` (`max block = 11`, `checks/output/sym/03-abelian-block-sparse.txt`, §6), and even near $\chi \approx 200$ individual blocks typically remain $\chi_b \lesssim 50$. Because `ITensors.enable_threaded_blocksparse()` dispatches Julia task synchronisation across these small blocks, scheduling overhead can outweigh BLAS parallelism and slow contractions down relative to sequential block-sparse execution. This core transcript records per-sector block sizes only and includes no wall-clock timings; on small-block 1D chains, keep block-sparse threading disabled (`BLAS.set_num_threads(1)`, `NDTensors.Strided.disable_threads()`, no `enable_threaded_blocksparse()`) unless a direct wall-clock benchmark on the target bond profile shows a speedup.
2. **Serialization cache incompatibility:** reusing a dense checkpoint inside a QN run fails because `replace_siteinds` swaps site legs while leaving dense link indices; callers must verify `hasqns(cached) == conserve_qns`.
3. **Upstream `ITensorMPS.removeqns(::MPS)` namespace bug (v0.4.2):** `ITensorMPS/src/abstractmps.jl:2406` calls `ITensorMPS.removeqns` recursively instead of `ITensors.removeqns(::ITensor)`, throwing `MethodError` (reproduced in §6). Converting a QN MPS to dense requires `MPS([dense(T) for T in ψ])`, which succeeds cleanly with `hasqns = false` and exact unit norm `1.000000`.

## 6. Checks

```bash
julia --project=checks checks/sym/03-abelian-block-sparse.jl > checks/output/sym/03-abelian-block-sparse.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script verifies `s[1] == dag(s[1])`, $Q_{\mathrm{tot}} = 2$ flux localisation moving from site `4` to site `2` under `orthogonalize!`, `setindex!`/`random_mps`/`directsum` rejection guards, opposing link arrows (`In` vs. `Out`) breaking `+(ψ, apply(H, ψ); alg = "directsum")`, QN overlap-environment arrow parity (`0.000000` vs. `conj` failure), $N=8$ dimer multiplet-slicing jump ($6.552\times 10^{-2}$ dense vs. $6.860\times 10^{-15}$ QN), $N=8, p=4$ trivial-charge auxiliary-leg parity ($|\Delta E| = 2.576\times 10^{-14}$, infidelity $2.220\times 10^{-16}$, centre bond `32 -> 28`), the $N=12$ extensive-offset cancellation benchmark for (4) (`1.058e-2`–`8.483e-3` unshifted across $\operatorname{Tr}(\rho) = 6082.3 \to 96.0$ vs. `2.166e-4` distributed shifted), negative-modulus `Electron` spaces (`using_auto_fermion() = false`), the `removeqns` `MethodError` vs. `dense(T)` (`norm = 1.000000`), and the $N=12$ sector fragmentation (`5` sectors, max block `11`). Transcript: `checks/output/sym/03-abelian-block-sparse.txt`.

## 7. Summary

- `ITensors.jl` enforces Abelian conservation structurally via flux-constant block-sparse storage (`nzblocks`), direction-blind `Index` equality paired with runtime arrow checks, and per-sector SVD/QR/`factorize` decompositions that cannot leak amplitude across sectors.
- Overlap environments in QN DMRG `linsolve` require `dag(prime(b[j], "Link"))` plus an outer `dag` rather than `conj(b[j])`, and `+(ψ, Hψ; alg = "directsum")` fails when link arrows oppose.
- Trivial-charge auxiliary indices keep auxiliary-leg Kronecker-sum operators block-sparse; they rely on `Index(::QNBlocks)` preserving exact block insertion order without merging, guarded `setindex!`, and `onehot(dag(t) => m)` slicing, cutting the $N=8, p=4$ centre bond `32 -> 28`.
- Incoherent QN `densitymatrix` addition applies a relative cutoff to $\|\psi_1\|^2+\|\psi_2\|^2$ rather than to $\|\psi_1+\psi_2\|^2$, so nearly cancelling summands lose the fraction (4) of their sum; absorbing large offsets into the MPO removes the cancellation at zero extra MPO rank (tn-02).
- Fragmented QN blocks on 1D chains ($N=12$ centre bond splits `29` into 5 sectors, max block `11`) mean task-scheduling overhead in `enable_threaded_blocksparse()` can outweigh parallelism on small bonds (core checks record sector sizes only, without wall-clock timings), and `ITensorMPS 0.4.2`'s `removeqns(::MPS)` requires the per-tensor `dense(T)` workaround.

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §1: `ITensors/src/lib/QuantumNumbers/src/qn.jl`
- §1: `ITensors/src/index.jl`
- §1: `ITensors/src/qn/flux.jl`
- §2: `ITensors/src/indexset.jl`, `itensor.jl`, `qn/qnindex.jl`, `qn/qnitensor.jl`, `symmetrystyle.jl`
- §2: `ITensorMPS/src/abstractmps.jl:1463-1495`
- §3: `NDTensors/src/blocksparse/linearalgebra.jl`
- §4: `ITensorMPS/src/mps.jl:347-370`, `abstractmps.jl:2362-2369`
- §4: `ITensorMPS/src/mpo.jl`
- §4: `ITensors/src/fermions/fermions.jl`
- §5.1: `ITensors/src/qn/qnindex.jl:128-133`
- §5.2: `abstractmps.jl:1424-1449`

---

**Links:** [[docs/tn/01-mps-geometry.md]] · [[docs/tn/02-mpo-compression.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/nla/02-svd.md]] · [[docs/nla/04-hermitian.md]] · [[docs/sym/04-nonabelian-sweep-stack.md]]
