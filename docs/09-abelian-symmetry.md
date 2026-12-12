---
title: "Abelian symmetry protection and block-sparse tensor linear algebra"
tags:
  - method/mps
  - concept/symmetry
  - concept/block-sparse
  - concept/truncation
  - review/part-iii
source: "imaginary_time_evo: ref/itensor_symmetry.md, ref/mps_solvers_and_stiffness.md, ref/custom_linsolver.md, src/trapezoid.jl, src/spectral.jl; ITensors 0.9.32; ITensorMPS 0.4.2; NDTensors 0.4.32"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "III"
chapters: "9"
---

*Part III, Chapter 9 — Structural Abelian symmetry enforcement in `ITensors.jl` and `ITensorMPS.jl`. Chapter 4 noted that commuting charges block-diagonalise Hermitian operators, and Chapter 8 introduced MPS/MPO gauge and dual environments. This chapter audits the block-sparse algebra underneath production QN runs: directional flux conservation, arrow-guarded contractions and overlap environments, per-sector SVD and multiplet protection, MPS/MPO flux localisation and fermionic grading, zero-charge `QN()` stage MPOs, the $c^2$-cancellation proof of unshifted-MPO `densitymatrix` error inversion, and the $\chi \le 200$ block-sparse multithreading anti-scaling and `removeqns` defects.*

# 9. Abelian symmetry protection and block-sparse tensor linear algebra

## 1. The Abelian QN data model and flux conservation

Symmetry protection in `ITensors 0.9.32` (`../imaginary_time_evo/ref/itensor_symmetry.md`, §1) is **structural**, enforced by the block-sparse tensor type rather than by post-hoc numerical projection. It covers commuting **Abelian** symmetries ($U(1)$ integer charges and $\mathbb Z_m$ modular charges, up to `maxQNs = 4` named components per `QN`):

- **`QN` and `QNVal` (`ITensors/src/lib/QuantumNumbers/src/qn.jl`):** each component carries `(name, val, modulus)`. Modulus `1` denotes an additive $U(1)$ charge (e.g. `QN("Sz", ±1)`), modulus $m > 1$ denotes $\mathbb Z_m$ arithmetic (`QN("SzParity", 1, 2)`), and a **negative** modulus marks a fermionic charge (`QN("Nf", n, -1)`).
- **`QNIndex` and direction-blind equality (`ITensors/src/index.jl`):** an `Index` carries `(id::UInt64, space, dir::Arrow, tags, plev)`, where `space` is `Vector{Pair{QN, Int}}` and `dir` is `In = -1`, `Out = +1`, or `Neither = 0`. Crucially, `Index` equality compares **`(id, plev, tags)` and ignores `dir`**: `s[1] == dag(s[1])` evaluates to `true` even though `dir(s[1]) = Out` and `dir(dag(s[1])) = In` (`checks/output/09-abelian-symmetry.txt`, §1). Direction is validated separately on every tensor operation.
- **Directional flux conservation (`ITensors/src/qn/flux.jl`):** the flux of block $b$ on index $i$ is $\varphi(i, b) = \mathrm{dir}(i)\,\mathrm{qn}(i, b)$, and the flux of a tensor block $\mathbf b = (b_1, \dots, b_N)$ is

$$
\varphi(\mathbf b) = \sum_{n=1}^{N} \mathrm{dir}(i_n)\,\mathrm{qn}(i_n, b_n).
\tag{1}
$$

Every non-zero block of a valid block-sparse `ITensor` shares one constant flux `flux(T)` (verified by `checkflux(T)`). Calling `ITensor(QN(), inds...)` pre-allocates all zero-flux blocks (and errors if none exist, `ITensors/src/qn/qnitensor.jl:158-166`), whereas `ITensor(inds::QNIndices)` returns an `emptyITensor` (`nnzblocks = 0`, `flux === nothing`) whose flux is fixed dynamically by its first `setindex!` write. All symmetry-forbidden blocks are **structurally absent** from storage (`nzblocks(T)`), so neither contractions nor decompositions ever touch forbidden amplitudes.

## 2. Structural protection rules and arrow algebra

Five runtime checks enforce algebraic closure across tensor operations (`ITensors/src/indexset.jl`, `itensor.jl`, `qn/qnindex.jl`, `qn/qnitensor.jl`, `symmetrystyle.jl`):

| operation | enforced rule | verified consequence (`checks/output/09-abelian-symmetry.txt`, §2) |
|---|---|---|
| contraction `A * B` | shared QN indices must have **opposite arrows** (`dir(i) == -dir(j)`) | `x[1] * conj(b[1])` rejected (same arrow) |
| binary `A + B`, `A - B`, `axpy!` | all matching indices must have **same arrows** (unary `α * A` has one tensor) | `Θ - b_eff_qn` succeeds iff arrows align |
| `directsum(i, j)` | both indices must have **same direction**; concatenates via `vcat` without merging duplicate QNs | `directsum(s1, dag(s1))` rejected; `+(ψ, ψ; alg="directsum")` succeeds, whereas `+(ψ, apply(H, ψ); alg="directsum")` fails when link arrows oppose (`In` vs. `Out`) |
| `setindex!` | target block flux must equal `flux(T)` | wrong-flux write throws hard error, never silent zero |
| `SymmetryStyle` trait | `HasQNs()` vs. `NonQN()` dispatches dense vs. block-sparse paths | `symmetrystyle(ψ) == HasQNs()` |

**Two immediate consequences for the source solvers:**

1. **Overlap-environment arrows (`ref/custom_linsolver.md`, §5.1).** Forming the projected right-hand side $b_{\mathrm{loc}} = P^*|b\rangle$ in Chapter 8 (§3) contracts ket tensors $x^{[j]}$ with conjugated fixed target tensors $b^{[j]}$. On dense tensors, plain `conj(b[j])` works; on QN tensors it leaves arrows unchanged and fails contraction immediately. Priming only the virtual link and applying `dag`—`Lb = Lb * x[j] * dag(prime(b[j], "Link"))`, followed by an outer `dag(...)` on the assembled two-site contraction—opposes every contracted arrow while returning $b_{\mathrm{eff}}$ with the **identical** open arrows as $\Theta$, allowing `Θ - b_eff` inside GMRES with exact overlap parity $|\langle x|b\rangle - \langle\Theta|b_{\mathrm{eff}}\rangle| = 0.00$ (`checks/output/09-abelian-symmetry.txt`, §2).
2. **Why `trapezoid_rhs` falls back to `alg = "densitymatrix"`.** Contrary to informal folklore, `+(ψ₁, ψ₂; alg = "directsum")` (`ITensorMPS/src/abstractmps.jl:1463-1495`) *does* work on QN MPSs whenever both inputs carry identical bond-arrow orientations (verified on `+(ψ, ψ; alg = "directsum")`). It fails specifically in `trapezoid_rhs` because `ψ` and `Hψ = apply(H, ψ; alg = "densitymatrix")` can carry opposite link directions (`In` vs. `Out` on bond 1), forcing the fallback to density-matrix addition (§5.2).

## 3. Block-sparse decompositions, truncation, and multiplet safety

Block-sparse factorisations operate strictly within non-zero symmetry blocks without dense expansion (`NDTensors/src/blocksparse/linearalgebra.jl`):

- **Block-sparse SVD (`svd(::BlockSparseTensor)`):** runs dense SVD $T_b = U_b S_b V_b^*$ on each non-zero block $b$, pools all squared singular values $\{s_{b,k}^2\}$ globally to determine the discarded-weight threshold `docut` (Chapter 2, Eq. (11)), and retains per-block rank

$$
r_b = \#\{k : s_{b,k}^2 > \texttt{docut}\},
\tag{2}
$$

dropping any block with $r_b = 0$ and building the new virtual bond index exclusively from the kept sectors. Consequently, **truncation and gauge moves can remove whole sectors or shrink block ranks, but structurally cannot mix or leak amplitude across QN sectors.**
- **`factorize` and `combiner`:** as audited in Chapter 2 (§6), untruncated `factorize` dispatches to block-sparse QR (`NDTensors.qx`), `cutoff <= 1e-12` dispatches to block-sparse `"svd"`, and `cutoff > 1e-12` dispatches to `"eigen"`. Index grouping via `combiner(inds::QNIndices)` forms the tensor product of QN spaces and merges equal-QN blocks (e.g. combining two $S = 1/2$ sites yields 3 merged blocks: `Sz = -2 => 1`, `Sz = 0 => 2`, `Sz = +2 => 1`).

**Multiplet slicing vs. sector protection.** Chapter 2 (§5.1) showed that slicing *inside* a degenerate multiplet ($\delta = \sigma_k - \sigma_{k+1} = 0$) amplifies $O(10^{-16})$ roundoff to $O(\sqrt{\texttt{cutoff}})$. On an $N = 8$ singlet-dimer state evolved by two steps of $(\hat I - 0.15\hat H)$ (`checks/output/09-abelian-symmetry.txt`, §3), perturbing the dense centre two-site tensor by two independent $O(10^{-15})$ perturbations and cutting inside an exact degenerate multiplet ($k = 2$, $\sigma_2 = 4.706\times 10^{-2}$) yields $\|\Delta\Theta\|_F = 6.552\times 10^{-2}$ (a $13$-order jump!), whereas keeping complete symmetry blocks under QN block-sparse SVD at `cutoff = 1e-14` holds $\|\Delta\Theta\|_F = 6.860\times 10^{-15}$ with exact `flux = QN("Sz", 0)`. Note that Abelian $U(1)$ still allows intra-$S^z$ multiplet slicing when multiple $SU(2)$ total-spin multiplets share the same $S^z$ sector; full multiplet indivisibility requires non-Abelian $SU(2)$ ([[docs/appendix-a-telum-symmetry.md]]).

## 4. MPS/MPO flux topology and fermionic grading

In a QN MPS (`ITensorMPS/src/mps.jl:347-370`, `abstractmps.jl:2362-2369`), virtual bond $j$ appears as `l[j]` in site $j$ and `dag(l[j])` in site $j + 1$, giving opposite arrows on every contraction. For a product state `MPS(sites, states)`, cumulative left charges fix each bond sector:

$$
Q_j = \sum_{k=1}^{j} q_k,
\qquad
\varphi(T_j) = \mathrm{dir}(a_{j-1})\,\mathrm{qn}(a_{j-1}) + \mathrm{dir}(s_j)\,\mathrm{qn}(s_j) + \mathrm{dir}(a_j)\,\mathrm{qn}(a_j) = 0 \quad (j < N).
\tag{3}
$$

Two properties follow directly (`checks/output/09-abelian-symmetry.txt`, §1–§2):
1. **Where total flux $Q_{\mathrm{tot}}$ resides.** Every site tensor has `flux(T_j) = QN()` *only* when $Q_{\mathrm{tot}} = 0$ (e.g. the even-$N$ Néel state). When $Q_{\mathrm{tot}} \ne 0$ (verified on `["Up","Up","Up","Dn"]`, $Q_{\mathrm{tot}} = \mathrm{QN}(\text{"Sz"}, 2)$), sites `1..N-1` have zero flux while **site `N`** holds $Q_{\mathrm{tot}}$; calling `orthogonalize!(ψ, c)` moves $Q_{\mathrm{tot}}$ strictly onto the orthogonality centre `ψ[c]`, and `flux(ψ)` sums over the orthogonality region.
2. **Fixed-sector states and `random_mps`.** Because each bond sector locks a definite charge partition, a single QN MPS cannot superpose different total-charge sectors. Consequently `random_mps(sites; linkdims = 3)` throws `"initial state required"` until a reference product state fixes $Q_{\mathrm{tot}}$, after which `randomizeMPS!` grows symmetry-allowed link sectors via zero-flux two-site unitaries (`randomU`).

For a QN MPO (`ITensorMPS/src/mpo.jl`), site $j$ carries `(dag(l[j-1]), dag(s_j), s_j', l[j])`: the `In` unprimed ket leg `dag(s_j)` opposes the `Out` site leg of the MPS, and `s_j'` returns the `Out` bra leg.

**Fermionic grading (`ITensors/src/fermions/fermions.jl`).** Fermionic anticommutation signs are decoupled from the Abelian block structure via negative-modulus QNs (`Electron` sites carry `QN(("Nf", n, -1), ("Sz", ±1))`, verified in §6). `fparity(qn)` sums fermionic charges mod 2, and `NDTensors.permfactor` computes parity-odd permutation signs—but only when `ITensors.enable_auto_fermion()` or `with_auto_fermion()` is turned on; **`using_auto_fermion()` defaults to `false`**, leaving spin chains unaffected and requiring `Op("F", n)` Jordan–Wigner strings in standard fermionic MPOs (Chapter 10, §2).

## 5. Production QN mechanics and runtime pitfalls

### 5.1 Zero-charge stage index and insertion-order MPO layout

Extending the coupled $(L+1)$-site stage solver (`../imaginary_time_evo/src/spectral.jl:182-302, 499-639`) to QN-conserving chains without losing block sparsity relies on four low-level `ITensors` invariants:

1. **Zero-charge stage space:** Legendre modes $\mu \in \{0,\dots,p-1\}$ carry no physical symmetry charge, so `spectral_step` assigns `t = Index([QN() => p], "Stage"; dir = ITensors.Out)` and `b0 = Index([QN() => 2], "Link,stage"; dir = ITensors.Out)`.
2. **Insertion-order preservation in `combined_mpo`:** each physical link is built as `Index(vcat([QN() => 1], space(aH)), "Link,spec,l=$j"; dir = dir(aH))`. Because `Index(::QNBlocks)` stores blocks in **exact insertion order without merging duplicate QNs** (`ITensors/src/qn/qnindex.jl:128-133`), the prepended identity channel remains permanently at index `1` and Hamiltonian channel `a` at `1 + a`.
3. **Zero-skipping `setindex!` and arrow-consistent slicing:** every assignment into `ITensor(QN(), inds...)` is guarded with `iszero(val) || ...` so forbidden blocks are never written; modal slicing contracts `onehot(dag(t) => m)` to oppose `t`'s `Out` arrow.
4. **Verified parity and bond pruning (`checks/output/09-abelian-symmetry.txt`, §4):** on $N = 8, p = 4, h = 1.0, \texttt{cutoff} = 0.0$, QN and dense `spectral_step` agree on $|c_0\rangle$ to $|E_{\mathrm{QN}} - E_{\mathrm{dense}}| = 2.58\times 10^{-14}$ and infidelity $2.22\times 10^{-16}$, while structural $S^z = 0$ blocking prunes the centre bond from `32` (`[4, 8, 16, 32, 16, 8, 4, 2]`) to **`28`** (`[4, 8, 16, 28, 16, 8, 4, 2]`).

### 5.2 Unshifted-MPO incoherent density-matrix trace inflation and $c^2$-cancellation

Because opposing link arrows force QN `trapezoid_rhs` onto `+(ψscaled, (-c) * Hψ; alg = "densitymatrix")` (§2), `ITensorMPS` (`abstractmps.jl:1424-1449`) builds the bond reduced density matrix as an **incoherent** sum without cross-term interference:

$$
\rho_n = \operatorname{Tr}_L(\rho_1) + \operatorname{Tr}_L(\rho_2),
\qquad
\operatorname{Tr}(\rho_n) = \|(1 + cE_0)\psi\|^2 + \|c\hat H\psi\|^2 \approx 1 + 2(c|E_0|)^2 + c^2\sigma_H^2(\tau).
\tag{4}
$$

When evolving an **unshifted** Hamiltonian $\hat H$ with large extensive ground-state energy $|E_0| \propto L$ and external scalar shift $s = E_0$, the two cancelling $O(c|E_0|)$ summands inflate $\operatorname{Tr}(\rho_n) \approx 2 c^2 E_0^2$ while the true cooling direction $\hat H_s|\psi\rangle$ carries squared weight $c^2\sigma_H^2(\tau)$. **Because both scale as $c^2$, the step size $c$ cancels out identically** (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §3.2 Trap 5): at discarded-weight threshold $\epsilon_{\mathrm{disc}} = \texttt{cutoff}$, each substep projects out a fraction

$$
\frac{\epsilon_{\mathrm{disc}}\,\operatorname{Tr}(\rho_n)}{c^2\sigma_H^2(\tau)} \;\approx\; \frac{2\,\epsilon_{\mathrm{disc}}\,E_0^2}{\sigma_H^2(\tau)}
\tag{5}
$$

of the cooling signal independent of $c$, accumulating proportionally to the substep count $n$ and producing the counterintuitive **`n=16 > n=8 > n=4` error inversion** observed on $L = 100$.

Measured on an $N = 12$ QN Heisenberg chain shifted by an extensive offset $-50.0$ ($E_0 = -55.142$, matching an $L \approx 125$ chain) from a smooth late-$\tau$ state ($\sigma_H^2 = 1.721\times 10^{-4}$, giving $2\epsilon_{\mathrm{disc}}E_0^2/\sigma_H^2 = 0.353$ per substep at `cutoff = 1e-8`, `checks/output/09-abelian-symmetry.txt`, §5):

| substeps $n$ ($\tau_{\mathrm{tot}} = 4.0$) | $c = \Delta\tau/2$ | $\operatorname{Tr}(\rho) \approx 1 + 2(c|E_0|)^2$ | unshifted MPO error | distributed shifted MPO error | ratio |
|---:|---:|---:|---:|---:|---:|
| 2 | 1.000 | 6082.3 | `1.058e-2` | `5.679e-4` | **18.6×** |
| 4 | 0.500 | 1521.3 | `9.838e-3` | **`2.166e-4`** | **45.4×** |
| 8 | 0.250 | 381.1 | `9.225e-3` | `2.301e-4` | **40.1×** |
| 16 | 0.125 | 96.0 | `8.483e-3` | `4.898e-4` | **17.3×** |

Cutting $c$ by $8\times$ shrinks $\operatorname{Tr}(\rho)$ by **$63\times$** (`6082 -> 96`), yet the unshifted error stalls near $10^{-2}$ directly as predicted by (5), whereas pre-distributing $-E_0/L$ into the MPO drops error **$45.4\times$** (at zero MPO bond-dimension cost, Chapter 10 §5). Moreover, hardware-matched $L = 100$ cluster benchmarks (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §3.2) confirm that tightening `add_cutoff` by $\operatorname{Tr}(\rho)$ on an unshifted MPO is **insufficient**: it still exposes `apply(H, ψ)` dynamic-range noise ($\|H\psi\| \approx 44.13$) inside $|b\rangle$, locking $\chi = 200$ from $\tau = 512$, slowing runtime **`2.16×`** (`3510.87 s` vs. `1621.71 s`), and degrading error `9×` (`9.38e-4` vs. `1.04e-4`), whereas distributed MPO shifting cuts error **`78–79×`** at $\tau = 64, 128$ and restores monotonic $O(n^{-2})$ convergence.

### 5.3 Block-sparse multithreading anti-scaling and upstream library gotchas

Three operational pitfalls govern QN performance and interoperability in `ITensors 0.9.32` / `ITensorMPS 0.4.2`:

1. **Block-sparse multithreading anti-scaling ($\chi \le 200$):** on a 1D $U(1)$ chain, a moderate bond dimension fragments into small per-sector blocks—for example, the $N = 12$ centre bond of total dimension `29` splits into 5 $S^z$ sectors with dimensions `[2, 7, 11, 7, 2]` (`max block = 11`, `checks/output/09-abelian-symmetry.txt`, §6), and even at $\chi = 200$ individual blocks stay $\chi_b \lesssim 50$. Enabling `ITensors.enable_threaded_blocksparse()` dispatches Julia task synchronization across these tiny blocks and causes severe slowdowns (`../imaginary_time_evo/ref/itensor_symmetry.md`, §8.3, measured on $N = 20$ with `BLAS = 1`, `Strided` disabled):
   - `spectral_step` ($\chi = 51$): sequential QN **`0.808 s`** vs. threaded QN **`9.848 s`** (**12.2× slower**);
   - `trapezoid_step` ($\chi = 150$): sequential QN **`0.423 s`** vs. threaded QN **`13.141 s`** (**31.1× slower**), whereas sequential QN already runs **`4.5×` faster than single-threaded dense** (`1.915 s`).
   Production runs therefore disable block-sparse threading by default (`BLAS.set_num_threads(1)`, `NDTensors.Strided.disable_threads()`, `ITE_THREADED_BLOCKSPARSE = 0`).
2. **Serialization cache incompatibility:** reusing a dense checkpoint inside a QN run fails because `replace_siteinds` swaps site legs while leaving dense link indices; callers must verify `hasqns(cached) == conserve_qns`.
3. **Upstream `ITensorMPS.removeqns(::MPS)` namespace bug (v0.4.2):** `ITensorMPS/src/abstractmps.jl:2406` calls `ITensorMPS.removeqns` recursively instead of `ITensors.removeqns(::ITensor)`, throwing `MethodError` (reproduced in §6). Converting a QN MPS to dense requires `MPS([dense(T) for T in ψ])`, which succeeds cleanly with `hasqns = false` and exact unit norm `1.000000`.

## 6. Checks

```bash
julia --project=checks checks/09-abelian-symmetry.jl > checks/output/09-abelian-symmetry.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029. The script verifies `s[1] == dag(s[1])`, $Q_{\mathrm{tot}} = 2$ flux localisation moving from site `4` to site `2` under `orthogonalize!`, `setindex!`/`random_mps`/`directsum` rejection guards, opposing link arrows (`In` vs. `Out`) breaking `+(ψ, apply(H, ψ); alg = "directsum")`, QN overlap-environment arrow parity (`0.000000` vs. `conj` failure), $N=8$ dimer multiplet-slicing jump ($6.552\times 10^{-2}$ dense vs. $6.860\times 10^{-15}$ QN), $N=8, p=4$ `QN()` stage parity ($|\Delta E| = 2.576\times 10^{-14}$, infidelity $2.220\times 10^{-16}$, centre bond `32 -> 28`), the $N=12$ extensive-offset $c^2$-cancellation benchmark (`1.058e-2`–`8.483e-3` unshifted across $\operatorname{Tr}(\rho) = 6082.3 \to 96.0$ vs. `2.166e-4` distributed shifted), negative-modulus `Electron` spaces (`using_auto_fermion() = false`), the `removeqns` `MethodError` vs. `dense(T)` (`norm = 1.000000`), and the $N=12$ sector fragmentation (`5` sectors, max block `11`). Transcript: `checks/output/09-abelian-symmetry.txt`.

## 7. Summary

- `ITensors.jl` enforces Abelian conservation structurally via flux-constant block-sparse storage (`nzblocks`), direction-blind `Index` equality paired with runtime arrow checks, and per-sector SVD/QR/`factorize` decompositions that cannot leak amplitude across sectors.
- Overlap environments in QN DMRG `linsolve` require `dag(prime(b[j], "Link"))` plus an outer `dag` rather than `conj(b[j])`, and `+(ψ, Hψ; alg = "directsum")` fails when link arrows oppose.
- Zero-charge `QN()` stage MPOs rely on `Index(::QNBlocks)` preserving exact block insertion order without merging, guarded `setindex!`, and `onehot(dag(t) => m)` slicing, cutting the $N=8, p=4$ centre bond `32 -> 28`.
- Incoherent QN `densitymatrix` addition on an unshifted MPO obeys $c^2$-cancellation (5), discarding $\sim 2\epsilon_{\mathrm{disc}}E_0^2/\sigma_H^2(\tau)$ per substep regardless of step size $c$; distributed local MPO shifting removes the cancellation at zero extra MPO rank (Chapter 10).
- At $\chi \le 200$, fragmented QN blocks make `enable_threaded_blocksparse()` `12–31×` slower than sequential QN (which already runs `4.5×` faster than dense), and `ITensorMPS 0.4.2`'s `removeqns(::MPS)` requires the per-tensor `dense(T)` workaround.

---

**Links:** [[docs/08-mps-geometry.md]] · [[docs/10-mpo-compression.md]] · [[docs/11-dmrg-linsolve.md]] · [[docs/02-svd.md]] · [[docs/04-hermitian.md]] · [[docs/appendix-a-telum-symmetry.md]]
