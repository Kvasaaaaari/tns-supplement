---
title: "MPO construction as low-rank operator compression"
tags:
  - method/mpo
  - method/svd
  - concept/compression
  - concept/automaton
  - track/tn
source: "ITensorMPS 0.4.2 src/opsum_to_mpo; Hubig–McCulloch–Schollwöck 2017; Parker–Cao–Zaletel 2020"
status: final
sr: passed
sr_basis: "6735e42@docs/07-mpo-compression.md"
series: "TNs supplement"
track: "tn"
id: "tn-02"
aliases: ["tn-02"]
requires: ["nla-02", "tn-01"]
---

*Track TN, tn-02 — How symbolic many-body Hamiltonians become minimal-rank matrix product operators. tn-01 took an MPO of bond dimension $w$ as given and sym-03 established Abelian block-sparse tensor storage. This chapter dissects how `ITensorMPS.jl` compiles an `OpSum` into a compressed MPO via bipartite-cut SVD (`svdMPO` and `qn_svdMPO`), exposes two numerical-linear-algebra traps of per-bond SVD compression (intra-sector scale-hierarchy dropping and extensive-versus-intensive Jordan-block Schmidt scaling), connects them to Hubig et al. (2017) and Parker–Cao–Zaletel (2020) balanced truncation, and tabulates exact minimal bond dimensions across common benchmark models before handing off non-Abelian obstructions to sym-04.*

> [!note] Where this chapter sits
> tn-01 took an MPO of bond dimension $w$ as given. This chapter shows where $w$ comes from: an MPO is a low-rank compression of a sum of operator strings, built bond by bond with the SVD of nla-02, §4. The same bipartite argument returns in sym-04, §4 for non-Abelian channels.

# MPO construction as low-rank operator compression

## 1. Why is a naive operator automaton too large?

A local or long-range many-body Hamiltonian is supplied symbolically as a sum of $K$ operator strings,

$$
\hat H = \sum_{t=1}^{K} c_t \prod_{r=1}^{m_t} \hat O^{(t)}_{j_r},
\tag{1}
$$

where each term acts nontrivially on sites $j_{\min}(t) \le \dots \le j_{\max}(t)$. Constructing an MPO representation $\hat H = W^{[1]} W^{[2]} \cdots W^{[N]}$ naively—assigning one dedicated virtual bond channel to every term—produces a finite-state machine (FSM) of bond dimension $w = O(K)$, inflating every Track Alg sweep contraction by $O(K^2)$ (tn-01, §3).

In `ITensorMPS 0.4.2`, compilation begins with two canonicalisation passes:
1. **Site sorting (`sorteachterm`):** each term's local factors are sorted into ascending site order, accumulating a $-1$ anticommutation sign whenever two fermionic operators (marked by `has_fermion_string`) swap past one another.
2. **Term merging (`sortmergeterms`):** identical site-ordered operator strings are deduplicated by summing their scalar coefficients.

Rather than instantiating the full $O(K)$ automaton and compressing afterward, `ITensorMPS` performs low-rank SVD compression on the fly at every bond.

## 2. How does bipartite SVD compress an MPO bond by bond (`svdMPO`)?

At each bond $(n-1, n)$, `svdMPO` reduces the crossing terms to a scalar bipartite coefficient matrix and compresses it by truncated SVD (nla-02, §4):

1. **Three-way term partition at site $n$:** every term with $j_{\min} \le n \le j_{\max}$ is factored into
   $$
   \text{term} = c \cdot \underbrace{L}_{< n} \cdot \underbrace{O_n}_{= n} \cdot \underbrace{R}_{> n}.
   $$
   On a pass-through site where $O_n$ is empty, if `!using_auto_fermion()` (sym-03, §4) and $R$ has odd fermionic parity (`isfermionic(R, sites)`), the compiler inserts the Jordan–Wigner parity operator `Op("F", n)`; otherwise it inserts `Op("Id", n)`.
2. **Sparse bond coefficient matrix $M^{(n-1)}$:** every distinct left prefix $L$ receives a row index and every distinct suffix $(O_n, R)$ receives a column index, populating $M^{(n-1)}_{\mathrm{row}(L),\,\mathrm{col}(O_n R)} = c$.
3. **Right-isometry insertion across bond $(n-1, n)$:** computing the truncated SVD
   $$
   M^{(n-1)} = U\,\Sigma\,V^* \approx U_{:,1:r}\,\Sigma_{1:r}\,V_{:,1:r}^*,
   \tag{2}
   $$
   retains the smallest rank $r$ whose discarded squared singular-value weight satisfies $\sum_{k>r}\sigma_k^2 \le \texttt{cutoff}\sum_k \sigma_k^2$ (default `cutoff = 1e-15`). Storing only the right isometry $V^{(n-1)} \in \mathbb C^{n_c \times r}$ ($V^{(n-1)*}V^{(n-1)} = I_r$) and inserting $V^{(n-1)}V^{(n-1)*}$ across bond $(n-1, n)$ compresses the crossing channel dimension from $n_c$ down to $r$.
4. **$(2+r)$-channel MPO site tensor $W^{[n]}$:** each virtual bond carries two fixed boundary states—channel `1` ("finished", accumulating completed terms) and channel `end` ("ready", spawning new terms)—plus active compressed channels `2:(1+r)`:
   - onsite ($L = R = \emptyset$): placed into `(end, 1)`;
   - starting ($L = \emptyset, R \ne \emptyset$): projected by $V^{(n)}_{\mathrm{col},c}$ into `(end, 1 + c)`;
   - ending ($L \ne \emptyset, R = \emptyset$): projected by $(V^{(n-1)}_{\mathrm{row},r})^*$ into `(1 + r, 1)`;
   - continuing ($L \ne \emptyset, R \ne \emptyset$): projected by $(V^{(n-1)}_{\mathrm{row},r})^* V^{(n)}_{\mathrm{col},c}$ into `(1 + r, 1 + c)`.
   Boundary vectors $L_{\mathrm{vec}} = e_{\mathrm{end}}$ and $R_{\mathrm{vec}} = e_1$ close sites $1$ and $N$.

**Bipartite compression on long-range couplings.** For a two-body interaction $\sum_{1 \le i < j \le N} C_{ij} \hat S_i^z \hat S_j^z$ on $N = 20$ sites ($K = 190$ distinct terms, with $100$ crossing the midpoint cut $n = 10$), $M^{(10)}$ coincides up to row/column ordering with the $10\times 10$ coupling submatrix $C_{1:10,\,11:20}$. Measured in `checks/output/tn/02-mpo-compression.txt` (§2):

| long-range profile $C_{ij}$ ($N=20$, 190 terms) | `cutoff` | midpoint SVD rank $r$ of $C_{1:10,11:20}$ | compiled MPO bond dim $D$ | exact $2 + r$ |
|---|---:|---:|---:|---:|
| 3-exponential sum $\sum_{a=1}^3 w_a \lambda_a^{j-i}$ | `1e-15` | 3 | 5 | 5 |
| power-law $\lvert i - j\rvert^{-2}$ | `1e-14` | 6 | 8 | 8 |
| power-law $\lvert i - j\rvert^{-2}$ | `1e-10` | 5 | 7 | 7 |
| power-law $\lvert i - j\rvert^{-2}$ | `1e-6` | 4 | 6 | 6 |

Across every profile and cutoff, `svdMPO` reproduces $D = 2 + r$ to the exact integer, collapsing $100$ midpoint-crossing terms to $3$–$6$ active channels.

## 3. What changes with conserved charges (`qn_svdMPO`)?

When `sites` carry Abelian quantum numbers (sym-03), every operator string has a unique additive charge transfer across bond $(n-1, n)$:

$$
q_{\mathrm{left}}(L) = -\sum_{t \in L} \mathrm{flux}(t),
\qquad
q_{\mathrm{right}} = q_{\mathrm{left}} + \mathrm{flux}(O_n).
\tag{3}
$$

Because terms with different left charges cannot interfere linearly inside $M^{(n-1)}$, `qn_svdMPO` partitions $M^{(n-1)}$ into independent sparse scalar blocks $M_q^{(n-1)}$ keyed by $q = q_{\mathrm{left}}$, runs a separate truncated SVD (2) on each block to obtain sector rank $r_q$, and builds the MPO link `QNIndex` directly as

```julia
[QN() => 1, (q => r_q for q in sectors)..., Hflux => 1]
```

with zero cross-sector mixing. For nearest-neighbour spin-$1/2$ Heisenberg ($U(1)_{S^z}$), the three active crossing operators $\hat S^z$, $\hat S^+$, $\hat S^-$ sit in separate charge blocks $q \in \{0, +2, -2\}$, yielding $r_0 = r_{+2} = r_{-2} = 1$ and exact Abelian bond dimension $D = 2 + 3 = 5$.

## 4. Where does per-bond SVD compression fail?

Although `svdMPO` and `qn_svdMPO` are fast and exact for small-rank local models, performing independent relative-cutoff SVDs on individual bond matrices $M^{(n-1)}$ suffers from two structural limitations rooted in numerical linear algebra:

1. **Non-global optimality and intra-sector scale-hierarchy dropping.** Because each bond SVD uses a *relative* discarded-weight cutoff $\sum_{k>r}\sigma_k^2 \le \texttt{cutoff}\sum_k \sigma_k^2$ without global canonicalisation across the chain, combining a strong nearest-neighbour coupling and a weak long-range coupling inside the same symmetry sector places $\sigma_{\mathrm{nn}} \gg \sigma_{\mathrm{lr}}$ in the same block $M_q^{(n-1)}$. Measured on an $N=8$ $S^z$–$S^z$ model with $J_{\mathrm{nn}} = 10^4$ and $J_{\mathrm{lr}} = 10^{-3}|i-j|^{-2}$ (`checks/output/tn/02-mpo-compression.txt`, §3): at `cutoff = 0.0` the MPO has $D = 6$ and long-range expectation $\langle\hat H_{\mathrm{lr}}\rangle = 6.254\times 10^{-4}$ on $|\uparrow\dots\uparrow\rangle$, whereas at `cutoff = 1e-12` ($\sigma_{\mathrm{lr}}^2 / \sigma_{\mathrm{nn}}^2 \sim 10^{-14} < 10^{-12}$) `svdMPO` collapses $D$ from $6$ to $3$ and silently drops 40.0% of the long-range tail ($\langle\hat H_{\mathrm{lr}}\rangle = 3.750\times 10^{-4}$).
2. **Extensive-versus-intensive Jordan-block operator Schmidt scaling.** Even if one instead compresses a compiled MPO globally via MPS-style sequential SVD (`truncate!(H)`), a local Hamiltonian $\hat H = \sum_{n=1}^N \hat h_n$ has a $2\times 2$ Jordan block connecting the "ready" and "finished" identity channels. Under the normalized Hilbert–Schmidt inner product $\operatorname{Tr}(A^*B)/2^N$, the two extensive identity-channel operator Schmidt values grow as $\sigma_1 = \sigma_2 \propto \sqrt{N}$ while the active local interaction channels stay intensive ($O(1)$). Measured at the midpoint cut of the open Heisenberg MPO (`checks/output/tn/02-mpo-compression.txt`, §3):

| chain length $N$ | extensive $\sigma_1 = \sigma_2$ | intensive $\sigma_3 = \sigma_4 = \sigma_5$ | ratio $\sigma_1 / \sigma_3$ |
|---:|---:|---:|---:|
| 8 | $0.750$ | $0.250$ | $3.00$ |
| 16 | $1.146$ | $0.250$ | $4.58$ |
| 32 | $1.677$ | $0.250$ | $6.71$ |
| 64 | $2.411$ | $0.250$ | $9.64$ |

As $N \to \infty$, naive Frobenius MPO truncation increasingly weights the extensive $O(\sqrt{N})$ identity channels over the intensive $O(1)$ couplings by $O(N)$ in squared weight. Two literature frameworks resolve these defects:
- **Symbolic FSM deparallelisation and delinearisation (Hubig, McCulloch & Schollwöck 2017):** merges proportional rows/columns exactly before rescaled SVD compression, avoiding scale distortion on exact symbolic sums.
- **Local MPO canonical form and balanced truncation (Parker, Cao & Zaletel 2020):** separates the upper-triangular extensive Jordan block from the strictly active block in an "almost Schmidt" canonical gauge and compresses the active block via balanced truncation (generalising Kung's control-theoretic algorithm), giving intensive error bounds independent of $N$.

## 5. What are the minimal MPO bond dimensions of common models?

Across common benchmark models, exact Abelian `qn_svdMPO` bond dimensions compare with the non-Abelian $SU(2)$ minimal bond dimensions (derived in sym-04, §4) as follows (`checks/output/tn/02-mpo-compression.txt`, §1):

| model | Abelian symmetry (`ITensorMPS`) | Abelian $D$ (measured) | $SU(2)$ $D$ (sym-04) | structural reason |
|---|---|---:|---:|---|
| 1D TFIM ($N=12$) | none / $\mathbb Z_2$ | 3 | 3 | 1 active $\hat S^z$ channel |
| 1D Heisenberg ($N=12$) | $U(1)_{S^z}$ | 5 | 3 | Abelian splits $\hat S^z, \hat S^+, \hat S^-$; $SU(2)$ fuses into one $j=1$ IROP |
| 1D Heisenberg + distributed shift $-(s/N)\hat I$ | $U(1)_{S^z}$ | **5** | **3** | Onsite shift enters `(end, 1)` corner only; zero extra bond channels |
| 1D Hubbard ($N=8$) | $U(1)_N \times U(1)_{S^z}$ | 6 | 4 | Abelian has 4 spin-resolved hoppings ($c^\dagger_\uparrow, c_\uparrow, c^\dagger_\downarrow, c_\downarrow$); $SU(2)$ has 2 spin-doublet channels |
| Single-orbital AIM (Wilson chain, $N=10$) | $U(1)_N \times U(1)_{S^z}$ | 6 | 4 | Site-dependent nearest-neighbour hoppings $t_n$ share the same 4 Abelian channels |
| Single-orbital AIM (Star geometry, $N=10$) | $U(1)_N \times U(1)_{S^z}$ | **6** | **4** | Impurity operators $c^\dagger_{1,\sigma}, c_{1,\sigma}$ propagate across all bath sites via Jordan–Wigner parity strings and terminate with weight $V_k$—exact $D$ independent of bath size $N$ |
| Auxiliary-leg Kronecker sum $\hat A\otimes\hat I + \hat B\otimes\hat H_s$ | $U(1)_{S^z}$ + `QN()` auxiliary | $D_H + 1 = 6$ | $D_H + 1 = 4$ | One trivial-sector identity channel prepended via tn-01, §5.1 |

Two operational consequences follow directly for Tracks TN, Sym, and Alg:
1. **Distributed local shifting is free in MPO rank.** Absorbing a scalar offset $-E_0/N$ into every site's onsite block `(end, 1)` removes the need to add $E_0|\psi\rangle$ as a separate, nearly cancelling MPS term (the cancellation of sym-03, §5.2) at zero increase in $D_H$ ($D = 5 \to 5$).
2. **Non-Abelian compilation hits representation-theoretic obstructions.** Because `qn_svdMPO` relies fundamentally on additive charge arithmetic (3), rank-2 charge-shifting operators, and element-wise `setindex!`, it does not carry over directly to non-Abelian $SU(2)/SU(N)$ symmetry; sym-04 (§4) analyses the structural obstructions and the resulting tiers (two-body compression without recoupling vs. general $k$-body coupling trees).

## 6. Checks

```bash
julia --project=checks checks/tn/02-mpo-compression.jl > checks/output/tn/02-mpo-compression.txt 2>&1
```

Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, seed 20261029. The script verifies exact Abelian bond dimensions ($D=5$ for both unshifted and distributed-shifted $N=12$ Heisenberg, $D=3$ for TFIM, $D=6$ for $N=8$ Hubbard and both Wilson-chain and star-geometry $N=10$ AIM), matches midpoint bipartite SVD ranks to compiled MPO bond dimensions on $N=20$ long-range models ($3$-exponential $r=3 \Rightarrow D=5$; power-law $|i-j|^{-2}$ yielding $D=8, 7, 6$ at `cutoff` $10^{-14}, 10^{-10}, 10^{-6}$), reproduces the $4.004\times 10^{-1}$ relative long-range energy loss ($6.254\times 10^{-4} \to 3.750\times 10^{-4}$, $D=6 \to 3$) under intra-sector $10^4$ vs. $10^{-3}$ scale hierarchy at `cutoff = 1e-12`, and measures the open-Heisenberg operator Schmidt ratio $\sigma_1/\sigma_3$ growing from $3.00$ ($N=8$) to $9.64$ ($N=64$) while intensive $\sigma_3 = 0.250$ stays constant. Transcript: `checks/output/tn/02-mpo-compression.txt`.

## 7. Summary

- `ITensorMPS.jl` compiles `OpSum` into an MPO via on-the-fly bipartite-cut SVD (`svdMPO`), inserting right isometries $V^{(n-1)}V^{(n-1)*}$ across each bond to produce a $(2+r)$-channel automaton rather than an $O(K)$ naive FSM.
- For Abelian QNs, `qn_svdMPO` exploits additive charge conservation (3) to partition each bond matrix by $q_{\mathrm{left}}$ and compress sectors independently.
- Independent per-bond SVDs lack global canonicalisation: intra-sector scale hierarchies ($10^4$ vs. $10^{-3}$) can silently discard weak long-range tails under relative `cutoff`, while extensive identity-channel Jordan blocks scale as $\sigma_1 \propto \sqrt{N}$ against intensive $O(1)$ couplings—motivating Hubig et al. (2017) deparallelisation and Parker–Cao–Zaletel (2020) balanced truncation.
- Distributed local MPO shifting leaves $D_H$ strictly unchanged ($D=5$ for Abelian Heisenberg), and single-orbital star-geometry AIM retains exact bath-size-independent bond dimension ($D=6$ Abelian, $D=4$ $SU(2)$).

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §1: `src/opsum_to_mpo/opsum_to_mpo_generic.jl:167-290`
- §2: `ITensorMPS/src/opsum_to_mpo/opsum_to_mpo.jl:5-143`
- §3: `ITensorMPS/src/opsum_to_mpo/opsum_to_mpo_qn.jl:5-256`
- §4: `ITensorMPS/src/mpo.jl:82`

---

**Links:** [[docs/tn/01-mps-geometry.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/nla/02-svd.md]]
