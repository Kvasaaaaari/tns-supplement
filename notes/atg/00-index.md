---
title: "ATG reading notes — Index, synthesis, physics bridge, and remark glossary"
tags:
  - topic/atg
  - concept/asymptotic-spectrum
  - concept/tensor-networks
  - concept/entanglement
  - concept/schur-weyl
status: draft
series: "ATG reading notes (informal)"
source: "OpenAI Math ATG preprints 01–21 (Nov–Dec 2026); Strassen 1986–1991; Christandl–Vrana–Zuiddam 2018–2023; Vrana 2023; dual-agent audits (t-db2c054b, t-ce48dd7d, t-92dc1af8, t-47e7c7cf, t-979d970a, t-9ba7c5f8)"
---

*Informal study hub for the foundational core (Papers 01–03 and 14) of Arithmetic Tensor Geometry (ATG), read through the lens of formal tensor-network complexity and asymptotic resource theory. Kept under `notes/atg/` outside the CI-tracked `docs/` tracks.*

> [!warning] Epistemic boundary
> All 21 ATG preprints in `openai/math` (Nov–Dec 2026) are AI-generated manuscripts whose overarching number-theoretic claims have not completed independent human peer review. These notes isolate the formal tensor-algebraic, convex-geometric, and adelic machinery of the foundational layers from the unverified downstream conjecture claims.

# ATG Reading Notes — Index

## 1. Reading sequence

Notes `01`–`07` each maintain a **single logarithm convention** ($\log_2$ bits for Papers 01–02 and planar cluster bounds; $\ln$ nats for Paper 03, order-3 probes, and Vrana Schur–Weyl convergence), followed by the unified worked-examples compendium (`08`).

| # | Note | Log | Core mathematical arc | Key tensor-network connection |
| :-: | :--- | :-: | :--- | :--- |
| 01 | [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md) | $\log_2$ | Strassen preordered semiring & duality $\to$ Square Counterexample $\to$ CVZ quantum functionals $\to$ ATG Paper 01 compatible Euclidean pricing, mean-width rigidity (Thm. 5.3), and diagonalization existence (Thm. 1.2) | Bell wires, COPY/GHZ tensors, SLOCC restriction, graph tensors ($\langle n,m,p\rangle$), failure of bipartite Rényi-0 cut averaging ($\oplus$-superadditivity), Euclidean perimeter law beyond star-tree metrics |
| 02 | [02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md) | $\log_2$ | Dual-error decomposition $Y = Z + G + L$ ($2^{-b}\mathbb Z$ grid + $2^q\mathbb Z$ divisibility + Frobenius residual $L \in 2^{-b}\mathbb Z$) $\to$ planar supremum lower bound (Thm. 1.1) & finite-$n$ parameter sweep (§2.3) $\to$ adèles & Sec. 16 field-trace / Vandermonde transfer | Converse to Eckart–Young / TT-rounding upper bounds: asymptotic quantization-robustness lower bounds under simultaneous Frobenius noise and high-order modular perturbations |
| 03 | [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md) | $\ln$ | Paper 03 Theorem A.1 global height budget $0 \le \sum_v n_v \mathbb E\operatorname{gap}_v(T) \le \lambda h_F(T)$ $\to$ **unconditional two-site proof** (Prop. 3.1) identifying $P_\infty$ with Rényi-$\alpha$ entanglement entropy ($\alpha = \lambda/(2d+\lambda) \in (0,1)$) and $P_p$ with Smith normal form decay $\to$ order-$\ge 3$ obstruction $\to$ Paper 14 & Hodge/flag filtrations | Exact bridge from ATG local functionals to bipartite Rényi-$\alpha$ / von Neumann entanglement entropy ($S_0 - S_\alpha$ non-flatness gap), Smith normal form analogue of singular-value decay, and non-commuting flag geometry |
| 04 | [04-order3-counterexamples.md](04-order3-counterexamples.md) | $\ln$ | Three unconditional counterexamples breaking naive lifts of Proposition 3.1 (Props. 4.1–4.3): HOSVD core failure on $W$ and $X_\varepsilon$, bipartite Rényi-$\alpha$ averaging failure on the unit square ($U\oplus V$ & finite-$\lambda$ $S_1$), and mod-$p$ tensor rank jump $R_{\mathbb Q}(T_{p,m})=2 < 3 = R_{\mathbb F_p}(W)$ | Shows precisely why Tucker/HOSVD cores, bipartite cut averaging, and bare finite-field tensor rank fail Paper 03 Theorem A.1's contraction, $\operatorname{soft}$, and local upper-bound axioms |
| 05 | [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md) | $\ln$ | Cayley's hyperdeterminant $\operatorname{Det}(T)$ & diagonal AM–GM theorem vs. $\operatorname{Det}=0$ breakdown on $W$ (Prop. 5.1) $\to$ exact axiomatic mirror sandwich on $(T_{p,m}, S_{p,m})$ (Prop. 5.2) $\to$ exact CVZ triangle evaluations (Prop. 5.3), Vrana Schur–Weyl Rényi-$\alpha$ audit, & $3\times 4$ rectangle $\lvert S\rvert=4$ cut wall | Links quantum $3$-tangle $\tau = 4\lvert\operatorname{Det}\rvert$, $3$-qubit entanglement polytope facets $\Delta(W)$, and Vrana/Bugár–Vrana Rényi functionals to Paper 03's $\operatorname{soft}_{W+\lambda/2}$ law and the $\lvert S\rvert=4$ geometric wall |
| 06 | [06-vrana-renyi-and-schur-weyl-convergence.md](06-vrana-renyi-and-schur-weyl-convergence.md) | $\ln$ | Exact Vrana evaluation $P^{\mathrm{Vrana}}_{\infty,\lambda}(W)=\Psi$ on all triangles (Prop. 6.1), 2-qubit single-copy gap $E_{\alpha,\theta} < E^{\alpha,\theta}$ in Def. 4.4 (Prop. 6.2), and exact 512-bit finite-$n$ Schur–Weyl convergence on $W$, $\varepsilon_3$, and $(T_{p,m}, S_{2,1}, \psi_{0.1})$ | Quantifies finite-copy Schur–Weyl convergence ($(\log n)/n$ & $1-c/n$ curvature, Weyl-chamber Vandermonde repulsion to staircase irreps, and vacuum trapping at $n \lesssim 1/x^*$) |
| 07 | [07-cluster-price-and-planar-bounds.md](07-cluster-price-and-planar-bounds.md) | $\log_2$ | Sharpening $\lvert C_\square\rangle$ on the $3\times 4$ rectangle from $[6, 11]$ to $[8, 10]$ bits conditionally and $[20/3, 12]$ unconditionally (Props. 7.1–7.3): exact $\widetilde R_{\mathrm{geom}}=10$, Crofton refutation for spectral $H$, exact rational $W_3 H_8 Z_3 = \mathbf 1_4\mathbf 1_4^T$, exact $Q(\lvert C_\square\rangle^{\otimes 2})=2$, & 8-bit geodesic midpoint | Separates shared-label preparation cost $\widetilde R_{\mathrm{geom}}$ from spectral prices $H$ on 2D MBQC/PEPS cluster states and reduces $[8, 10]$ to $E_{AC}(2)\otimes E_{BD}(2) \lesssim \lvert C_\square\rangle$ over $\mathbb C$ |
| 08 | [08-physics-and-tn-worked-examples.md](08-physics-and-tn-worked-examples.md) | $\log_2$ / $\ln$ | Six step-by-step physics & TN worked examples spanning Notes 01–07: 1D open/periodic AKLT, 2D square cluster & toric-code star, 1D rainbow-cut SVD vs. dual-error quantization, four-quadrant Prop. 3.1 cuts, Ising cat vs. $W$-magnon tilt curve, and non-commuting Pauli $Z/X/Y$ flags | Directly translates ATG's Euclidean perimeter law, dual-error rigidity, Rényi–Smith duality, border-rank degeneration, and three-flag obstructions into canonical condensed-matter / QI models |

*Archived development blueprint:* [plan-order3-probes.md](plan-order3-probes.md) (`status: completed`, formerly `04-plan-order3-probes.md`). *(Numbering note for historical audit threads `t-db2c054b` and `t-9ba7c5f8`: old Notes `05`/`06`/`07` were renumbered to `04`/`05`/`08`, old `06 §6` moved to `02 §2.3`, and old Note `08` split by logarithm convention into `06` (Part II, $\ln$) and `07` (Part I, $\log_2$).)*

---

## 2. Executive summary & epistemic inventory (Notes 01–08)

Across Notes 01–08, the foundational core of ATG (Papers 01–03 and 14) was dissected from first principles, separated from unverified downstream number-theoretic conjecture claims, stress-tested via exact counterexamples and numerical experiments, and audited through two rounds of dual-agent adversarial review (pure-math CLI sparring in `t-ce48dd7d`, `t-92dc1af8`, `t-47e7c7cf`, `t-979d970a`; independent-code clean-room audits in `t-db2c054b` and `t-9ba7c5f8`).

### 2.1 Four-stage mathematical & numerical arc

1. **Strassen spectrum $\to$ Euclidean pricing $\to$ dual-error rigidity (Notes 01–02):** Shows why weighted geometric means of bipartite Rényi-0 cuts fail $\oplus$-additivity (Square Counterexample: $F(U\oplus V) = 3 > 2\sqrt 2$), how CVZ quantum functionals restore $\oplus$-additivity via Gibbs duality over $\Delta(T)$ yet hit the $|S|\ge 4$ star-tree / Buneman four-point wall and the field wall ($\mathbb C$ vs. $\mathbb F_p$), and how Paper 01's mean-width rigidity (no-carry Behrend digits $\{0,\dots,\lceil M/2\rceil-1\}$, exact $Q+(-Q) = [0,u]+[0,v]+[0,w]$, Hausdorff regularity) pairs with Paper 02's dual-error decomposition $Y = Z + G + L$ ($L \in 2^{-b}\mathbb Z$ forced automatically, $n$-copy rate rigidity & §2.3 sweep, and Gautschi/Beckermann exponential Vandermonde conditioning).
2. **Two-site Rényi–Smith duality & order-3 breakdown (Notes 03–05):** Proves unconditionally (Prop. 3.1 over any number field $K$, via $K$-rational contraction squeeze and $\mathcal O_{K,\mathfrak p}$ DVR SNF) that Paper 03's axioms collapse on matrices to Rényi-$\alpha$ entanglement entropy ($\alpha = \frac{\lambda}{2d+\lambda} \in (0, 1)$, interpolating Hartley $S_0 \to$ von Neumann $S_1$) at $v \mid \infty$ and Smith normal form invariant-factor decay at $v \nmid \infty$. Demonstrates via three explicit counterexamples (Note 04) why HOSVD cores, bipartite Rényi-$\alpha$ averaging, and bare $\operatorname{rank}_{\mathbb F_p}$ fail at order $3$, establishes exact Cayley hyperdeterminant mirror sandwiches on $(T_{p,m}, S_{p,m})$, and audits Vrana's (2023) Schur–Weyl Rényi-$\alpha$ functional (Note 05).
3. **Finite-copy $T^{\otimes n}$ Schur–Weyl convergence (Note 06):** Proves unconditionally $P^{\mathrm{Vrana}}_{\infty,\lambda}(W) = \Psi(\theta,\lambda; W)$ on all triangles (Prop. 6.1) and a strict 2-qubit single-copy gap $E_{\alpha,\theta} < E^{\alpha,\theta}$ in Vrana Def. 4.4 (Prop. 6.2). Exact 512-bit `BigFloat` + Kronecker-pruned decompositions across $W$ ($n \le 42$, $r(n) = \frac{1}{4} + \frac{27}{32n} - \frac{189}{256n^2} + O(n^{-3})$ to $n = 180$), periodic AKLT $\varepsilon_3$ ($n \le 7$), and $(T_{p,m}, S_{2,1}, \psi_{0.1})$ ($n \le 16$) reveal exact $(\log n)/n$ saddle-point laws with $1 - c/n$ ($c\approx 6.4$) curvature, Weyl-chamber Vandermonde repulsion to staircase irreps, and finite-$n$ vacuum trapping at $(0,0,0)$ until $n \gtrsim 1/x^*$ ($n = 6, 8, 11$).
4. **2D square cluster state $|C_\square\rangle$ price window (Note 07) & physics handbook (Note 08):** Sharpens $H(|C_\square\rangle)$ on the $3\times 4$ rectangle from $[6, 11]$ to **$[8, 10]$ bits** (conditional on Paper 01 Thm. 5.3 & Cor. 3.4) and **$[20/3, 12]$ bits** unconditionally; pins exact $\widetilde R_{\mathrm{geom}}(|C_\square\rangle) = 10$ bits via auxiliary point $O = [A,C]\cap[B,D]$ and Crofton integration while refuting $H \ge \mathcal C$ on $U\oplus V$ ($\mathcal C \approx 3.12016 > 3$) and $W$; beats Lindsey's bound via exact rational $W_3 H_8 Z_3 = \mathbf 1_4\mathbf 1_4^T$ ($H \ge 20/3$); constructs exact integer $\langle 3\rangle_4\otimes |C_\square\rangle^{\otimes 2}$ tiling; proves exact $Q(|C_\square\rangle^{\otimes 2}) = 2$; and reduces $[8, 10]$ to the single open question $E_{AC}(2)\otimes E_{BD}(2) \lesssim |C_\square\rangle$ over $\mathbb C$.

### 2.2 Epistemic inventory: proved vs. conditional vs. open

| Category | Concrete results in Notes 01–08 |
| :--- | :--- |
| **Unconditional (proved & verified here)** | Prop. 3.1 two-site Rényi–Smith duality over arbitrary $K$; Note 04 three order-3 counterexamples (Props. 4.1–4.3); Note 05 Cayley hyperdeterminant mirror sandwich & CVZ compliance (Props. 5.1–5.3); Prop. 6.1 $P^{\mathrm{Vrana}}_{\infty,\lambda}(W) = \Psi$; Prop. 6.2 2-qubit $E_{\alpha,\theta} < E^{\alpha,\theta}$; exact finite-$n$ Schur–Weyl Tables 1–3; Prop. 7.1 exact $\widetilde R_{\mathrm{geom}}(\lvert C_\square\rangle) = 10$ bits, Crofton-vs-$H$ refutation ($U\oplus V$, $W$), direct-sum $H \le 12$ bits; Prop. 7.2 exact rational $W_3 H_8 Z_3 = \mathbf 1_4\mathbf 1_4^T$ ($H \ge 20/3$), exact integer $\langle 3\rangle_4$-tiling, exact $Q(\lvert C_\square\rangle^{\otimes 2}) = 2$ |
| **Conditional on claimed ATG axioms** | $H(\lvert C_\square\rangle) \in [8, 10]$ bits on the $3\times 4$ rectangle (Paper 01 Thm. 5.3 for $\le 10$; Cor. 3.4 for $\ge 8$); asymptotic dual-error rate rigidity (Paper 02 Thm. 1.1); general order-$\ge 3$ global height budget (Paper 03 Thm. A.1) |
| **Open frontiers & next steps** | (1) Whether $E_{AC}(2)\otimes E_{BD}(2) \lesssim \lvert C_\square\rangle$ over $\mathbb C$ (closing $[8, 10]$) and border subrank $\underline Q(\lvert C_\square\rangle^{\otimes 2}) \ge 3$; (2) analytic derivation of the Richardson-identified $27/(32n) - 189/(256n^2)$ series for $r(n)$ on $W$; (3) extending the finite-$n$ vacuum-trapping diagnostic ($n \lesssim 1/x^*$) to weakly perturbed spin-1/2 Heisenberg / transverse-field Ising ground states |

---

## 3. Physics & tensor-network bridge

### 3.1 Structural dictionary across ATG, QI, and condensed-matter TNs

| Formal ATG / asymptotic-spectrum primitive | Physical / quantum-information / TN counterpart | Concrete result & link |
| :--- | :--- | :--- |
| Multi-site shared label $D_J(r)$ & mean width $W(\operatorname{conv} J)\log_2 r$ | Multipartite GHZ / COPY spider & perimeter-law cost strictly below edge-by-edge PEPS bond counting | 1D open AKLT lossless ($H = N-1$); toric-code star cuts PEPS loop $14 \to 7$ bits; $\lvert C_\square\rangle$ cuts $14 \to 10$ bits ([07 §1](07-cluster-price-and-planar-bounds.md), [08 Ex. 1–2](08-physics-and-tn-worked-examples.md)) |
| Preparation cost $\widetilde R_{\mathrm{geom}}(\lvert C_\square\rangle) = 10$ vs. $H(\lvert C_\square\rangle) \in [8, 10]$ | MBQC 2D cluster-state asymptotic SLOCC preparation cost (auxiliary routing at $O$) vs. multipartite entanglement monotones | Shows all 7 bipartite cuts and all 6 pair-mergings fail to separate 4-party $\lvert C_\square\rangle$ from factorized diagonal Bell pairs $E_{AC}\otimes E_{BD}$ ([07 §§1–2](07-cluster-price-and-planar-bounds.md)) |
| Two-site $P_\infty(M) = \lambda\log F_\infty + d\,S_\alpha(\rho)$ & $\operatorname{gap}_\infty = d(S_0 - S_\alpha)$ | Bipartite Rényi-$\alpha$ entanglement spectrum non-flatness ($\alpha \in (0,1)$ bridging $\log\chi = S_0$ to von Neumann $S_1$) | Separates gapped 1D MPS (fast decay, large $\operatorname{gap}_\infty$) from rainbow/TFD cuts ($\operatorname{gap}_\infty = 0$); SNF $\operatorname{gap}_p$ tracks mod-$p$ stabilizer/lattice rank collapse ([03 §3](03-adelic-comparison-and-filtrations.md), [08 Ex. 4](08-physics-and-tn-worked-examples.md), [nla-02](../../docs/nla/02-svd.md), [tn-01](../../docs/tn/01-mps-geometry.md)) |
| Border-rank degeneration $\lvert\psi_\epsilon\rangle \to \lvert W\rangle$ & $p$-adic twin $T_{p,m} \to W$ | Ferromagnetic Ising cat state (GHZ) under weak transverse tilt degenerating to a single-magnon $W$ spin wave | Rank jump $2 \to 3$ triggers an interior $\operatorname{gap}_\infty$ peak and appears in finite-copy Keyl–Werner / Schur–Weyl spectrum estimation as vacuum trapping for $n \lesssim 1/x^*$ ([05 §2](05-order3-bounds-and-hyperdeterminant.md), [06 §2](06-vrana-renyi-and-schur-weyl-convergence.md), [08 Ex. 5](08-physics-and-tn-worked-examples.md)) |
| Periodic 3-site AKLT $\varepsilon_3 = P_{S=1}^{\otimes 3}\langle 2,2,2\rangle$ | SPT valence-bond solid ring projection compressing Strassen's $\langle 2,2,2\rangle$ into the antisymmetric singlet $\varepsilon_3$ | Zero asymptotic Vrana gap ($\rho_s = I_3/3$), while finite-$n$ Schur–Weyl peaks sit on staircase irreps $([3,2,1])^3$ due to Weyl-chamber Vandermonde repulsion ([06 Table 2](06-vrana-renyi-and-schur-weyl-convergence.md), [08 Ex. 1B](08-physics-and-tn-worked-examples.md)) |
| Paper 02 dual-error rigidity $Y = Z + G + L$ ($Z \in 2^{-b}\mathbb Z, G \in 2^q\mathbb Z$) | Asymptotic quantization-robustness lower bound under fixed-point bit width $b$, modular corruption, and Frobenius noise | Resource-theoretic converse to single-copy Eckart–Young / TT-rounding upper bounds ([02 §§2.3 & 4](02-dual-error-and-cross-place-transfer.md), [08 Ex. 3](08-physics-and-tn-worked-examples.md), [nla-02](../../docs/nla/02-svd.md), [nla-03](../../docs/nla/03-conditioning.md)) |
| Two-flag Bruhat adaptation vs. three-flag obstruction (Papers 03 §5 & 14) | Quantum tomography with two non-commuting Pauli frames $(Z, X)$ vs. three frames $(Z, X, Y)$ | Any two Pauli frames share a Bruhat adapted basis ($\mathrm{GHZ}_2$), whereas adding $Y$ enters an irreducible rank-3 $\mathfrak{sl}_2$ curved-flag obstruction ([03 §5](03-adelic-comparison-and-filtrations.md), [08 Ex. 6](08-physics-and-tn-worked-examples.md), [sym-03](../../docs/sym/03-abelian-block-sparse.md)) |

### 3.2 Hard physical & epistemic boundaries

1. **Asymptotic multi-copy resource theory $\neq$ single-copy finite-$\chi$ TN sweep algorithms:** ATG and Vrana/CVZ functionals live strictly in the $n \to \infty$ regularized limit, and Paper 01's $H_S$ is non-constructive ([01 §3.3](01-strassen-to-euclidean-spectrum.md)). They do **not** supply finite-$\chi$ compression algorithms for DMRG, TDVP, or PEPS sweeps; their physical value is as exact theoretical benchmarks for multipartite entanglement irreducibility, asymptotic MBQC preparation costs, and finite-$n$ collective Keyl–Werner measurement scaling (vacuum trapping, Vandermonde repulsion, $(\log n)/n$ & $1-c/n$ bias).
2. **Continuous complex wavefunctions vs. arithmetic height $h_F$ and $p$-adic places:** Generic continuous condensed-matter ground states have no algebraic-integer or rational-lattice structure, so the global height budget $\sum_v n_v \mathbb E\operatorname{gap}_v \le \lambda h_F$ has literal $p$-adic meaning only for discrete/integral states (stabilizer/Clifford states, exact AKLT/toric-code states, or fixed-point quantized tensors). On general complex many-body wavefunctions, the physically active content sits strictly on the **Archimedean** side (Rényi-$\alpha$ entanglement spectra, entanglement polytopes, and finite-$n$ Schur–Weyl convergence).

---

## 4. Conceptual Remark Index (math & QI review guide)

Every advanced algebraic, quantum-information, convex-geometric, or number-theoretic concept used across Notes 01–08 has a self-contained inline remark right where it appears (34 Remarks total):

### Algebraic complexity, QI, and convex geometry (Note 01)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 1.1** | Commutative & preordered semirings | [01 §1](01-strassen-to-euclidean-spectrum.md) | Ring without subtraction: block-diagonal $\oplus$ accumulates rank and cannot cancel blocks back to $0$ |
| **Remark 1.2** | Multi-site COPY / $\delta$-tensor (GHZ state) | [01 §1](01-strassen-to-euclidean-spectrum.md) | Simultaneously an Ising lattice vertex spider, an all-or-nothing GHZ cat state, and the semiring currency $\langle r \rangle_S$ |
| **Remark 1.3** | SLOCC preorder & $\bigotimes_s A_s$ equivalence | [01 §1](01-strassen-to-euclidean-spectrum.md) | Probabilistic local measurements + phone calls collapse to arbitrary local linear maps; illustrates GHZ vs. $W$ ($\lvert W\rangle \unlhd \lvert\mathrm{GHZ}\rangle$) |
| **Remark 1.4** | Zariski closure, border rank & Positivstellensatz | [01 §1](01-strassen-to-euclidean-spectrum.md) | Rank-$\le r$ tensors are not closed for order $\ge 3$; Strassen's $\Delta(S)$ acts as a compact Farkas-style dual witness space |
| **Remark 1.5** | Entanglement polytopes & Gibbs variational duality | [01 §2.2](01-strassen-to-euclidean-spectrum.md) | Kirwan convexity of reachable local spectra $\Delta(T)$; free-energy maximization $\max_p [h_2(p)+p\log A+(1-p)\log B] = \log(A+B)$ repairs $\oplus$-additivity |
| **Remark 1.6** | Star-tree metrics & Buneman's four-point condition | [01 §2.3](01-strassen-to-euclidean-spectrum.md) | Every triangle is a star-tree metric, but a $3\times 4$ rectangle ($6 < 8 < 10$) violates the four-point condition |
| **Remark 1.7** | Support functions, Minkowski sums, mean width & Behrend sets | [01 §3.2](01-strassen-to-euclidean-spectrum.md) | Directional shadows average to $\frac{1}{2}\operatorname{per}(K)$ in $\mathbb R^2$; $Q+(-Q)$ decomposes into 3 segments; thin spheres build $n^{1-o(1)}$ 3-AP-free sets |
| **Remark 1.8** | Self-reference / diagonalization vs. explicit construction | [01 §3.3](01-strassen-to-euclidean-spectrum.md) | Feeding a compressed network to itself ($Z = \hat Z + I$) proves existence of flat spaces without giving an evaluation formula |

### $p$-adic analysis, adèles, and cross-place arithmetic (Note 02)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 2.1** | $p$-adic valuations, ultrametric inequality & $\mathbb Q_p$ | [02 §1](02-dual-error-and-cross-place-transfer.md) | Higher $p$-divisibility means smaller $\lvert x\rvert_p = p^{-v_p(x)}$; $\lvert x+y\rvert_p \le \max(\lvert x\rvert_p,\lvert y\rvert_p)$; Ostrowski exhausts all absolute values on $\mathbb Q$ |
| **Remark 2.2** | Number fields, places & restricted product $\mathbb A_K$ | [02 §3.1](02-dual-error-and-cross-place-transfer.md) | Almost-everywhere integrality ($a_v \in \mathcal O_v$) makes $\mathbb A_K$ locally compact and hosts the global product formula |
| **Remark 2.3** | Field trace $\operatorname{Tr}_{K/\mathbb Q}$ as matrix trace | [02 §3.2](02-dual-error-and-cross-place-transfer.md) | Sums all complex embeddings into $\mathbb Q$, letting a tuned multiplier $\xi$ isolate one embedding inside a rational tensor |
| **Remark 2.4** | Vandermonde interpolation, conditioning & denominator bit-budgets | [02 §3.2](02-dual-error-and-cross-place-transfer.md) | Any real-interval nodes incur exponential $\kappa_2(V)$ (Gautschi/Beckermann) and linear $2$-adic denominators, entering Paper 02 through bit-width $b$ |

### Heights, functional distributions, Rényi–Smith duality, and flags (Note 03)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 3.1** | Totally imaginary fields & projective logarithmic height $h_F$ | [03 §1](03-adelic-comparison-and-filtrations.md) | Uniformly complex infinite places; $h_F(cT)=h_F(T)$ measures irreducible arithmetic bit-size after clearing common factors |
| **Remark 3.2** | Functional-space probability measures & plurisubharmonicity | [03 §2](03-adelic-comparison-and-filtrations.md) | $\mathbb E P_v(T)$ averages over candidate functionals (minimax style), not places/entries; PSH supplies complex-line maximum principles |
| **Remark 3.3** | Rényi-$\alpha$ entanglement entropy hierarchy | [03 §3](03-adelic-comparison-and-filtrations.md) | $S_0 \ge S_\alpha \ge S_1 \ge S_2 \ge S_\infty$; $\operatorname{gap}_\infty = d(S_0 - S_\alpha)$ measures Schmidt-spectrum non-flatness |
| **Remark 3.4** | Smith normal form (SNF) over a PID vs. SVD | [03 §3](03-adelic-comparison-and-filtrations.md) | $\mathrm{GL}_n(\mathbb Z_p)$ unimodular diagonalization is the exact $p$-adic twin of unitary SVD, with determinantal divisors mirroring Cauchy–Binet |
| **Remark 3.5** | Why HOSVD (Tucker) is *not* unitary diagonalization | [03 §3.2](03-adelic-comparison-and-filtrations.md) | All-orthogonal Tucker cores are generically dense, not diagonal, blocking direct evaluation via $\operatorname{soft}_W$ on order $\ge 3$ |
| **Remark 3.6** | Filtrations, complete flags, Hodge structures & Bruhat bases | [03 §5](03-adelic-comparison-and-filtrations.md) | Any two flags share an adapted basis (Bruhat), while three lines in $\mathbb C^2$ cannot—mirroring non-commuting quantum observables |

### Order-3 obstructions and $p$-adic rank jumps (Note 04)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 4.1** | Mode-$s$ matricization & all-orthogonal HOSVD cores | [04 §1](04-order3-counterexamples.md) | Unfolding an order-$3$ tensor fixes $U_s$ via $T_{(s)}$ SVD; all-orthogonal cores are gauge-ambiguous on degenerate spectra and fail contraction monotonicity |
| **Remark 4.2** | Subtlety of the $\lambda \to \infty$ direct-sum cancellation for $S_1$ | [04 §2](04-order3-counterexamples.md) | At $\alpha = 1$, $S_1$ asymptotically tracks $\operatorname{soft}_{W+\lambda/2}$ up to $O(1/\lambda)$, yet fails both $\operatorname{soft}$ on unequal norms and contraction monotonicity at finite $\lambda$ |
| **Remark 4.3** | Matrix pencils, $p$-adic degeneration & bare $\operatorname{rank}_{\mathbb F_p}$ | [04 §3](04-order3-counterexamples.md) | $2\times 2\times 2$ rank-$2$ reduces to pencil diagonalizability; $T_{p,m} \to W \pmod{p^m}$ jumps rank $2 \to 3$, violating $P_p \le H + \lambda\log F_p$ if bare $\operatorname{rank}_{\mathbb F_p}$ is used |

### Hyperdeterminants, integral orbits, entanglement polytopes, and Rényi functionals (Note 05)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 5.1** | Cayley's hyperdeterminant, $3$-tangle $\tau = 4\lvert\operatorname{Det}\rvert$ & $\mathrm{SL}_2^{\times 3}$ invariants | [05 §1](05-order3-bounds-and-hyperdeterminant.md) | Degree-$4$ pencil discriminant generating $\mathrm{SL}_2^{\times 3}$ invariants; separates $\mathrm{GHZ}$ ($\operatorname{Det}=1$) from $W$ ($\operatorname{Det}=0$) and equals $\tau/4$ |
| **Remark 5.2** | $p$-adic integral orbits $\mathrm{GL}_2(\mathbb Z_p)^{\times 3}$ vs. rational orbits $\mathrm{GL}_2(\mathbb Q)^{\times 3}$ | [05 §2](05-order3-bounds-and-hyperdeterminant.md) | $T_{p,m}, S_{p,m}$ are unimodularly equivalent to $\mathrm{GHZ}$ at every $\ell \neq p$ ($\operatorname{gap}_\ell = 0$), isolating the entire height budget onto $\{p, \infty\}$ |
| **Remark 5.3** | Three-qubit entanglement polytope facets ($\Delta(\mathrm{GHZ})$ vs. $\Delta(W)$) | [05 §3](05-order3-bounds-and-hyperdeterminant.md) | Higuchi–Sudbery–Szulc triangle inequalities cut out $\Delta(\mathrm{GHZ})$; $W$-class adds the single facet $x_1+x_2+x_3 \le 1$ (Walter–Doran–Gross–Christandl) |
| **Remark 5.4** | Rényi-$\alpha$ quantum functionals (Vrana 2023; Bugár–Vrana 2024) | [05 §4](05-order3-bounds-and-hyperdeterminant.md) | Schur–Weyl regularization hits Paper 03's exact $\operatorname{soft}_{W+\lambda/2}$ law on triangles over $\mathbb C$, stopping at the $\lvert S\rvert\ge 4$ geometric wall and the $p$-adic wall |

### Finite-$n$ Schur–Weyl convergence and Vrana Rényi functionals (Note 06)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 6.1** | Schur–Weyl duality, Young diagrams, Keyl–Werner & Johnson scheme $J(n,w)$ | [06 intro](06-vrana-renyi-and-schur-weyl-convergence.md) | Hook-length $\dim[\mu]$, Keyl–Werner concentration, Weyl-chamber Vandermonde repulsion, Kronecker selection rules, and $(m+1)$-dim Johnson tridiagonal projectors |
| **Remark 6.2** | Exact $(\log n)/n$ Schur–Weyl saddle-point laws & $1/n$ curvature | [06 §2](06-vrana-renyi-and-schur-weyl-convergence.md) | Facet ratio $r(n)=\frac{1}{4}+\frac{27}{32n}-\frac{189}{256n^2}+O(n^{-3})$ yields exact `max`/`sum` $(\log n)/n$ rates on $W$, with a $1-c/n$ correction ($c\approx 6.4$) dominating pre-asymptotic `sum` slopes |
| **Remark 6.3** | Finite-$n$ vacuum trapping on $T_{p,m}$ & mirror validation of Prop. 5.2 | [06 §2](06-vrana-renyi-and-schur-weyl-convergence.md) | `max` stays trapped at $(0,0,0)$ until $n \gtrsim 1/x^*$ ($n=6,8,11$), while $P^{\mathrm{Vrana}}(S(\epsilon))-2\log\epsilon = P^{\mathrm{Vrana}}(T(1/\epsilon)) \to P^{\mathrm{Vrana}}(W)$ validates Prop. 5.2's mirror law |

### 2D square cluster-state bounds and planar cut geometry (Note 07)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 7.1** | Crofton's kinematic line measure & $\widetilde R_{\mathrm{geom}}$ vs. spectral price $H$ | [07 §1](07-cluster-price-and-planar-bounds.md) | Rigid-motion-invariant $dL = d\theta\,dp$ gives $\mu(L \text{ sep. } S_i)=2W(S_i)$, pinning $\widetilde R_{\mathrm{geom}}(\lvert C_\square\rangle)=10$ bits while leaving spectral $H < \mathcal C$ open |
| **Remark 7.2** | Walsh–Hadamard, Lindsey's lemma, Luque–Thibon & tri-colored sum-free sets | [07 §2](07-cluster-price-and-planar-bounds.md) | Disjoint-support linear combinations beat Lindsey's $KL \le 2^n$; degree-$2$ $\mathrm{SL}_2^{\times 4}$ invariant $H_{\mathrm{LT}}$ blocks $n=1$ degeneration; XOR subrank equals tri-colored sum-free size |

### Physics and tensor-network worked-example concepts (Note 08)

| Remark | Concept | Where | One-line takeaway |
| :--- | :--- | :--- | :--- |
| **Remark 8.1** | AKLT valence-bond solids, SPT string order & measurement teleportation | [08 Ex. 1](08-physics-and-tn-worked-examples.md) | Spin-$1$ projection $P_{S=1}$ loses zero Euclidean price along a 1D straight AKLT chain ($H = N-1$ bits), while closing a 3-site loop compresses $\langle 2,2,2\rangle \to \varepsilon_3$ under $H_{\mathrm{CVZ}}$ |
| **Remark 8.2** | Graph/cluster states, PEPS bond counting & stabilizer parity duality | [08 Ex. 2](08-physics-and-tn-worked-examples.md) | Multipoint shared labels undercut naive $\chi=2$ PEPS perimeter counting ($14 \to 7$ bits for toric-code star; $14 \to 11 \to 10$ bits for $\lvert C_\square\rangle$) |
| **Remark 8.3** | Rainbow/thermofield-double states & Eckart–Young vs. rate rigidity | [08 Ex. 3](08-physics-and-tn-worked-examples.md) | Eckart–Young governs finite-$\chi$ Archimedean truncation, whereas Paper 02's Claimed Thm. 1.1 posits asymptotic rate rigidity immune to $2^q$ modular corruption |
| **Remark 8.4** | Single-magnon $W$ spin waves, border rank & Pauli tomography frames | [08 Ex. 5–6](08-physics-and-tn-worked-examples.md) | Weak-field magnon border rank ($\epsilon\to 0$) is the Archimedean twin of $p$-adic degeneration ($T_{p,m}$); adding $Y$ to $Z, X$ crosses from Bruhat $\mathrm{GHZ}_2$ into rank-$3$ $\mathfrak{sl}_2$ |

---

## 5. Reproducible verification scripts

All numerical values, exact rational invariants, and counterexample checks in Notes 02 and 04–08 are verified by standalone Python 3 and Julia standard-library scripts (zero external dependencies):

| Script | Scope | Key assertions verified |
| :--- | :--- | :--- |
| [scripts/order3_counterexamples.py](scripts/order3_counterexamples.py) | Note 04 (WP1) | HOSVD core failure on $W$, $X$, $X_\varepsilon$; Rényi-$\alpha$ Square Counterexample & finite-$\lambda$ $S_1$ failures; exact $R_{\mathbb Q}(T_{p,m})=2$ vs. $R_{\mathbb F_p}(W)=3$ (pencil + brute-force over $\mathbb F_2$) |
| [scripts/hyperdet_sandwich.py](scripts/hyperdet_sandwich.py) | Note 05 Part I (WP3) | Exact `Fraction` Cayley hyperdeterminant $\operatorname{Det}(T_{p,m})=p^{2m}$, $\operatorname{Det}(S_{p,m})=p^{6m}$; unimodularity at $\ell\neq p$; mirror sandwich bounds & diagonal AM–GM checks |
| [scripts/cvz_polytope_and_p02_sweep.py](scripts/cvz_polytope_and_p02_sweep.py) | Note 05 Part II (WP2) & Note 02 §2.3 | Exact KKT optimization of $F^{\hat\theta}(W)$ over $\Delta(W)$ & leg-movement Lipschitz; Rényi-$\alpha$ candidate audits; $3\times 4$ rectangle Crofton cuts & $\operatorname{soft}$ failure; Paper 02 sweep across $(n, b, q, \lVert L\rVert_F)$ |
| [scripts/schur_weyl_convergence.jl](scripts/schur_weyl_convergence.jl) | Note 06 | Brute-force $S_n$ cross-checks ($<10^{-12}$); 512-bit `BigFloat` + Kronecker-pruned $W$ ($n\le 42$), `SymTridiagonal` facet ratio $r(180)$, and $(\log n)/n$ fits; exact $\varepsilon_3$ ($n\le 7$, equilat & $3$-$4$-$5$); 512-bit `BigFloat` $(T_{p,m}, S_{2,1}, \psi_{0.1})$ ($n\le 16$) vs. Vrana Eq. (33) limits |
| [scripts/cluster_price_and_bounds.py](scripts/cluster_price_and_bounds.py) | Note 07 & Note 06 Prop. 6.2 | Auxiliary-point 10-bit contraction & Crofton counterexamples ($W$, $U\oplus V$); exact rational $W_3 H_8 Z_3 = \mathbf 1_4\mathbf 1_4^T$ ($H\ge 20/3$), exact integer $\langle 3\rangle_4\otimes\lvert C_\square\rangle^{\otimes 2}\succeq E_{AC}(4)\otimes E_{BD}(4)$, $\mathcal M_{\mathbb F_2}$ XOR form, Luque–Thibon $H_{\mathrm{LT}}$, 8-bit automorphism midpoint, and 2-qubit $E_\alpha < E^\alpha$ gap |
| [scripts/physics_tn_examples.py](scripts/physics_tn_examples.py) | Note 08 (Ex. 1–6) | Open/periodic AKLT contractions ($\varepsilon_3$); $\lvert C_\square\rangle$ & toric-code star cut ranks + 11-bit contraction; $I_{64}$ SVD vs. Paper 02; four-quadrant Prop. 3.1 SNF/SVD audit; $\lvert\psi_\epsilon\rangle$ golden-ratio peak; Pauli $Z/X/Y$ Bruhat & $\mathfrak{sl}_2$ spectra |

---

## 6. Position inside the 21-paper ATG dependency graph

```mermaid
flowchart TD
    P01["Paper 01: Euclidean geometry in the asymptotic spectrum"]
    P02["Paper 02: Arithmetic tensor geometry (Y = Z + G + L)"]
    P03["Paper 03: Adelic comparison & Hodge filtrations"]
    P14["Paper 14: Simultaneous adelic comparison"]
    B1["Branch 1: Periods, monodromy & transcendence (04 -> 05, 06, 07, 11, 12; 09)"]
    B2["Branch 2: Diophantine heights & Beal / abc / Vojta (08 -> 13; 15 -> 16 -> 17)"]
    B3["Branch 3: Zeta / L-functions, Sha & BSD rank (10; 18 -> 19 -> 20)"]
    B4["Branch 4: Char-p Tate conjecture via communication bounds (21)"]

    P01 --> P02 --> P03 --> P14
    P03 --> B1
    P01 --> B2
    P14 --> B2
    P01 --> B3
    P03 --> B3
    P14 --> B3
    P01 --> B4
```

## 7. Cross-references to the core `TNs Supplement` tracks

- [nla-02](../../docs/nla/02-svd.md) — SVD truncation and Frobenius perturbation (Archimedean counterpart to Paper 02's dual-error bound and Paper 03's two-site Rényi-$\alpha$ functional).
- [nla-03](../../docs/nla/03-conditioning.md) — Matrix conditioning and perturbation amplification §§1–4 (context for Paper 02 Remark 2.4's Gautschi/Beckermann Vandermonde conditioning).
- [tn-01](../../docs/tn/01-mps-geometry.md) — MPS/MPO gauge, Schmidt rank, and bipartite entanglement scaling (contrasted with Paper 01's non-constructive multipartite mean-width geometry).
- [tn-02](../../docs/tn/02-mpo-compression.md) — Upper-triangular FSM MPO structure (algebraically homologous to Paper 08's single-defect decoder stack $X_m$).
- [sym-03](../../docs/sym/03-abelian-block-sparse.md) — Block-sparse direct sums over symmetry sectors (contrasted with Paper 01's $\oplus$-additivity obstruction and Paper 03's filtration/flag encodings).
