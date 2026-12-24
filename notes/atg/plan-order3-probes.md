---
title: "Development plan: explicit order-3 tensor probes beyond Proposition 3.1"
tags:
  - topic/atg
  - concept/asymptotic-spectrum
  - concept/tensor-networks
  - concept/quantum-functionals
status: completed
series: "ATG reading notes (informal)"
source: "Building on Notes 01–03 (Proposition 3.1); Dür–Vidal–Cirac 2000; Walter–Doran–Gross–Christandl 2013; Vrana–Christandl 2015; Christandl–Vrana–Zuiddam 2018/2023"
---

*Planning blueprint for extending [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), Proposition 3.1 from two-site matrices to explicit order-$3$ (and four-site non-tree) test tensors. No new claims are proved here; this note specifies the benchmark tensor zoo, the four staged work packages, concrete hypotheses to prove or refute, and verification deliverables.*

> [!tip] Execution status (completed)
> All four work packages have been completed and verified under `notes/atg/`:
> - **WP1:** [04-order3-counterexamples.md](04-order3-counterexamples.md) and [scripts/order3_counterexamples.py](scripts/order3_counterexamples.py)
> - **WP3 & WP2:** [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), [scripts/hyperdet_sandwich.py](scripts/hyperdet_sandwich.py), and [scripts/cvz_polytope_and_p02_sweep.py](scripts/cvz_polytope_and_p02_sweep.py)
> - **Index & Remark glossary:** synced in [00-index.md](00-index.md) (Remarks `4.1`–`4.3` and `5.1`–`5.4`).

# Development Plan: Explicit Order-3 Tensor Probes Beyond Proposition 3.1

## 1. Motivation and core question

In [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), §3, **Proposition 3.1** completely solved Paper 03 Theorem A.1 on two-site tensors (matrices) unconditionally:
- Unitary SVD fixes $P_\infty(M) = \lambda \log F_\infty(M) + d\,S_\alpha(\rho)$ with $\alpha = \frac{\lambda}{2d+\lambda} \in (0,1)$;
- $\mathrm{GL}(\mathcal O_v)$ Smith normal form fixes $P_p(M) = d \log \sum_j |a_{p,j}|_p^{\lambda/d}$;
- Cauchy–Binet plus the product formula on one nonzero $r\times r$ minor proves $\sum_v n_v (P_v(M) - H(M)) \ge \frac{\lambda}{2}\log r \ge 0$ without needing Paper 03's 218-page Height Estimate.

At order $3$ ($|S| = 3$), unitary diagonalization, $p$-adic Smith normal form, and Cauchy–Binet all disappear simultaneously. The goal of the next development phase is **not** to attempt a full verification of Paper 03's general theorem, but to build an **explicit, computable laboratory of small order-$3$ integer and complex tensors** that pinpoints:
1. Exactly how and why naive extensions of Proposition 3.1 break;
2. What computable upper/lower bounds *do* exist at $v \mid \infty$ (via CVZ and Rényi quantum functionals on entanglement polytopes) and at $v \nmid \infty$ (via Cayley's hyperdeterminant and matrix pencils on $2\times 2\times 2$ tensors);
3. Where the genuine jump from deterministic local functionals to Borel probability distributions (and from star-tree metrics at $|S|=3$ to Euclidean geometry at $|S|=4$) becomes forced.

---

## 2. Benchmark tensor zoo

All experiments and explicit calculations center on five concrete small-dimension tensors:

| ID | Tensor | Shape | Known algebraic / QI invariants | Role in the plan |
| :--- | :--- | :---: | :--- | :--- |
| **B1** | $\mathrm{GHZ} = \langle 2 \rangle_3 = e_{000} + e_{111}$ | $2\times 2\times 2$ | $R = \underline R = \widetilde R = \widetilde Q = 2$; $\operatorname{Det}(\mathrm{GHZ}) = 1$ | Sanity benchmark: locally diagonalizable at both $\infty$ and $p$, so $H, P_\infty, P_p$ are exact |
| **B2** | $W = e_{100} + e_{010} + e_{001}$ | $2\times 2\times 2$ | $R = 3$, $\underline R = \widetilde R = 2$, $\widetilde Q = 2^{h_2(1/3)} = 3/2^{2/3} \approx 1.8899$; $\operatorname{Det}(W) = 0$ | Archetypal non-diagonalizable tensor; tests whether $\mathbb E P_\infty(W)$ separates from $H(W)$ |
| **B3** | $T_{p,m} = \frac{1}{p^m}\bigl((e_0 + p^m e_1)^{\otimes 3} - e_0^{\otimes 3}\bigr) = W + p^m \bar W + p^{2m} e_{111}$ | $2\times 2\times 2$ | $R_{\mathbb Q}(T_{p,m}) = 2 < 3 = R_{\mathbb F_p}(T_{p,m})$; $\operatorname{Det}(T_{p,m}) = p^{2m}$; $h_F(T_{p,m}) = \frac{1}{2}\log(3 + 3p^{2m} + p^{4m})$ | **Killer arithmetic counterexample:** rank *jumps up* mod $p$, while $p$-adic hyperdeterminant vanishes to order $2m$ |
| **B4** | $\langle 2,2,2 \rangle = E_{AB}(2)\otimes E_{BC}(2)\otimes E_{CA}(2)$ | $4\times 4\times 4$ | $R = 7$, $\widetilde Q = 4$, $H_{\text{tri}} = P\log 2$ (exact on any triangle!) | Graph-tensor / cyclic-MPS benchmark; tests how $P_v$ behaves on tensor products of bipartite wires |
| **B5** | $3\times 4$ rectangle pairings ($E_{AC}\otimes E_{BD}$, $D_S(2)$, $E_{AB}\otimes E_{CD}$, and block direct sums) | $4$-site | Non-tree Euclidean metric ($6 < 7 < 8 < 10$) | Tests the $\lvert S\rvert=3 \to \lvert S\rvert=4$ boundary where CVZ singleton functionals fail to match Euclidean distances |

---

## 3. Staged work packages (WP1–WP4)

### WP1 — Counterexample bank: breaking three naive lifts of Proposition 3.1
*Target output: new note `notes/atg/04-order3-counterexamples.md`.*

Construct and prove three crisp failure modes showing why order-$3$ local functionals cannot be built by naive matrix tricks:

1. **Failure of HOSVD core Rényi entropy:** Compute the explicit HOSVD of $W$ (B2) and a weighted variant $W_c = e_{100} + e_{010} + c\,e_{001}$; demonstrate that naively applying Rényi-$\alpha$ entropy to the squared entries of the HOSVD core violates either local contraction monotonicity ($\|L\|_\infty \le 1$) or $\otimes$-additivity.
2. **Failure of bipartite flattening Rényi-$S_\alpha$ averaging:** Generalize the Square Counterexample ([01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), §2.1) from Rényi-$0$ ($\log \operatorname{rank}$) to Rényi-$\alpha$ ($\alpha \in (0,1]$): check whether taking a weighted average of $S_\alpha(\rho_{A|B})$ across cuts violates the $\operatorname{soft}_{W(S)+\lambda/2}$ direct-sum axiom (8) of Paper 03.
3. **Failure of bare mod-$p$ tensor rank ($p$-adic rank-increase trap):** Using **B3** ($T_{p,m} = W + p^m\bar W + p^{2m}e_{111}$), verify explicitly that:
   - All three $2 \times 4$ flattenings have rank $2$ over both $\mathbb Q$ and $\mathbb F_p$;
   - Over $\mathbb Q$, $T_{p,m} = (A_1 \otimes A_2 \otimes A_3)\mathrm{GHZ}$ has exact tensor rank $2$ and $H(T_{p,m}) = H(\mathrm{GHZ}) = W(S)\log 2$;
   - Reducing modulo $p$ yields $T_{p,m} \equiv W \pmod{p^m}$, whose $\mathbb F_p$-tensor rank **increases** from $2$ to $3$!
   This proves rigorously why any valid $p$-adic local functional $P_p$ obeying $P_p(T) \le H(T) + \lambda\log F_p(T)$ cannot be defined from bare $\operatorname{rank}_{\mathbb F_p}(T)$ and instead must track $p$-adic degeneration / integral orbit obstructions.

### WP2 — Archimedean bounds on 3-site tensors: CVZ & Rényi quantum functionals vs. $P_\infty$
*Target output: section in `notes/atg/05-order3-bounds-and-hyperdeterminant.md`.*

Exploit the special fact from [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), §2.3 that on **3 sites** every Euclidean triangle $(d_{AB}, d_{BC}, d_{AC})$ *is* a star-tree metric with $\theta_A = \frac{1}{2}(d_{AB}+d_{AC}-d_{BC})$, etc.:

1. **Exact CVZ evaluation on B1–B4:** Compute $F^{\hat\theta}(W)$ on an arbitrary triangle (using the exact three-qubit entanglement polytope facet $x_1 + x_2 + x_3 \le 1$, where uniform $\theta = (1/3,1/3,1/3)$ gives $F^{\hat\theta}(W) = 2^{h_2(1/3)} = 3/2^{2/3}$), and compare $W(S)\log F^{\hat\theta}(T)$ with the interval $[\widetilde Q(T), \widetilde R(T)]$ and with Paper 01's exact geometric price on $\langle 2,2,2 \rangle$.
2. **Test candidate Archimedean $P_\infty$ via Rényi quantum functionals (Vrana 2021 / CVZ):** Check whether the $\alpha$-deformed quantum functionals (which replace von Neumann entropy $S_1$ by Rényi-$\alpha$ entropy over local projections/orbit closures) satisfy Theorem A.1(2)'s contraction monotonicity, $\otimes$-additivity, and $\operatorname{soft}_{W(S)+\lambda/2}$ direct-sum rule on $3$-site tensors—and determine explicitly where they agree with or deviate from Paper 03's axioms!
3. **Boundary at $|S| = 4$ (B5):** Record cleanly how this star-tree escape route breaks immediately on the $3\times 4$ rectangle (B5), where no singleton weighting $\theta$ matches all pairwise distances.

### WP3 — Non-Archimedean $2\times 2\times 2$ analysis: Cayley's hyperdeterminant and $\operatorname{gap}_p(T_{p,m})$
*Target output: companion section in `notes/atg/05-order3-bounds-and-hyperdeterminant.md`.*

For $2\times 2\times 2$ tensors over $\mathbb Q$, **Cayley's hyperdeterminant** $\operatorname{Det}(T)$ (degree $4$, homogeneous of degree $2$ in each $\det g_s$ under $\mathrm{GL}_2^{\times 3}$) is the closest higher-order relative of $\det(M)$:

1. **Axiomatic lower and upper bounds on $P_p(T_{p,m})$ using Theorem A.1(2) & (4) alone:**
   - Express $T_{p,m} = (A_1 \otimes A_2 \otimes A_3)\mathrm{GHZ}$ and $\mathrm{GHZ} = (A_1^{-1} \otimes A_2^{-1} \otimes A_3^{-1})T_{p,m}$ explicitly with $A_1 = \bigl(\begin{smallmatrix} p^{-m} & -p^{-m}\\ 1 & 0 \end{smallmatrix}\bigr)$ and $A_2 = A_3 = \bigl(\begin{smallmatrix} 1 & 1\\ p^m & 0 \end{smallmatrix}\bigr)$.
   - Compute the exact operator norms $\|A_s\|_p$, $\|A_s^{-1}\|_p$, $\|A_s\|_\infty$, $\|A_s^{-1}\|_\infty$ and apply Theorem A.1(4) ("operator cost bound") in both directions to sandwich $P_p(T_{p,m})$ and $P_\infty(T_{p,m})$ purely from the axioms—without knowing the underlying probability measure!
   - Compare the resulting lower bound on $\operatorname{gap}_p(T_{p,m}) + \operatorname{gap}_\infty(T_{p,m})$ against the exact height budget $\lambda h_F(T_{p,m}) = \frac{\lambda}{2}\log(3 + 3p^{2m} + p^{4m})$ as $m \to \infty$, and check how the slope tracks $v_p(\operatorname{Det}(T_{p,m})) = 2m$!
2. **Test whether $\operatorname{Det}(T)$ yields a matrix-style AM–GM inequality on generic $2\times 2\times 2$ integer tensors:** Explore whether $\log |\operatorname{Det}(T)|_v$ can play the role of $\log|\mu|_v$ from Proposition 3.1 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), Eqs. (19)–(20)) on the open rank-$2$ orbit ($\operatorname{Det}(T) \neq 0$), and pinpoint exactly where the analogy fails when $\operatorname{Det}(T) = 0$ (the $W$-state orbit).

### WP4 — Lightweight reproducible verification scripts (outside CI `checks/`)
*Target output: optional standalone scripts under `notes/atg/scripts/` (Python/Julia), keeping `checks/` and `docs/` untouched.*

1. Exact rational $2\times 2\times 2$ analyzer: Cayley hyperdeterminant $\operatorname{Det}(T)$, flattening ranks & Smith normal forms over $\mathbb Z_p$, operator-norm sandwich bounds on $P_p(T_{p,m})$ and $P_\infty(T_{p,m})$ from WP3.
2. Entanglement polytope & CVZ quantum functional optimizer on 3-qubit states ($W$, $W_c$, $T_{p,m}$).
3. Paper 02 dual-error parameter sweep: plotting the exact tightness gap of [02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md), Eqs. (7) and (10) across copy number $n$, bit-width $b$, and $2$-adic depth $q$.

---

## 4. Recommended execution order and scope guardrails

- **Suggested order:** **WP1** (fastest payoff, sharpens intuition via concrete counterexamples) $\to$ **WP3** (direct axiomatic sandwich on $T_{p,m}$ + Cayley hyperdeterminant, immediately extends Proposition 3.1!) $\to$ **WP2** (CVZ / Rényi quantum functionals on triangles vs. 4-site rectangle) $\to$ **WP4** (reproducible scripts to verify every number).
- **Epistemic guardrail:** All results in WP1 and WP3 that rely solely on linear algebra, invariant theory, and Theorem A.1's *stated axioms* must be clearly separated from unverified claims about the *existence* of Paper 03's order-$\ge 3$ functionals.
- **Vault isolation guardrail:** Keep all exploratory notes and scripts inside `notes/atg/` so the core `docs/` tracks and `bash checks/run_ci.sh` remain completely clean unless explicitly promoted later.
