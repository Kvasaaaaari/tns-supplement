---
title: "Order-3 counterexamples: why Proposition 3.1 cannot lift naively (WP1)"
tags:
  - topic/atg
  - concept/asymptotic-spectrum
  - concept/tensor-networks
  - concept/hosvd
  - concept/entanglement
status: draft
series: "ATG reading notes (informal)"
source: "WP1 of plan-order3-probes.md; De Lathauwer–De Moor–Vandewalle 2000 (HOSVD); Dür–Vidal–Cirac 2000; verified by scripts/order3_counterexamples.py"
---

*Informal formal-theory note (outside the CI-tracked `docs/` curriculum). Sequel to [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), executing WP1 of [plan-order3-probes.md](plan-order3-probes.md). All theorems and counterexamples below are proved unconditionally from linear algebra, quantum information, and the stated axioms of ATG Paper 03 Theorem A.1, and independently verified by [order3_counterexamples.py](scripts/order3_counterexamples.py).*

> [!note] Epistemic boundary
> Nothing in this note depends on unverified proofs from the ATG preprints. Every counterexample tests concrete candidate functionals directly against the *stated axioms* of Paper 03 Theorem A.1 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), §2) and Strassen's asymptotic spectrum ([01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), §1).

# Order-3 counterexamples: why Proposition 3.1 cannot lift naively

Proposition 3.1 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), §3) established that on two-site tensors (matrices), Paper 03's local functionals are uniquely fixed to Rényi-$\alpha$ entanglement entropy at $v \mid \infty$ (via SVD) and Smith normal form decay at $v \nmid \infty$. When moving to order-$3$ (and four-site) tensors, three tempting "matrix-inspired" candidates fail completely:

1. **Archimedean HOSVD core Rényi-$\alpha$ functional** (§1) — breaks gauge uniqueness, violates Paper 03's local upper bound $P_\infty \le H + \lambda\log F_\infty$ on the $W$-state, and strictly violates local contraction monotonicity ($\|M_\varepsilon\|_\infty = 1$) on a unique-HOSVD perturbation of the 3-qubit parity tensor.
2. **Weighted bipartite flattening Rényi-$\alpha$ averaging** (§2) — strictly violates the $\operatorname{soft}_{W(S)+\lambda/2}$ direct-sum rule at every finite $\lambda > 0$ on the unit-square $U \oplus V$, while its $\alpha = 1$ (von Neumann) limit violates both finite-$\lambda$ direct sums and contraction monotonicity.
3. **Bare modulo-$p$ tensor rank** (§3) — unlike matrix rank, order-$3$ tensor rank can **strictly increase** upon reduction modulo $p$, exhibited by $T_{p,m} = W + p^m \bar W + p^{2m} e_{111}$ ($R_{\mathbb Q} = 2 < 3 = R_{\mathbb F_p}$).

---

## 1. Failure of the HOSVD core Rényi-$\alpha$ functional

### 1.1 The candidate lift

For a matrix $M = U\Sigma V^*$, Proposition 3.1 writes $P_\infty(M) = (d + \lambda/2)\log\sum_j |\Sigma_{jj}|^{2\alpha}$ with $\alpha = \frac{\lambda}{2d+\lambda}$. A natural first guess for an order-$3$ tensor $T \in \mathbb C^{n_1 \times n_2 \times n_3}$ placed on a triangle $S$ of half-perimeter $W(S)$ is to compute its **Higher-Order SVD (HOSVD)** $T = (U_1 \otimes U_2 \otimes U_3) C$ and evaluate the exact same formula on the core tensor entries $C_{ijk}$:

$$
\widetilde P_{\mathrm{HOSVD}}(T) := \left(W(S) + \frac{\lambda}{2}\right)\log \sum_{i,j,k} |C_{ijk}|^{2\alpha} = \lambda \log \|T\|_F + W(S)\,S_\alpha\!\bigl(\{q_{ijk}\}\bigr),
\tag{1}
$$

where $\alpha := \frac{\lambda}{2W(S) + \lambda} \in (0, 1)$ and $q_{ijk} := |C_{ijk}|^2 / \|C\|_F^2$ ($\sum_{i,j,k} q_{ijk} = 1$). On any unitarily diagonalizable tensor such as $\mathrm{GHZ} = e_{000} + e_{111}$, $C = \mathrm{GHZ}$ has two unit entries, giving $\widetilde P_{\mathrm{HOSVD}}(\mathrm{GHZ}) = (W(S) + \lambda/2)\log 2$, matching Paper 03 Eq. (9).

> [!note] Remark 4.1 — Mode-$s$ matricization and all-orthogonal HOSVD cores
> For $T \in \mathbb C^{n_1 \times n_2 \times n_3}$, the **mode-$s$ matricization** (unfolding/flattening) $T_{(s)} \in \mathbb C^{n_s \times \prod_{t \neq s} n_t}$ arranges the $s$-th index as rows and the remaining indices as columns. Letting $T_{(s)} = U_s \Sigma_s V_s^*$ be the ordinary matrix SVD of each unfolding, the **HOSVD core** is $C := (U_1^* \otimes U_2^* \otimes U_3^*)T$. Its slices along any mode are pairwise orthogonal (all-orthogonality) and their Frobenius norms equal the mode-$s$ singular values $\Sigma_s$, so $\|C\|_F = \|T\|_F$. However, when a mode-$s$ flattening has **degenerate singular values**, $U_s$ is only determined up to an arbitrary unitary rotation inside the degenerate eigenspace—which mixes core entries and changes $\sum |C_{ijk}|^{2\alpha}$!

### 1.2 Three independent failures of $\widetilde P_{\mathrm{HOSVD}}$

**Proposition 4.1 (Refutation of $\widetilde P_{\mathrm{HOSVD}}$).** Let $S$ be an equilateral triangle of side $L > 0$, so $W(S) = \frac{3}{2}L$, and let $\lambda > 0$.

1. **Violation of Paper 03 Theorem A.1(3) on the $W$-state.** For $W = e_{100} + e_{010} + e_{001}$, every mode-$s$ flattening has distinct singular values $(\sqrt 2, 1)$, so $C = W$ uniquely (up to diagonal phases). Thus $\widetilde P_{\mathrm{HOSVD}}(W) = (W(S) + \lambda/2)\log 3$. Yet $W \unlhd \mathrm{GHZ}$ implies $W \lesssim \mathrm{GHZ}$ and hence $H(W) \le H(\mathrm{GHZ}) = W(S)\log 2$ ([01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), Eq. (8)), while $\|W\|_F = \sqrt 3$. Therefore $\widetilde P_{\mathrm{HOSVD}}(W)$ exceeds the mandatory upper bound $H(W) + \lambda\log F_\infty(W)$ by a strictly positive margin independent of $\lambda$:
   $$
   \widetilde P_{\mathrm{HOSVD}}(W) - \bigl(H(W) + \lambda\log\|W\|_F\bigr) \ge W(S)\log\frac{3}{2} > 0.
   \tag{2}
   $$
2. **Gauge ambiguity on the 3-qubit parity tensor.** Apply the unitary Hadamard gate $U_H = \frac{1}{\sqrt 2}\bigl(\begin{smallmatrix}1 & 1\\ 1 & -1\end{smallmatrix}\bigr)$ to all three legs of $\mathrm{GHZ}$:
   $$
   X := U_H^{\otimes 3}\,\mathrm{GHZ} = \frac{1}{\sqrt 2}\bigl(e_{000} + e_{011} + e_{101} + e_{110}\bigr).
   \tag{3}
   $$
   Every mode-$s$ flattening of $X$ has degenerate singular values $(1, 1)$, so both $C^{(1)} = \mathrm{GHZ}$ (choosing $U_s = U_H$) and $C^{(2)} = X$ (choosing $U_s = I_2$, since $X$ is already all-orthogonal) are valid HOSVD cores of the *same* tensor $X$, yet
   $$
   \widetilde P_{\mathrm{HOSVD}}(C^{(2)}) = \left(2W(S) + \frac{\lambda}{2}\right)\log 2 = \widetilde P_{\mathrm{HOSVD}}(C^{(1)}) + W(S)\log 2.
   \tag{4}
   $$
3. **Strict violation of contraction monotonicity on a unique-HOSVD family.** For $\varepsilon \in (0, 1)$, let $L_\varepsilon := \operatorname{diag}(1, 1-\varepsilon)$ and define the local contraction $M_\varepsilon := L_\varepsilon U_H$ (which satisfies $\|M_\varepsilon\|_\infty = 1$ because $\|L_\varepsilon\|_\infty = 1$ and $U_H$ is unitary). Set $t := (1-\varepsilon)^2 \in (0, 1)$ and
   $$
   X_\varepsilon := M_\varepsilon^{\otimes 3}\,\mathrm{GHZ} = \frac{1}{\sqrt 2}\Bigl(e_{000} + t\bigl(e_{011} + e_{101} + e_{110}\bigr)\Bigr).
   \tag{5}
   $$
   For every mode $s \in \{1, 2, 3\}$, the two rows of $(X_\varepsilon)_{(s)}$ are orthogonal with strictly distinct squared norms $\frac{1}{2}(1 + t^2) > t^2$ (their difference is $\frac{1}{2}(1-t^2) > 0$). Hence the HOSVD of $X_\varepsilon$ is **unique** (up to diagonal phases) with $U_1 = U_2 = U_3 = I_2$ and $C = X_\varepsilon$. Evaluating Eq. (1) yields
   $$
   \widetilde P_{\mathrm{HOSVD}}(X_\varepsilon) = \left(W(S) + \frac{\lambda}{2}\right)\log\!\left(\frac{1 + 3t^{2\alpha}}{2^\alpha}\right) \xrightarrow{\;\varepsilon \to 0^+\;} \left(2W(S) + \frac{\lambda}{2}\right)\log 2,
   \tag{6}
   $$
   so for every $\lambda > 0$ and all sufficiently small $\varepsilon > 0$, the contraction $M_\varepsilon^{\otimes 3}$ ($\|M_\varepsilon\|_\infty = 1$) **increases** $\widetilde P_{\mathrm{HOSVD}}$ by nearly $+W(S)\log 2$ (and breaks continuity at $\varepsilon = 0$).

Verified numbers at $L = 1$ ($W(S) = 1.5$, $\varepsilon = 10^{-4}$, from [order3_counterexamples.py](scripts/order3_counterexamples.py)):

| Scale $\lambda$ | $W$-state excess over Thm. A.1(3) (exact $1.5\log(3/2)$) | Contraction violation $\widetilde P_{\mathrm{HOSVD}}(X_\varepsilon) - \widetilde P_{\mathrm{HOSVD}}(\mathrm{GHZ})$ | Limit as $\varepsilon \to 0^+$ ($1.5\log 2$) |
| :---: | :---: | :---: | :---: |
| $0.5$ | $+0.608198$ | $+1.039646$ | $+1.039721$ |
| $1.0$ | $+0.608198$ | $+1.039571$ | $+1.039721$ |
| $2.0$ | $+0.608198$ | $+1.039421$ | $+1.039721$ |
| $10.0$ | $+0.608198$ | $+1.038221$ | $+1.039721$ |

---

## 2. Failure of weighted bipartite Rényi-$\alpha$ averaging under direct sums

On the unit square $S = \{A, B, C, D\}$ ($W(S) = 2$), let $\rho_1(T)$ and $\rho_2(T)$ be the normalized reduced density matrices across the vertical and horizontal midline cuts (each crossing one edge of length $1$). Mimicking Proposition 3.1 by summing the two bipartite Rényi-$\alpha$ entropies with matched index $\alpha := \frac{\lambda}{2W(S)+\lambda} = \frac{\lambda}{4+\lambda} \in (0, 1)$ gives the candidate

$$
\widetilde P_{\mathrm{avg}}(T) := \lambda \log \|T\|_F + S_\alpha(\rho_1(T)) + S_\alpha(\rho_2(T)).
\tag{7}
$$

**Proposition 4.2 (Rényi-$\alpha$ Square Counterexample).** Let $U = E_{\mathrm{top}}(2)$ and $V = E_{\mathrm{left}}(2)$ be binary wires along the top and left edges of the unit square.

1. **Strict direct-sum violation at every finite $\lambda > 0$.** We have $\|U\|_F = \|V\|_F = \sqrt 2$, $\widetilde P_{\mathrm{avg}}(U) = \widetilde P_{\mathrm{avg}}(V) = (1 + \lambda/2)\log 2$, so Paper 03's Archimedean direct-sum rule $\operatorname{soft}_{2+\lambda/2}$ requires
   $$
   \operatorname{soft}_{2+\lambda/2}\!\bigl(\widetilde P_{\mathrm{avg}}(U),\, \widetilde P_{\mathrm{avg}}(V)\bigr) = (3 + \lambda)\log 2.
   \tag{8}
   $$
   In $U \oplus V$, however, $\|U \oplus V\|_F = 2$ and both midline flattenings have singular values $(1, 1, \sqrt 2)$, giving $\rho_1(U\oplus V) = \rho_2(U\oplus V) = \operatorname{diag}\!\bigl(\frac{1}{2}, \frac{1}{4}, \frac{1}{4}\bigr)$. Hence the direct-sum excess is
   $$
   \widetilde P_{\mathrm{avg}}(U \oplus V) - \operatorname{soft}_{2+\lambda/2}\!\bigl(\widetilde P_{\mathrm{avg}}(U),\, \widetilde P_{\mathrm{avg}}(V)\bigr) = 2\left[S_\alpha\!\left(\tfrac{1}{2}, \tfrac{1}{4}, \tfrac{1}{4}\right) - \frac{3}{2}\log 2\right] > 0 \quad (\forall \lambda \in (0, \infty)),
   \tag{9}
   $$
   because $\frac{3}{2}\log 2 = S_1(\frac{1}{2}, \frac{1}{4}, \frac{1}{4})$ and $S_\alpha(p)$ is strictly decreasing in $\alpha$ for every non-uniform distribution $p$. As $\lambda \to 0^+$ ($\alpha \to 0^+$), Eq. (9) recovers Paper 01's Square Counterexample $2\log 3 - 3\log 2 = \log(9/8) \approx 0.11778$.
2. **Why taking $\alpha = 1$ (von Neumann entropy $S_1$) does not rescue $\widetilde P_{\mathrm{avg}}$.** Setting $\alpha = 1$ defines $\widetilde P_{\mathrm{vN}}(T) := \lambda\log\|T\|_F + S_1(\rho_1) + S_1(\rho_2)$. At any finite $\lambda > 0$, $\widetilde P_{\mathrm{vN}}$ still breaks $\operatorname{soft}_{2+\lambda/2}$ on unequal-norm direct sums (e.g., on $U \oplus 2V$ at $\lambda = 1$, $\widetilde P_{\mathrm{vN}}(U \oplus 2V) - \operatorname{soft}_{2.5}(\widetilde P_{\mathrm{vN}}(U), \widetilde P_{\mathrm{vN}}(2V)) \approx -0.29786$), and **strictly violates single-site contraction monotonicity** ($\|L\|_\infty = 1$): on a top-edge matrix $M_1 = \operatorname{diag}(1, 0.5)$ at $\lambda = 0.1$, applying $L = \operatorname{diag}(0.5, 1)$ gives $M_2 = \operatorname{diag}(0.5, 0.5)$ with $\widetilde P_{\mathrm{vN}}(M_2) - \widetilde P_{\mathrm{vN}}(M_1) \approx +0.14693 > 0$.

> [!note] Remark 4.2 — Subtlety of the $\lambda \to \infty$ direct-sum cancellation for $S_1$
> Why does the violation (9) vanish as $\lambda \to \infty$ ($\alpha \to 1^-$)? Expanding $\operatorname{soft}_{W+\lambda/2}(\lambda\log\|T_j\|_F + E_j) - \lambda\log\|\bigoplus_j T_j\|_F$ for large $\lambda$ (with $p_j = \|T_j\|_F^2 / \sum_k \|T_k\|_F^2$) gives $W\,H(p) + \sum_j p_j E_j + O(\lambda^{-1})$, which matches the exact splitting law $S_1(\bigoplus_j p_j \rho_j) = H(p) + \sum_j p_j S_1(\rho_j)$ of von Neumann entropy! The obstruction at $\alpha = 1$ therefore moves from the $\lambda \to \infty$ asymptotic limit into **finite-$\lambda$ contraction monotonicity** and **finite-$\lambda$ direct sums** (confirming Proposition 3.1's rigidity: only $\alpha = \lambda/(2d+\lambda)$ is compatible with contractions at finite $\lambda$).

Verified numbers from [order3_counterexamples.py](scripts/order3_counterexamples.py):

| $\lambda$ | Matched $\alpha = \frac{\lambda}{4+\lambda}$ | $\widetilde P_{\mathrm{avg}}(U\oplus V) - \operatorname{soft}_{2+\lambda/2}$ |
| :---: | :---: | :---: |
| $10^{-4}$ | $0.000025$ | $+0.117780$ (limit $\log(9/8) \approx 0.117783$) |
| $0.5$ | $0.1111$ | $+0.105120$ |
| $1.0$ | $0.2000$ | $+0.094884$ |
| $2.0$ | $0.3333$ | $+0.079373$ |
| $4.0$ | $0.5000$ | $+0.059758$ |
| $20.0$ | $0.8333$ | $+0.020008$ |

---

## 3. Non-Archimedean trap: order-3 tensor rank can *increase* modulo $p$

For any integer matrix $M$, reducing modulo a prime $p$ can only **drop or preserve** rank ($\operatorname{rank}_{\mathbb F_p}(M) \le \operatorname{rank}_{\mathbb Q}(M)$), because every vanishing minor over $\mathbb Q$ remains zero modulo $p$. For order-$3$ tensors, **this fundamental intuition reverses**.

Fix a prime $p$ and integer $m \ge 1$, and define the primitive $2\times 2\times 2$ integer tensor (benchmark **B3** of [plan-order3-probes.md](plan-order3-probes.md)):

$$
T_{p,m} := \frac{1}{p^m}\Bigl((e_0 + p^m e_1)^{\otimes 3} - e_0^{\otimes 3}\Bigr) = W + p^m \bar W + p^{2m} e_{111},
\tag{10}
$$

where $W = e_{100} + e_{010} + e_{001}$ and $\bar W = e_{110} + e_{101} + e_{011}$.

**Proposition 4.3 (Modulo-$p$ Tensor Rank Jump).** For every prime $p$ and integer $m \ge 1$:
1. All three $2 \times 4$ flattenings $(T_{p,m})_{(s)}$ have rank $2$ over both $\mathbb Q$ and $\mathbb F_p$.
2. Over $\mathbb Q$, $T_{p,m}$ has exact tensor rank $R_{\mathbb Q}(T_{p,m}) = 2$ (it lies in the $\mathrm{GL}_2(\mathbb Q)^{\times 3}$-orbit of $\mathrm{GHZ}$).
3. Reducing modulo $p$ yields $T_{p,m} \equiv W \pmod{p^m}$, whose exact tensor rank over $\mathbb F_p$ is
   $$
   R_{\mathbb F_p}(T_{p,m}) = R_{\mathbb F_p}(W) = 3 \;>\; 2 = R_{\mathbb Q}(T_{p,m}).
   \tag{11}
   $$

*Proof.*
- Equation (10) explicitly writes $T_{p,m}$ as a sum of two rank-$1$ tensors over $\mathbb Q$, so $R_{\mathbb Q}(T_{p,m}) \le 2$; since the mode-$1$ flattening contains the $2\times 2$ minor $(T_{p,m})_{::0} = \bigl(\begin{smallmatrix}0 & 1\\ 1 & p^m\end{smallmatrix}\bigr)$ of determinant $-1 \not\equiv 0 \pmod p$ (and symmetrically for modes $2$ and $3$), all three flattenings have rank $2$ over both $\mathbb Q$ and $\mathbb F_p$, giving $R_{\mathbb Q}(T_{p,m}) = 2$.
- Over any field $\mathbb F$ (in particular $\mathbb F = \mathbb F_p$), slice $W$ along mode $3$ into two $2\times 2$ matrices:
  $$
  W_{::0} = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad W_{::1} = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}.
  \tag{12}
  $$
  Suppose $R_{\mathbb F}(W) \le 2$, so $W = \sum_{r=1}^2 u_r \otimes v_r \otimes w_r$. Then both slices $W_{::0}$ and $W_{::1}$ lie in $\operatorname{span}_{\mathbb F}\{u_1 v_1^T, u_2 v_2^T\}$. Since $\det W_{::0} = -1 \neq 0$, $\{u_1, u_2\}$ and $\{v_1, v_2\}$ are bases of $\mathbb F^2$, in which $W_{::0}$ and $W_{::1}$ are simultaneously diagonal. Consequently, $W_{::0}^{-1} W_{::1}$ must be diagonalizable over $\mathbb F$. Direct multiplication gives
  $$
  W_{::0}^{-1} W_{::1} = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}\begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} 0 & 0 \\ 1 & 0 \end{pmatrix},
  \tag{13}
  $$
  a nonzero nilpotent Jordan block that is not diagonalizable over *any* field $\mathbb F$. Hence $R_{\mathbb F}(W) \ge 3$; the three-term definition gives $R_{\mathbb F}(W) = 3$. $\square$

> [!note] Remark 4.3 — Matrix pencils, $p$-adic degeneration, and why $P_p$ cannot use bare $\operatorname{rank}_{\mathbb F_p}$
> Writing an order-$3$ tensor $T \in \mathbb F^{2\times 2\times 2}$ as a **matrix pencil** $x_0 T_{::0} + x_1 T_{::1}$ reduces rank-$2$ testability over $\mathbb F$ to simultaneous diagonalizability of the two slices (when one slice is invertible, diagonalizability of $T_{::0}^{-1} T_{::1}$). In $T_{p,m}$, $T_{p,m}$ is a **$p$-adic degeneration** of $\mathrm{GHZ}$ into $W$: its $\mathbb Q$-rank is $2$ only because the local transformation from $\mathrm{GHZ}$ uses denominators $p^{-m}$, which blow up in $\mathbb Q_p$ and cannot be carried out inside $\mathrm{GL}_2(\mathbb Z_p)^{\times 3}$. If one tried to define a $p$-adic functional via $W(S)\log R_{\mathbb F_p}(T)$, then on $T_{p,m}$ it would output $W(S)\log 3 > W(S)\log 2 = H(T_{p,m}) + \lambda\log F_p(T_{p,m})$—directly violating Paper 03's local upper bound $P_p(T) \le H(T) + \lambda\log F_p(T)$! How Theorem A.1's axioms *actually* sandwich $P_p(T_{p,m})$ and $P_\infty(T_{p,m})$ is worked out in [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md).
