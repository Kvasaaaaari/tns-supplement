---
title: "Order-3 axiomatic sandwiches, Cayley's hyperdeterminant, and CVZ / Rényi bounds"
tags:
  - concept/asymptotic-spectrum
  - concept/hyperdeterminant
  - concept/entanglement-polytope
  - concept/renyi-entropy
  - concept/adeles
  - topic/atg
status: draft
series: "ATG reading notes (informal)"
source: "Unconditional invariant-theory, quantum-information, and numerical probes extending Notes 01–04; conditional sandwiches from ATG Paper 03 Theorem A.1"
---

*Informal formal-theory note (outside the CI-tracked `docs/` curriculum). Sequel to [04-order3-counterexamples.md](04-order3-counterexamples.md), executing WP3 (Part I: Cayley's hyperdeterminant and the $(T_{p,m}, S_{p,m})$ axiomatic sandwich) and WP2 (Part II: exact CVZ triangle evaluations, Rényi-$\alpha$ order-3 functional audits, and the $3\times 4$ rectangle cut wall; the Paper 02 dual-error sweep now lives in [02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md), §2.3) of [plan-order3-probes.md](plan-order3-probes.md). All numerical tables are reproduced by [scripts/hyperdet_sandwich.py](scripts/hyperdet_sandwich.py) and [scripts/cvz_polytope_and_p02_sweep.py](scripts/cvz_polytope_and_p02_sweep.py).*

> [!warning] Epistemic boundary
> As in [04-order3-counterexamples.md](04-order3-counterexamples.md), every result below is explicitly tagged as either:
> - **Unconditional:** proved purely from linear algebra, $\mathrm{SL}_2^{\times 3}$ invariant theory, quantum information theory, convex optimization, and exact rational/floating-point arithmetic; or
> - **Conditional on Paper 03 Theorem A.1:** derived solely by applying the stated axioms of Theorem A.1 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), §2) to explicit $2\times 2\times 2$ tensors, without asserting that Paper 03's general order-$\ge 3$ existence proof has been peer-reviewed.
>
> All logarithms throughout this note are **natural logarithms ($\log = \ln$, nats)**, matching ATG Paper 03 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md)).

# Order-3 axiomatic sandwiches, Cayley's hyperdeterminant, and CVZ / Rényi bounds

---

## Part I — $2\times 2\times 2$ Cayley Hyperdeterminant and Axiomatic Sandwiches (WP3)

### 1. Cayley's hyperdeterminant as an order-3 minor analogue—and its singular locus

In [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), §3 (Proposition 3.1), the unconditional proof of the two-site global product inequality relies on a single global algebraic invariant: picking one nonzero $r\times r$ minor $\mu \in K^\times$ of a rank-$r$ matrix $M$, the Cauchy–Binet formula bounds the product of singular values at $v \mid \infty$ and the Smith normal form determinant at $v \nmid \infty$ from below by $|\mu|_v$, allowing the classical product formula $\sum_v n_v \log|\mu|_v = 0$ to cancel every place-dependent factor.

For $2\times 2\times 2$ tensors $T = (a_{ijk})_{i,j,k \in \{0,1\}} \in K^{2\times 2\times 2}$, the unique (up to scalar multiple) generator of the ring of $\mathrm{SL}_2(K)^{\times 3}$-invariant polynomials is **Cayley's hyperdeterminant** (degree $4$):

$$
\begin{aligned}
\operatorname{Det}(T) :={}&
a_{000}^2 a_{111}^2 + a_{001}^2 a_{110}^2 + a_{010}^2 a_{101}^2 + a_{100}^2 a_{011}^2 \\
&- 2\bigl(a_{000}a_{001}a_{110}a_{111} + a_{000}a_{010}a_{101}a_{111} + a_{000}a_{100}a_{011}a_{111} \\
&\qquad + a_{001}a_{010}a_{101}a_{110} + a_{001}a_{100}a_{011}a_{110} + a_{010}a_{100}a_{011}a_{101}\bigr) \\
&+ 4\bigl(a_{000}a_{011}a_{101}a_{110} + a_{001}a_{010}a_{100}a_{111}\bigr).
\end{aligned}
\tag{1}
$$

Under local invertible transformations $(g_1 \otimes g_2 \otimes g_3) \in \mathrm{GL}_2(K)^{\times 3}$, $\operatorname{Det}$ transforms as a relative invariant of weight $(2, 2, 2)$:

$$
\operatorname{Det}\bigl((g_1 \otimes g_2 \otimes g_3)T\bigr) = (\det g_1)^2 (\det g_2)^2 (\det g_3)^2\,\operatorname{Det}(T).
\tag{2}
$$

Evaluating (1) on the two standard $3$-qubit benchmarks immediately separates their orbits:
- $\operatorname{Det}(\mathrm{GHZ}) = 1$ (since $a_{000} = a_{111} = 1$, all other entries $0$), and $\operatorname{Det}(a\,e_{000} + b\,e_{111}) = a^2 b^2$;
- $\operatorname{Det}(W) = 0$ (since $a_{100} = a_{010} = a_{001} = 1$, all other entries $0$, so every monomial in (1) vanishes identically).

> [!note] Remark 5.1 — Cayley's hyperdeterminant, the quantum $3$-tangle $\tau = 4|\operatorname{Det}|$, and $\mathrm{SL}_2^{\times 3}$ invariant theory
> Over $\mathbb C$, the group $\mathrm{GL}_2(\mathbb C)^{\times 3}$ partitions nonzero $2\times 2\times 2$ tensors into exactly **six orbits** (the celebrated $3$-qubit SLOCC classification of Dür–Vidal–Cirac): separable product states ($e_{000}$), three biseparable EPR classes ($E_{AB}, E_{BC}, E_{CA}$), the rank-$3$ $W$-state orbit, and the Zariski-open rank-$2$ $\mathrm{GHZ}$ orbit.
> - **Polynomial discriminant:** Viewing $T$ as a $2\times 2$ matrix pencil $M(x_0, x_1) = x_0 T_{::0} + x_1 T_{::1}$, its determinant $q(x_0, x_1) = \det(x_0 T_{::0} + x_1 T_{::1})$ is a binary quadratic form whose ordinary discriminant $\operatorname{disc}(q) = b^2 - 4ac$ equals $\operatorname{Det}(T)$! Thus $\operatorname{Det}(T) = 0$ precisely when the pencil has a repeated root (a non-diagonalizable Jordan block, as in $W$, or a rank drop).
> - **Quantum $3$-tangle:** For a normalized $3$-qubit state $|\psi\rangle$, Coffman–Kundu–Wootters's **residual tangle** is $\tau(\psi) = 4|\operatorname{Det}(\psi)|$ (reaching $\tau(\mathrm{GHZ}/\sqrt{2}) = 1$ and $\tau(W/\sqrt{3}) = 0$). It quantifies genuine tripartite $\mathrm{GHZ}$-type entanglement that cannot be captured by pairwise concurrences, yet vanishes identically on the genuinely tripartite-entangled $W$ state.

Can $|\operatorname{Det}(T)|_v^{1/4}$ serve as the order-$3$ replacement for Proposition 3.1's nonzero minor $|\mu|_v$? Proposition 5.1 gives the exact answer: **yes on the diagonalizable rank-$2$ locus, and it collapses completely on the $W$-orbit.**

**Proposition 5.1 (Hyperdeterminant Transport Bound, Diagonal AM–GM Theorem, and Singular-Locus Breakdown).** *Let $K$ be a totally imaginary number field with normalized local degree weights $n_v = [K_v : \mathbb Q_{v_0}]/[K : \mathbb Q]$ ($\sum_{v \mid \infty} n_v = 1$, matching [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), Eq. (1)), $Q = \{A, B, C\} \subset \mathbb R^2$ a triangle with half-perimeter $W(Q) > 0$, and $\lambda > 0$.*

1. **(Unconditional universal transport lower bound.)** *For any place $v \in M_K$, any $T \in K_v^{2\times 2\times 2}$ with $\operatorname{Det}(T) \neq 0$, and any $g_1, g_2, g_3 \in \mathrm{GL}_2(K_v)$ satisfying $(g_1 \otimes g_2 \otimes g_3)T = \mathrm{GHZ}$,*
   $$
   \prod_{s=1}^3 \|g_s\|_v \ge |\operatorname{Det}(T)|_v^{-1/4}.
   \tag{3}
   $$
2. **(Exact order-$3$ Proposition 3.1 analogue on diagonalized rank-$2$ tensors, conditional on Theorem A.1(2).)** *For $D = a\,e_{000} + b\,e_{111}$ ($a, b \in K^\times$, so $\operatorname{Det}(D) = a^2 b^2 \in K^\times$) and $\alpha := \frac{\lambda}{2W(Q)+\lambda} \in (0, 1)$, the direct-sum and scaling axioms of Theorem A.1(2) uniquely determine*
   $$
   P_\infty(D) = \left(W(Q) + \frac{\lambda}{2}\right)\log\bigl(|a|_\infty^{2\alpha} + |b|_\infty^{2\alpha}\bigr), \qquad
   P_p(D) = W(Q)\log\bigl(|a|_p^{\lambda/W(Q)} + |b|_p^{\lambda/W(Q)}\bigr).
   \tag{4}
   $$
   *Applying AM–GM to each two-term sum yields, at every place $v \in M_K$,*
   $$
   P_\infty(D) \ge \left(W(Q) + \frac{\lambda}{2}\right)\log 2 + \frac{\lambda}{4}\log|\operatorname{Det}(D)|_\infty, \qquad
   P_p(D) \ge W(Q)\log 2 + \frac{\lambda}{4}\log|\operatorname{Det}(D)|_p.
   \tag{5}
   $$
   *Summing (5) with weights $n_v$ and invoking the scalar product formula $\sum_{v \in M_K} n_v \log|\operatorname{Det}(D)|_v = 0$ reproduces Paper 03's global product inequality unconditionally on $D$:*
   $$
   \sum_{v \in M_K} n_v\bigl(P_v(D) - W(Q)\log 2\bigr) \ge \frac{\lambda}{2}\log 2 > 0.
   \tag{6}
   $$
3. **(Unconditional breakdown on the singular locus $\operatorname{Det}(T) = 0$.)** *On the entire $W$-state orbit $\mathrm{GL}_2(K)^{\times 3}\cdot W$, $\operatorname{Det}(T) = 0$, so $\log|\operatorname{Det}(T)|_v = -\infty$ at every place and neither (3) nor (5) yields a finite lower bound.*

*Proof.*
- *(1)* At both Archimedean ($|\det g|_v = \sigma_1(g)\sigma_2(g) \le \sigma_1(g)^2 = \|g\|_v^2$) and non-Archimedean ($|\det g|_v = |g_{00}g_{11} - g_{01}g_{10}|_v \le \max_{i,j}|g_{ij}|_v^2 = \|g\|_v^2$) places, $|\det g_s|_v \le \|g_s\|_v^2$. Applying (2) to $(g_1\otimes g_2\otimes g_3)T = \mathrm{GHZ}$ gives $1 = |\operatorname{Det}(\mathrm{GHZ})|_v = |\operatorname{Det}(T)|_v \prod_{s=1}^3 |\det g_s|_v^2 \le |\operatorname{Det}(T)|_v \prod_{s=1}^3 \|g_s\|_v^4$. Taking fourth roots gives (3).
- *(2)* Since $D = a\,e_{000} \oplus b\,e_{111}$ is a direct sum of two rank-$1$ tensors, Theorem A.1(2)'s scaling rule $P_v(c\,e_{000}) = \lambda\log|c|_v$ and direct-sum rule $\operatorname{soft}_{W(Q)+\lambda/2}$ ($v \mid \infty$) or $\operatorname{soft}_{W(Q)}$ ($v \nmid \infty$) immediately yield (4). By AM–GM, $u + w \ge 2\sqrt{uw}$; at $v \mid \infty$, $(W(Q)+\frac{\lambda}{2})\log(|a|_\infty^{2\alpha}+|b|_\infty^{2\alpha}) \ge (W(Q)+\frac{\lambda}{2})\log 2 + (W(Q)+\frac{\lambda}{2})\alpha\log|ab|_\infty = (W(Q)+\frac{\lambda}{2})\log 2 + \frac{\lambda}{4}\log|a^2 b^2|_\infty$, since $(W(Q)+\frac{\lambda}{2})\alpha = \frac{\lambda}{2}$ and $\operatorname{Det}(D) = a^2 b^2$. At $v \nmid \infty$, $W(Q)\log(|a|_p^{\lambda/W(Q)} + |b|_p^{\lambda/W(Q)}) \ge W(Q)\log 2 + \frac{\lambda}{2}\log|ab|_p = W(Q)\log 2 + \frac{\lambda}{4}\log|\operatorname{Det}(D)|_p$. Summing over $M_K$ with $\sum_{v \mid \infty} n_v = 1$ and $\sum_v n_v\log|\operatorname{Det}(D)|_v = 0$ yields (6).
- *(3)* Direct evaluation of (1) gives $\operatorname{Det}(W) = 0$, hence $\operatorname{Det}((g_1\otimes g_2\otimes g_3)W) = 0$ by (2). $\square$

Numerical check from [scripts/hyperdet_sandwich.py](scripts/hyperdet_sandwich.py) at equilateral $L = 1$ ($W(Q) = 3/2$), $\lambda = 1$ ($\alpha = 1/4$):
- $D = e_{000} + 5\,e_{111}$ ($\operatorname{Det} = 25$): $P_\infty(D) = 2.3487 \ge 2.1910$ (hyperdet AM–GM bound);
- $D = e_{000} + 125\,e_{111}$ ($\operatorname{Det} = 15625$): $P_\infty(D) = 4.9996 \ge 3.8005$;
- $D = 2\,e_{000} + 27\,e_{111}$ ($\operatorname{Det} = 2916$): $P_\infty(D) = 3.7773 \ge 3.3808$.

---

### 2. Exact axiomatic sandwich on the mirror pair $(T_{p,m}, S_{p,m})$

For a general non-diagonal tensor in the open $\mathrm{GHZ}$ orbit, we do *not* know a closed formula for $P_v(T)$ under Paper 03 Theorem A.1. Yet the axioms of Theorem A.1 alone tightly sandwich $P_p$ and $P_\infty$—and reveal a clean mirror symmetry between the $p$-adic and Archimedean places—on the explicit **mirror pair** $(T_{p,m}, S_{p,m})$ built around the $p$-adic $W$-degeneration of [04-order3-counterexamples.md](04-order3-counterexamples.md), §3.

Fix a prime $p$ and integer $m \ge 1$, and write $\bar W := e_{110} + e_{101} + e_{011}$. Define the two primitive integer $2\times 2\times 2$ tensors:

$$
\begin{aligned}
T_{p,m} &:= \frac{1}{p^m}\Bigl((e_0 + p^m e_1)^{\otimes 3} - e_0^{\otimes 3}\Bigr) = W + p^m \bar W + p^{2m} e_{111}, \\
S_{p,m} &:= (p^m e_0 + e_1)^{\otimes 3} - p^{3m} e_0^{\otimes 3} = e_{111} + p^m \bar W + p^{2m} W.
\end{aligned}
\tag{7}
$$

Both tensors lie in the rational orbit $\mathrm{GL}_2(\mathbb Q)^{\times 3}\cdot \mathrm{GHZ}$ via explicit factorizations $T_{p,m} = (A_1 \otimes A_2 \otimes A_3)\mathrm{GHZ}$ and $S_{p,m} = (B_1 \otimes B_2 \otimes B_3)\mathrm{GHZ}$:

$$
A_1 = \begin{pmatrix} p^{-m} & -p^{-m} \\ 1 & 0 \end{pmatrix},\quad
A_2 = A_3 = \begin{pmatrix} 1 & 1 \\ p^m & 0 \end{pmatrix}; \qquad
B_1 = \begin{pmatrix} p^m & -p^m \\ 1 & 0 \end{pmatrix},\quad
B_2 = B_3 = \begin{pmatrix} p^m & p^m \\ 1 & 0 \end{pmatrix},
\tag{8}
$$

with inverses

$$
A_1^{-1} = \begin{pmatrix} 0 & 1 \\ -p^m & 1 \end{pmatrix},\quad
A_2^{-1} = A_3^{-1} = \begin{pmatrix} 0 & p^{-m} \\ 1 & -p^{-m} \end{pmatrix}; \qquad
B_1^{-1} = \begin{pmatrix} 0 & 1 \\ -p^{-m} & 1 \end{pmatrix},\quad
B_2^{-1} = B_3^{-1} = \begin{pmatrix} 0 & 1 \\ p^{-m} & -1 \end{pmatrix}.
\tag{9}
$$

Direct evaluation of (2) yields $\det A_1 = p^{-m}$, $\det A_2 = \det A_3 = -p^m$, $\det B_1 = p^m$, $\det B_2 = \det B_3 = -p^m$, hence exact Cayley hyperdeterminants

$$
\operatorname{Det}(T_{p,m}) = p^{2m}, \qquad \operatorname{Det}(S_{p,m}) = p^{6m},
\tag{10}
$$

and exact $p$-adic operator-norm products $\prod_{s=1}^3 \|A_s^{-1}\|_p = 1 \cdot p^m \cdot p^m = p^{2m}$ and $\prod_{s=1}^3 \|B_s^{-1}\|_p = p^m \cdot p^m \cdot p^m = p^{3m}$ (strictly exceeding Proposition 5.1's universal lower bounds $|\operatorname{Det}(T_{p,m})|_p^{-1/4} = p^{m/2}$ and $|\operatorname{Det}(S_{p,m})|_p^{-1/4} = p^{3m/2}$).

> [!note] Remark 5.2 — $p$-adic integral orbits $\mathrm{GL}_2(\mathbb Z_p)^{\times 3}$ vs. rational orbits $\mathrm{GL}_2(\mathbb Q)^{\times 3}$
> At every prime $\ell \neq p$, the integer $p^m$ is a **unit** in $\mathbb Z_\ell$ ($|p^m|_\ell = 1$), so every matrix $A_s, A_s^{-1}, B_s, B_s^{-1}$ in (8)–(9) belongs to $\mathrm{GL}_2(\mathbb Z_\ell)$ with ultrametric operator norm $\|A_s\|_\ell = \|A_s^{-1}\|_\ell = \|B_s\|_\ell = \|B_s^{-1}\|_\ell = 1$!
> Consequently, $T_{p,m}$ and $S_{p,m}$ are **$\ell$-adically indistinguishable from $\mathrm{GHZ}$** at every prime $\ell \neq p$: contraction monotonicity in both directions forces $P_\ell(T_{p,m}) = P_\ell(S_{p,m}) = P_\ell(\mathrm{GHZ}) = W(Q)\log 2$, and since $F_\ell(T_{p,m}) = F_\ell(S_{p,m}) = 1$, their local comparison loss $\operatorname{gap}_\ell$ vanishes identically for all $\ell \neq p$.
> At the single bad prime $v = p$, however, $A_1, A_2^{-1}, A_3^{-1}$ contain denominators $p^{-m}$, so $T_{p,m}$ and $\mathrm{GHZ}$ lie in *different* $\mathrm{GL}_2(\mathbb Z_p)^{\times 3}$ integral orbits even though they share the same $\mathrm{GL}_2(\mathbb Q)^{\times 3}$ rational orbit. This isolates the entire adelic budget (Eq. (12) of [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md)) onto the two places $\{p, \infty\}$.

**Proposition 5.2 (Conditional Axiomatic Sandwich for $(T_{p,m}, S_{p,m})$ under Paper 03 Theorem A.1).** *Place $T_{p,m}$ and $S_{p,m}$ on a Euclidean triangle $Q = \{A, B, C\}$ with half-perimeter $W(Q)$ and longest edge $d_{\max} := \max(d_{AB}, d_{BC}, d_{CA})$, and fix $\lambda > 0$. For every functional pair $(H, P_v)$ in the support of Paper 03 Theorem A.1 (working over a totally imaginary field $K$ in which $p$ is inert or averaging over $v \mid p$ and $v \mid \infty$):*

1. **(Global price and vanishing off-$p$ losses.)** *Unconditionally, both tensors satisfy $A_s, B_s \in \mathrm{GL}_2(\mathbb Z_\ell)$ at every prime $\ell \neq p$ (with exact $\operatorname{Det}$ in (10) and heights in (12)). Conditionally on Paper 03 Theorem A.1(1)–(2), local linear invertibility over $\mathbb Q$ and unimodularity at $\ell \neq p$ force*
   $$
   H(T_{p,m}) = H(S_{p,m}) = W(Q)\log 2, \qquad \operatorname{gap}_\ell(T_{p,m}) = \operatorname{gap}_\ell(S_{p,m}) = 0 \quad (\forall\,\ell \neq p).
   \tag{11}
   $$
   *Hence the global height budget inequality reduces to two terms: $\operatorname{gap}_p + \operatorname{gap}_\infty \le \lambda h_F$, where (unconditionally)*
   $$
   h_F(T_{p,m}) = \frac{1}{2}\log\bigl(3 + 3p^{2m} + p^{4m}\bigr) = 2m\log p + O(p^{-2m}), \qquad
   h_F(S_{p,m}) = \frac{1}{2}\log\bigl(1 + 3p^{2m} + 3p^{4m}\bigr) = 2m\log p + \frac{1}{2}\log 3 + O(p^{-2m}).
   \tag{12}
   $$
2. **(Exact sandwich and $m \to \infty$ limits for $T_{p,m}$.)** *At $v \mid \infty$ and $v \mid p$,*
   $$
   2\lambda m\log p \;\le\; P_\infty(T_{p,m}) \;\le\; W(Q)\log 2 + \lambda h_F(T_{p,m}), \qquad
   d_{\max}\log 2 \;\le\; P_p(T_{p,m}) \;\le\; W(Q)\log 2,
   \tag{13}
   $$
   *and as $m \to \infty$, continuity of $\exp P_v$ forces the exact limits*
   $$
   \lim_{m\to\infty}\bigl(P_\infty(T_{p,m}) - 2\lambda m\log p\bigr) = 0, \quad
   \lim_{m\to\infty} \operatorname{gap}_\infty(T_{p,m}) = W(Q)\log 2, \quad
   \lim_{m\to\infty} P_p(T_{p,m}) = P_p(W) \in \bigl[d_{\max}\log 2,\; H(W)\bigr].
   \tag{14}
   $$
3. **(Exact mirror swap for $S_{p,m}$.)** *As $m \to \infty$, continuity of $\exp P_v$ (Theorem A.1(2)) forces $S_{p,m}$ to exchange the Archimedean and $p$-adic behaviors of $T_{p,m}$:*
   $$
   \lim_{m\to\infty} P_p(S_{p,m}) = 0, \quad
   \lim_{m\to\infty} \operatorname{gap}_p(S_{p,m}) = W(Q)\log 2, \quad
   \lim_{m\to\infty}\bigl(P_\infty(S_{p,m}) - 2\lambda m\log p\bigr) = P_\infty(W) \in \left[\left(d_{\max} + \frac{\lambda}{2}\right)\log 2,\; H(W) + \frac{\lambda}{2}\log 3\right].
   \tag{15}
   $$

*Proof.*
- *(1)* Local linear invertibility over $\mathbb Q$ forces $H(T_{p,m}) = H(S_{p,m}) = H(\mathrm{GHZ}) = W(Q)\log 2$. Unimodularity at $\ell \neq p$ (Remark 5.2) gives $P_\ell = W(Q)\log 2$ and $F_\ell = 1$, hence $\operatorname{gap}_\ell = 0$. Since both tensors are primitive over $\mathbb Z$ ($F_p = 1$), $h_F = \log\|T\|_F$ yields (12).
- *(2)* At $v \mid \infty$, applying the norm-$1$ linear functional $(0, 1)^{\otimes 3}$ extracts the scalar corner entry $p^{2m}$, so contraction monotonicity and scaling give $P_\infty(T_{p,m}) \ge P_\infty(p^{2m}) = 2\lambda m\log p$; the upper bound is Theorem A.1(3). Rescaling by $p^{-2m}$ gives $p^{-2m} T_{p,m} = e_{111} + p^{-m}\bar W + p^{-2m} W \to e_{111}$ in $\mathbb C^{2\times 2\times 2}$, so continuity of $\exp P_\infty$ yields $P_\infty(T_{p,m}) - 2\lambda m\log p = P_\infty(p^{-2m}T_{p,m}) \to P_\infty(e_{111}) = 0$, hence $\operatorname{gap}_\infty(T_{p,m}) = W(Q)\log 2 + \lambda(h_F(T_{p,m}) - 2m\log p) - P_\infty(p^{-2m}T_{p,m}) \to W(Q)\log 2$.
  At $v \mid p$, contracting the leg opposite $d_{\max}$ (say $C$, without loss of generality by symmetry of $T_{p,m}$) with the norm-$1$ covector $(1, 0)$ produces the $2\times 2$ matrix slice
  $$
  (T_{p,m})_{::0} = \begin{pmatrix} 0 & 1 \\ 1 & p^m \end{pmatrix} \in \mathrm{GL}_2(\mathbb Z_p) \qquad (\det = -1).
  \tag{16}
  $$
  Because $(T_{p,m})_{::0}$ is unimodular over $\mathbb Z_p$, it is $\mathrm{GL}_2(\mathbb Z_p)^{\times 2}$-equivalent to $I_2$, so Proposition 3.1 gives $P_p((T_{p,m})_{::0}) = d_{\max}\log 2$, proving the $m$-independent uniform lower bound $P_p(T_{p,m}) \ge d_{\max}\log 2$! Since $F_p(T_{p,m}) = 1$, Theorem A.1(3) gives $P_p(T_{p,m}) \le W(Q)\log 2$. As $m \to \infty$, $T_{p,m} \to W$ in $\mathbb Q_p^{2\times 2\times 2}$, so continuity of $\exp P_p$ yields $P_p(T_{p,m}) \to P_p(W) \le H(W) + \lambda\log F_p(W) = H(W)$.
- *(3)* In $\mathbb Q_p^{2\times 2\times 2}$, $S_{p,m} = e_{111} + p^m\bar W + p^{2m}W \to e_{111}$, so $P_p(S_{p,m}) \to P_p(e_{111}) = 0$ and $\operatorname{gap}_p(S_{p,m}) \to W(Q)\log 2$. At $v \mid \infty$, $p^{-2m}S_{p,m} = W + p^{-m}\bar W + p^{-2m}e_{111} \to W$, so $P_\infty(S_{p,m}) - 2\lambda m\log p \to P_\infty(W)$. Applying the norm-$1$ covector $(1, 0)$ to the leg opposite $d_{\max}$ of $W$ produces the swap matrix $\bigl(\begin{smallmatrix}0 & 1\\ 1 & 0\end{smallmatrix}\bigr)$, which is unitarily equivalent to $I_2$, forcing $P_\infty(W) \ge P_\infty(I_2) = (d_{\max} + \frac{\lambda}{2})\log 2$; the upper bound is $H(W) + \lambda\log F_\infty(W) = H(W) + \frac{\lambda}{2}\log 3$. $\square$

### 2.1 Verified numerical sandwich & height-budget scaling (`hyperdet_sandwich.py`)

Evaluating Proposition 5.2 on the equilateral triangle of side $L = 1$ ($W(Q) = 3/2$, $d_{\max} = 1$, $W(Q)\log 2 \approx 1.03972$) at $\lambda = 1$:

| Family | $(p, m)$ | $v_p(\operatorname{Det})$ | $h_F$ | $P_\infty$ sandwich (corner LB / Thm. A.1 UB) | $P_p$ sandwich (slice LB / UB) | $\prod_s \lVert A_s^{-1}\rVert_p$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $T_{p,m}$ | $(2, 1)$ | $2$ | $1.7170$ | $[1.3863,\; 2.7567]$ | $[0.6931,\; 1.0397]$ | $4$ |
| $T_{p,m}$ | $(2, 3)$ | $6$ | $4.1821$ | $[4.1589,\; 5.2219]$ | $[0.6931,\; 1.0397]$ | $64$ |
| $T_{p,m}$ | $(2, 6)$ | $12$ | $8.3181$ | $[8.3178,\; 9.3579]$ | $[0.6931,\; 1.0397]$ | $4096$ |
| $T_{p,m}$ | $(5, 1)$ | $2$ | $3.2777$ | $[3.2189,\; 4.3174]$ | $[0.6931,\; 1.0397]$ | $25$ |
| $T_{p,m}$ | $(5, 2)$ | $4$ | $6.4401$ | $[6.4378,\; 7.4799]$ | $[0.6931,\; 1.0397]$ | $625$ |
| $T_{p,m}$ | $(5, 4)$ | $8$ | $12.8755$ | $[12.8755,\; 13.9152]$ | $[0.6931,\; 1.0397]$ | $390625$ |

And for the mirror family $S_{p,m}$ at $L = 1, \lambda = 1$ (where $\lim_{m\to\infty}\operatorname{gap}_p(S_{p,m}) = 1.0397$ and $\lim_{m\to\infty}(P_\infty(S_{p,m}) - 2m\log p) = P_\infty(W) \in [1.0397,\; 1.5890]$):

| Family | $(p, m)$ | $v_p(\operatorname{Det})$ | $h_F(S_{p,m})$ | $h_F / \bigl(v_p(\operatorname{Det})\log p\bigr)$ | Asymptotic $P_\infty(S_{p,m}) - 2\lambda m\log p$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $S_{p,m}$ | $(2, 1)$ | $6$ | $2.0554$ | $0.494$ | $\to P_\infty(W) \in [1.0397,\; 1.5890]$ |
| $S_{p,m}$ | $(2, 4)$ | $24$ | $6.0964$ | $0.366 \to 1/3$ | $\to P_\infty(W) \in [1.0397,\; 1.5890]$ |
| $S_{p,m}$ | $(5, 1)$ | $6$ | $3.7880$ | $0.392$ | $\to P_\infty(W) \in [1.0397,\; 1.5890]$ |
| $S_{p,m}$ | $(5, 3)$ | $18$ | $10.2060$ | $0.352 \to 1/3$ | $\to P_\infty(W) \in [1.0397,\; 1.5890]$ |

Two structural lessons emerge immediately from these tables:
1. **Why naive operator-norm transport fails at $v = p$:** Pulling $\mathrm{GHZ} = (A_1^{-1}\otimes A_2^{-1}\otimes A_3^{-1}) T_{p,m}$ back via Theorem A.1(4) gives $P_p(T_{p,m}) \ge W(Q)\log 2 - 2\lambda m\log p \to -\infty$, completely missing the true $m$-independent plateau $P_p(T_{p,m}) \in [0.6931,\; 1.0397]$ detected by the unimodular slice (16).
2. **Height budget vs. hyperdeterminant slope:** For $T_{p,m}$, $h_F \sim 2m\log p = v_p(\operatorname{Det})\log p$, while for $S_{p,m}$, $h_F \sim 2m\log p = \frac{1}{3}v_p(\operatorname{Det})\log p$. Yet in **both** families the total comparison deficit $\operatorname{gap}_p + \operatorname{gap}_\infty$ remains $O(1)$ (capped by $2W(Q)\log 2$), rather than growing linearly with $m$. The reason is geometric: degenerating $\mathrm{GHZ}$ into $W$ (or $e_{111}$) can erase at most $W(Q)\log 2$ of global geometric structure per place, whereas the growing height $2\lambda m\log p$ is absorbed almost entirely by the leading scalar entry $p^{2m}$ in $P_\infty$.

---

## Part II — CVZ & Rényi Quantum Functionals and the $|S|=4$ Wall (WP2)

### 3. Exact CVZ triangle evaluations and compliance with Paper 03 Theorem A.1(1)

Let $Q = \{A, B, C\} \subset \mathbb R^2$ be a Euclidean triangle with side lengths $(d_{AB}, d_{BC}, d_{CA})$ and half-perimeter $W(Q) = \frac{1}{2}(d_{AB}+d_{BC}+d_{CA})$. Its unique **star-tree weights** are

$$
\theta_A := \frac{d_{AB} + d_{CA} - d_{BC}}{2}, \qquad
\theta_B := \frac{d_{AB} + d_{BC} - d_{CA}}{2}, \qquad
\theta_C := \frac{d_{BC} + d_{CA} - d_{AB}}{2}, \qquad
\hat\theta_s := \frac{\theta_s}{W(Q)}.
\tag{17}
$$

By the triangle inequality, $\theta_s \ge 0$ (strictly positive for every non-degenerate triangle), $\theta_A + \theta_B + \theta_C = W(Q)$, and $\theta_u + \theta_v = d_{uv}$ for all $u \neq v$. Using the Christandl–Vrana–Zuiddam (CVZ) quantum functional $F^{\hat\theta}(T)$ ([01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), §2.2), define

$$
H_{\mathrm{CVZ}}(T) := W(Q)\log F^{\hat\theta}(T).
\tag{18}
$$

**Proposition 5.3 (Unconditional Compliance of $H_{\mathrm{CVZ}}$ on $3$-Site Complex Tensors).** *On every Euclidean triangle $Q = \{A, B, C\}$, the functional $H_{\mathrm{CVZ}}(T) = W(Q)\log F^{\hat\theta}(T)$ satisfies every global geometric axiom of Paper 03 Theorem A.1(1)—scalar invariance, $1$-homogeneity under positive dilation of $Q$, $\otimes$-additivity, restriction monotonicity, exact values on all shared-label tensors $D_I(q)$, and the direct-sum rule $H_{\mathrm{CVZ}}(T_1 \oplus T_2) = \operatorname{soft}_{W(Q)}(H_{\mathrm{CVZ}}(T_1), H_{\mathrm{CVZ}}(T_2))$—together with the exact leg-movement Lipschitz bound: moving a $q$-dimensional leg by distance $\delta$ changes $H_{\mathrm{CVZ}}(T)$ by at most $\delta\log q$.*

*Proof.* Because $F^{\hat\theta}$ is a point of Strassen's asymptotic spectrum over $\mathbb C$, it is scale-invariant, restriction-monotone, $\otimes$-multiplicative, and $\oplus$-additive. Taking $W(Q)\log(\cdot)$ gives $\otimes$-additivity, restriction monotonicity, $1$-homogeneity (since $W(tQ) = tW(Q)$ leaves $\hat\theta$ fixed), and
$$
H_{\mathrm{CVZ}}(T_1 \oplus T_2) = W(Q)\log\bigl(F^{\hat\theta}(T_1) + F^{\hat\theta}(T_2)\bigr) = \operatorname{soft}_{W(Q)}\!\bigl(H_{\mathrm{CVZ}}(T_1), H_{\mathrm{CVZ}}(T_2)\bigr).
\tag{19}
$$
On pairwise EPR tensors, $W(Q)\log F^{\hat\theta}(E_{uv}(q)) = (\theta_u + \theta_v)\log q = d_{uv}\log q$, and on $\mathrm{GHZ}_q$, $W(Q)\log F^{\hat\theta}(\mathrm{GHZ}_q) = W(Q)\log q$. Finally, for any pure $3$-party state $|\psi\rangle_{ABC}$ with $\dim V_A = q$, let $H_s := H(\rho_s(\psi))$. Moving leg $A$ by distance $\delta$ keeps $d_{BC}$ fixed (with $\theta_s \ge 0$ preserved everywhere by the Euclidean triangle inequality, extending continuously to collinear limits) and changes $d_{AB}, d_{CA}$ by $|\Delta d_{AB}|, |\Delta d_{CA}| \le \delta$. Expanding $\Delta\sum_s \theta_s H_s$ in terms of $\Delta d_{AB}$ and $\Delta d_{CA}$ gives
$$
\Delta\left(\sum_{s=1}^3 \theta_s H_s\right) = \frac{\Delta d_{AB}}{2}\,I(A:B) + \frac{\Delta d_{CA}}{2}\,I(A:C),
\tag{20}
$$
where $I(A:B) = H_A + H_B - H_C \ge 0$ and $I(A:C) = H_A + H_C - H_B \ge 0$ are the quantum mutual informations (nonnegative by subadditivity and pure-state duality $H_{AB} = H_C$). Since $I(A:B) + I(A:C) = 2H_A \le 2\log q$,
$$
\left|\Delta\sum_{s=1}^3 \theta_s H_s\right| \le \frac{\delta}{2}\bigl(I(A:B) + I(A:C)\bigr) = \delta H_A \le \delta\log q.
\tag{21}
$$
Because $\log F^{\hat\theta}(T)$ is obtained by optimizing/regularizing $\sum_s \hat\theta_s H(\rho_s)$ over the moment polytope $\Delta(T)$ (which does not depend on $Q$), taking the supremum preserves the Lipschitz constant $\delta\log q$. $\square$

> [!note] Remark 5.3 — Three-qubit entanglement polytope facets (Higuchi–Sudbery–Szulc & Walter–Doran–Gross–Christandl)
> For a $3$-qubit pure state $|\psi\rangle \in (\mathbb C^2)^{\otimes 3}$, let $x_s \in [0, 1/2]$ denote the smaller eigenvalue of its single-qubit reduced density matrix $\rho_s$.
> - **Full $3$-qubit polytope $\Delta(\mathrm{GHZ})$ (Higuchi–Sudbery–Szulc 2003):** The triples $(x_1, x_2, x_3)$ achievable by *any* $3$-qubit pure state form the convex polytope cut out by $0 \le x_s \le 1/2$ and the three polygon/triangle inequalities $x_1 \le x_2 + x_3$, $x_2 \le x_1 + x_3$, $x_3 \le x_1 + x_2$. Its apex $(1/2, 1/2, 1/2)$ is attained by $\mathrm{GHZ}$.
> - **$W$-class polytope $\Delta(W)$ (Walter–Doran–Gross–Christandl 2013):** States in the $\mathrm{SL}_2(\mathbb C)^{\times 3}$ orbit closure of $W$ satisfy one additional linear facet:
>   $$
>   x_1 + x_2 + x_3 \le 1,
>   \tag{22}
>   $$
>   which strictly slices off the $\mathrm{GHZ}$ apex $(1/2, 1/2, 1/2)$ (where $x_1+x_2+x_3 = 3/2 > 1$). Combinatorially, on $n$ copies $W^{\otimes n}$, each computational-basis term has Hamming weights $n_1 + n_2 + n_3 = n$, and a two-row $S_n$-irrep $(n - k_s, k_s)$ can appear in weight space $n_s$ only if $k_s \le n_s$, immediately forcing $k_1 + k_2 + k_3 \le n$.

Because $W$ is a tight (free) tensor, CVZ (2018/2023) gives $\log F^{\hat\theta}(W) = \max_{x \in \Delta(W)} \sum_{s=1}^3 \hat\theta_s h_2(x_s)$, where $h_2(x) = -x\log x - (1-x)\log(1-x)$. Since $h_2$ is strictly increasing and concave on $[0, 1/2]$, for any non-degenerate triangle ($\hat\theta_s > 0$) the unique maximizer lies on the active facet $x_1 + x_2 + x_3 = 1$ (which automatically satisfies all three Higuchi–Sudbery–Szulc inequalities whenever $x_s \le 1/2$!) and obeys the KKT equation $\hat\theta_s \log\frac{1-x_s}{x_s} = \mu$:

$$
x_s(\mu) = \frac{1}{1 + e^{\mu / \hat\theta_s}}, \qquad \sum_{s=1}^3 \frac{1}{1 + e^{\mu^* / \hat\theta_s}} = 1 \quad (\mu^* > 0).
\tag{23}
$$

Moreover, every weighted $W$-tensor $W_{\mathbf c} = c_1 e_{100} + c_2 e_{010} + c_3 e_{001}$ with $c_1 c_2 c_3 \neq 0$ lies in the $\mathrm{GL}_2(\mathbb C)^{\times 3}$-orbit of $W$, so $\Delta(W_{\mathbf c}) = \Delta(W)$ and $H_{\mathrm{CVZ}}(W_{\mathbf c}) = H_{\mathrm{CVZ}}(W)$ identically. For the $2\times 2$ matrix-multiplication tensor $\langle 2, 2, 2 \rangle = E_{AB}(2)\otimes E_{BC}(2)\otimes E_{CA}(2)$, $\otimes$-additivity gives $H_{\mathrm{CVZ}}(\langle 2,2,2\rangle) = (d_{AB}+d_{BC}+d_{CA})\log 2 = 2W(Q)\log 2$.

Verified exact evaluations from [scripts/cvz_polytope_and_p02_sweep.py](scripts/cvz_polytope_and_p02_sweep.py):

| Triangle $(d_{AB}, d_{BC}, d_{CA})$ | $W(Q)$ | $\hat\theta = (\hat\theta_A, \hat\theta_B, \hat\theta_C)$ | $F^{\hat\theta}(W)$ | $H_{\mathrm{CVZ}}(W)$ | $H_{\mathrm{CVZ}}(\mathrm{GHZ})$ | $H_{\mathrm{CVZ}}(\langle 2,2,2\rangle)$ | Maximizer $x^*(W)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Equilateral $(1, 1, 1)$ | $1.50$ | $(0.333, 0.333, 0.333)$ | $1.88988$ | $0.95477$ | $1.03972$ | $2.07944$ | $(0.333, 0.333, 0.333)$ |
| Right $3$-$4$-$5$ $(4, 3, 5)$ | $6.00$ | $(0.500, 0.167, 0.333)$ | $1.90824$ | $3.87708$ | $4.15888$ | $8.31777$ | $(0.404, 0.238, 0.358)$ |
| Isosceles skinny $(1, 5, 5)$ | $5.50$ | $(0.091, 0.091, 0.818)$ | $1.95577$ | $3.68930$ | $3.81231$ | $7.62462$ | $(0.264, 0.264, 0.472)$ |
| Obtuse $(2, 2, 3.8)$ | $3.90$ | $(0.487, 0.026, 0.487)$ | $1.97287$ | $2.65001$ | $2.70327$ | $5.40655$ | $(0.466, 0.069, 0.466)$ |
| Collinear $(1, 2, 3)$ | $3.00$ | $(0.333, 0.000, 0.667)$ | $2.00000$ | $2.07944$ | $2.07944$ | $4.15888$ | $(0.500, 0.000, 0.500)$ |

At the equilateral point, $F^{\hat\theta}(W) = e^{h_2(1/3)} = 3/2^{2/3} \approx 1.88988$, matching the exact asymptotic subrank $\widetilde Q(W)$ of Vrana–Christandl (2015). As the triangle flattens toward collinearity ($\hat\theta_B \to 0$), the facet $x_1+x_2+x_3 \le 1$ ceases to bind the two surviving coordinates, so $x^*(W) \to (1/2, 0, 1/2)$ and $H_{\mathrm{CVZ}}(W) \to H_{\mathrm{CVZ}}(\mathrm{GHZ})$.

---

### 4. Auditing Rényi-$\alpha$ order-3 candidates against Paper 03 Theorem A.1(2)–(3)

Proposition 5.3 settles the *global* functional $H$ on triangles over $\mathbb C$. What about the *Archimedean local* functional $P_{\infty,\lambda}$ at finite scale $\lambda > 0$? Guided by Proposition 3.1's two-site index $\alpha := \frac{\lambda}{2W(Q)+\lambda} \in (0, 1)$, we test three natural $\alpha$-deformed order-$3$ candidates directly against Paper 03 Theorem A.1(2)–(3).

#### Candidate A: Single-copy marginal Rényi-$\alpha$ average
Define
$$
\widetilde P_{\mathrm{marg},\alpha}(T) := \lambda\log F_\infty(T) + \sum_{s=1}^3 \theta_s\,S_\alpha\bigl(\rho_s(T)\bigr)
= \left(W(Q) + \frac{\lambda}{2}\right)\log\prod_{s=1}^3 \left(\sum_j \sigma_j(T_{(s)})^{2\alpha}\right)^{\hat\theta_s}.
\tag{24}
$$
- **What passes (unconditionally):** Scalar scaling, $\otimes$-additivity, exact normalization on $\mathrm{GHZ}_q$ and $E_{uv}(q)$, **and unconditional single-site contraction monotonicity** $\|L_k\|_\infty \le 1$—because every single-site contraction leaves every flattening singular value $\sigma_j(T_{(s)})$ non-increasing!
- **Two exact failures:**
  1. *Strict violation of $\operatorname{soft}_{W(Q)+\lambda/2}$ on direct sums:* Setting $X_{i,s} := \sum_j \sigma_j((T_i)_{(s)})^{2\alpha}$, we have
     $$
     \exp\!\left(\frac{\widetilde P_{\mathrm{marg},\alpha}(T_1 \oplus T_2)}{W(Q)+\lambda/2}\right)
     = \prod_{s=1}^3 (X_{1,s} + X_{2,s})^{\hat\theta_s}
     \ge \prod_{s=1}^3 X_{1,s}^{\hat\theta_s} + \prod_{s=1}^3 X_{2,s}^{\hat\theta_s}
     = \exp\!\left(\frac{\operatorname{soft}_{W(Q)+\lambda/2}(\widetilde P(T_1), \widetilde P(T_2))}{W(Q)+\lambda/2}\right),
     \tag{25}
     $$
     by concavity of the weighted geometric mean, with **strict inequality** whenever $(X_{1,1}, X_{1,2}, X_{1,3})$ and $(X_{2,1}, X_{2,2}, X_{2,3})$ are not proportional! On the equilateral triangle ($L = 1, \lambda = 1, \alpha = 1/4$), $\widetilde P_{\mathrm{marg},\alpha}$ is accidentally exact on symmetric $\mathrm{GHZ} \oplus W$ (discrepancy $0$), yet strictly exceeds $\operatorname{soft}_{W+\lambda/2}$ on $E_{AB}(2) \oplus E_{BC}(2)$ by $+0.044544$ and on $\mathrm{GHZ} \oplus W_{(1,1,2)}$ by $+0.000098$.
  2. *Violation of Theorem A.1(3) against $H_{\mathrm{CVZ}}$ on $W$:* Because $S_\alpha(2/3, 1/3) > S_1(2/3, 1/3) = h_2(1/3)$ for every $\alpha \in (0, 1)$, on the equilateral triangle $\widetilde P_{\mathrm{marg},\alpha}(W)$ strictly exceeds $H_{\mathrm{CVZ}}(W) + \lambda\log F_\infty(W)$ by $W(Q)(S_\alpha(2/3,1/3) - h_2(1/3)) = +0.063001$ (at $L = \lambda = 1$).

#### Candidate B: Polytope-optimized Rényi-$\alpha$
Defining $\widetilde P_{\mathrm{poly},\alpha}(T) := \lambda\log F_\infty(T) + W(Q)\sup_{p \in \Delta(T)} \sum_{s=1}^3 \hat\theta_s S_\alpha(p_s)$ fails already on $2\times 2$ matrices: for $M_\varepsilon = \operatorname{diag}(1, \varepsilon)$ ($\varepsilon > 0$), $\mathrm{GL}_2^{\times 2}$-invariance of $\Delta(M_\varepsilon)$ fixes the supremum at $\log 2$, so $\widetilde P_{\mathrm{poly},\alpha}(M_\varepsilon) \to d\log 2 > 0 = \widetilde P_{\mathrm{poly},\alpha}(M_0)$ as $\varepsilon \to 0^+$ (at $d=\lambda=1, \varepsilon=10^{-6}$: $0.693147$ vs. Proposition 3.1's exact $0.000150$), violating continuity of $\exp P_\infty$ and contraction monotonicity.

#### Candidate C: Vrana's Schur–Weyl Rényi-$\alpha$ quantum functional
To restore both exact $\operatorname{soft}_{W(Q)+\lambda/2}$ additivity and continuity without losing contraction monotonicity, one must regularize over Schur–Weyl isotypic projections $P_{\boldsymbol\mu} = P_{\mu^{(1)}} \otimes P_{\mu^{(2)}} \otimes P_{\mu^{(3)}}$ on $T^{\otimes n}$ (Vrana 2023, *Comm. Math. Phys.* 402):

$$
P^{\mathrm{Vrana}}_{\infty,\lambda}(T) := \left(W(Q) + \frac{\lambda}{2}\right)\lim_{n\to\infty}\frac{1}{n}\log \sum_{\boldsymbol\mu \vdash n} \|P_{\boldsymbol\mu} T^{\otimes n}\|_F^{2\alpha} \prod_{s=1}^3 \bigl(\dim[\mu^{(s)}]\bigr)^{\hat\theta_s(1-\alpha)}, \qquad \alpha = \frac{\lambda}{2W(Q)+\lambda}.
\tag{26}
$$

Look at how every single Paper 03 Archimedean axiom clicks into place on a triangle $Q$:
1. **Exact temperature match on $\oplus$:** In $(T_1 \oplus T_2)^{\otimes n} = \bigoplus_{k=0}^n \binom{n}{k} T_1^{\otimes k}\otimes T_2^{\otimes (n-k)}$, the squared norm picks up $\binom{n}{k}^\alpha$ while the symmetric-group dimension $\prod_s \dim[\mu^{(s)}]^{\hat\theta_s(1-\alpha)}$ picks up $\binom{n}{k}^{1-\alpha}$; their product is **exactly** $\binom{n}{k}^1$, so $\exp\bigl(P^{\mathrm{Vrana}}_{\infty,\lambda}/(W+\lambda/2)\bigr)$ is additive under $\oplus$, yielding $P^{\mathrm{Vrana}}_{\infty,\lambda}(T_1 \oplus T_2) = \operatorname{soft}_{W(Q)+\lambda/2}(P^{\mathrm{Vrana}}_{\infty,\lambda}(T_1), P^{\mathrm{Vrana}}_{\infty,\lambda}(T_2))$.
2. **Unconditional contraction monotonicity:** Every local map $L_s^{\otimes n}$ commutes with $S_n$ (hence with $P_{\mu^{(s)}}$) and has $\|L_s^{\otimes n}\|_\infty \le 1$, decreasing $\|P_{\boldsymbol\mu} T^{\otimes n}\|_F$ term by term.
3. **Keyl–Werner large-deviation form & exact local upper bound:** Writing $I_T(\bar{\boldsymbol\mu}) := -\lim_{n\to\infty}\frac{1}{n}\log\|P_{n\bar{\boldsymbol\mu}}(T/\|T\|_F)^{\otimes n}\|_F^2 \ge 0$ (finite on $\Delta(T)$), Varadhan's lemma rewrites (26) as
   $$
   P^{\mathrm{Vrana}}_{\infty,\lambda}(T) = \lambda\log F_\infty(T) + \sup_{\bar{\boldsymbol\mu} \in \Delta(T)} \left[\sum_{s=1}^3 \theta_s H(\bar\mu^{(s)}) - \frac{\lambda}{2}\,I_T(\bar{\boldsymbol\mu})\right] \le H_{\mathrm{CVZ}}(T) + \lambda\log F_\infty(T),
   \tag{27}
   $$
   recovering $H_{\mathrm{CVZ}}(T)$ as $\lambda \to 0^+$ and Proposition 3.1 exactly on $2$-site matrices (where $I_M(x) = D((1-x, x) \,\|\, \operatorname{spec}(\rho))$).
4. **Exact value on equilateral $W$ and strictly positive gap on non-equilateral triangles:** Given Vrana's variational representation (27), for $W = e_{100}+e_{010}+e_{001}$ Keyl–Werner concentration gives $I_W(1/3,1/3,1/3) = 0$. On an equilateral triangle, $x^* = (1/3,1/3,1/3)$ simultaneously maximizes $\sum_s \theta_s h_2(x_s)$ over $\Delta(W)$ and minimizes $I_W(x) \ge 0$, yielding exact equality
   $$
   P^{\mathrm{Vrana}}_{\infty,\lambda}(W)\big|_{\text{equilat.}} = W(Q)\,h_2(1/3) + \frac{\lambda}{2}\log 3 = H_{\mathrm{CVZ}}(W) + \lambda\log F_\infty(W) \qquad (\operatorname{gap}_\infty^{\mathrm{Vrana}}(W) = 0).
   \tag{28}
   $$
   At $L = \lambda = 1$, $P^{\mathrm{Vrana}}_{\infty,1}(W) = 2\log 3 - \log 2 \approx 1.50408$, sitting squarely inside Proposition 5.2's axiomatic window $[1.03972,\; 1.58903]$! On every **non-equilateral** triangle, by contrast, marginal projection $\|P_{\boldsymbol\mu}\hat W^{\otimes n}\|_F^2 \le \|P_{\mu^{(s)}}\hat W^{\otimes n}\|_F^2 = \operatorname{Tr}(P_{\mu^{(s)}}\rho_s(W)^{\otimes n})$ and the Keyl–Werner spectrum-estimation large-deviation bound give the continuous marginal lower bound $I_W(x) \ge \max_s D\bigl((1-x_s, x_s)\,\|\,(2/3, 1/3)\bigr) > 0$ for all $x \neq (1/3,1/3,1/3)$. Choosing a small closed ball $\overline{B}_\varepsilon(x^*(W))$ around the unique maximizer $x^*(W) \neq (1/3,1/3,1/3)$ (uniqueness holds on every non-equilateral triangle, including the collinear boundary where one $\theta_s = 0$) whose closure excludes $(1/3,1/3,1/3)$, continuity of the marginal KL bound gives $I_W \ge c_1 > 0$ on $\overline{B}_\varepsilon(x^*(W))$, while uniqueness of the maximizer on the compact complement $\Delta(W)\setminus B_\varepsilon(x^*(W))$ (deleting the open ball $B_\varepsilon(x^*(W))$) forces $\sum_s \theta_s h_2(x_s) \le H_{\mathrm{CVZ}}(W) - c_2$ ($c_2 > 0$); hence $\operatorname{gap}_\infty^{\mathrm{Vrana}}(W) \ge \min(\frac{\lambda}{2}c_1, c_2) > 0$ strictly. Comparing against the facet variational estimate $\Psi(\theta,\lambda; W) := \max_{p \in \Delta_2}\bigl[\sum_s \theta_s h_2(p_s) + \frac{\lambda}{2}H(p)\bigr]$ and the elementary diagonal-contraction lower bound $\mathrm{LB}_{\mathrm{diag}}$ (applying $L_s = \operatorname{diag}(1, \sqrt{p_s/p_{\max}})$ to map $W \to p_{\max}^{-1/2}W_{\sqrt{p}}$) gives the verified table from [scripts/cvz_polytope_and_p02_sweep.py](scripts/cvz_polytope_and_p02_sweep.py):

| Triangle | $\lambda$ | $\mathrm{LB}_{\mathrm{diag}}$ | $\Psi(\theta,\lambda; W)$ | $\mathrm{UB}_{\mathrm{CVZ}} = H_{\mathrm{CVZ}}(W) + \frac{\lambda}{2}\log 3$ | $\mathrm{UB}_{\mathrm{CVZ}} - \Psi$ | $\widetilde P_{\mathrm{marg},\alpha}(W)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Equilateral $(1,1,1)$ | $0.5$ | $1.22942$ | $1.22942$ | $1.22942$ | $0.00000$ | $1.30179$ |
| Equilateral $(1,1,1)$ | $1.0$ | $1.50408$ | $1.50408$ | $1.50408$ | $0.00000$ | $1.56708$ |
| Equilateral $(1,1,1)$ | $2.0$ | $2.05338$ | $2.05338$ | $2.05338$ | $0.00000$ | $2.10339$ |
| Right $3$-$4$-$5$ | $0.5$ | $4.10645$ | $4.14651$ | $4.15174$ | $0.00523$ | $4.41941$ |
| Right $3$-$4$-$5$ | $1.0$ | $4.36839$ | $4.41686$ | $4.42639$ | $0.00953$ | $4.68105$ |
| Right $3$-$4$-$5$ | $2.0$ | $4.91770$ | $4.95947$ | $4.97569$ | $0.01623$ | $5.20718$ |
| Skinny $(1,5,5)$ | $0.5$ | $3.88053$ | $3.95427$ | $3.96396$ | $0.00969$ | $4.07289$ |
| Skinny $(1,5,5)$ | $1.0$ | $4.07794$ | $4.22017$ | $4.23861$ | $0.01844$ | $4.33467$ |
| Skinny $(1,5,5)$ | $2.0$ | $4.59944$ | $4.75428$ | $4.78792$ | $0.03364$ | $4.86127$ |

Notice that across all nine parameter rows above, $\widetilde P_{\mathrm{marg},\alpha}(W) > \mathrm{UB}_{\mathrm{CVZ}}$ strictly—though on strongly skewed triangles at large $\lambda$, $H_{\mathrm{CVZ}}(W) \to W(Q)\log 2$ can eventually overtake $W(Q) S_\alpha(2/3, 1/3) \to W(Q) h_2(1/3)$ and flip the sign, so the local-upper-bound counterexample holds unconditionally for every $\lambda > 0$ on the equilateral triangle (and at moderate $\lambda$ off-equilateral), whereas the direct-sum $\operatorname{soft}_{W+\lambda/2}$ violation (25) holds for every $\lambda > 0$. Meanwhile, $\Psi(W)$ stays strictly below $\mathrm{UB}_{\mathrm{CVZ}}$ on every non-equilateral triangle and locks tightly onto $\mathrm{UB}_{\mathrm{CVZ}}$ at the equilateral point. *(Sequel in [06-vrana-renyi-and-schur-weyl-convergence.md](06-vrana-renyi-and-schur-weyl-convergence.md): Proposition 6.1 proves unconditionally that $P^{\mathrm{Vrana}}_{\infty,\lambda}(W) = \Psi(\theta,\lambda; W)$ on every Euclidean triangle and every $\lambda > 0$, Proposition 6.2 shows that Vrana's unregularized single-copy lower functional satisfies $E_{\alpha,\theta} < E^{\alpha,\theta}$ strictly already on two qubits, and §2 measures exact finite-$n$ Schur–Weyl convergence on $W$, $\varepsilon_3$, and $(T_{p,m}, S_{2,1})$.)*

> [!note] Remark 5.4 — Rényi-$\alpha$ quantum functionals (Vrana 2023; Bugár–Vrana 2024) and the two walls before Paper 03
> Equation (26) shows that **on $3$-site triangles at the Archimedean place**, Vrana's Schur–Weyl Rényi-$\alpha$ construction (CMP 2023, arXiv:2008.11108) matches the exact algebraic signature of Paper 03 Theorem A.1(2)–(3), including the non-obvious $\operatorname{soft}_{W(Q)+\lambda/2}$ direct-sum temperature! Two fundamental walls nevertheless separate this literature from Paper 03's full theorem:
> 1. **The $|S| \ge 4$ geometric wall:** Vrana (2023) weights only single-site ($1$-vs-$(k-1)$) marginals, which match Euclidean distances only for $|S| \le 3$ (§5 below). Bugár–Vrana (2024, *Ann. Henri Poincaré*, arXiv:2208.14438) extend the construction to arbitrary bipartitions via weighted operator geometric means, yielding *subadditive/submultiplicative* upper monotones rather than exact $\oplus$-additive and $\otimes$-multiplicative spectral functionals.
> 2. **The non-Archimedean $p$-adic wall:** Equation (26) depends essentially on unitary Schur–Weyl duality over $\mathbb C$ and Keyl–Werner spectrum concentration. There is no analogous unitary-invariant Schur–Weyl projector decomposition over $\mathbb Q_p$ that simultaneously couples to the Archimedean functional via a global product inequality across all places $v \in M_K$.

---

### 5. Quantitative $|S|=3 \to |S|=4$ wall on the $3\times 4$ rectangle (`B5`)

Consider four sites at the vertices of the $3\times 4$ rectangle $A=(0,0)$, $B=(4,0)$, $C=(4,3)$, $D=(0,3)$, with side lengths $d_{AB}=d_{CD}=4$, $d_{BC}=d_{AD}=3$, diagonals $d_{AC}=d_{BD}=5$, and half-perimeter $W(S) = 7$.

1. **Singleton star-tree impossibility (unconditional):** Fitting $d_{uv} = \theta_u + \theta_v$ requires the sum $\Sigma_\theta := \theta_A + \theta_B + \theta_C + \theta_D$ to match three incompatible pairing totals simultaneously:
   $$
   d_{AD} + d_{BC} = 6, \qquad W(S) = 7, \qquad d_{AB} + d_{CD} = 8, \qquad d_{AC} + d_{BD} = 10.
   \tag{29}
   $$
   For *every* $\theta \in \mathbb R^4$, the triangle inequality forces
   $$
   \max_{u < v} |(\theta_u + \theta_v) - d_{uv}| \ge \max\!\left(\frac{|\Sigma_\theta - 6|}{2},\; \frac{|\Sigma_\theta - 10|}{2}\right) \ge \frac{10 - 6}{4} = 1,
   \tag{30}
   $$
   attained at $\theta_u = 2$ ($\Sigma_\theta = 8$, $\ell_2$ residual $2.0$, overestimating $\mathrm{GHZ}_2$ as $8\log 2$ instead of $7\log 2$). Enforcing the $\mathrm{GHZ}_2$ normalization $\Sigma_\theta = W(S) = 7$ yields $\theta_u = 7/4 = 1.75$ (max distance error $1.5$), which prices all three pairings identically at $7\log 2$—collapsing the diagonal pairing $E_{AC}(2)\otimes E_{BD}(2)$ from its exact price $10\log 2$ down by $-30\%$.
2. **Exact nonnegative planar Crofton cut decomposition—and why linear cut averaging still fails:** Allowing both the $4$ singleton cuts ($s_A, s_B, s_C, s_D$) and the $3$ balanced $2$-vs-$2$ bipartition cuts ($c_{\mathrm{vert}}$ separating $\{A,D\}|\{B,C\}$, $c_{\mathrm{horiz}}$ separating $\{A,B\}|\{C,D\}$, $c_{\mathrm{diag}}$ separating $\{A,C\}|\{B,D\}$), the linear system matching the pairings $(6, 8, 10)$ and $W(S) = 7$ has the unique nonnegative solution
   $$
   s_A = s_B = s_C = s_D = 1, \qquad c_{\mathrm{vert}} = 2, \qquad c_{\mathrm{horiz}} = 1, \qquad c_{\mathrm{diag}} = 0.
   \tag{31}
   $$
   Geometrically, (31) is the exact Crofton line-intersection measure of the $3\times 4$ rectangle ($c_{\mathrm{diag}} = 0$ because no straight line in $\mathbb R^2$ separates opposite corners $\{A,C\}$ from $\{B,D\}$), and [scripts/cvz_polytope_and_p02_sweep.py](scripts/cvz_polytope_and_p02_sweep.py) verifies that (31) reproduces $W(\operatorname{conv} I)$ identically on all $11/11$ subsets $I \subseteq \{A,B,C,D\}$ of size $\ge 2$.
   Yet forming the weighted bipartite Rényi-$\alpha$ average $\widetilde P_{\mathrm{Crofton},\alpha}(T) := \lambda\log F_\infty(T) + \sum_C w_C S_\alpha(\rho_C(T))$ ($\alpha = \frac{\lambda}{14+\lambda}$) over those exact Crofton weights **still breaks Paper 03 Theorem A.1(2)** on the direct sum of the horizontal and vertical pairings $U := E_{AB}(2)\otimes E_{CD}(2)$ and $V := E_{AD}(2)\otimes E_{BC}(2)$:

| $\lambda$ | $\alpha = \frac{\lambda}{14+\lambda}$ | $\widetilde P_{\mathrm{Crofton},\alpha}(U \oplus V)$ | $\operatorname{soft}_{7+\lambda/2}(\widetilde P(U), \widetilde P(V))$ | Excess (violation) |
| :---: | :---: | :---: | :---: | :---: |
| $0.5$ | $0.0345$ | $10.87327$ | $10.25701$ | $+0.616269$ |
| $1.0$ | $0.0667$ | $11.37415$ | $10.77577$ | $+0.598380$ |
| $2.0$ | $0.1250$ | $12.37885$ | $11.81349$ | $+0.565357$ |
| $10.0$ | $0.4167$ | $20.51069$ | $20.12128$ | $+0.389410$ |

Thus passing from $|S|=3$ to $|S|=4$ encounters *two* stacked obstructions: singleton functionals fail geometrically on the distances themselves (30), and even exact Crofton $2$-vs-$2$ cut weights cannot be combined additively without breaking the direct-sum law.

