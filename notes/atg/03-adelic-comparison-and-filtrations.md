---
title: "Adelic comparison for tensors, Rényi–Smith duality, and filtrations (ATG Papers 03 & 14)"
tags:
  - concept/asymptotic-spectrum
  - concept/adeles
  - concept/entanglement
  - concept/filtrations
  - concept/tensor-networks
  - topic/atg
status: draft
series: "ATG reading notes (informal)"
source: "OpenAI Math ATG Paper 03 (Adelic comparison for tensors and Hodge filtrations, 218 pp., Dec 2026) and Paper 14 (Simultaneous adelic comparison and arithmetic tensor geometry, 162 pp., Dec 2026)"
---

*Informal formal-theory note (outside the CI-tracked `docs/` curriculum). Sequel to [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md) and [02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md). This note dissects Paper 03's central Adelic Comparison Theorem (Theorem A.1) and Paper 14's simultaneous-scale upgrade, gives a complete unconditional proof of the two-site (matrix) case identifying the Archimedean local functional with Rényi-$\alpha$ entanglement entropy and the non-Archimedean functional with Smith normal form decay, isolates the exact obstruction that appears at tensor order $\ge 3$, and explains how filtrations and flags are encoded into positioned tensors.*

> [!warning] Epistemic status
> ATG Papers 03 and 14 are AI-generated preprints from `openai/math` (Dec 2026) whose general higher-order proofs have not completed human peer review. Accordingly, **Theorem 2.1 (Paper 03, Theorem A.1)** and **§4 (Paper 14)** are recorded as *claimed* general theorems for order $\ge 3$ tensors, whereas **Proposition 3.1 (the two-site matrix specialization)** is proved unconditionally and self-containedly in §3 using only SVD, Smith normal form, Cauchy–Binet, AM–GM, and the classical scalar product formula.

# Adelic comparison for tensors, Rényi–Smith duality, and filtrations (ATG Papers 03 & 14)

## 1. Normalization, logarithmic height, and Gaussian mean width

> [!important] Logarithm convention shift
> Papers 01 and 02 (in the reading guide) measure bits in $\log_2$. Starting with Paper 03, all functionals use the **natural logarithm** $\log = \ln$. Prices convert by $H_{\ln} = (\ln 2)\,H_{\log_2}$ and must not be mixed numerically across notes.

Let $K$ be a totally imaginary number field with place set $M_K$. At each place $v \in M_K$ lying over $v_0 \in M_{\mathbb Q}$ ($\infty$ or a prime $p$), let $K_v$ be the completion, equip $K_v$ with the unique **unsquared** absolute value $|\cdot|_v$ extending the standard absolute value on $\mathbb Q_{v_0}$ (so $|z|_v = \sqrt{z\bar z}$ at complex places, placing the factor of $2$ into $n_v$ rather than into $|\cdot|_v$), and define the local degree weight

$$
n_v := \frac{[K_v : \mathbb Q_{v_0}]}{[K : \mathbb Q]}, \qquad \text{so that } \sum_{v \mid \infty} n_v = 1 \text{ and } \sum_{v \mid p} n_v = 1 \text{ for every prime } p.
\tag{1}
$$

With this normalization, the scalar product formula reads $\sum_{v \in M_K} n_v \log |c|_v = 0$ for every $c \in K^\times$.

For a nonzero positioned $K$-tensor $T$ with coordinates $(T_\nu)$ in a fixed product basis and legs placed on a finite nonempty set $S \subset \mathbb R^2$, define the place-wise norms and **logarithmic height**:

$$
F_v(T) := \begin{cases}
\left(\sum_\nu |T_\nu|_v^2\right)^{1/2}, & v \mid \infty \text{ (Frobenius / } \ell_2 \text{ norm)}, \\
\max_\nu |T_\nu|_v, & v \nmid \infty \text{ (ultrametric max norm)},
\end{cases}
\qquad
h_F(T) := \sum_{v \in M_K} n_v \log F_v(T).
\tag{2}
$$

Picking any single nonzero coordinate $T_{\nu_0} \in K^\times$ gives $F_v(T) \ge |T_{\nu_0}|_v$ at every place, so the scalar product formula immediately guarantees nonnegativity:

$$
h_F(T) = \sum_v n_v \log F_v(T) \ge \sum_v n_v \log |T_{\nu_0}|_v = 0.
\tag{3}
$$

Operator norms $\|L\|_v$ of local linear maps are induced by the same vector norms ($\ell_2$ spectral norm at $v \mid \infty$, ultrametric max-induced norm at $v \nmid \infty$).

> [!note] Remark 3.1 — Totally imaginary fields and the projective meaning of logarithmic height $h_F(T)$
> - **Why "totally imaginary"?** A number field $K$ is **totally imaginary** if it has *no* real embeddings $K \hookrightarrow \mathbb R$, so every infinite place $v \mid \infty$ is complex ($K_v \cong \mathbb C$, $[K_v : \mathbb R] = 2$, e.g. $K = \mathbb Q(i)$ or any CM field). This makes all Archimedean places uniformly complex, letting complex analysis (plurisubharmonicity and complex interpolation) apply without splitting real and complex cases.
> - **What logarithmic height measures:** For a reduced fraction $a/b \in \mathbb Q$, the projective height $\log\max(|a|, |b|)$ is roughly the **bit-length** needed to specify the fraction exactly. For a tensor $T$, multiplying $T$ by any scalar $c \in K^\times$ shifts $\log F_v(cT) = \log F_v(T) + \log |c|_v$; summing with weights $n_v$ kills $\sum_v n_v \log |c|_v = 0$ by the product formula! Thus $h_F(T)$ is **projectively invariant** ($h_F(cT) = h_F(T)$): clearing denominators and dividing out common prime factors across all coordinates leaves the minimal irreducible arithmetic size of $T$. For a primitive integer tensor ($\gcd_\nu |T_\nu| = 1$), $F_p(T) = 1$ at every prime $p$ and $h_F(T)$ collapses to $\log \|T\|_F$.

Two geometric primitives govern the direct-sum and leg-placement rules:

1. **Gaussian mean width.** For $g \sim N(0, I_2)$,
   $$
   W(S) := \sqrt{2\pi}\,\mathbb E_g \max_{x \in S} \langle x, g \rangle.
   \tag{4}
   $$
   Writing $g = r(\cos\theta, \sin\theta)$ in polar coordinates ($\mathbb E[r] = \sqrt{\pi/2}$, $\theta$ uniform on $[0, 2\pi)$) yields
   $$
   W(S) = \sqrt{2\pi}\cdot\sqrt{\frac{\pi}{2}}\cdot\frac{1}{2\pi}\int_0^{2\pi} s_{\operatorname{conv} S}(\cos\theta, \sin\theta)\,d\theta = \frac{1}{2}\operatorname{per}(\operatorname{conv} S),
   \tag{5}
   $$
   by Cauchy's perimeter formula—matching the planar half-perimeter $\Delta(S)$ of Papers 01–02 (and $W(\{x,y\}) = \|x - y\|_2$, $W(\{x\}) = 0$).
2. **Temperature-$w$ log-sum-exp ($\operatorname{soft}_w$).** For $w > 0$,
   $$
   \operatorname{soft}_w(a_1, \dots, a_m) := w \log \sum_{j=1}^m e^{a_j / w}, \qquad \operatorname{soft}_0 := \max.
   \tag{6}
   $$
   Its gradient $\partial_{a_j} \operatorname{soft}_w = e^{a_j/w} / \sum_k e^{a_k/w}$ is the Boltzmann / softmax distribution, and its Legendre dual is the Gibbs variational principle of [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), Eq. (13).

---

## 2. Claimed Theorem A.1: The Adelic Comparison Theorem for tensors

**Claimed Theorem 2.1 (Paper 03, Theorem A.1, p. 6; guide pp. 22–23).** On positioned $K$-tensors over a totally imaginary number field $K$, there exists a global geometric tensor functional $H$ and, for every scale $\lambda > 0$ and every place $v \in M_K$, a Borel probability measure (invariant under translations of $\mathbb R^2$) on local tensor functionals $P_v = P_{v,\lambda}$ (with pointwise convergence topology; each rule below holds on the support of the measure; both $H$ and $P_v$ take $-\infty$ on $0$ and finite real values on nonzero tensors) such that:

1. **Global geometric rules ($H$).** $H$ is invariant under nonzero scalar multiplication $c \in K^\times$, $1$-homogeneous under positive dilation of leg positions, additive under $\otimes$, non-increasing under local linear maps at each site, and obeys the direct-sum rule
   $$
   H(T \otimes U) = H(T) + H(U), \qquad H\!\left(\bigoplus_j T_j\right) = \operatorname{soft}_{W(S)}\!\bigl(H(T_j)\bigr).
   \tag{7}
   $$
2. **Local geometric and norm rules ($P_v$).** $P_v$ is additive under $\otimes$, scales on nonzero scalars as $P_v(c) = \lambda \log |c|_v$, and is non-increasing under single-site linear maps with operator norm $\|L\|_v \le 1$. Its direct-sum rule splits between Archimedean and finite places:
   $$
   P_v\!\left(\bigoplus_j T_j\right) = \begin{cases}
   \operatorname{soft}_{W(S) + \lambda/2}\!\bigl(P_v(T_j)\bigr), & v \mid \infty, \\
   \operatorname{soft}_{W(S)}\!\bigl(P_v(T_j)\bigr), & v \nmid \infty.
   \end{cases}
   \tag{8}
   $$
   In particular, for the shared-label tensor $D_S(q) = \bigoplus_{j=1}^q 1$,
   $$
   P_\infty(D_S(q)) = \left(W(S) + \frac{\lambda}{2}\right)\log q, \qquad P_p(D_S(q)) = W(S)\log q.
   \tag{9}
   $$
   Moreover, $\exp P_v$ is continuous in tensor coordinates, $P_v$ is plurisubharmonic at $v \mid \infty$, and moving a $q$-dimensional leg by distance $d$ increases $H$ or $P_v$ by at most $d\log q$ ($P_v$ is *not* required to be $1$-homogeneous in leg positions).
3. **Local upper bound and Global Product Inequality.** For every nonzero positioned $K$-tensor $T$,
   $$
   P_v(T) \le H(T) + \lambda \log F_v(T) \quad (\forall v \in M_K), \qquad \sum_{v \in M_K} n_v \bigl(\mathbb E P_v(T) - H(T)\bigr) \ge 0.
   \tag{10}
   $$
   Here $\mathbb E$ averages over the probability distribution of $P_v$ while $T$ is held fixed; all but finitely many summands are $\le 0$, and the theorem asserts convergence of the sum (which must not be split into two separately divergent sums).
4. **Operator cost bound.** If a $K$-linear operator $L$ has uniform $H$-increment at most $a$ (meaning $\sup_T [H((L \otimes 1)T) - H(T)] \le a$), then its uniform $P_v$-increment is at most $a + \lambda \log \|L\|_v$.

> [!note] Remark 3.2 — What $\mathbb E P_v(T)$ averages over, and what plurisubharmonicity means
> - **Randomness is over functionals, not over places or tensor entries:** In Eq. (10), the tensor $T$ and the place $v$ are completely deterministic and fixed. The Borel probability measure sits on the compact topological space of *admissible local functionals* $P_v$ (analogous to choosing a mixed strategy in a minimax / Yao's principle argument when no single deterministic functional satisfies all bounds simultaneously for order-$\ge 3$ tensors). The degree weights $n_v$ are normalization weights summing to $1$ above each $v_0$, not a probability distribution over $M_K$.
> - **Plurisubharmonicity (PSH) at $v \mid \infty$:** A function $u : \mathbb C^N \to [-\infty, \infty)$ is **plurisubharmonic** if it is upper semicontinuous and its restriction $z \mapsto u(T_0 + z T_1)$ to every complex line is subharmonic—meaning its value at the center of any disk never exceeds its average over the boundary circle (prototype: $u(z) = \log |f(z)|$ for a holomorphic function $f$). Plurisubharmonicity is the several-complex-variables analogue of convexity and supplies the maximum-principle / Hadamard three-lines interpolation estimates used to bound transport prices at infinite places.

### 2.1 Global height as the budget for local comparison losses

Define the nonnegative **local comparison loss** at place $v$:

$$
\operatorname{gap}_v(T) := H(T) + \lambda \log F_v(T) - P_v(T) \ge 0.
\tag{11}
$$

Subtracting the second inequality of (10) from $\lambda h_F(T) = \sum_v n_v \lambda \log F_v(T)$ gives the **Global Height Budget Inequality**:

$$
0 \le \sum_{v \in M_K} n_v\,\mathbb E\operatorname{gap}_v(T) \le \lambda\,h_F(T).
\tag{12}
$$

The intuition is completely transparent:
- **Scalar case ($T = c \in K^\times$):** $H(c) = 0$, $F_v(c) = |c|_v$, $P_v(c) = \lambda \log |c|_v$, so $\operatorname{gap}_v(c) = 0$ at every place and (10) collapses identically to the classical product formula $\sum_v n_v \log |c|_v = 0$.
- **General tensors:** The global height $\lambda h_F(T)$ caps the *total* weighted sum of local structural deficits across all Archimedean and $p$-adic places. A tensor cannot simultaneously suffer large rank/entanglement-spectrum collapse at many places unless its global coefficient height pays for it.

> [!note] Preserving the notation boundary between Papers 02 and 03
> Paper 02's $\mathcal P_2(T) = \sup_H H(T)$ takes the supremum over all admissible planar systems; Paper 03 Theorem A.1 asserts the *existence* of a compatible $H$ paired with the local laws $\{P_{v,\lambda}\}$. One cannot replace $H$ by $\mathcal P_2$ in (10)–(12) without an additional argument.

---

## 3. Exact solution and unconditional proof for two-site tensors (matrices): Rényi-$\alpha$ entropy meets Smith normal form

For two-site tensors (matrices $M \in K^{n_1 \times n_2}$ with legs placed at distance $d = W(S) > 0$), **the axioms of Theorem 2.1 uniquely determine $H(M)$ and every local functional $P_{v,\lambda}(M)$**—the probability distribution collapses to a point mass—and the global inequality (10)/(12) admits a short, completely self-contained proof. More remarkably, the Archimedean local functional turns out to be an exact **Rényi-$\alpha$ entanglement entropy**.

**Proposition 3.1 (Unconditional Two-Site Adelic Comparison & Rényi–Smith Duality).** Let $M \in K^{n_1 \times n_2}$ be a nonzero matrix of rank $r \ge 1$ over **any number field $K$** (in particular $K = \mathbb Q$ or any totally imaginary field; at real infinite places, plurisubharmonicity applies on the complexification $K_v \otimes_{\mathbb R}\mathbb C \cong \mathbb C$), placed at two sites separated by $d > 0$, and let $\lambda > 0$. Define the Rényi index
$$
\alpha := \frac{\lambda}{2d + \lambda} \in (0, 1).
\tag{13}
$$
1. **Archimedean identification (SVD $\to$ Rényi-$\alpha$ entanglement entropy).** At every $v \mid \infty$, let $\sigma_{v,1} \ge \dots \ge \sigma_{v,r} > 0$ be the nonzero singular values of $\sigma_v(M)$, and let $p_{v,j} := \sigma_{v,j}^2 / \|M\|_{F,v}^2$ be the Schmidt probabilities of the normalized bipartite state $\rho_v = \sigma_v(M)\sigma_v(M)^* / F_v(M)^2$. The functional
   $$
   P_{v,\lambda}(M) = \left(d + \frac{\lambda}{2}\right)\log \sum_{j=1}^r \sigma_{v,j}^{2\alpha} = \lambda \log F_v(M) + d\,S_\alpha(\rho_v),
   \tag{14}
   $$
   where $S_\alpha(\rho_v) := \frac{1}{1-\alpha}\log \sum_{j=1}^r p_{v,j}^\alpha$ is the Rényi-$\alpha$ entanglement entropy, is the **unique** functional obeying Theorem 2.1(2) (including dimension-changing single-site contractions $\|L\|_v \le 1$) and **unconditionally satisfies every axiom of Theorem 2.1(2)** (including plurisubharmonicity for all $\alpha \in (0, 1)$, even in the quasi-norm regime $2\alpha < 1$, and leg-movement Lipschitz). Consequently,
   $$
   \operatorname{gap}_v(M) = d\,\bigl(S_0(\rho_v) - S_\alpha(\rho_v)\bigr) \ge 0,
   \tag{15}
   $$
   which vanishes if and only if the entanglement spectrum is completely flat ($\sigma_{v,1} = \dots = \sigma_{v,r}$). As $\lambda \to 0^+$, $\alpha \to 0^+$ and $S_\alpha \to S_0 = \log r$; as $\lambda \to \infty$, $\alpha \to 1^-$ and **$S_\alpha(\rho_v) \to S_1(\rho_v) = -\sum_j p_{v,j}\log p_{v,j}$ (von Neumann entanglement entropy)**.
2. **Non-Archimedean identification (Smith normal form $\to$ invariant-factor decay).** At every finite place $v \nmid \infty$, let $M = U \operatorname{diag}(a_{v,1}, \dots, a_{v,r}, 0, \dots) V$ ($U, V \in \mathrm{GL}(\mathcal O_v)$, ordered so $|a_{v,1}|_v \ge \dots \ge |a_{v,r}|_v > 0$) be a Smith normal form over the PID $\mathcal O_v$. The functional
   $$
   P_{v,\lambda}(M) = d \log \sum_{j=1}^r |a_{v,j}|_v^{\lambda / d}, \qquad F_v(M) = |a_{v,1}|_v, \qquad \operatorname{gap}_v(M) = d \log \frac{r}{\sum_{j=1}^r (|a_{v,j}|_v / |a_{v,1}|_v)^{\lambda / d}} \ge 0
   \tag{16}
   $$
   is the **unique** functional obeying Theorem 2.1(2) and **unconditionally satisfies every axiom of Theorem 2.1(2)** (including $\|L\|_v \le 1$ contraction monotonicity, continuity of $\exp P_{v,\lambda}$, and leg-movement Lipschitz).
3. **Unconditional Global Product Inequality.** Setting $H(M) = d\log r$, only finitely many places have $P_{v,\lambda}(M) \neq H(M)$, and for every fixed nonzero $r \times r$ minor $\mu = \det M_{I_0, J_0} \in K^\times$,
   $$
   \sum_{v \in M_K} n_v \bigl(P_{v,\lambda}(M) - H(M)\bigr) \ge \frac{\lambda}{2}\log r + \frac{\lambda}{r}\sum_{v \in M_K} n_v \log |\mu|_v = \frac{\lambda}{2}\log r \ge 0,
   \tag{17}
   $$
   and hence $0 \le \sum_v n_v \operatorname{gap}_v(M) \le \lambda h_F(M) - \frac{\lambda}{2}\log r \le \lambda h_F(M)$.

> [!note] Remark 3.3 — The Rényi-$\alpha$ entanglement entropy hierarchy ($S_0 \ge S_\alpha \ge S_1 \ge S_2 \ge S_\infty$)
> For a normalized bipartite pure state $|\psi\rangle_{AB} = \sum_{j=1}^r \sqrt{p_j}\,|u_j\rangle_A |v_j\rangle_B$ ($\sum_j p_j = 1$, $p_j = \sigma_j^2 / \|M\|_F^2$), the **Rényi entropies** $S_\alpha(\rho) := \frac{1}{1-\alpha}\log \sum_{j=1}^r p_j^\alpha$ decrease monotonically in $\alpha \in [0, \infty]$:
> - **$\alpha = 0$ (Hartley / max-entropy):** $S_0(\rho) = \log r = \log \chi$, counting every nonzero Schmidt value equally—it equals the exact bond-dimension cost but is blind to small singular-value tails.
> - **$\alpha \in (0, 1)$ (ATG Archimedean regime, $\alpha = \frac{\lambda}{2d+\lambda}$):** Smoothly penalizes decaying singular values while remaining strictly sensitive to small tails.
> - **$\alpha \to 1$ (von Neumann / Shannon entropy):** $S_1(\rho) = -\sum_j p_j \log p_j$, governing asymptotic entanglement distillation and optimal compression rates (reached in Eq. (14) as $\lambda \to \infty$).
> - **$\alpha = 2$ (purity / collision entropy):** $S_2(\rho) = -\log\operatorname{Tr}(\rho^2)$; **$\alpha \to \infty$ (min-entropy):** $S_\infty(\rho) = -\log p_{\max}$.
>
> Consequently, $\operatorname{gap}_v(M) = d(S_0(\rho_v) - S_\alpha(\rho_v))$ in Eq. (15) directly measures **spectral non-flatness**: it is $0$ iff the state is maximally entangled (flat Schmidt spectrum, proportional to an isometry), and grows large when a few leading singular values dominate the Frobenius norm.

> [!note] Remark 3.4 — Smith normal form (SNF) over a PID as the $p$-adic twin of SVD
> Compare how matrices diagonalize at infinite versus finite places:
> - **Over $\mathbb C$ (SVD, [nla-02](../../docs/nla/02-svd.md)):** Unitary matrices $U, V \in U(n)$ preserve the Euclidean norm ($\|Ux\|_2 = \|x\|_2$) and reduce any matrix to $M = U \operatorname{diag}(\sigma_1, \dots, \sigma_r, 0, \dots) V^*$. By **Cauchy–Binet**, $\prod_{j=1}^r \sigma_j = (\sum_{|I|=|J|=r} |\det M_{I,J}|^2)^{1/2}$.
> - **Over $\mathcal O_v = \mathbb Z_p$ (Smith normal form):** Because $\mathbb Z_p$ is a **principal ideal domain (PID)**—every ideal is generated by a single prime power $p^m$—unimodular matrices $U, V \in \mathrm{GL}_n(\mathbb Z_p)$ ($\det U \in \mathbb Z_p^\times$, preserving the ultrametric max norm $\|Ux\|_p = \|x\|_p$) reduce any matrix via elementary integer row/column operations to $M = U \operatorname{diag}(p^{m_1}, \dots, p^{m_r}, 0, \dots) V$ with $m_1 \le m_2 \le \dots \le m_r$. By the **determinantal divisor theorem**, $\sum_{j=1}^r m_j = \min_{|I|=|J|=r} v_p(\det M_{I,J})$, equivalently $\prod_{j=1}^r |p^{m_j}|_p = \max_{|I|=|J|=r} |\det M_{I,J}|_p$.
>
> Thus SNF's invariant factors $p^{m_j}$ play the *exact* same structural role at finite places that singular values $\sigma_j$ play at infinite places, and both detect continuous/deep decay beyond bare rank.

*Proof.*
- **Uniqueness of $P_v$ at $v \mid \infty$ (via $K$-rational contraction squeeze, without assuming continuity):** Let $\sigma_v(M) = U \Sigma V^*$ be the thin SVD over $K_v$ with isometric $U \in K_v^{n_1\times r}$, $V \in K_v^{n_2\times r}$ and $\Sigma = \operatorname{diag}(\sigma_{v,1}, \dots, \sigma_{v,r}) > 0$. Because $U, V, \Sigma$ need not have entries in $K$ (e.g. $U = \bigl(\begin{smallmatrix}1&1\\1&6\end{smallmatrix}\bigr)$ over $\mathbb Q$ has irrational singular values $\sigma^2 = (39\pm 7\sqrt{29})/2$), we squeeze $M$ between $K$-diagonal matrices using contractions strictly over $K$:
  - *Lower squeeze ($D' = A M B$):* By density of $K$ in $K_v$, pick $\widetilde U \in K^{r\times n_1}$ close to $U^*$ and $\widetilde V \in K^{n_2\times r}$ close to $V$ so that $G := \widetilde U M \widetilde V \in \mathrm{GL}_r(K)$ is arbitrarily close to $\Sigma$, and pick positive rational diagonal $\Sigma_{\mathbb Q} \in \mathrm{GL}_r(K)$ arbitrarily close to $\Sigma$. Setting $A := (1-\delta)\Sigma_{\mathbb Q} G^{-1}\widetilde U \in K^{r\times n_1}$ and $B := (1+\varepsilon)^{-1}\widetilde V \in K^{n_2\times r}$ gives $A M B = \frac{1-\delta}{1+\varepsilon}\Sigma_{\mathbb Q} =: D'$ identically over $K$, with $\|A\|_v \to 1-\delta < 1$ and $\|B\|_v \to (1+\varepsilon)^{-1} < 1$, so $\|A\|_v, \|B\|_v \le 1$ once the approximations are tight enough.
  - *Upper squeeze ($M = L D R$):* Factor $M = X Y$ over $K$ with full-rank $X \in K^{n_1\times r}, Y \in K^{r\times n_2}$. Over $K_v$, $X = U C_1$ and $Y = C_2 V^*$ with $C_1, C_2 \in \mathrm{GL}_r(K_v)$ and $C_1 C_2 = \Sigma$. Choosing $Q_1 \in \mathrm{GL}_r(K)$ close to $C_1$ makes $L_0 := X Q_1^{-1} \in K^{n_1\times r}$ close to $U$ and $R_0 := Q_1 Y \in K^{r\times n_2}$ close to $\Sigma V^*$. Setting $D := (1+\delta)\Sigma_{\mathbb Q}$, $L := (1+\varepsilon)^{-1} L_0 \in K^{n_1\times r}$, and $R := (1+\varepsilon) D^{-1} R_0 \in K^{r\times n_2}$ gives $L D R = L_0 R_0 = M$ identically over $K$, with $\|L\|_v \to (1+\varepsilon)^{-1} < 1$ and $\|R\|_v \to \frac{1+\varepsilon}{1+\delta} < 1$ whenever $0 < \varepsilon < \delta$.
  Applying Theorem 2.1(2)'s contraction monotonicity over $K$ yields $P_v(D') \le P_v(M) \le P_v(D)$. Moreover, $\otimes$-additivity $P_v(1 \otimes 1) = 2P_v(1)$ fixes $P_v(1) = 0$; on any positive diagonal $K$-matrix $\operatorname{diag}(c_1, \dots, c_r) = \bigoplus_{j=1}^r (c_j \cdot 1)$, the scalar rule $P_v(c_j) = \lambda \log |c_j|_v$ and direct-sum rule (8) give $P_v(\operatorname{diag}(c_1,\dots,c_r)) = (d + \lambda/2)\log \sum_{j=1}^r |c_j|_v^{\lambda / (d + \lambda/2)}$. Letting $\varepsilon, \delta \to 0^+$ (and $\Sigma_{\mathbb Q} \to \Sigma$) pinches $P_v(M) = (d + \lambda/2)\log \sum_{j=1}^r \sigma_{v,j}^{\lambda / (d + \lambda/2)}$. Note that $1 - \alpha = \frac{2d}{2d+\lambda}$, so $d + \frac{\lambda}{2} = \frac{d}{1-\alpha}$, $\frac{\lambda}{d + \lambda/2} = 2\alpha$, and $\frac{\alpha d}{1-\alpha} = \frac{\lambda}{2}$. Factoring out $F_v(M)^{2\alpha} = (\sum_k \sigma_{v,k}^2)^\alpha$:
  $$
  P_v(M) - \lambda \log F_v(M) = \frac{d}{1-\alpha}\log \sum_{j=1}^r \sigma_{v,j}^{2\alpha} - \frac{\alpha d}{1-\alpha}\log \sum_{k=1}^r \sigma_{v,k}^2 = \frac{d}{1-\alpha}\log \sum_{j=1}^r p_{v,j}^\alpha = d\,S_\alpha(\rho_v).
  \tag{18}
  $$
  Monotonicity of Rényi entropy ($S_\alpha \le S_0 = \log r$) gives $\operatorname{gap}_v(M) = d(S_0(\rho_v) - S_\alpha(\rho_v)) \ge 0$.
- **Uniqueness of $P_v$ at $v \nmid \infty$:** Run Smith normal form over the discrete valuation ring (hence PID) $\mathcal O_{K,\mathfrak p} := \{x \in K : |x|_v \le 1\} \subset K$ (the localization of $\mathcal O_K$ at $\mathfrak p$), rather than passing to the completion $\mathcal O_v$. This yields $M = U \operatorname{diag}(a_{v,1}, \dots, a_{v,r}, 0, \dots) V$ with $U, V \in \mathrm{GL}(\mathcal O_{K,\mathfrak p}) \subset \mathrm{GL}(K)$ and $a_{v,j} \in K$ ordered so $|a_{v,1}|_v \ge \dots \ge |a_{v,r}|_v > 0$. By the ultrametric triangle inequality, $\|U\|_v = \|U^{-1}\|_v = \|V\|_v = \|V^{-1}\|_v = 1$, which also implies $F_v(M) = |a_{v,1}|_v$. Applying contraction monotonicity strictly over $K$ (together with norm-$1$ coordinate embeddings/projections dropping the trailing zero rows and columns) in both directions fixes $P_v(M) = \operatorname{soft}_d(\lambda \log |a_{v,j}|_v) = d \log \sum_{j=1}^r |a_{v,j}|_v^{\lambda/d}$, and $|a_{v,j}|_v \le |a_{v,1}|_v$ yields $\operatorname{gap}_v(M) \ge 0$.
- **Existence (verification of all axioms of Theorem 2.1(2)):** Scaling, $\otimes$-additivity, and $\operatorname{soft}$ direct sums follow immediately from singular-value and invariant-factor calculus. Continuity of $\exp P_v$ holds at $v \mid \infty$ by continuity of singular values, and at $v \nmid \infty$ because the determinantal divisors $D_k(M) := \max_{|I|=|J|=k}|\det M_{I,J}|_v = \prod_{j=1}^k |a_{v,j}|_v$ are continuous in $M$ (fixing $|a_{v,1}|_v, \dots, |a_{v,r}|_v$ continuously), while for any rank-raising perturbation $M + E$, putting $M$ in SNF over $\mathcal O_{K,\mathfrak p}$ and taking the Schur complement of the leading $r\times r$ block yields the ultrametric Weyl bound $|a_{v,j}(M+E)|_v \le \|E\|_v$ for all $j > r$, so newly created invariant factors vanish continuously as $\|E\|_v \to 0$. Contraction monotonicity ($\|L\|_v \le 1$) holds at $v \mid \infty$ by Weyl's inequality $\sigma_j(LM) \le \|L\|_\infty \sigma_j(M) \le \sigma_j(M)$, and at $v \nmid \infty$ because $L \in M(\mathcal O_v)$ implies $D_k(LM) \le D_k(M)$ for all $k$ (by Cauchy–Binet over $\mathcal O_v$), yielding weak log-majorization $\sum_{j=1}^k \log|a_{v,j}(LM)|_v \le \sum_{j=1}^k \log|a_{v,j}(M)|_v$, whence Karamata's inequality for the increasing convex map $t \mapsto e^{(\lambda/d)t}$ gives $P_v(LM) \le P_v(M)$. **Plurisubharmonicity at $v \mid \infty$ (all $\alpha \in (0, 1)$, including the quasi-norm regime $2\alpha < 1$):** on any holomorphic matrix line $M(z) = M_0 + z M_1$, each $f_k(z) := \sum_{j=1}^k \log\sigma_j(M(z)) = \log\|\Lambda^k M(z)\|_{\mathrm{op}} = \sup_{\|u\|=\|v\|=1}\log|\langle u, (\Lambda^k M(z)) v\rangle|$ is subharmonic (with $f_0 := 0$). For every fixed $\varepsilon > 0$, define $t_j^\varepsilon(z) := \log\max(\sigma_j(M(z)), \varepsilon)$ (non-increasing in $j$); then each partial sum $\sum_{j=1}^k t_j^\varepsilon(z) = \max_{0\le i\le k}[f_i(z) + (k-i)\log\varepsilon]$ is a finite maximum of subharmonic functions and hence subharmonic. Writing $y_j^\varepsilon := \frac{1}{2\pi}\int_0^{2\pi} t_j^\varepsilon(z_0 + \rho e^{i\theta})\,d\theta$, subharmonicity yields the exact clipped weak majorization $\mathbf t^\varepsilon(z_0) \prec_w \mathbf y^\varepsilon$ at fixed $\varepsilon > 0$. Since $\Phi(\mathbf t) := \log\sum_{j=1}^{\min(n_1,n_2)} e^{2\alpha t_j}$ is convex, symmetric, and increasing for every $\alpha > 0$, Jensen's inequality plus Schur-convexity gives $\frac{1}{2\pi}\int_0^{2\pi} \Phi(\mathbf t^\varepsilon(z_0 + \rho e^{i\theta}))\,d\theta \ge \Phi(\mathbf y^\varepsilon) \ge \Phi(\mathbf t^\varepsilon(z_0))$; letting $\varepsilon \to 0^+$ by monotone convergence yields subharmonicity of $P_v(M(z))$. **Leg-movement Lipschitz:** moving a leg of dimension $q$ by $\delta$ changes the site distance $d \mapsto d'$ with $|d' - d| \le \delta$; differentiating $P_v(M; d) = w \log\sum_{j=1}^r c_j^{\lambda/w}$ (with $w = d + \lambda/2, c_j = \sigma_{v,j}$ at $v \mid \infty$, and $w = d, c_j = |a_{v,j}|_v$ at $v \nmid \infty$) yields $\frac{\partial P_v}{\partial d} = H(q^{(v)}) \in [0, \log r] \subseteq [0, \log q]$ (exact Shannon entropy of the tilted Boltzmann weights $q^{(v)}_j \propto c_j^{\lambda/w}$), giving the sharper monotonicity bound $0 \le P_v(M; d') - P_v(M; d) \le (d' - d)\log r \le \delta\log q$ for $d' \ge d$ (and $|P_v(M; d') - P_v(M; d)| \le \delta\log q$ in general).
- **Global product inequality:** Fix any nonzero $r \times r$ minor $\mu = \det M_{I_0, J_0} \in K^\times$.
  - At $v \mid \infty$, AM–GM on the $r$ terms $\sigma_{v,j}^{2\alpha}$ plus Cauchy–Binet gives
    $$
    P_v(M) - d\log r \ge \frac{\lambda}{2}\log r + \frac{\lambda}{r}\log\!\left(\prod_{j=1}^r \sigma_{v,j}\right) = \frac{\lambda}{2}\log r + \frac{\lambda}{2r}\log \sum_{|I|=|J|=r} |\det M_{I,J}|_v^2 \ge \frac{\lambda}{2}\log r + \frac{\lambda}{r}\log |\mu|_v.
    \tag{19}
    $$
  - At $v \nmid \infty$, AM–GM on $|a_{v,j}|_v^{\lambda/d}$ plus the determinantal divisor theorem for Smith normal form ($\prod_{j=1}^r |a_{v,j}|_v = \max_{|I|=|J|=r} |\det M_{I,J}|_v$) gives
    $$
    P_v(M) - d\log r \ge \frac{\lambda}{r}\log\!\left(\prod_{j=1}^r |a_{v,j}|_v\right) = \frac{\lambda}{r}\log \max_{|I|=|J|=r} |\det M_{I,J}|_v \ge \frac{\lambda}{r}\log |\mu|_v.
    \tag{20}
    $$
  - While (20) already holds at every finite place, noting that at all finite places $v$ where $M$ is $v$-integral ($|a_{v,1}|_v \le 1$) and $|\mu|_v = 1$ we have $1 \ge |a_{v,1}|_v \ge \dots \ge |a_{v,r}|_v$ with $\prod_{j=1}^r |a_{v,j}|_v \ge 1$ forces $|a_{v,j}|_v = 1$ for every $j$ and hence $P_v(M) - H(M) = \operatorname{gap}_v(M) = 0$—proving that only finitely many summands are nonzero.
  - Weighting (19)–(20) by $n_v$ and summing over $v \in M_K$, using $\sum_{v\mid\infty} n_v = 1$ and the scalar product formula $\sum_v n_v \log |\mu|_v = 0$, yields (17). $\square$

### 3.1 Numerical checks on illustrative two-site matrices

All entries below ($K = \mathbb Q$, instantiating Proposition 3.1, which holds for any number field $K$, whereas Claimed Theorem 2.1 requires $K$ totally imaginary) were verified by exact rational Smith normal form and SVD:

| Matrix $M$ | $(d, \lambda)$ | Rényi $\alpha$ | $\operatorname{gap}_\infty = d(S_0 - S_\alpha)$ | Finite $\sum_p \operatorname{gap}_p$ | Total $\sum_v \operatorname{gap}_v$ | Budget $\lambda h_F(M)$ | Key phenomenon |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $2 I_4$ (Paper 03, p. 23) | $(3, 1)$ | $1/7$ | $0$ | $0$ | $0$ | $\log 2 \approx 0.6931$ | Flat spectrum; hits lower bound (17) with exact equality $\sum(P_v-H) = \log 2$ |
| $H_2 = \bigl(\begin{smallmatrix}1 & 1\\ 1 & -1\end{smallmatrix}\bigr)$ (Hadamard) | $(1, 1)$ | $1/3$ | $0$ | $\log\frac{4}{3} \approx 0.2877$ ($p=2$) | $0.2877$ | $\log 2 \approx 0.6931$ | Flat Archimedean spectrum ($\sigma_1=\sigma_2=\sqrt 2$), yet $2$-adic rank drops to $1$ |
| $U = \bigl(\begin{smallmatrix}1 & 1\\ 1 & 6\end{smallmatrix}\bigr)$ (Paper 10, p. 65) | $(1, 1)$ | $1/3$ | $0.3583$ | $\log\frac{2}{1.2} \approx 0.5108$ ($p=5$) | $0.8692$ | $\log\sqrt{39} \approx 1.8318$ | Entries coprime to $5$, yet Smith form $\operatorname{diag}(1,5)$ triggers hidden $5$-adic loss |
| $\operatorname{diag}(1, 5^3)$ | $(1, 1)$ | $1/3$ | $0.6343$ | $\log\frac{2}{1+5^{-3}} \approx 0.6852$ ($p=5$) | $1.3195$ | $\log\sqrt{1+5^6} \approx 4.8283$ | Detects divisibility depth $m=3$ beyond bare $\operatorname{rank}_{\mathbb F_5} = 1$ |

### 3.2 Why order $\ge 3$ tensors are genuinely harder

Proposition 3.1 pinpoints *precisely* where Paper 03's 218-page machinery becomes indispensable. For order-two tensors (matrices), two classical canonical decompositions exist simultaneously:
- At $v \mid \infty$: **SVD** reduces every matrix to a direct sum of $1$-dimensional scalars by norm-$1$ unitary maps.
- At $v \nmid \infty$: **Smith normal form** reduces every matrix to a direct sum of $1$-dimensional scalars by norm-$1$ $\mathrm{GL}(\mathcal O_v)$ maps.
- Globally: **Cauchy–Binet** and determinantal divisors link the product of singular values directly to the product of invariant factors via a single $r \times r$ minor $\mu$.

For order $\ge 3$ tensors ($|S| \ge 3$), **all three tools disappear**: generic tensors cannot be diagonalized by local unitary maps (no higher-order orthogonal SVD into rank-1 direct sums; cf. [nla-02](../../docs/nla/02-svd.md), [tn-01](../../docs/tn/01-mps-geometry.md)) or by $\mathrm{GL}(\mathcal O_v)$ maps (no tensor Smith normal form), nor is there a determinant/minor connecting Archimedean and $p$-adic norms. Consequently, the local axioms (8) no longer pin down $P_v(T)$ uniquely—which is why Paper 03 must work with **Borel probability distributions** over local functionals $P_{v,\lambda}$ and prove a genuine higher-order **Height Estimate**.

> [!note] Remark 3.5 — Why HOSVD (Tucker decomposition) is *not* unitary diagonalization
> Numerical linear algebra does provide a **Higher-Order SVD (HOSVD / Tucker decomposition)** for any order-$3$ tensor: $T = (U_1 \otimes U_2 \otimes U_3) C$ with unitary $U_s$ and an *all-orthogonal* core tensor $C$ whose mode-$s$ flattenings have orthogonal rows. Crucially, however, $C$ is **not diagonal** ($C_{ijk}$ is generically dense rather than supported on $i = j = k$). Therefore $C$ does not decompose into a direct sum $\bigoplus_j \sigma_j \cdot 1$ of $1$-dimensional scalars, so Theorem 2.1(2)'s direct-sum rule (8) cannot evaluate $P_\infty(C)$ directly. While generic $2\times 2\times 2$ tensors are locally $\mathrm{GL}$-diagonalizable (with the $3$-qubit $W$-state $|100\rangle + |010\rangle + |001\rangle$ a measure-zero non-diagonalizable exception), already for local dimension $n \ge 3$ a generic $n\times n\times n$ tensor cannot be diagonalized even by arbitrary invertible maps ($3n^2 - 2n < n^3$ for rank-$n$ orbits), let alone local unitaries.

---

## 4. Proof architecture of Paper 03 and Paper 14's simultaneous-scale upgrade

### 4.1 Two-stage construction of Theorem A.1 (guide p. 25)

Paper 03 (§A, Height Estimate and regularization) builds $(H, \{P_{v,\lambda}\})$ in two stages:

1. **Stage 1 — Global $H$ and the Height Estimate.** Given high tensor powers $T^{\otimes t}$ placed across a planar grid, subtract lower-price $K$-tensors independently at each place inside a finite set containing all infinite places, all $2$-adic places, and all places where $T$ is non-integral. The Height Estimate proves that if the per-copy Euclidean price drops by a fixed positive margin, the weighted sum of per-copy logarithmic residual norms cannot stay uniformly below a negative threshold. To control the potentially large height of the comparison maps, Paper 03 lifts to high-degree field extensions with many embeddings, applies unnormalized field traces (extending Paper 02 §16), and randomizes matrix entries so unwanted conjugate lifts cancel in expectation.
2. **Stage 2 — Regularization and local functionals.** Regularizing $H + \lambda \log F_v$ produces the compatible additive local functionals $P_{v,\lambda}$ (with Borel probability distributions via compactness), while a parity (even/odd) construction pins down the exact $\lambda/2$ shift in the Archimedean direct-sum rule (8) that matches the $\sqrt q$ Frobenius norm of $D_S(q)$.

### 4.2 Paper 14: Simultaneous Adelic Comparison across all scales $\lambda$

In Paper 03 Theorem A.1, the probability law for $P_{v,\lambda}$ is allowed to depend on the chosen scale $\lambda > 0$. When downstream Diophantine and $L$-function applications (Papers 15–18) compare multiple polynomial powers or integrate local gains across continuous frequency bands $z$, choosing a fresh measurement law at each scale risks incompatibility—exchanging the choice of functional with taking limits can destroy the bound.

**Paper 14** (*Simultaneous adelic comparison and arithmetic tensor geometry*, Theorem 1.3; guide p. 72) resolves this order-of-limits obstruction by asserting that a **single global geometric functional $H$ and a single probability law per prime $p$** simultaneously satisfy the comparison inequality across **all tensors and all positive scales $\lambda > 0$**, and further characterizes finite-ring limits of polynomial measurements via minimal rescaled valuations over angular sectors.

---

## 5. From tensors to filtrations, flags, and the formal TN synthesis

Why is Paper 03 titled *Adelic comparison for tensors **and Hodge filtrations***?

A matrix product formula on raw coordinates cannot track a **filtration** (or complete **flag**) $0 = F^0 \subset F^1 \subset \dots \subset F^m = V$, because different places $v \in M_K$ adapt best to different local bases that need not come from a single global $K$-basis. Paper 03 (Sections B, C, F, G, H) encodes filtrations and comparison isomorphisms (beginning with the two Hodge lines of an elliptic curve and extending to general filtered vector spaces and change-of-basis maps) directly as positioned tensors, applying complex interpolation to bound transport prices.

In the downstream architecture of ATG, this tensor-to-filtration encoding becomes the universal bridge:
- **Periods and monodromy (Paper 04):** Encodes Betti–de Rham comparison $c_U$, weight filtrations, and active/dormant filtrations into filtered tensor states so that Theorem A.1 / H.1 yields synchronized comparison across Galois translates (Theorem 5.5) and ultimately the Period Orbit Bound (Theorem 7.3).
- **Metric cones of filtrations and flags (Papers 17, 19, 20):** Measures pairwise flag distances on a jointly adapted basis via $d(F, G) = (\frac{1}{s}\sum_{j=1}^s (a_j - b_j)^2)^{1/2}$ (Paper 19, guide p. 125). Because any two flags admit a common adapted basis whereas three or more generally do not, the geometry mirrors the non-commuting operator obstruction of quantum many-body physics.

> [!note] Remark 3.6 — Filtrations, complete flags, Hodge structures, and why three flags fail to share a basis
> - **Filtration vs. complete flag:** A **filtration** of a vector space $V$ is a nested chain of subspaces $0 = F^0 \subset F^1 \subset \dots \subset F^m = V$. When $\dim F^k = k$ increases by $1$ at each step, it is a **complete flag** (for $V = \mathbb C^2$, a complete flag is simply a single line $0 \subset L \subset \mathbb C^2$, i.e., a point of the projective line $\mathbb P^1$).
> - **Hodge filtration and periods:** On a smooth complex algebraic variety such as an elliptic curve $E$, algebraic differential forms define the **de Rham cohomology** $H^1_{\mathrm{dR}}(E)$ equipped with the **Hodge filtration** $0 \subset H^{1,0}(E) \subset H^1_{\mathrm{dR}}(E)$ (holomorphic $1$-forms inside all closed $1$-forms). Integrating de Rham basis forms $\omega_i$ over topological **Betti homology** loops $\gamma_j$ yields the **period matrix** $P_{ij} = \int_{\gamma_j} \omega_i$, which measures how the algebraic Hodge filtration sits relative to the rational Betti lattice.
> - **Two flags vs. three flags (Bruhat decomposition):** Any *two* complete flags on $V$ admit a common adapted basis (by the Bruhat decomposition $\mathrm{GL}_n = \bigsqcup_w B w B$, every pair of flags can be brought into relative permutation position), so their pairwise spectral distance $d(F, G)$ is well-defined. By contrast, **three distinct lines through the origin in $\mathbb C^2$ cannot simultaneously be coordinate axes of a single basis**—so the space of all flags is curved rather than flat Euclidean, directly echoing why three non-commuting observables / density matrices cannot be simultaneously diagonalized.

### Formal synthesis across Papers 01–03 from the Tensor-Network viewpoint

Stepping back across the entire three-paper foundation ([01](01-strassen-to-euclidean-spectrum.md)–[02](02-dual-error-and-cross-place-transfer.md)–[03](03-adelic-comparison-and-filtrations.md)), the formal relationship between ATG and tensor networks crystallizes into three precise mathematical themes:

1. **Exact multipartite resource geometry (Paper 01):** Extends Strassen's asymptotic spectrum and Christandl–Vrana–Zuiddam's quantum functionals from star-tree metrics over $\mathbb C$ to compatible Euclidean mean-width geometry over arbitrary fields $k$, revealing why bipartite Rényi-0 cuts cannot simply be averaged ($\oplus$-superadditivity) and why direct sums obey a temperature-$W(S)$ free-energy law ($\operatorname{soft}_{W(S)}$).
2. **Asymptotic quantization / perturbation rigidity (Paper 02):** Provides the exact converse to single-copy Eckart–Young / TT-rounding upper bounds—showing that in the $T^{\otimes n}$ limit, simultaneous Frobenius noise $L$ and $2^q$-modular perturbations $G$ on a $b$-bit dyadic grid cannot discount the multipartite spectral price when $\alpha_n + \beta_n \to 0$.
3. **Adelic entanglement-spectrum duality (Paper 03 & 14):** Unifies the **Archimedean Rényi-$\alpha$ entanglement spectrum** ($\alpha = \lambda/(2d+\lambda) \in (0,1)$, interpolating between bond-dimension Rényi-0 and von Neumann entropy $S_1$) with the **non-Archimedean Smith normal form spectrum** under one global height budget (12)—provably exact and unique for bipartite states (Proposition 3.1), and pushed via probabilistic local functionals into the uncharted non-diagonalizable terrain of order $\ge 3$ tensors.
