---
title: "2D square cluster-state Euclidean price bounds and planar preparation cost"
tags:
  - topic/atg
  - concept/cluster-states
  - concept/asymptotic-spectrum
  - concept/tensor-networks
status: draft
series: "ATG reading notes (informal)"
source: "Dual-agent adversarial research extending Note 01, Note 05 §5 (|S|=4 wall), and Note 08 Ex. 2; verified by scripts/cluster_price_and_bounds.py"
---

*Informal formal-theory & exact-algebra research note (outside the CI-tracked `docs/` curriculum). Extends [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), the $|S|=4$ geometric wall of [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md) (§5), and the 2D cluster-state benchmark of [08-physics-and-tn-worked-examples.md](08-physics-and-tn-worked-examples.md) (Ex. 2): narrows the Euclidean price window $H(\lvert C_\square\rangle) \in [6, 11]$ bits on the $3\times 4$ rectangle to $[8, 10]$ bits conditionally (and $[20/3, 12]$ bits unconditionally), pins the asymptotic shared-label preparation cost at $\widetilde R_{\mathrm{geom}}(\lvert C_\square\rangle) = 10$ bits unconditionally while refuting Crofton lower bounds on spectral prices $H$, proves exact $Q(\lvert C_\square\rangle^{\otimes 2}) = 2$, and isolates the exact open algebraic frontier $E_{AC}(2)\otimes E_{BD}(2) \lesssim \lvert C_\square\rangle$. All algebraic identities, rational restrictions, and counterexamples are reproduced by [scripts/cluster_price_and_bounds.py](scripts/cluster_price_and_bounds.py).*

> [!warning] Epistemic & logarithm convention
> - All logarithms throughout this note are **base-$2$ ($\log_2$, bits)**, matching ATG Paper 01 ([01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md)) and [08-physics-and-tn-worked-examples.md](08-physics-and-tn-worked-examples.md), Ex. 2.
> - Every algebraic restriction, Sylvester rank bound, Crofton integral counterexample, Luque–Thibon invariant, and subrank proof below is **unconditional**. Bounds invoking ATG Paper 01's subset compatibility / interior-point freeness (Claimed Theorem 5.3) or simultaneous-geodesic convexity (Claimed Corollary 3.4) are labeled **conditional** explicitly.

# 2D Square Cluster-State Price Bounds and Planar Preparation Cost

In [08-physics-and-tn-worked-examples.md](08-physics-and-tn-worked-examples.md), Ex. 2, we placed the 4-qubit square cluster state $|C_\square\rangle$ on the $3\times 4$ rectangle $A=(0,0)$, $B=(4,0)$, $C=(4,3)$, $D=(0,3)$ ($d_{AB}=d_{CD}=4$, $d_{AD}=d_{BC}=3$, $d_{AC}=d_{BD}=5$, $W(S)=7$) and sandwiched its Euclidean price inside $H(|C_\square\rangle) \in [6, 11]$ bits using the Hadamard-rotated normal form

$$
(H^{\otimes 4})\bigl(4|C_\square\rangle\bigr) = 2\,T_\square, \qquad
T_\square := \sum_{u,v \in \{0,1\}} (-1)^{uv}\,|u\rangle_A |v\rangle_B |u\rangle_C |v\rangle_D.
\tag{1}
$$

Three structural results below narrow this window from $[6, 11]$ to **$[8, 10]$ bits** (conditional on Paper 01's subset compatibility / interior-point freeness and simultaneous-geodesic convexity) and **$[20/3, 12]$ bits** unconditionally (pure restriction and $\oplus$-additivity alone), pin the asymptotic shared-label preparation cost at **exactly $10$ bits**, and isolate the exact remaining algebraic question.

---

## 1. Exact geometric preparation cost $\widetilde R_{\mathrm{geom}}(|C_\square\rangle) = 10$ bits—and why Crofton bounds $\widetilde R_{\mathrm{geom}}$, not $H$

Define the **asymptotic shared-label preparation cost** of a positioned tensor $\psi$ on $S \subset \mathbb R^2$ as

$$
\widetilde R_{\mathrm{geom}}(\psi) := \inf\left\{\frac{1}{n}\sum_i W(S_i)\log_2 r_i \;:\; \psi^{\otimes n} \otimes 1_{S'\setminus S} \;\preceq\; \bigotimes_i D_{S_i}(r_i),\; S \subseteq S' \subset \mathbb R^2 \text{ finite}\right\}.
\tag{2}
$$

Every compatible planar Euclidean pricing system $H$ satisfying Paper 01's subset compatibility and mean-width calibration obeys $H(\psi) \le \widetilde R_{\mathrm{geom}}(\psi)$—with **strict inequality possible** (for example $H_{\mathrm{CVZ}}(W) = 1.37744 < 1.50000 = \widetilde R_{\mathrm{geom}}(W)$ on the unit equilateral triangle).

**Proposition 7.1 (Auxiliary-Point 10-Bit Upper Bound, Exact $\widetilde R_{\mathrm{geom}}$, and Refutation of Spectral Crofton Lower Bounds).** *Let $ABCD$ be any convex quadrilateral in $\mathbb R^2$ with diagonal lengths $d_{AC}, d_{BD}$ (on the $3\times 4$ rectangle, $d_{AC} = d_{BD} = 5$).*

1. **(Upper bound via diagonal intersection point; $\widetilde R_{\mathrm{geom}} \le d_{AC} + d_{BD}$ unconditional, $H \le d_{AC} + d_{BD}$ conditional on Paper 01 Thm. 5.3.)** *Place an auxiliary site at the diagonal intersection $O := [A,C] \cap [B,D]$ (on the $3\times 4$ rectangle, $O = (2, 1.5)$), and form the 5-site shared-label resource $\widetilde U := D_{\{A,C,O\}}(2) \otimes D_{\{B,D,O\}}(2)$ on $S' = \{A,B,C,D,O\}$. Applying the single-site linear functional $L_O(|u,v\rangle_O) := (-1)^{uv}$ at $O$ yields $(I_{ABCD}\otimes L_O)\widetilde U = T_\square \otimes 1_O$. Since $O \in [A,C]$ and $O \in [B,D]$, interior-point freeness gives $W(\{A,C,O\}) = d_{AC}$ and $W(\{B,D,O\}) = d_{BD}$, forcing*
   $$
   \widetilde R_{\mathrm{geom}}(|C_\square\rangle) \;\le\; d_{AC} + d_{BD} \quad (\text{unconditional}), \qquad
   H(|C_\square\rangle) \;\le\; d_{AC} + d_{BD} \quad (= 10\text{ bits on } 3\times 4\text{ rect., via Paper 01 Thm. 5.3}).
   \tag{3}
   $$
   *(Without subset compatibility / interior-point freeness, writing $T_\square = |00\rangle_{AC}\otimes(|00\rangle+|11\rangle)_{BD} + |11\rangle_{AC}\otimes(|00\rangle-|11\rangle)_{BD} \preceq T_0 \oplus T_1$ with $T_0 \cong T_1 \cong E_{BD}(2)$ via $[I_2\;\; I_2]$ on legs $B, D$ invokes only monotonicity and $\oplus$-additivity, giving the **unconditional** upper bound $H(|C_\square\rangle) \le W(S) + d_{BD} = a + b + \sqrt{a^2+b^2} = 12$ bits on the $3\times 4$ rectangle.)*
2. **(Unconditional Crofton lower bound on $\widetilde R_{\mathrm{geom}}$.)** *Let $dL$ be the Euclidean kinematic line measure on $\mathbb R^2$ normalized so that $\mu(\{L : L \text{ separates } P, Q\}) = 2\|P - Q\|_2$. For any finite set $S_i \subset \mathbb R^2$, Crofton's formula gives $\mu(\{L : L \text{ separates } S_i\}) = \operatorname{per}(\operatorname{conv} S_i) = 2W(S_i)$. Because every single-site linear map (including contractions at auxiliary sites) leaves the bipartite flattening rank $\operatorname{rank}_L(\psi)$ across any line $L$ non-increasing, any preparation $\psi^{\otimes n}\otimes 1 \preceq \bigotimes_i D_{S_i}(r_i)$ obeys $n\log_2 \operatorname{rank}_L(\psi) \le \sum_i \mathbf 1[L \text{ separates } S_i]\log_2 r_i$. Integrating against $\frac{1}{2}dL$ yields*
   $$
   \widetilde R_{\mathrm{geom}}(\psi) \;\ge\; \mathcal C(\psi) := \frac{1}{2}\int \log_2 \operatorname{rank}_L(\psi)\,dL.
   \tag{4}
   $$
   *Because $ABCD$ is **convex** (for a non-convex quadrilateral with $D \in \operatorname{conv}\{A,B,C\}$, $\mathcal C$ exceeds $d_{AC}+d_{BD}$), solving the kinematic-measure equations for the four single-vertex cuts ($s_A, s_B, s_C, s_D$, each $\log_2 \operatorname{rank} = 1$) and two planar $2\mid 2$ cuts ($p = \mu(AB\vert CD)$, $q = \mu(AD\vert BC)$, each $\log_2 \operatorname{rank} = 2$) gives $\mathcal C(|C_\square\rangle) = \Sigma_d - P = d_{AC} + d_{BD}$ (on the $3\times 4$ rectangle: $s = 2, p = 2, q = 4$, giving $\frac{1}{2}(4\cdot 2\cdot 1 + (2+4)\cdot 2) = 10$ bits). Combining (3) and (4) pins down*
   $$
   \widetilde R_{\mathrm{geom}}(|C_\square\rangle) = d_{AC} + d_{BD} \qquad (= 10\text{ bits on the } 3\times 4\text{ rectangle}).
   \tag{5}
   $$
3. **(Unconditional refutation of $H(\psi) \ge \mathcal C(\psi)$ for spectral prices $H$.)** *The Crofton integral (4) does **not** lower-bound spectral prices $H(\psi)$—nor even the planar supremum $\mathcal P_2(\psi) = \sup_H H(\psi)$—because $\mathcal C$ is strictly superadditive under $\oplus$ and blind to sub-rank entanglement compression:*
   - *Direct sum (genuine counterexample beating **every** admissible $H$ and $\mathcal P_2$):* On $U \oplus V = E_{AB}(2) \oplus E_{AD}(2)$ placed on the unit square ($W(S)=2$), $s = 2 - \sqrt 2$, $p = q = 2(\sqrt 2 - 1)$, vertex cut ranks $(4, 3, 2, 3)$ in cyclic order $(A, B, C, D)$, and balanced cut ranks $(3, 3)$ yield $\mathcal C(U \oplus V) = 3 - \frac{3}{\sqrt 2} + \sqrt 2\log_2 3 \approx 3.12016 > 3.00000 = 2\log_2(2^{1/2}+2^{1/2}) = H(U \oplus V) = \mathcal P_2(U \oplus V)$.
   - *Single irreducible tensor (beating the CVZ quantum-functional price):* On $W$ placed on the unit equilateral triangle ($W(Q)=3/2$), $\mathcal C(W) = \frac{1}{2}(3\cdot 1\cdot 1) = 1.50000 > 1.37744 = \frac{3}{2}h_2(1/3) = H_{\mathrm{CVZ}}(W)$.

> [!note] Remark 7.1 — Crofton's kinematic line measure and what $\widetilde R_{\mathrm{geom}}(|C_\square\rangle) = 10$ settles
> - **Crofton's kinematic line measure:** Parametrize every unoriented line in $\mathbb R^2$ by its normal angle $\theta \in [0, \pi)$ and signed distance $p \in \mathbb R$ from the origin ($x\cos\theta + y\sin\theta = p$). Up to a constant factor, $dL := d\theta\,dp$ is the **unique** measure on planar lines invariant under Euclidean translations and rotations. A segment $[P, Q]$ projects onto the normal direction $\theta$ with length $\|P - Q\|_2|\cos(\theta - \theta_{PQ})|$, so the measure of lines separating $P$ and $Q$ is $\int_0^\pi \|P - Q\|_2|\cos\phi|\,d\phi = 2\|P - Q\|_2$. For any finite set $S_i \subset \mathbb R^2$, a generic line separates $S_i$ iff it intersects the boundary $\partial(\operatorname{conv} S_i)$ in exactly two points; summing $2\cdot\text{edge length}$ around the boundary and dividing by $2$ yields Crofton's identity $\mu(\{L : L \text{ separates } S_i\}) = \operatorname{per}(\operatorname{conv} S_i) = 2W(S_i)$. On a convex quadrilateral $ABCD$, every pair-separating line is either one of the four single-vertex cuts or one of the two opposite-side cuts ($AB\vert CD$, $AD\vert BC$), yielding the closed-form linear system whose solution gives $\mathcal C(|C_\square\rangle) = d_{AC} + d_{BD}$.
> - **What Proposition 7.1 settles vs. leaves open:** Auxiliary-point routing through $O = [A,C]\cap[B,D]$ compresses the upper bound from $11$ down to **$10$ bits**, and Crofton flattening monotonicity proves unconditionally that **no** asymptotic restriction from any product of shared-label resources (even with arbitrary auxiliary vertices and $n \to \infty$ copies) can beat $10$ bits. What Crofton *cannot* rule out is a spectral point $H \in \Delta(S)$ sitting strictly below $\widetilde R_{\mathrm{geom}}(|C_\square\rangle) = 10$, exactly as $H_{\mathrm{CVZ}}(W) < \widetilde R_{\mathrm{geom}}(W)$.

---

## 2. Raising the lower bound: exact rational extraction ($20/3$ bits) and geodesic convexity ($8$ bits)

Can we push the **lower bound** on $H(|C_\square\rangle)$ above $6$ bits—either unconditionally via asymptotic restriction from $E_{AC}(K)\otimes E_{BD}(L) \preceq |C_\square\rangle^{\otimes n}$, or via Paper 01's geometric axioms?

**Proposition 7.2 (Exact Diagonal-Pair Extraction $E_{AC}(K)\otimes E_{BD}(L) \preceq |C_\square\rangle^{\otimes n}$ and Fourier/XOR Normal Form).** *Over any field $\mathbb F$ with $\operatorname{char}\mathbb F \neq 2$:*

1. **(Unconditional Sylvester necessity.)** *An exact restriction $E_{AC}(K)\otimes E_{BD}(L) \preceq T_\square^{\otimes n}$ is equivalent to the existence of rank-$\le 1$ matrices $X_u = a_u c_u^T \in \mathbb F^{K\times K}$ and $Y_v = b_v d_v^T \in \mathbb F^{L\times L}$ ($u, v \in \mathbb F_2^n$) satisfying*
   $$
   \Phi\,H_{2^n}\,\Psi^T = \operatorname{vec}(I_K)\operatorname{vec}(I_L)^T,
   \tag{6}
   $$
   *where column $u$ of $\Phi \in \mathbb F^{K^2 \times 2^n}$ is $\operatorname{vec}(X_u)$, column $v$ of $\Psi \in \mathbb F^{L^2 \times 2^n}$ is $\operatorname{vec}(Y_v)$, and $(H_{2^n})_{u,v} = (-1)^{u\cdot v}$ is the invertible $2^n\times 2^n$ Walsh–Hadamard matrix. Choosing a linearly independent subset $S_0$ of the columns $\{\operatorname{vec}(X_u)\}$ spanning $\operatorname{col}(\Phi)$ writes $I_K = \sum_{u \in S_0} c_u X_u$, forcing $K = \operatorname{rank}(I_K) \le \sum_{u\in S_0}\operatorname{rank}(X_u) \le |S_0| = \operatorname{rank}(\Phi)$ (and similarly $\operatorname{rank}(\Psi) \ge L$). Sylvester's rank inequality then forces*
   $$
   1 = \operatorname{rank}(\Phi H_{2^n} \Psi^T) \ge \operatorname{rank}(\Phi) + \operatorname{rank}(\Psi) - 2^n \ge K + L - 2^n \implies K + L \le 2^n + 1
   \tag{7}
   $$
   *(attained for every $n \ge 1$ by $(K, L) = (2^n - 1, 2)$; for single-copy qubit-to-qubit degeneration at $n = 1$, Luque–Thibon's degree-$2$ $\mathrm{SL}_2^{\times 4}$-invariant yields $H_{\mathrm{LT}}(T_\square) = 0 \neq 2 = H_{\mathrm{LT}}(E_{AC}(2)\otimes E_{BD}(2))$, unconditionally forbidding $E_{AC}(2)\otimes E_{BD}(2) \unlhd |C_\square\rangle$).*
2. **(Exact rational $n = 3$ construction beating Lindsey's bound $KL \le 2^n$.)** *Subspace/combinatorial restrictions ($u\cdot v = 0$ on $U \times V$) are capped by Lindsey's lemma at $KL \le 2^n$ (rate $\frac{\log_2(KL)}{n} \le 1$, giving only $H \ge 5$ bits). Using linear combinations with disjoint supports, exact rational matrices $W_3 \in \mathbb Q^{4\times 8}$ (support partition $\{010\}, \{111\}, \{000,011,100\}, \{001,101,110\}$) and $Z_3 \in \mathbb Q^{8\times 4}$ (support partition $\{110\}, \{011\}, \{001,101,111\}, \{000,010,100\}$) satisfy $W_3 H_8 Z_3 = \mathbf 1_4 \mathbf 1_4^T$ identically (verified in `cluster_price_and_bounds.py`):*
   $$
   W_3 = \begin{pmatrix}
   0 & 0 & 1 & 0 & 0 & 0 & 0 & 0 \\
   0 & 0 & 0 & 0 & 0 & 0 & 0 & -1 \\
   -1 & 0 & 0 & -3 & 3 & 0 & 0 & 0 \\
   0 & -\tfrac{1}{3} & 0 & 0 & 0 & 1 & \tfrac{1}{3} & 0
   \end{pmatrix}, \qquad
   Z_3^T = \begin{pmatrix}
   0 & 0 & 0 & 0 & 0 & 0 & -1 & 0 \\
   0 & 0 & 0 & -1 & 0 & 0 & 0 & 0 \\
   0 & 1 & 0 & 0 & 0 & \tfrac{1}{2} & 0 & \tfrac{1}{2} \\
   2 & 0 & 2 & 0 & 1 & 0 & 0 & 0
   \end{pmatrix}.
   \tag{8}
   $$
   *Setting $X_u = (W_3)_{j(u), u} E_{j(u), j(u)}$ and $Y_v = (Z_3)_{v, \ell(v)} E_{\ell(v), \ell(v)}$ gives the exact rational restriction $E_{AC}(4)\otimes E_{BD}(4) \preceq |C_\square\rangle^{\otimes 3}$ (rate $\log_2(16)/3 = 4/3 > 1$), raising the **pure-restriction** lower bound (requiring neither Paper 01 Thm. 5.3 nor Cor. 3.4) above $6$ bits:*
   $$
   H(|C_\square\rangle) \;\ge\; \frac{2}{3}\,H\bigl(E_{AC}(2)\otimes E_{BD}(2)\bigr) = \frac{2}{3}(d_{AC} + d_{BD}) = \frac{20}{3} \approx 6.6667\text{ bits}.
   \tag{9}
   $$
   *(Similarly, at $n = 2$, the exact integer witness $W_2 = [e_1; e_2; -e_3] \in \mathbb Z^{3\times 4}$ and $Z_2 = [[1,0],[1,0],[1,0],[0,-1]] \in \mathbb Z^{4\times 2}$ satisfies $W_2 H_4 Z_2 = \mathbf 1_3\mathbf 1_2^T$, hitting the Sylvester ceiling $K + L = 5 = 2^2 + 1$ with rate $\frac{\log_2 6}{2} = 1.2925$. Tiling the $4\times 4$ index grid into $3\times 2 + 3\times 2 + 1\times 4$ using two copies of $(W_2, Z_2)$ and one trivial $u=00$ row yields an **exact integer** padded restriction $E_{AC}(4)\otimes E_{BD}(4) \preceq \langle 3\rangle_4 \otimes |C_\square\rangle^{\otimes 2}$ with squared map Frobenius norms $(7, 12, 7, 12)$, beating the trivial $r = 4$ padding.)*
3. **(Fourier/XOR normal form and exact $n = 2$ subrank $Q(|C_\square\rangle^{\otimes 2}) = 2$.)** *Applying the local unitary $H_A \otimes I_B \otimes H_C \otimes I_D$ maps $T_\square$ to the all-$+1$ XOR group-algebra tensor $\mathcal M_{\mathbb F_2} := \sum_{a,c \in \{0,1\}} |a\rangle_A |a\oplus c\rangle_B |c\rangle_C |a\oplus c\rangle_D$. Its support is free (non-tight in the $\mathcal M_{\mathbb F_2}$ basis, whereas $T_\square$ with $0 \leftrightarrow 1$ flipped on $C,D$ is tight and oblique with $\sum i_s = 2$). Combinatorial extraction of $\mathrm{GHZ}_4(M)$ from $\mathcal M_{\mathbb F_2}^{\otimes n}$ is identically a tri-colored sum-free set in $\mathbb F_2^n$; at $n = 2$, restricting $a \in \{00, 01\}$, $c \in \{00, 10\}$, $b, d \in \{00, 11\}$ gives $Q(|C_\square\rangle^{\otimes 2}) \ge 2$. Conversely, exact $Q(|C_\square\rangle^{\otimes 2}) \le 2$ holds unconditionally (while border subrank $\underline Q(|C_\square\rangle^{\otimes 2}) \ge 3$ remains open): if $\mathrm{GHZ}_4(3) \preceq T_\square^{\otimes 2}$, then $\Phi H_4 \Psi^T = \sum_{k=1}^3 \operatorname{vec}(E_{kk})\operatorname{vec}(E_{kk})^T$ has rank $3$, forcing $\min(\operatorname{rank}\Phi, \operatorname{rank}\Psi) = 3$ (say $\operatorname{rank}\Phi = 3$). Then $\operatorname{col}(\Phi) = \operatorname{span}\{E_{11}, E_{22}, E_{33}\}$, so each rank-$\le 1$ matrix $X_u$ is diagonal with at most one nonzero entry ($X_u = \sum_{k=1}^3 W_{k,u} E_{kk}$, two rows of $W$ singletons $\{u_1\}, \{u_2\}$ and one row on $\{u_3, u_4\}$). Hence $M := W H_4$ has a $1$-dimensional kernel spanned by $c = \frac{1}{4}(z_{u_3} h_{u_3} + z_{u_4} h_{u_4})$, whose amplitude takes just two values $\alpha_\pm$ on the two halves $S_\pm = \{v : (u_3\oplus u_4)\cdot v = 0, 1\}$, and every off-diagonal entry obeys $(Y_v)_{ij} = O_{ij} c_v$ while $(Y_v)_{kk} = p^{(k)}_v + \delta_k c_v$. Evaluating the $(1,2)$ principal minor $(Y_v)_{11}(Y_v)_{22} = O_{12}O_{21}c_v^2$ across $S_+$ and $S_-$ forces $\alpha_+^2 = -\alpha_-^2 \neq 0$ and $\delta_1 = \delta_2 = 0$; substituting into the $(1,3)$ principal minor then forces $(Y_v)_{33} = 0$ for all $v \in \mathbb F_2^2$, contradicting $\sum_v M_{3,v}(Y_v)_{33} = 1$ (and $r = 4$ is excluded immediately by $\operatorname{rank}(\Phi) \le 4$ forcing invertible diagonal $W$ and hence diagonal $Y_v$ with constant-sign $(1,2)$ entries). Thus $Q(|C_\square\rangle^{\otimes 2}) = 2$ exactly.*

> [!note] Remark 7.2 — Walsh–Hadamard matrices, Lindsey's lemma, Luque–Thibon $\mathrm{SL}_2^{\times 4}$ invariants, and tri-colored sum-free sets
> Four classical algebraic-combinatorics and invariant-theory primitives govern Proposition 7.2:
> - **Walsh–Hadamard matrix & Lindsey's lemma:** The $2^n\times 2^n$ matrix $(H_{2^n})_{u,v} = (-1)^{u\cdot v}$ ($u, v \in \mathbb F_2^n$) is the character table of $(\mathbb F_2^n, +)$, satisfying $H_{2^n}^2 = 2^n I$ and spectral norm $\|H_{2^n}\|_{\mathrm{op}} = 2^{n/2}$. For indicator vectors $\mathbf 1_U, \mathbf 1_V$ of subsets $U, V \subseteq \mathbb F_2^n$, Cauchy–Schwarz gives **Lindsey's lemma**: $|\sum_{u\in U, v\in V}(-1)^{u\cdot v}| \le \|H_{2^n}\|_{\mathrm{op}}\|\mathbf 1_U\|_2\|\mathbf 1_V\|_2 = \sqrt{2^n |U||V|}$. Hence any all-$+1$ submatrix ($u\cdot v = 0$ on $U \times V$) obeys $|U||V| \le 2^n$. Allowing signed linear combinations with disjoint supports (Eq. (8)) escapes Lindsey's combinatorial cap up to Sylvester's rank ceiling $K + L \le 2^n + 1$.
> - **Luque–Thibon $\mathrm{SL}_2^{\times 4}$ invariants:** Extending Cayley's 3-qubit hyperdeterminant ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), Remark 5.1) to four qubits, Luque & Thibon (2003) proved that the polynomial invariant ring $\mathbb C[(\mathbb C^2)^{\otimes 4}]^{\mathrm{SL}_2^{\times 4}}$ is freely generated by four invariants of degrees $2, 4, 4, 6$. The unique degree-$2$ invariant $H_{\mathrm{LT}}(T) = \sum \pm T_{ijkl}T_{\bar i\bar j\bar k\bar l}$ vanishes on $T_\square$ yet equals $2$ on $E_{AC}(2)\otimes E_{BD}(2)$; because homogeneous $\mathrm{SL}_2^{\times 4}$-invariants behave continuously under Zariski closure (degeneration), $H_{\mathrm{LT}}(T_\square) = 0 \neq 2$ rules out single-copy degeneration $E_{AC}(2)\otimes E_{BD}(2) \unlhd |C_\square\rangle$.
> - **Tri-colored sum-free sets and subrank:** A list of triples $\{(a_i, b_i, c_i)\}_{i=1}^M \subset (\mathbb F_2^n)^3$ is a **tri-colored sum-free set** if $a_i \oplus b_j \oplus c_k = 0 \iff i = j = k$ (the $\mathbb F_2^n$ sibling of Behrend's 3-AP-free sets, [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), Remark 1.7). In the XOR basis $\mathcal M_{\mathbb F_2}$, combinatorial diagonalization into $\mathrm{GHZ}_4(M)$ is identically a tri-colored sum-free set, whose size is bounded exponentially below $3^n$ by the Ellenberg–Gijswijt / Croot–Lev–Pach polynomial method ($O(2.756^n)$).

**Proposition 7.3 (Geodesic Midpoint 8-Bit Lower Bound and Negative Separation Audit).** *On the $3\times 4$ rectangle:*

1. **(Conditional on Paper 01 Corollary 3.4: simultaneous-geodesic convexity.)** *Let $\mathbf x = (A, B, C, D)$ and $\mathbf y = (D, C, B, A)$. Because swapping $(A\leftrightarrow D, B\leftrightarrow C)$ is an exact automorphism of $|C_\square\rangle$, the positioned tensors $(|C_\square\rangle; \mathbf x)$ and $(|C_\square\rangle; \mathbf y)$ are identically equal at the exact same four points—so $H(|C_\square\rangle; \mathbf y) = H(|C_\square\rangle; \mathbf x)$ without invoking reflection invariance of $H$. Their simultaneous-geodesic midpoint $\gamma(1/2) = \frac{1}{2}(\mathbf x + \mathbf y)$ merges $\{A, D\}$ at $(0, 1.5)$ and $\{B, C\}$ at $(4, 1.5)$ (distance $4$), where $\operatorname{rank}(M_{AD\vert BC}) = 4$, yielding*
   $$
   H(|C_\square\rangle) \;\ge\; H\bigl(|C_\square\rangle;\; \gamma(1/2)\bigr) = 4\log_2 4 = \mathbf{8\text{ bits}}
   \tag{10}
   $$
   *so **$H(|C_\square\rangle) \in [8, 10]$ bits** conditional on Paper 01 Thm. 5.3 and Cor. 3.4, and **$H(|C_\square\rangle) \in [20/3, 12]$ bits** unconditionally. On an $a\times b$ rectangle, this gives $\max(2a, 2b) \le H(|C_\square\rangle) \le 2\sqrt{a^2+b^2}$ conditionally (and $\frac{4}{3}\sqrt{a^2+b^2} \le H(|C_\square\rangle) \le a + b + \sqrt{a^2+b^2}$ unconditionally). Note that every 1D orthogonal projection of the $3\times 4$ rectangle gives at most $\max(8\lvert\cos\theta\rvert, 6\lvert\sin\theta\rvert) \le 8$ bits even on $E_{AC}(2)\otimes E_{BD}(2)$ (and turning oblique projections at $\theta \notin \{0, \pi/2\}$ into lower bounds would additionally require rotation/reflection invariance of $H$, which is not an axiom).*
2. **(Negative separation audit — isolating the open frontier.)** *Every currently computable spectral functional $\phi \in \Delta(4)$ satisfies $\phi(E_{AC}(2)\otimes E_{BD}(2)) \le \phi(|C_\square\rangle)$:*
   - *All 7 bipartite flattening ranks:* $(2,2,2,2; 4,4,1) \le (2,2,2,2; 4,4,2)$.
   - *All CVZ singleton quantum functionals $F^\theta$ and Strassen support functionals $\zeta^\theta$:* both states have maximally mixed single-qubit marginals, so $F^\theta = \zeta^\theta = 2$ for every $\theta$.
   - *All 6 pair-merging 3-party spectral points:* merging any adjacent pair ($AB, BC, CD, DA$) makes the $(-1)^{uv}$ phase local, rendering the two 3-tensors isomorphic; merging opposite corners ($AC$ or $BD$) reduces $E_{AC}\otimes E_{BD}$ to a single Bell wire $E_{BD}(2) \preceq \mathrm{GHZ}_3 = (|C_\square\rangle)_{AC,B,D}$.

   *Consequently, closing $[8, 10]$ reduces cleanly to one sharp open algebraic question: whether $E_{AC}(2)\otimes E_{BD}(2) \lesssim |C_\square\rangle$ over $\mathbb C$ (which would pin $H(|C_\square\rangle) = 10$ bits for every admissible $H$), or whether a genuinely 4-party non-quantum-functional spectral point $\phi \in \Delta(4)$ separates them.*

| Bound / Quantity on $\lvert C_\square\rangle$ ($3\times 4$ rect.) | Value (bits) | Mechanism | Epistemic status |
| :--- | :---: | :--- | :--- |
| Baseline Note 08 Ex. 2 window | $[6,\; 11]$ | $\langle +\rvert_A$ measurement / $D_{\{A,C,D\}}(2)\otimes E_{BD}(2)$ | Unconditional / Paper 01 Thm. 5.3 |
| Pure-restriction lower bound (Prop. 7.2) | $\ge 20/3 \approx 6.667$ | Exact rational $W_3 H_8 Z_3 = \mathbf 1_4 \mathbf 1_4^T \implies E_{AC}(4)\otimes E_{BD}(4) \preceq \lvert C_\square\rangle^{\otimes 3}$ | **Unconditional** |
| Direct-sum upper bound (Prop. 7.1) | $\le 12.000$ | $T_\square \preceq T_0 \oplus T_1$ ($T_u \cong E_{BD}(2)$) via $\oplus$-additivity: $W(S) + d_{BD} = 12$ | **Unconditional** |
| Geodesic-midpoint lower bound (Prop. 7.3) | **$\ge 8.000$** | Midpoint of $(A,B,C,D)$ and automorphism $(D,C,B,A)$ $\to$ $AD\vert BC$ cut | Conditional on Paper 01 Cor. 3.4 |
| Auxiliary-point upper bound (Prop. 7.1) | **$\le 10.000$** | $O = [A,C]\cap[B,D]$: $D_{\{A,C,O\}}(2)\otimes D_{\{B,D,O\}}(2) \to T_\square\otimes 1_O$ | Conditional on Paper 01 Thm. 5.3 |
| Exact geometric preparation cost $\widetilde R_{\mathrm{geom}}$ | **$10.000$ (exact)** | Auxiliary-point UB ($10$) matched by Crofton flattening LB ($10$) | **Unconditional** |
