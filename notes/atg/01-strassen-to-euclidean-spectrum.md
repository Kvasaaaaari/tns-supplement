---
title: "From Strassen's asymptotic spectrum to Euclidean tensor geometry"
tags:
  - concept/asymptotic-spectrum
  - concept/quantum-functionals
  - concept/tensor-networks
  - topic/atg
status: draft
series: "ATG reading notes (informal)"
source: "Strassen 1986, 1988, 1991; Christandl–Vrana–Zuiddam 2016/2019 (arXiv:1609.07476), 2018/2023 (arXiv:1709.07851); OpenAI Math ATG preprints 01–03 (Nov–Dec 2026)"
---

*Informal formal-theory note (outside the CI-tracked `docs/` curriculum). This note maps the algebraic lineage from Strassen's asymptotic spectrum of tensors through Christandl–Vrana–Zuiddam quantum functionals to Paper 01 of the Arithmetic Tensor Geometry (ATG) series, highlighting exact structural homologies and fundamental divergences with tensor networks, and setting up the interface to Papers 02–03.*

> [!warning] Epistemic status and scope
> The 21 Arithmetic Tensor Geometry preprints released in `openai/math` (Nov–Dec 2026) are AI-generated manuscripts claiming resolutions of numerous major open conjectures in number theory and arithmetic geometry. Although partial Lean formalizations exist for a subset of topics, kernel compilation verifies only internal logical validity of the formalized statement rather than semantic equivalence to the informal manuscripts or classical conjectures, and full specialist human peer review remains ongoing. Throughout these notes, established literature (Strassen; Christandl–Vrana–Zuiddam) is separated from ATG's claimed theorems and proof skeletons. The focus here is **formal multipartite tensor complexity and asymptotic resource theory**, not finite-$\chi$ numerical tensor-network sweep algorithms.

# From Strassen's asymptotic spectrum to Euclidean tensor geometry

## 1. The preordered semiring of tensors and Strassen's duality

Fix a finite set of sites (tensor legs) $S$ and an arbitrary coefficient field $\mathbb F$. Let $\mathcal T_{\mathbb F}(S)$ denote the set of isomorphism classes of finite-dimensional tensors $T \in \bigotimes_{s \in S} V_s$ modulo padding any local factor $V_s$ with zero coordinates. Equipped with direct sum $\oplus$ (block-diagonal superposition across separate local coordinates at every site) and Kronecker/tensor product $\otimes$ (merging local spaces at each site, $V_s \otimes W_s$), $(\mathcal T_{\mathbb F}(S), \oplus, \otimes)$ forms a commutative **semiring**:

- The additive identity is the zero tensor $0$; the multiplicative identity is the rank-1 product state $1 = \bigotimes_{s \in S} e_0^{(s)}$ with $\dim V_s = 1$ for all $s \in S$.
- Every natural number $r \in \mathbb N$ embeds canonically as the $r$-fold direct sum of $1$, which is the **$r$-level multi-site COPY / $\delta$-tensor (GHZ state)**:
  $$
  \langle r \rangle_S = D_S(r) := 1^{\oplus r} = \sum_{i=0}^{r-1} \bigotimes_{s \in S} e_i^{(s)}.
  \tag{1}
  $$

> [!note] Remark 1.1 — Semiring axioms and why $(\mathcal T_{\mathbb F}(S), \oplus, \otimes)$ is a semiring (not a ring)
> A **commutative semiring** $(R, +, \cdot, 0, 1)$ satisfies the same axioms as a commutative ring *except* the existence of additive inverses: $(R, +, 0)$ and $(R, \cdot, 1)$ are commutative monoids, multiplication distributes over addition ($a\cdot(b+c) = a\cdot b + a\cdot c$), and $0\cdot a = 0$ (prototype: $(\mathbb N, +, \times)$). On $\mathcal T_{\mathbb F}(S)$:
> - **No subtraction under $\oplus$:** Direct sum $X \oplus Y$ places $X$ and $Y$ in *disjoint* coordinate blocks at every site ($\dim(V_s \oplus W_s) = \dim V_s + \dim W_s$). Unlike entrywise tensor addition $X + Y$ inside a fixed space, one cannot cancel a nonzero tensor block back to $0$ by adding an "inverse" tensor; dimensions and ranks strictly accumulate.
> - **Distributivity and natural-number arithmetic:** Site-wise isomorphism $V_s \otimes (W_s \oplus U_s) \cong (V_s \otimes W_s) \oplus (V_s \otimes U_s)$ yields $T \otimes (X \oplus Y) = (T \otimes X) \oplus (T \otimes Y)$, and $r \mapsto \langle r \rangle_S$ is a semiring homomorphism: $\langle r \rangle_S \oplus \langle s \rangle_S = \langle r+s \rangle_S$ and $\langle r \rangle_S \otimes \langle s \rangle_S = \langle rs \rangle_S$.
> - **Preordered semiring:** Adding a reflexive, transitive relation $\preceq$ compatible with both operations ($X \preceq Y \implies X \oplus Z \preceq Y \oplus Z$ and $X \otimes Z \preceq Y \otimes Z$) is the entire algebraic structure required by Strassen's duality (Theorem 1.1).

> [!note] Remark 1.2 — Physical and tensor-network meaning of the COPY / $\delta$-tensor (GHZ state)
> The unit tensor $\langle r \rangle_S$ in Eq. (1) has three equivalent physical readings:
> 1. **Quantum many-body (GHZ / "Schrödinger's cat" state):** For $r=2$ and $|S|=3$, $\langle 2 \rangle_{\{1,2,3\}} = |000\rangle + |111\rangle$ (unnormalized). Measuring any single qubit in the $Z$-basis locks all remaining qubits to the same outcome, while global $X$-basis parity ($X_1 X_2 X_3 = +1$) distinguishes this coherent superposition from a classical coin flip. Yet tracing out *one* qubit leaves the separable mixed state $\frac{1}{2}(|00\rangle\langle 00| + |11\rangle\langle 11|)$ with zero residual pairwise entanglement—sharply different from the $W$-state $|100\rangle + |010\rangle + |001\rangle$, which retains pairwise entanglement after losing a qubit.
> 2. **Tensor-network diagrammatics (COPY spider / Ising vertex):** Entrywise, $(\delta)_{i_1\dots i_k} = 1$ if $i_1 = \dots = i_k$ and $0$ otherwise. Feeding a basis vector $e_i$ into one leg broadcasts $e_i \otimes \dots \otimes e_i$ across all other legs. In the tensor-network representation of the classical Ising partition function, every lattice vertex of degree $z$ is literally a $z$-leg COPY tensor forcing all incident bond spins to agree, while Boltzmann weights live on the edges.
> 3. **Resource currency:** Any rank-$r$ tensor $T = \sum_{i=1}^r a_i^{(1)} \otimes \dots \otimes a_i^{(k)}$ is manufactured from $\langle r \rangle_S$ by applying the local map $A_s : e_i \mapsto a_i^{(s)}$ at each site $s$, which is why $R(T) = \min\{r : T \preceq \langle r \rangle_S\}$ measures the minimal shared-label currency needed to build $T$.

On $\mathcal T_{\mathbb F}(S)$, Strassen introduces the **restriction preorder** $\preceq$:

$$
X \preceq Y \iff \exists \{A_s : V_s \to W_s\}_{s \in S} \text{ linear maps such that } X = \left(\bigotimes_{s \in S} A_s\right) Y.
\tag{2}
$$

In quantum information theory (over $\mathbb F = \mathbb C$), restriction is precisely **SLOCC** (Stochastic Local Operations and Classical Communication) convertibility of pure multipartite states.

> [!note] Remark 1.3 — Operational meaning of the SLOCC preorder and why it equals $\bigotimes_s A_s$
> Suppose separated laboratories hold one leg each of a pure state $|\psi\rangle$. They cannot exchange qubits or apply joint multi-lab gates, but may perform local quantum operations (unitaries, ancillas, generalized Kraus measurements $\{K_m\}$ with $\sum_m K_m^\dagger K_m = I$) and communicate classical measurement outcomes by phone (**LOCC**).
> - **Deterministic LOCC vs. Stochastic LOCC (SLOCC):** Deterministic LOCC demands reaching $|\phi\rangle$ with probability $1$ on *every* measurement branch (governed in the bipartite case by Nielsen's majorization theorem). **SLOCC** relaxes this to converting $|\psi\rangle \to |\phi\rangle$ with *some* nonzero probability $p > 0$ (keep the state on the lucky outcome branch, discard otherwise).
> - **Why SLOCC $\iff$ arbitrary local linear maps:** Multiplying all local Kraus operators applied at lab $s$ along a single successful outcome branch yields one linear map $A_s$, so $|\phi\rangle \propto (\bigotimes_s A_s)|\psi\rangle$. Conversely, given *any* nonzero local linear maps $\{A_s\}$ with $|\phi\rangle = (\bigotimes_s A_s)|\psi\rangle$, rescaling $\widetilde A_s := A_s / \|A_s\|_{\mathrm{op}}$ makes $\widetilde A_s^\dagger \widetilde A_s \le I$, so $\{\widetilde A_s, \sqrt{I - \widetilde A_s^\dagger \widetilde A_s}\}$ is a valid two-outcome local quantum measurement at lab $s$; all labs succeeding simultaneously happens with probability $p = \|\phi\|^2 / \prod_s \|A_s\|_{\mathrm{op}}^2 > 0$.
> - **Arrow direction and entanglement classes:** Watch the direction of $\preceq$: "$|\psi\rangle$ can be converted into $|\phi\rangle$ by SLOCC" means $|\phi\rangle \preceq |\psi\rangle$ ($|\psi\rangle$ is the *richer* resource). Because $A_s$ need not be unitary, bipartite SLOCC depends *only* on Schmidt rank (all rank-$r$ bipartite states are SLOCC-equivalent). On three qubits (Dür–Vidal–Cirac 2000), $|\mathrm{GHZ}\rangle$ ($R=2$) and $|W\rangle$ ($R=3$) are **incomparable** under exact single-copy SLOCC ($|\mathrm{GHZ}\rangle \not\preceq |W\rangle$ and $|W\rangle \not\preceq |\mathrm{GHZ}\rangle$). Yet taking $A_\varepsilon |0\rangle = \varepsilon^{-1/3}(|0\rangle + \varepsilon|1\rangle)$ and $A_\varepsilon |1\rangle = -\varepsilon^{-1/3}|0\rangle$ gives $(A_\varepsilon^{\otimes 3})|\mathrm{GHZ}\rangle = \varepsilon^{-1}((|0\rangle+\varepsilon|1\rangle)^{\otimes 3} - |000\rangle) \to |W\rangle$ as $\varepsilon \to 0$ (with normalized SLOCC success probability scaling as $\sim \frac{3}{16}\varepsilon^2 \to 0$, so $|W\rangle$ is reached only in the limit), illustrating $|W\rangle \unlhd |\mathrm{GHZ}\rangle$ (border rank $\underline R(W) = 2$) and hence $|W\rangle \lesssim |\mathrm{GHZ}\rangle$ asymptotically.

Three core objects of algebraic complexity and tensor-network theory live directly inside $(\mathcal T_{\mathbb F}(S), \oplus, \otimes, \preceq)$:

1. **Tensor rank and subrank.** Tensor rank is the smallest natural number dominating $T$, while subrank is the largest natural number dominated by $T$:
   $$
   R(T) := \min\{r \in \mathbb N : T \preceq \langle r \rangle_S\}, \qquad Q(T) := \max\{r \in \mathbb N : \langle r \rangle_S \preceq T\}.
   \tag{3}
   $$
   Operationally, $R(T)$ is the minimal GHZ resource needed to prepare $T$ under SLOCC, and $Q(T)$ is the maximal GHZ state distillable from $T$ under SLOCC.
2. **Graph tensors and matrix multiplication.** Given a finite graph $G = (S, E)$ with edge bond dimensions $\{n_e\}_{e \in E}$, placing an unnormalized maximally entangled pair (binary/multi-level wire) $E_{uv}(n_e) = \sum_{i=0}^{n_e-1} e_i^{(u)} \otimes e_i^{(v)}$ on every edge $e = \{u,v\}$ and merging incident legs at each vertex produces a **graph tensor** $\mathsf{GT}(G)$. For $G = K_3$ (a triangle with bond dimensions $n, m, p$), the resulting cyclic three-site tensor network is identically the **matrix multiplication tensor**:
   $$
   \langle n, m, p \rangle = E_{AB}(n) \otimes E_{BC}(m) \otimes E_{CA}(p).
   \tag{4}
   $$
   The matrix multiplication exponent is $\omega = \log_2 \widetilde R(\langle 2,2,2\rangle)$.
3. **Asymptotic restriction and collapse of border rank.** For finite copies, Zariski/analytic orbit closure yields **degeneration** ($X \unlhd Y$) and **border rank** $\underline R(T)$, which can be strictly smaller than $R(T)$ (for instance, the three-qubit $W$-state satisfies $\underline R(W) = 2 < 3 = R(W)$). Passing to high tensor powers defines **asymptotic restriction**:
   $$
   X \lesssim Y \iff \exists (r_n)_{n\ge 1} \text{ with } r_n^{1/n} \to 1 \text{ such that } X^{\otimes n} \preceq \langle r_n \rangle_S \otimes Y^{\otimes n} \quad (\forall n \ge 1).
   \tag{5}
   $$
   Whenever $Y$ is power-universal ($\langle 2 \rangle_S \preceq Y^{\otimes c}$ for some $c$), Eq. (5) simplifies to $X^{\otimes n} \preceq Y^{\otimes (n + o(n))}$. Degeneration implies asymptotic restriction ($X \unlhd Y \implies X \lesssim Y$), so rank and border rank share the same **asymptotic rank**:
   $$
   \widetilde R(T) := \lim_{n \to \infty} R(T^{\otimes n})^{1/n} = \lim_{n \to \infty} \underline R(T^{\otimes n})^{1/n}, \qquad \widetilde Q(T) := \lim_{n \to \infty} Q(T^{\otimes n})^{1/n}.
   \tag{6}
   $$

**Theorem 1.1 (Strassen's Asymptotic Spectrum Duality, 1988).** Define the **asymptotic spectrum** $\Delta(S)$ as the set of all monotone semiring homomorphisms (spectral points) $\phi : \mathcal T_{\mathbb F}(S) \to \mathbb R_{\ge 0}$ satisfying
$$
\phi(0) = 0, \qquad \phi(1) = 1, \qquad \phi(X \oplus Y) = \phi(X) + \phi(Y), \qquad \phi(X \otimes Y) = \phi(X)\phi(Y),
\tag{7}
$$
and $X \preceq Y \implies \phi(X) \le \phi(Y)$. Under the topology of pointwise convergence, $\Delta(S)$ is a nonempty compact Hausdorff space, and for all $X, Y \in \mathcal T_{\mathbb F}(S)$:
$$
X \lesssim Y \iff \forall \phi \in \Delta(S),\; \phi(X) \le \phi(Y).
\tag{8}
$$
Consequently,
$$
\widetilde R(T) = \max_{\phi \in \Delta(S)} \phi(T), \qquad \widetilde Q(T) = \min_{\phi \in \Delta(S)} \phi(T).
\tag{9}
$$

Strassen's duality is a Positivstellensatz for preordered semirings: its proof is non-constructive (via separation / Hahn–Banach / Zorn's lemma). It proves that $\Delta(S)$ completely governs asymptotic SLOCC convertibility and multilinear complexity, without supplying explicit elements of $\Delta(S)$.

> [!note] Remark 1.4 — Zariski closure, border rank, and the Positivstellensatz / duality picture
> Two classical algebraic concepts sit behind Eqs. (5)–(9):
> - **Why border rank can be strictly smaller than rank (non-closedness of low-rank tensors):** For matrices, the set $\{M : \operatorname{rank}(M) \le r\}$ is closed—every limit of rank-$\le r$ matrices has rank $\le r$, because all $(r+1)\times(r+1)$ minors vanish continuously. For order-$\ge 3$ tensors, $\{T : R(T) \le r\}$ is **not closed** (neither in the Euclidean topology over $\mathbb C$ nor in the algebraic **Zariski topology**, whose closed sets are zero loci of polynomials). Taking the closure adds boundary points such as the $W$-state ($R(W)=3$, $\underline R(W)=2$, Remark 1.3). Algebraically, **degeneration** $X \unlhd Y$ means there exist polynomial families $A_s(\varepsilon)$ with $(\bigotimes_s A_s(\varepsilon)) Y = \varepsilon^e X + O(\varepsilon^{e+1})$.
> - **What "Positivstellensatz" and "compact Hausdorff" mean in Theorem 1.1:** Think of Farkas' lemma in linear programming ($Ax \le b$ is infeasible iff a dual witness $y \ge 0$ certifies the obstruction). Strassen's duality is a multiplicative-additive analogue: $X \not\lesssim Y$ iff some dual witness $\phi \in \Delta(S)$ satisfies $\phi(X) > \phi(Y)$. Because every $\phi \in \Delta(S)$ is trapped inside the bounded interval $0 \le \phi(T) \le R(T)$ for each $T$, $\Delta(S)$ embeds as a closed subset of the product $\prod_T [0, R(T)]$, which is compact Hausdorff by Tychonoff's theorem—guaranteeing that $\max_{\phi \in \Delta(S)}$ and $\min_{\phi \in \Delta(S)}$ in Eq. (9) are actually attained.

---

## 2. Why bipartite cuts fail to average, and what CVZ quantum functionals solve

### 2.1 Bipartite flattenings and the Square Counterexample

For any bipartition $S = A \sqcup B$, reshaping $T$ into a matrix $M_{A|B}(T)$ and taking its rank $\phi_{A|B}(T) := \operatorname{rank}(M_{A|B}(T))$ defines a valid spectral point in $\Delta(S)$: matrix rank is additive under $\oplus$, multiplicative under $\otimes$, and non-increasing under local linear maps. In tensor-network language, $\log_2 \phi_{A|B}(T) = S_0(A|B)$ is the bipartite Rényi-0 entanglement entropy (log Schmidt rank across the cut $A|B$).

A natural temptation for multipartite tensors ($|S| \ge 3$) is to combine multiple bipartite cuts by taking a weighted geometric mean of flattening ranks (equivalently, a weighted arithmetic mean of Rényi-0 entropies). This fails $\oplus$-additivity.

**Counterexample (Square Counterexample, ATG Paper 01, pp. 2–3).** Place four sites on the vertices of a square. Let $U$ be a binary wire (rank-2 EPR bond) along the top edge and $V$ a binary wire along the left edge. Let $R_1$ be the flattening rank across the vertical midline and $R_2$ across the horizontal midline, and set $F := \sqrt{R_1 R_2}$:

| Tensor | Vertical rank $R_1$ | Horizontal rank $R_2$ | $F = \sqrt{R_1 R_2}$ |
| :--- | :---: | :---: | :---: |
| $U$ (top wire) | $2$ | $1$ | $\sqrt{2}$ |
| $V$ (left wire) | $1$ | $2$ | $\sqrt{2}$ |
| $U \oplus V$ | $3$ | $3$ | $3$ |

Although $F$ is monotone under restriction and multiplicative under $\otimes$,
$$
F(U \oplus V) = 3 \neq 2\sqrt{2} = F(U) + F(V).
\tag{10}
$$
Formally, by Cauchy–Schwarz / Hölder's inequality, any weighted geometric mean of additive functionals is **superadditive**:
$$
\sqrt{(a_1 + b_1)(a_2 + b_2)} \ge \sqrt{a_1 a_2} + \sqrt{b_1 b_2},
\tag{11}
$$
with equality (for two factors) if and only if $a_1 b_2 = a_2 b_1$ (for $\ge 3$ factors, non-proportional degenerate tuples such as $a=(1,0,0), b=(0,1,0)$ can also achieve equality). Thus naive linear combinations of bipartite cut entropies cannot yield multipartite spectral points once tensors are allowed to take block-diagonal direct sums across distinct entanglement topologies.

### 2.2 Christandl–Vrana–Zuiddam (CVZ) quantum functionals over $\mathbb C$

Strassen (1991) constructed explicit *support functionals* that act as spectral points on the restricted class of *oblique* tensors. Christandl, Vrana, and Zuiddam (STOC 2018; JAMS 2023) constructed the first universal family of explicit spectral points on all complex tensors ($\mathbb F = \mathbb C$): the **quantum functionals**.

Given a probability distribution $\theta = (\theta_s)_{s \in S}$ on the single sites ($\theta_s \ge 0$, $\sum_{s \in S} \theta_s = 1$), let $\Delta(T)$ be the **entanglement polytope** (Kirwan moment polytope) formed by the vectors of local marginal spectra $(\operatorname{spec}(\rho_s))_{s \in S}$ of unit-norm states in the SLOCC orbit closure $\overline{(\prod_{s\in S}\mathrm{GL}(V_s))\cdot T}$. The CVZ quantum functional is
$$
F^\theta(T) := \sup_{\vec\lambda \in \Delta(T)} 2^{\sum_{s \in S} \theta_s H(\rho_s)},
\tag{12}
$$
where $H(\rho_s) = -\operatorname{Tr}(\rho_s \log_2 \rho_s)$ is the von Neumann / Shannon entropy of the single-site reduced density matrix $\rho_s$.

Why does optimizing von Neumann entropy over the orbit closure repair $\oplus$-additivity? On a direct sum $T_1 \oplus T_2$ (which is block-diagonal at every site, with $|S| \ge 2$), scaling the two blocks by $\sqrt{p}$ and $\sqrt{1-p}$ inside the SLOCC orbit closure yields block-diagonal marginals $\rho_s = p\,\rho_{1,s} \oplus (1-p)\,\rho_{2,s}$ whose entropy splits as $H(\rho_s) = h_2(p) + p\,H(\rho_{1,s}) + (1-p)\,H(\rho_{2,s})$. Since $\sum_s \theta_s = 1$, optimizing over $p \in [0,1]$ invokes the Gibbs variational / Legendre duality identity:
$$
\max_{p \in [0,1]} \bigl[\, h_2(p) + p\log_2 A + (1-p)\log_2 B \,\bigr] = \log_2(A + B),
\tag{13}
$$
achieved at $p = A/(A+B)$, immediately establishing the **lower bound** $F^\theta(T_1 \oplus T_2) \ge F^\theta(T_1) + F^\theta(T_2)$. (Because $\Delta(T_1 \oplus T_2)$ also contains non-block-diagonal orbits mixing the two summands, the reverse inequality $F^\theta(T_1 \oplus T_2) \le F^\theta(T_1) + F^\theta(T_2)$ is the nontrivial half of the Christandl–Vrana–Zuiddam additivity theorem, proved via Schur–Weyl / asymptotic upper-functional duality.)

> [!note] Remark 1.5 — Entanglement polytopes (Kirwan moment polytopes) and the Gibbs variational principle
> For readers outside quantum information or geometric invariant theory (GIT):
> - **Reduced density matrix $\rho_s$:** Given a normalized multipartite state $|\psi\rangle \in \bigotimes_{s \in S} V_s$, tracing out all sites except $s$ produces the Hermitian positive-semidefinite matrix $\rho_s := \operatorname{Tr}_{S\setminus\{s\}}(|\psi\rangle\langle\psi|)$ with $\operatorname{Tr}(\rho_s) = 1$. Its eigenvalues $\lambda^{(s)} = (\lambda_1^{(s)} \ge \lambda_2^{(s)} \ge \dots)$ are the squared Schmidt values across the bipartition $s \mid (S\setminus\{s\})$, and $H(\rho_s) = -\sum_i \lambda_i^{(s)}\log_2 \lambda_i^{(s)}$ measures how entangled site $s$ is with the rest of the system.
> - **Entanglement polytope $\Delta(T)$:** Apply every invertible SLOCC transformation $\bigotimes_s g_s \in \prod_s \mathrm{GL}(V_s)$ to $T$, normalize to unit norm, take the closure, and collect all resulting tuples of sorted local spectra $(\lambda^{(s)})_{s \in S}$. A theorem of symplectic geometry and GIT (Kirwan's convexity theorem; Walter–Doran–Gross–Christandl 2013) proves that $\Delta(T)$ is always a **convex polytope** cut out by finitely many linear inequalities (for three qubits, the Higuchi–Sudbery–Szulc polygon inequalities: $0 \le \lambda_{\min}^{(s)} \le 1/2$ together with all three permutations $\lambda_{\min}^{(1)} \le \lambda_{\min}^{(2)} + \lambda_{\min}^{(3)}$, $\lambda_{\min}^{(2)} \le \lambda_{\min}^{(1)} + \lambda_{\min}^{(3)}$, $\lambda_{\min}^{(3)} \le \lambda_{\min}^{(1)} + \lambda_{\min}^{(2)}$). Notably, $\Delta(W)$ is strictly smaller than $\Delta(\mathrm{GHZ})$, certifying $|W\rangle \not\succeq |\mathrm{GHZ}\rangle$ purely from local spectra.
> - **Why Eq. (13) is equilibrium statistical mechanics:** Maximizing Shannon entropy plus expected log-weight, $\max_p [H(p) + \sum_i p_i \log A_i] = \log \sum_i A_i$, is the exact Gibbs variational principle for the free energy $\log Z$ of a Boltzmann distribution $p_i = A_i / \sum_j A_j$. Optimizing over $\Delta(T)$ converts the superadditive geometric mean (11) back into an additive sum.

### 2.3 Two structural walls left by CVZ singleton functionals

Evaluating $F^\theta$ on a binary wire $E_{uv}(2)$ between sites $u$ and $v$ gives marginal entropies $H(\rho_u) = H(\rho_v) = 1$ and $H(\rho_w) = 0$ for $w \notin \{u,v\}$, so
$$
\log_2 F^\theta(E_{uv}(2)) = \theta_u + \theta_v.
\tag{14}
$$
This exposes two sharp limitations:

1. **The metric wall ($|S| \ge 4$).** A distance function of the form $d(u,v) = \theta_u + \theta_v$ is a **star-tree metric**.
   - For $|S| = 3$ (a triangle), *every* metric obeying the triangle inequality is a star-tree metric. For the $3$-$4$-$5$ right triangle ($A=(0,0), B=(3,4), C=(3,0)$), solving $\theta_A+\theta_B=5$, $\theta_B+\theta_C=4$, $\theta_A+\theta_C=3$ gives $(\theta_A, \theta_B, \theta_C) = (2, 3, 1)$ with total weight $6$, and rescaling $6\log_2 F^{\hat\theta}$ over $\mathbb C$ already reproduces all three Euclidean side lengths *and* assigns cost $6 = \frac{1}{2}(3+4+5)$ to the tripartite GHZ state $D_{\{A,B,C\}}(2)$.
   - For $|S| = 4$, take the $3 \times 4$ Euclidean rectangle $A=(0,0), C=(3,0), B=(3,4), D=(0,4)$. Any star-tree metric enforces $d(A,C) + d(B,D) = d(A,D) + d(B,C) = d(A,B) + d(C,D) = \sum_{u}\theta_u$. On the rectangle, these three sums are $3+3=6$, $4+4=8$, and $5+5=10$—all distinct. Hence **no CVZ singleton quantum functional (nor any tree metric) can realize Euclidean distances on $\ge 4$ points simultaneously**.
2. **The field wall.** Equation (12) relies on $\mathbb C$, positive-definite Hermitian inner products, and Kempf–Ness / moment-polytope geometry; it does not apply over finite fields $\mathbb F_p$, which arithmetic applications require.

> [!note] Remark 1.6 — Star-tree metrics and the four-point obstruction
> A metric $d(u,v) = \theta_u + \theta_v$ ($u \neq v$) is literally shortest-path distance on a **star graph** whose central hub connects to each leaf $s$ by an edge of length $\theta_s \ge 0$. Any three-point metric space embeds into a star by setting $\theta_A = \frac{1}{2}(d_{AB}+d_{AC}-d_{BC}) \ge 0$ (guaranteed by the triangle inequality). By contrast, a metric on $\ge 4$ points embeds into *some* weighted tree (internal vertices allowed) iff, for *every* quadruple of points, the two largest opposite-pair sums among $d(A,B)+d(C,D)$, $d(A,C)+d(B,D)$, and $d(A,D)+d(B,C)$ are equal (**Buneman's four-point condition**); it is a star-tree metric iff all three sums are equal. For a $3 \times 4$ Euclidean rectangle, the three sums are $6 < 8 < 10$ (all distinct), failing even the general tree condition—which is why Euclidean planar geometry lies outside CVZ singleton functionals.

---

## 3. ATG Paper 01: Compatible Euclidean geometry in the asymptotic spectrum

ATG Paper 01 (*Euclidean geometry in the asymptotic spectrum of tensors*) changes the question from finding a single explicit point in a fixed $\Delta(S)$ to constructing a **compatible system of spectral points indexed by all finite subsets of Euclidean space $\mathbb R^d$**, over an **arbitrary field** $\mathbb F$.

### 3.1 Axiomatics of Euclidean pricing

A **$d$-dimensional spectrally flat space** (compatible Euclidean pricing over a field $\mathbb F$) assigns to every finite set $S \subset \mathbb R^d$ with $|S| \ge 2$ a positive scale $\delta(S) > 0$ and a spectral point $F_S \in \Delta(S)$, defining the **Euclidean price** of a positioned tensor $(T; x_1, \dots, x_m)$ (with legs at the same point merged into a single factor space) as
$$
H(T; x_1, \dots, x_m) = H_S(T) := \delta(S)\log_2 F_S(T) \quad (T \neq 0), \qquad H_S(0) := -\infty,
\tag{15}
$$
with single-point nonzero tensors priced at $0$. In logarithmic coordinates, the spectral-point axioms plus geometric calibration become five rules:

1. **Tensor-product additivity:** $H_S(T \otimes U) = H_S(T) + H_S(U)$.
2. **SLOCC monotonicity:** $X \preceq Y \implies H_S(X) \le H_S(Y)$.
3. **Direct-sum free-energy (soft-max) law:** Writing $F_S(T) = 2^{H_S(T)/\delta(S)}$, additivity $F_S(\bigoplus_j T_j) = \sum_j F_S(T_j)$ reads
   $$
   H_S\!\left(\bigoplus_j T_j\right) = \delta(S)\log_2 \sum_j 2^{H_S(T_j)/\delta(S)},
   \tag{16}
   $$
   which in natural logarithms is the temperature-$\delta(S)$ log-sum-exp $\operatorname{soft}_{\delta(S)}(H_S(T_j))$ used throughout ATG Paper 03.
4. **Compatibility across subsets:** For $I \subseteq S$, padding $U$ with trivial 1-dimensional factors $1_{S\setminus I}$ leaves the price unchanged:
   $$
   H_S\!\left(U \otimes 1_{S \setminus I}\right) = H_I(U).
   \tag{17}
   $$
5. **Two-point Euclidean calibration:** For any two points $A, B \in \mathbb R^d$, $\delta(\{A,B\}) = \|A - B\|_2$. Because any rank-$r$ matrix is locally equivalent to $I_r = D_{\{A,B\}}(r)$, this fixes $F_{\{A,B\}}(M) = \operatorname{rank}(M)$ and
   $$
   H_{\{A,B\}}(M) = \|A - B\|_2 \log_2 \operatorname{rank}(M).
   \tag{18}
   $$

**Cross-set spectral renormalization.** Compatibility (17) couples the values of $F_S$ across different site counts. On the $3 \times 4$ rectangle $S = \{A,B,C,D\}$ where $\delta(S) = 7$ (see §3.2) and $I = \{A,C\}$ has $\|A-C\|_2 = 3$, the binary wire $D_I(2)$ satisfies $H_I(D_I(2)) = H_S(D_I(2)) = 3$. Hence $F_I(D_I(2)) = 2$, whereas inside the four-site system $7 \log_2 F_S(D_I(2)) = 3 \implies F_S(D_I(2)) = 2^{3/7}$. Comparing pairings on the rectangle directly illustrates the non-tree geometry achieved beyond CVZ:

| Tensor on $3 \times 4$ rectangle $S=\{A,B,C,D\}$ | Description | Euclidean price $H_S$ |
| :--- | :--- | :---: |
| $E_{AC}(2) \otimes E_{BD}(2)$ | Two horizontal edges (length $3$ each) | $3 + 3 = 6$ |
| $D_{\{A,B,C,D\}}(2)$ | Four-site GHZ / COPY state | $\frac{1}{2}(3+4+3+4) = 7$ |
| $E_{AD}(2) \otimes E_{BC}(2)$ | Two vertical edges (length $4$ each) | $4 + 4 = 8$ |
| $E_{AB}(2) \otimes E_{CD}(2)$ | Two crossing diagonals (length $5$ each) | $5 + 5 = 10$ |

**Triangle inequality from tensor contraction.** On three points $A, B, C$, contracting $T = E_{AC}(2) \otimes E_{BC}(2)$ at site $C$ via the local linear functional $L : \mathbb F^2 \otimes \mathbb F^2 \to \mathbb F$, $L(e_i \otimes e_j) = \delta_{ij}$, yields $(I_2 \otimes I_2 \otimes L)T = E_{AB}(2)$ (entanglement swapping / bond contraction). Monotonicity plus $\otimes$-additivity immediately forces
$$
d(A, B) = H(E_{AB}(2)) \le H(E_{AC}(2)) + H(E_{BC}(2)) = d(A, C) + d(C, B).
\tag{19}
$$

### 3.2 Rigidity: the Mean Width / Convex Hull Theorem (Claimed Theorem 5.3)

Assuming a compatible Euclidean pricing exists on $\mathbb R^d$, the cost of any multi-site shared-label tensor $D_J(r)$ is uniquely determined by convex geometry:
$$
H_S(D_J(r)) = \delta(J)\log_2 r = W(\operatorname{conv} J)\log_2 r,
\tag{20}
$$
where $W(K)$ is the **normalized mean width** of the convex hull $K = \operatorname{conv} J$ (normalized so a line segment has width equal to its length; in $\mathbb R^2$, $W(K) = \frac{1}{2}\operatorname{per}(K)$, with a degenerate segment counted there-and-back). The proof skeleton in ATG Paper 01 (§5, pp. 23–26; guide pp. 9–11) proceeds in four moves:

1. **Convexity $\implies$ interior points are free.** Assuming Paper 01's geodesic extension and simultaneous-geodesic convexity (Claimed Prop. 3.3 / Cor. 3.4), for fixed $V$ the price $f(z) := \delta(V \cup \{z\})$ of adding one shared leg at $z$ is convex in $z$. Placing $z$ at an existing vertex $v \in V$ permits free local copying ($f(v) = \delta(V)$). For any convex combination $z = \sum_v a_v v \in \operatorname{conv} V$,
   $$
   \delta(V) \le f(z) \le \sum_v a_v f(v) = \delta(V),
   \tag{21}
   $$
   where the left inequality follows by dropping the new leg via local restriction. Thus $\delta(V)$ depends only on $K = \operatorname{conv} V$.
2. **Triangle upper bound via Behrend 3-AP-free distillation ($\delta(Q) \le P/2$).** Let $Q$ be a triangle of perimeter $P$. Place independent $n$-level EPR wires carrying labels $i, j, k \in \{1, \dots, n\}$ on its three edges—yielding the matrix multiplication tensor $\langle n, n, n\rangle$ whose three vertices hold **index pairs** $(i,j)$, $(j,k)$, and $(k,i)$ (local dimension $n^2$ per site, total price $P\log_2 n$). Let $B \subset \{1, \dots, \lfloor n/3 \rfloor\}$ be a Behrend set containing no non-trivial 3-term arithmetic progression, with $|B| = n^{1 - o(1)}$. Apply diagonal local projections on the pair-basis spaces at the three vertices enforcing
   $$
   j - i \in B, \qquad k - j \in B, \qquad \frac{k - i}{2} \in B \quad (\text{with } k - i \text{ even}),
   \tag{22}
   $$
   and restricting $i \in \{1, \dots, \lfloor n/3 \rfloor\}$ at the two vertices observing $i$. Because $(k-i)/2$ is the midpoint of $j-i$ and $k-j$ in a 3-AP-free set, all three differences must coincide (say $= b \in B$), so no spurious support triples survive and the surviving support consists solely of $(i, i+b, i+2b)$ for $(i, b) \in \{1,\dots,\lfloor n/3\rfloor\}\times B$. Each vertex observes a pair that uniquely reconstructs $(i, b)$—namely $(i, i+b)$, $(i+b, i+2b)$, and $(i, i+2b)$—and locally relabels its surviving pair basis to $(i, b)$, distilling $\lfloor n/3 \rfloor |B| = n^{2 - o(1)}$ tripartite shared states $D_Q(n^{2-o(1)}) \preceq \langle n, n, n \rangle$ (compatible with local dimension $n^2$). Comparing prices and dividing by $\log_2 n$ as $n \to \infty$ gives
   $$
   2\,\delta(Q) \le P \implies \delta(Q) \le \frac{P}{2}.
   \tag{23}
   $$
   *(Complexity note: this is the same Salem–Spencer / Behrend trick underlying Strassen's lower bound $\widetilde Q(\langle n,n,n\rangle) = n^2$ for the asymptotic subrank of matrix multiplication.)*
3. **Triangle lower bound via Minkowski sum ($\delta(Q) \ge P/2$).** Working with a translation- and central-reflection-invariant, homogenized scale ($\delta(\text{pt}) = 0$, $\delta(K + x) = \delta(K)$, $\delta(-K) = \delta(K)$, $\delta(tK) = t\delta(K)$), joint convexity along simultaneous geodesics yields Minkowski subadditivity $\delta(K + L) \le \delta(K) + \delta(L)$. Sweeping $K$ along a segment $[0,v]$ for $m$ steps and invoking the copying/submodularity proposition (Prop. 5.2) forces exact segment additivity: $\delta(K + [0, v]) = \delta(K) + \|v\|_2$. Now let triangle $Q$ have cyclically oriented edge vectors $u, v, w$ with $u + v + w = 0$. Because both $Q + (-Q)$ and the zonotope $[0,u] + [0,v] + [0,w]$ are centered at $(u+v+w)/2 = 0$ and translation-invariant, the difference-body identity is exact for every placement of $Q$:
   $$
   Q + (-Q) = [0, u] + [0, v] + [0, w].
   \tag{24}
   $$
   Applying exact segment additivity to the left and Behrend's upper bound (23) to the right sandwiches $\delta(Q)$:
   $$
   P = \|u\|_2 + \|v\|_2 + \|w\|_2 = \delta(Q + (-Q)) \le \delta(Q) + \delta(-Q) \le \frac{P}{2} + \frac{P}{2} = P \implies \delta(Q) = \frac{P}{2}.
   \tag{25}
   $$
4. **General convex bodies.** Adding any $K$ to the set identity $Q + (-Q) = [0, u] + [0, v] + [0, w]$ and repeating the sandwich gives $\delta(K) + P = \delta(K + Q + (-Q)) \le \delta(K + Q) + \delta(-Q) \le \delta(K) + P$, forcing $\delta(K + Q) = \delta(K) + P/2$. Because every planar convex polygon decomposes as a Minkowski sum of triangles *and line segments* (segments are indispensable, e.g. a $3\times 4$ rectangle has no triangle summand), this fixes $\delta = W$ on all polygons in $\mathbb R^2$. Passing to general convex bodies additionally requires regularity such as continuity of $\delta$ in the Hausdorff metric or monotonicity under inclusion (without it, $\delta = W + c\,m_c$ where $m_c$ is the length of the strictly curved boundary arc satisfies every polygon axiom yet yields $\pi(1 + 2c)$ on the unit disk; in $d \ge 3$, a tetrahedron's difference body is not a zonotope, requiring Paper 01's higher-dimensional approximation step), and checking monotonicity of $\delta(tK)/t$ removes the preliminary homogenization.

> [!note] Remark 1.7 — Convex-geometry and additive-combinatorics toolkit behind Theorem 5.3
> Four standard tools drive the four steps above:
> - **Support function $s_K(u) := \max_{x \in K} \langle u, x \rangle$:** Geometrically, $s_K(u)$ is the signed distance from the origin to the supporting hyperplane of $K$ with outward unit normal $u$. The breadth (shadow width) of $K$ along direction $u$ is $s_K(u) + s_K(-u)$.
> - **Normalized mean width $W(K)$:** Averaging $s_K(u) + s_K(-u)$ uniformly over all unit directions $u \in S^{d-1}$ and rescaling so a line segment of length $L$ has $W = L$. In $\mathbb R^2$, a segment of length $L$ has directional shadow $L|\cos\theta|$, whose angular average is $2L/\pi$; multiplying by $\pi/2$ turns Cauchy's perimeter formula into $W(K) = \frac{1}{2}\operatorname{per}(K)$ (see also [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), Eq. (5)).
> - **Minkowski sum $K + L := \{x + y : x \in K,\, y \in L\}$:** Geometrically, sweeping a copy of $K$ across every point of $L$. Support functions linearize Minkowski sums: $s_{K+L}(u) = s_K(u) + s_L(u)$. For any triangle $Q$ with cyclically oriented edges $u, v, w$ ($u+v+w=0$), the difference body $Q + (-Q)$ is a centrally symmetric hexagon of perimeter $2P$, equal identically (without translation) to $[0,u] + [0,v] + [0,w]$.
> - **Behrend's 3-AP-free set ($|B| = n^{1 - o(1)}$):** How can a subset of $\{1, \dots, n\}$ avoid all non-trivial 3-term arithmetic progressions $x + z = 2y$ while remaining almost full density? Behrend (1946) writes integers in a tuned base $M$ using **no-carry digits** in $\{0, \dots, \lceil M/2 \rceil - 1\}^D$ (so $x + z = 2y$ in $\mathbb Z$ forces digit-wise equality $d_j(x) + d_j(z) = 2 d_j(y)$ with no base-$M$ carries; allowing all digits $\{0, \dots, M-1\}$ breaks this—for $M = 3, D = 3$, the digit vectors $(1,2,0), (2,0,1), (0,2,1)$ all lie on the sphere $\sum d_j^2 = 5$ yet encode $7, 11, 15$ with $7 + 15 = 2\cdot 11$), and intersects with a **thin sphere** $\sum_{j=1}^D x_j^2 = R^2$ chosen by pigeonhole to contain the most grid points. Because a Euclidean sphere is strictly convex, no three distinct points on it are collinear, so no non-trivial 3-AP can occur.

### 3.3 Existence by complexity-theoretic diagonalization (Claimed Theorem 1.2)

Unlike CVZ's explicit entropy formula (12), ATG Paper 01 does **not** construct $F_S$ explicitly. To prove that a $d$-dimensional spectrally flat Euclidean space exists for every integer $d \ge 1$ over any field $\mathbb F$, Theorem 1.2 proceeds via a five-step proof by contradiction (guide pp. 12–13):

1. Reduce to a finite field and assume a finite maximal achievable flat dimension $k_{\max}$.
2. Because $(k_{\max}+1)$-dimensional Euclidean cubes cannot be approximated arbitrarily well in spectral distance (otherwise scaling and taking limits would produce a $(k_{\max}+1)$-dimensional flat space), their pairwise distances suffer a uniform positive obstruction.
3. Placing distant anchor points along $k_{\max}$ mutually orthogonal directions detects local displacements and translates this geometric obstruction into local routing replacements that recursively compress bounded-degree computational networks.
4. Once compressed, the original network is large enough to simulate its own compressed simulator. Programming it to output $Z = \hat Z + I$ (where $\hat Z$ is the simulated output and $I$ is a borrowed-and-returned auxiliary wire tensor) yields $H(Z - \hat Z) = H(I)$.
5. This contradicts the simulation guarantee $H(Z - \hat Z) < H(I)$, refuting the finite-dimension upper bound.

**Consequence of non-constructiveness.** Because Theorem 1.2 gives existence without a closed-form evaluation algorithm for generic tensors, downstream ATG papers cannot assume uniqueness of $H_S$ outside shared-label tensors and matrices. Paper 02 therefore states its lower bounds for the supremum $\mathcal P_2(T) := \sup_H H(T)$ over all compatible planar systems, and Paper 03 asserts the *existence* of a suitable pair $(H, \{P_{v,\lambda}\})$ rather than naming a canonical formula.

> [!note] Remark 1.8 — Self-reference and diagonalization vs. explicit construction
> Step 4 of Theorem 1.2 uses the same logical mechanism as Cantor's diagonal argument and the Turing halting theorem: if a computational class (here, bounded-degree networks) could be compressed strongly enough to simulate *any* member of itself with strict cost margin $H(Z - \hat Z) < H(I)$, one can feed the simulator its own description and instruct it to output $Z = \hat Z + I$, producing an immediate contradiction. Such indirect proofs establish *existence* of flat spectral spaces in every dimension $d$ over every field $\mathbb F$, but yield no algorithm or closed-form formula to evaluate $H_S(T)$ on an arbitrary tensor.

---

## 4. Structural map to Tensor Networks: homologies and divergences

### 4.1 Exact structural dictionary

| ATG / Asymptotic-spectrum primitive | Tensor-network / quantum-information counterpart | Vault cross-reference |
| :--- | :--- | :--- |
| Binary wire $E_{AB}(2) = \sum_{i=0}^1 e_i^A \otimes e_i^B$ | Unnormalized Bell/EPR bond ($\chi = 2$) | [tn-01](../../docs/tn/01-mps-geometry.md), §1 |
| Multi-site shared label $D_I(r) = \sum_{i=0}^{r-1}\bigotimes_{s\in I} e_i^{(s)}$ | $r$-dimensional COPY / $\delta$-tensor (GHZ state) | — |
| Local linear restriction $X \preceq Y$ via $\bigotimes_s A_s$ | SLOCC transformation / local gauge or projection map | [tn-01](../../docs/tn/01-mps-geometry.md), §2 |
| Local contraction $L(e_i\otimes e_j) = \delta_{ij}$ on $E_{AC}\otimes E_{BC}$ | Bond contraction / entanglement swapping | [tn-01](../../docs/tn/01-mps-geometry.md), §1–3 |
| Two-site price $H_{\{A,B\}}(M) = \lVert A-B\rVert_2 \log_2 \operatorname{rank} M$ | Distance-weighted Rényi-0 entanglement entropy ($S_0 = \log_2 \chi$) | [nla-02](../../docs/nla/02-svd.md), §4 |
| Convex-hull mean width $W(\operatorname{conv} J)\log_2 r$ | Multipartite geometric perimeter/area-law functional beyond bipartite cuts | — |
| Direct-sum rule $\operatorname{soft}_{W(S)}(H(T_j))$ | Free energy (log-partition function) of parallel sectors at temperature $W(S)$ | [sym-03](../../docs/sym/03-abelian-block-sparse.md) (block-diagonal direct sums) |
| Single-defect decoder stack $X_m = \sum_k e_k^{(M)} \otimes U^{\otimes(k-1)} \otimes C \otimes U^{\otimes(m-k)}$ (Paper 08) | $W$-state / upper-triangular FSM MPO sum of local operators | [tn-02](../../docs/tn/02-mpo-compression.md) |
| Wire-token AST (`product`, `transport`, `split`, Paper 20) | Monoidal-category string diagram over finite rings/modules | — |

### 4.2 Fundamental divergences

1. **Asymptotic existence bounds vs. finite-$\chi$ constructive approximation.** Practical tensor-network methods (MPS/PEPS/MERA/TT, DMRG, TDVP) compute explicit low-rank factorizations for a *single* copy ($n = 1$) at finite bond dimension $\chi$, with concrete flop budgets such as $O(N w\chi^3 d)$. ATG works strictly in the $n \to \infty$ regularized regime and proves non-constructive lower bounds; it provides neither a compression algorithm nor an evaluable oracle for generic numerical tensors.
2. **Field-agnostic linear restriction vs. Hermitian inner-product geometry.** Standard tensor networks operate over $\mathbb C$ (or $\mathbb R$) with a positive-definite inner product, which enables QR/SVD canonical forms, orthonormal Galerkin projections ($P^*P = I$), Eckart–Young optimal truncation, and density-matrix positivity. ATG Paper 01 deliberately discards inner products to accommodate arbitrary fields (including $\mathbb F_p$), while Papers 02–03 reintroduce norms symmetrically across *all* Archimedean and $p$-adic places via the adelic product formula.
3. **Adversarial continuous probe coordinates vs. fixed lattice topology.** In physical tensor networks, spatial geometry is fixed by the Hamiltonian's interaction graph. In ATG, the leg coordinates $x_i \in \mathbb R^d$ are freely chosen by the analyst without altering the tensor entries; sliding, scaling, and reflecting these coordinates is an external probing tool used to extract geometric inequalities.

---

## 5. Formal gap leading into Papers 02 and 03

Paper 01 operates exclusively under **exact** local linear restriction $X \preceq Y$ over a single field. Exact restriction is algebraically brittle: perturbing a shared-label tensor $Y$ by even a tiny Frobenius-norm error $L$ (as in numerical SVD rounding) or a large integer multiple of $2^q$ (a $2$-adically tiny perturbation $G$) destroys exact algebraic convertibility $Y \preceq Z$, rendering Paper 01's monotonicity $H(Y) \le H(Z)$ inapplicable.

The next two foundational papers close this gap in two stages:

1. **Paper 02 ([02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md)):** Replaces exact restriction with the simultaneous dual-error decomposition $Y = Z + G + L$ ($Z_\nu \in 2^{-b}\mathbb Z$, $G_\nu \in 2^q\mathbb Z$, $\|L\|_F$ small) and proves quantitative lower bounds on $\mathcal P_2(Z)$ independent of $\|G\|_F$, then transfers to arbitrary primes $p$ via tensor powers $T^{\otimes t}$, field traces $\operatorname{Tr}_{K/\mathbb Q}(\xi U)$, and Vandermonde interpolation.
2. **Paper 03 & Paper 14 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md)):** Generalizes the number-field product formula $\sum_v n_v \log |c|_v = 0$ to positioned tensors $T$, pairing a global geometric functional $H(T)$ with local Borel probability distributions over functionals $P_{v,\lambda}(T)$ at every place $v$ (which on two-site matrices collapse uniquely to Rényi-$\alpha$ entanglement entropy at $v \mid \infty$ and Smith normal form divisibility depth at $v \nmid \infty$) under the global height budget
   $$
   0 \le \sum_v n_v\,\mathbb E\bigl[H(T) + \lambda \log F_v(T) - P_{v,\lambda}(T)\bigr] \le \lambda\,h_F(T).
   \tag{26}
   $$
