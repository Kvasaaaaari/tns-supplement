---
title: "Clebsch–Gordan isomorphisms, recoupling, and the reduced metric"
tags:
  - numerical-linear-algebra
  - concept/symmetry
  - concept/wigner-eckart
  - concept/representation-theory
  - track/sym
source: "Hall (2015); Varshalovich, Moskalev & Khersonskii (1988); Schulten & Gordon (1975); Weichselbaum (2012); Schmoll, Singh, Orús & McCulloch (2020)"
status: draft
sr: passed
series: "TNs supplement"
track: "sym"
id: "sym-02"
aliases: ["sym-02"]
requires: ["sym-01", "nla-02", "nla-04"]
---

*Track Sym, sym-02 — Coordinate-free algebraic bridge from Lie-algebra irreps (sym-01) to symmetric tensor networks. This chapter defines intertwiners, Clebsch–Gordan isometries, phase gauge, numerically stable CG evaluation, the isotypic decomposition, the $d_q$-weighted Frobenius inner product, and $6j$ recoupling trees—fixing every symbol and convention consumed by sym-03 and sym-04.*

> [!note] Where this chapter sits
> sym-01 classified the finite-dimensional irreps $V_j$ of $U(1)$ and $SU(2)$ and derived the tensor-product coproduct $\Delta(S^a)$. This chapter decomposes tensor products into irreps and derives the exact metric on reduced blocks (connecting to nla-02 for singular-value multiplicities and nla-04, §3 for non-isometric Gram matrices).
>
> **Scope (bosonic, non-graded).** All tensor products in this chapter are **bosonic (non-graded)** representations of $U(1)$ and $SU(2)$ (with a brief $SU(3)$ outer-multiplicity contrast). Fermionic parity grading introduces nontrivial braiding signs ($-1$ when odd-parity legs cross) that lie outside the trivial-braiding / trivial-associator Abelian limit and are handled separately at the tensor-library level in sym-03, §4.

# Clebsch–Gordan isomorphisms, recoupling, and the reduced metric

## 1. $G$-modules and intertwiners

A finite-dimensional Hilbert space $U$ equipped with a unitary representation $\rho_U : G \to U(U)$ is a **$G$-module**. Given two $G$-modules $U$ and $W$, a linear map $T : U \to W$ is an **intertwiner** (or $G$-equivariant map) if it commutes with the group action:

$$
T\,\rho_U(g) = \rho_W(g)\,T \qquad \forall g \in G.
\tag{1}
$$

The vector space of all intertwiners from $U$ to $W$ is denoted $\operatorname{Hom}_G(U, W)$, and $\operatorname{End}_G(U) := \operatorname{Hom}_G(U, U)$ is the algebra of $G$-invariant operators on $U$. Because $SU(2)$ is connected (sym-01, §4), (1) is equivalent to the Lie-algebra intertwining condition $T\,d\rho_U(X) = d\rho_W(X)\,T$ for all $X \in \mathfrak{su}(2)$.

On a tensor product $V_{j_1} \otimes V_{j_2}$, the diagonal action $(\rho_{j_1}\otimes\rho_{j_2})(g) = \rho_{j_1}(g)\otimes\rho_{j_2}(g)$ turns $V_{j_1} \otimes V_{j_2}$ into a unitary $G$-module of dimension $(2j_1+1)(2j_2+1)$ with generators $\Delta(S^a) = S^a_{(j_1)} \otimes I + I \otimes S^a_{(j_2)}$ (sym-01, Eq. (13)). Although $V_{j_1}$ and $V_{j_2}$ are irreducible, their tensor product is generally reducible whenever $j_1, j_2 > 0$. A **unitary $G$-module isomorphism** is a unitary intertwiner $\Phi : U \xrightarrow{\;\sim\;} W$ ($\Phi^*\Phi = I_U$, $\Phi\Phi^* = I_W$); because $\Phi$ is unitary, it preserves all inner products, norms, and spectral decompositions (nla-04, §1).

## 2. The Clebsch–Gordan isomorphism

For any two $SU(2)$ irreps $V_{j_1}$ and $V_{j_2}$, the tensor product decomposes orthogonally without multiplicity into the irreps whose spin satisfies the triangle rule:

$$
\Phi_{\mathrm{CG}} : \bigoplus_{J = |j_1 - j_2|}^{j_1 + j_2} V_J \;\xrightarrow{\;\sim\;}\; V_{j_1} \otimes V_{j_2},
\qquad
\sum_{J = |j_1 - j_2|}^{j_1 + j_2} (2J + 1) = (2j_1 + 1)(2j_2 + 1).
\tag{2}
$$

Restricting $\Phi_{\mathrm{CG}}$ to each summand $V_J$ defines an isometric **splitting map** $\iota_J : V_J \hookrightarrow V_{j_1}\otimes V_{j_2}$ and its adjoint **fusion map** $\pi_J := \iota_J^* : V_{j_1}\otimes V_{j_2} \twoheadrightarrow V_J$. Because $\Phi_{\mathrm{CG}}$ is a unitary intertwiner, these maps obey three structural identities:

$$
\pi_J\,\iota_{J'} = \delta_{JJ'}\,I_{V_J},
\qquad
\sum_{J = |j_1 - j_2|}^{j_1 + j_2} \iota_J\,\pi_J = I_{V_{j_1}\otimes V_{j_2}},
\qquad
\Delta(S^a)\,\iota_J = \iota_J\,S^a_{(J)}.
\tag{3}
$$

In the canonical orthonormal bases $\{|j_1,m_1\rangle \otimes |j_2,m_2\rangle\}$ and $\{|J, M\rangle\}$ of sym-01, Eq. (11), the matrix elements of $\iota_J$ are the **Clebsch–Gordan (CG) coefficients**:

$$
C^{J, M}_{j_1, m_1;\, j_2, m_2}
:= \langle j_1, m_1; j_2, m_2 | \iota_J | J, M\rangle.
\tag{4}
$$

Intertwining $\Delta(S^z)\,\iota_J = \iota_J\,S^z_{(J)}$ forces the selection rule $C^{J,M}_{j_1,m_1;j_2,m_2} = 0$ unless $m_1 + m_2 = M$.

## 3. Gauge freedom, Condon–Shortley phases, and outer multiplicity

By Schur's lemma (proved in §5 below), the space of intertwiners between two irreps has dimension $\dim\operatorname{Hom}_G(V_J, V_{J'}) = \delta_{JJ'}$. Applying this to (2) gives

$$
\dim\operatorname{Hom}_G\bigl(V_J,\, V_{j_1}\otimes V_{j_2}\bigr) =
\begin{cases}
1 & \text{if } |j_1 - j_2| \le J \le j_1 + j_2 \text{ and } j_1 + j_2 - J \in \mathbb Z,\\
0 & \text{otherwise.}
\end{cases}
\tag{5}
$$

Because every allowed $J$ appears with multiplicity $1$ (**multiplicity-freeness**), each isometry $\iota_J$ is unique up to a single scalar phase $e^{i\phi_J} \in U(1)$. The total gauge freedom in $\Phi_{\mathrm{CG}}$ is therefore $\prod_J U(1)$.

**Condon–Shortley phase convention.** With the real nonnegative ladder matrix elements of sym-01, Eq. (11), all CG coefficients are made real and unique by fixing the sign of the maximal-$m_1$ entry of each highest-weight state $|J, J\rangle$:

$$
C^{J, J}_{j_1, j_1;\, j_2, J - j_1} > 0
\qquad (\text{equivalently } C^{J, J}_{j_1, m_{1,\max};\, j_2, J - m_{1,\max}} > 0 \text{ with } m_{1,\max} = \min(j_1, J + j_2)).
\tag{6}
$$

Notice that (6) depends on the **ordered pair** $(j_1, j_2)$: swapping the two factors introduces the phase $(-1)^{j_1 + j_2 - J}$ because the maximal-$m_1$ endpoint is exchanged with the maximal-$m_2$ endpoint.

**Contrast with $SU(3)$ outer multiplicity.** Multiplicity-freeness is a special feature of $SU(2)$ (and $U(1)$), not of general compact Lie groups. For $SU(3)$, the adjoint tensor product decomposes as $\mathbf 8 \otimes \mathbf 8 = \mathbf 1 \oplus \mathbf 8_s \oplus \mathbf 8_a \oplus \mathbf{10} \oplus \overline{\mathbf{10}} \oplus \mathbf{27}$, where $\dim\operatorname{Hom}_{SU(3)}(\mathbf 8, \mathbf 8\otimes\mathbf 8) = 2$. Whenever an irrep $q$ appears with **outer multiplicity** $m > 1$ in a single fusion, the gauge freedom widens from $U(1)$ phases to an arbitrary unitary rotation in $U(m)$ on the outer-multiplicity index, requiring an additional label on every fusion vertex.

**Simplest check: $\tfrac{1}{2} \otimes \tfrac{1}{2} = \Lambda^2 \oplus \operatorname{Sym}^2$.** For $j_1 = j_2 = \tfrac{1}{2}$, (2) gives $V_{1/2}\otimes V_{1/2} \cong V_0 \oplus V_1$. The singlet $|0,0\rangle = \frac{1}{\sqrt{2}}(|\uparrow\downarrow\rangle - |\downarrow\uparrow\rangle)$ spans the antisymmetric subspace $\Lambda^2(\mathbb C^2)$ (swap eigenvalue $-1$), while the triplet $\{|\uparrow\uparrow\rangle,\;\frac{1}{\sqrt{2}}(|\uparrow\downarrow\rangle + |\downarrow\uparrow\rangle),\;|\downarrow\downarrow\rangle\}$ spans the symmetric subspace $\operatorname{Sym}^2(\mathbb C^2)$ (swap eigenvalue $+1$).

## 4. Computing Clebsch–Gordan coefficients stably

**Weight-space multiplicity counting.** On any finite-dimensional $SU(2)$-module $H$, let $W_M := \ker(\Delta(S^z) - M I)$ be the $S^z = M$ weight subspace with dimension $d(M) := \dim W_M$. Every irrep $V_J$ contributes one basis vector to $W_M$ for each $M \in \{-J, \dots, J\}$ and zero outside. Hence $d(J) = \sum_{J' \ge J}\operatorname{mult}(V_{J'}, H)$, which inverts immediately to

$$
\operatorname{mult}(V_J, H) = d(J) - d(J + 1).
\tag{7}
$$

On $H = V_{1/2}^{\otimes L}$, $d(M) = \binom{L}{(L - 2M)/2}$, so (7) yields the exact decomposition at every chain length without diagonalising a matrix—for example, $L = 4$ gives $d(0) = 6$, $d(1) = 4$, $d(2) = 1$, hence $m_0 = 6 - 4 = 2$, $m_1 = 4 - 1 = 3$, $m_2 = 1$, i.e. $V_{1/2}^{\otimes 4} \cong 2 V_0 \oplus 3 V_1 \oplus V_2$.

**Ladder recurrence for $\iota_J$.** Given $(j_1, j_2)$ and admissible $J$:

1. *Highest weight via a two-term kernel recurrence.* Inside $W_{M=J}$, expanding $|J, J\rangle = \sum_{m_1} c(m_1)\,|j_1, m_1; j_2, J - m_1\rangle$ and imposing $\Delta(S^+)|J, J\rangle = 0$ produces the exact two-term relation

$$
\sqrt{j_1(j_1+1) - m_1(m_1+1)}\,c(m_1) + \sqrt{j_2(j_2+1) - (m_2-1)m_2}\,c(m_1+1) = 0
\qquad (m_2 = J - m_1).
\tag{8}
$$

   Starting from $c(m_{1,\max}) = +1$ (fixing the Condon–Shortley phase (6)), stepping down via (8), and normalising $\|c\|_2 = 1$ yields the unique highest-weight column $|J, J\rangle$.
2. *Lowering across $M = J, \dots, -J$.* Applying $\Delta(S^-)$ recursively via sym-01, Eq. (11),

$$
|J, M - 1\rangle = \frac{\Delta(S^-)\,|J, M\rangle}{\sqrt{J(J+1) - M(M-1)}},
\tag{9}
$$

   generates all remaining $2J$ columns of $\iota_J$.

**Closed forms.** For $j_1 = j_2 = j$ coupled to the total singlet $J = 0$, every step of (8) has identical square-root factors $\sqrt{j(j+1) - m(m+1)}$ with $m_2 = -m_1$, giving alternating unit magnitudes and the closed form

$$
C^{0,0}_{j,m;\, j,-m} = \frac{(-1)^{j - m}}{\sqrt{2j + 1}},
\qquad m \in \{-j, \dots, j\}.
\tag{10}
$$

In particular, $j = \tfrac{1}{2}$ reproduces $|0,0\rangle = (|\uparrow\downarrow\rangle - |\downarrow\uparrow\rangle)/\sqrt{2}$, and $j = 1$ gives the triplet-triplet singlet $|tt;0\rangle = \frac{1}{\sqrt{3}}(|1,1;1,-1\rangle - |1,0;1,0\rangle + |1,-1;1,1\rangle)$ used throughout sym-04.

**Numerical stability warning (plain ladder vs. Racah vs. inward / re-orthogonalised methods).** Both textbook formulas fail at large $j$ in `Float64`, for different reasons:

1. *Plain `Float64` ladder lowering (9) is accurate only at small $j$.* Because the lowering factor $\sqrt{J'(J'+1) - M(M-1)}$ is strictly larger for $J' > J$ than for $J$, repeated application of $\Delta(S^-)$ amplifies floating-point roundoff components with $J' > J$ exponentially as $M$ descends. Across the $7$ sampled tensor products up to $(3, 3)$ the plain ladder matches an exact `Rational{BigInt}` oracle to $5.22\times 10^{-15}$, and at $j_1 = j_2 = 10, J = 6$ the $M = 0$ column still holds to $5.55\times 10^{-14}$; beyond $j \gtrsim 10$ it loses accuracy rapidly (`checks/output/sym/02-cg-and-recoupling.txt`, §1):

   | $j_1 = j_2$ | $J$ | plain `Float64` ladder $M = 0$ max error | $\lVert \text{col} \rVert_2$ (exact $1$) |
   |---:|---:|---:|---:|
   | $3$ | $2$ | $3.89\times 10^{-16}$ | $1.0000$ |
   | $10$ | $6$ | $5.55\times 10^{-14}$ | $1.0000$ |
   | $20$ | $12$ | $7.02\times 10^{-10}$ | $1.0000$ |
   | $30$ | $18$ | $1.18\times 10^{-6}$ | $1.0000$ |
   | $50$ | $30$ | $7.74\times 10^{1}$ | $225.9327$ |

   At the test point $j_1 = j_2 = 50, J = 30, M = 0$ with $m_1 = m_2 = 0$ (exact value $-1.149856561366\times 10^{-1}$), the plain `Float64` ladder returns $-49.09$ (error $4.90\times 10^1$). Re-orthogonalising against all higher $J' > J$ on each weight subspace $W_M$ (two-pass modified Gram–Schmidt) eliminates the growing $J' > J$ contamination and restores the full $M = 0$ column to max error $1.67\times 10^{-16}$ ($4.16\times 10^{-17}$ at $m_1 = m_2 = 0$).
2. *Naive `Float64` Racah alternating sums suffer catastrophic cancellation (nla-03).* Terms of opposite sign exceed the final coefficient by many orders of magnitude; at the same point $(50, 50; 30, 0)$ with $m_1 = m_2 = 0$, the naive `Float64` Racah sum loses eight digits (error $1.46\times 10^{-8}$).

For large $j$, reliable numerical evaluation therefore uses either exact `Rational{BigInt}` arithmetic (taking `Float64` square roots only at the end), re-orthogonalised ladder lowering against $J' > J$ at each $M$, or the **Schulten–Gordon (1975)** inward three-term recurrence—integrating inward from the classically forbidden boundaries into the interior to suppress growing solutions, which recovers the full $M = 0$ column to $5.55\times 10^{-17}$ at $(j = 50, J = 30)$ ($2.78\times 10^{-17}$ at $m_1 = m_2 = 0$) and to $6.94\times 10^{-17}$ at odd $j = 51, J = 30$ ($0.00\text{e+00}$ at $(3, 2)$). Avoiding floating-point alternating sums and unstabilised high-$j$ lowering in favour of exact rationals or inward recurrences (Schulten & Gordon 1975) maintains machine-precision accuracy across tested spins up to $j = 51$.

## 5. Isotypic decomposition, Schur's lemma, the $d_q$-weighted metric, and $6j$ recoupling

Let $H$ be any finite-dimensional unitary $G$-module (for instance, the bond space of an MPS or a multi-site Hilbert space). Grouping equivalent irreps $V_q$ together defines the **multiplicity space** $M_q := \operatorname{Hom}_G(V_q, H)$ with dimension $m_q := \dim M_q$. The evaluation map $(\phi, v) \mapsto \phi(v)$ induces the canonical **isotypic decomposition**

$$
H \;\cong\; \bigoplus_q M_q \otimes V_q,
\qquad
\dim H = \sum_q m_q\,d_q,
\tag{11}
$$

which is unitary when $M_q$ carries the inner product $\langle \phi, \psi\rangle_{M_q}\,I_{V_q} = \phi^*\psi$ (well-defined because $\phi^*\psi \in \operatorname{End}_G(V_q) = \mathbb C I_{V_q}$ by Schur's lemma).

**Schur's lemma and reduced blocks.** Every intertwiner $T \in \operatorname{Hom}_G(V_q, V_{q'})$ vanishes for $q \ne q'$ (since $\ker T$ and $\operatorname{range} T$ are invariant subspaces) and is a scalar multiple of $I_{V_q}$ for $q = q'$ (pick any eigenvalue $\lambda$ of $T$; then $\ker(T - \lambda I) \ne \{0\}$ is invariant, hence equals $V_q$). Applied to (11), every invariant operator $T \in \operatorname{End}_G(H)$ takes the block-diagonal reduced form

$$
T = \bigoplus_q T_q \otimes I_{V_q},
\qquad
T_q \in \operatorname{End}(M_q) \cong \mathbb C^{m_q \times m_q},
\qquad
\dim\operatorname{End}_G(H) = \sum_q m_q^2.
\tag{12}
$$

Two immediate numerical-linear-algebra consequences follow from (12):

1. **Singular-value multiplicities (nla-02).** If $T_q = U_q \Sigma_q W_q^*$ is the dense SVD of a reduced block, then $T = \bigoplus_q (U_q \otimes I_{V_q})(\Sigma_q \otimes I_{V_q})(W_q^* \otimes I_{V_q})$ is a valid SVD of the full operator: every singular value $\sigma$ appears in the full singular spectrum of $T$ with multiplicity $\sum_q d_q\,\operatorname{mult}_q(\sigma)$, where $\operatorname{mult}_q(\sigma)$ is its multiplicity inside $T_q$—hence at least $d_q$ whenever $\sigma$ occurs in sector $q$ (and exact multiplicity $d_q$ whenever $\sigma$ is simple within $T_q$ and not shared across distinct sectors).
2. **The $d_q$-weighted Frobenius inner product.** Taking the full Hilbert–Schmidt inner product of two invariant operators $S, T \in \operatorname{End}_G(H)$ written in the form (12) yields

$$
\langle S, T\rangle_F = \operatorname{Tr}(S^* T)
= \sum_q \operatorname{Tr}_{M_q}(S_q^* T_q)\,\operatorname{Tr}_{V_q}(I_{V_q})
= \sum_q d_q\,\operatorname{Tr}_{M_q}(S_q^* T_q).
\tag{13}
$$

   In raw vectorised coordinates $\{T_q\}$ without $\sqrt{d_q}$ absorbed, the physical inner product therefore carries the non-identity Gram matrix $G = \bigoplus_q d_q\,I_{m_q^2}$ on the $m_q^2$ stored entries of each square block $T_q$ (and $\bigoplus_q d_q\,I_{m_q n_q}$ for rectangular $m_q \times n_q$ blocks; cf. nla-04, §3 on non-isometric bases). Dropping the factor $d_q$ distorts norms, discarded weights, and the Hermiticity of recoupled local operators—the central mechanism analysed in sym-04, §2–§3.

**Operator-space count on $L = 4$.** On $H = V_{1/2}^{\otimes 4} \cong 2 V_0 \oplus 3 V_1 \oplus V_2$, (12) gives $\dim\operatorname{End}_G(H) = 2^2 + 3^2 + 1^2 = 14$. Restricting to the Abelian maximal torus $T = U(1) \subset SU(2)$ gives $S^z$ sector dimensions $(1, 4, 6, 4, 1)$ and $\dim\operatorname{End}_T(H) = 1^2 + 4^2 + 6^2 + 4^2 + 1^2 = 70$. Notice that $\dim\operatorname{End}_G(V_{1/2}^{\otimes 4}) = \dim\operatorname{Hom}_G(V_0, V_{1/2}^{\otimes 8}) = 14$ (the fourth Catalan number $C_4$) and $\dim\operatorname{End}_T(V_{1/2}^{\otimes 4}) = \binom{8}{4} = 70$, so the ratio $70/14 = 5$ is identically the global ED vector ratio $\dim(S^z=0)/\dim(S=0) = n + 1$ at $L = 2n = 8$ (revisited in sym-04, §1 and §5).

**Fusion trees and $6j$ recoupling.** To compute explicitly inside $M_q = \operatorname{Hom}_G(V_q, V_{j_1}\otimes\cdots\otimes V_{j_k})$, we choose a **fusion tree**: a parenthesisation that couples the external irreps pairwise via CG isometries (2). For three irreps $V_{j_1}\otimes V_{j_2}\otimes V_{j_3}$ coupled to total spin $J$, there are two planar parenthesised trees:

- Left-associative $((12)3)$: couple $(j_1, j_2) \to j_{12}$, then $(j_{12}, j_3) \to J$, producing orthonormal basis vectors $\{|(j_1 j_2) j_{12},\, j_3; J\rangle\}_{j_{12}}$ of $M_J$.
- Right-associative $(1(23))$: couple $(j_2, j_3) \to j_{23}$, then $(j_1, j_{23}) \to J$, producing orthonormal basis vectors $\{|j_1,\, (j_2 j_3) j_{23}; J\rangle\}_{j_{23}}$ of $M_J$.

Because both trees form orthonormal bases of the same multiplicity space $M_J$, they are related by a unitary **$6j$ recoupling matrix** (the associator $F$-matrix):

$$
\bigl[F^{j_1 j_2 j_3}_J\bigr]_{j_{12},\, j_{23}}
:= \bigl\langle (j_1 j_2) j_{12},\, j_3; J \;\big|\; j_1,\, (j_2 j_3) j_{23}; J\bigr\rangle
= (-1)^{j_1 + j_2 + j_3 + J}\sqrt{(2j_{12}+1)(2j_{23}+1)}
\begin{Bmatrix} j_1 & j_2 & j_{12} \\ j_3 & J & j_{23} \end{Bmatrix}.
\tag{14}
$$

**Worked $6j$ check for four spins-$\tfrac{1}{2}$ (feeding sym-04).** For $(j_1, j_2, j_3) = (\tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{2})$ coupled to $J_{123} = \tfrac{1}{2}$, the intermediate spin takes two values $j_{12}, j_{23} \in \{0, 1\}$, and (14) evaluates under the Condon–Shortley convention (6) to the symmetric involution

$$
U := F^{1/2,\, 1/2,\, 1/2}_{1/2} = \frac{1}{2}\begin{pmatrix} -1 & \sqrt{3} \\[2pt] \sqrt{3} & 1 \end{pmatrix},
\qquad
U^{\mathsf T} U = I_2, \qquad U = U^{\mathsf T}.
\tag{15}
$$

Coupling $J_{123} = \tfrac{1}{2}$ with a fourth spin-$\tfrac{1}{2}$ to total singlet $J = 0$ leaves the planar order $(1, 2, 3, 4)$ untouched (no leg crossings). Under Condon–Shortley phases, the left-associative basis $B_{(((12)3)4)}$ coincides identically with the pair-coupled basis $B_{(12)(34)} = [|ss\rangle,\, |tt; 0\rangle]$ (`||B_{(12)(34)}^T B_{(((12)3)4)} - I|| = 4.6e-16`), while in the right-associative basis $B_{((1(23))4)}$ the middle bond operator $\mathbf S_2 \cdot \mathbf S_3$ is diagonal with eigenvalues $(-\tfrac{3}{4}, \tfrac{1}{4})$. Consequently, the coupling order $(12)(34) \leftrightarrow ((1(23))4)$ fixes the exact sign of $U$ in (15) and immediately yields the projected bond matrix of sym-04, §3:

$$
H_a := B_{(12)(34)}^* (\mathbf S_2 \cdot \mathbf S_3) B_{(12)(34)}
= U \operatorname{diag}\!\bigl(-\tfrac{3}{4},\, \tfrac{1}{4}\bigr) U^{\mathsf T}
= \begin{pmatrix} 0 & \tfrac{\sqrt{3}}{4} \\[2pt] \tfrac{\sqrt{3}}{4} & -\tfrac{1}{2} \end{pmatrix}.
\tag{16}
$$

> [!question] Predict before reading on
> Why does swapping $(1(23))4$ to the non-planar pair ordering $(23)(14)$ flip the sign of the second column of $U$ (turning the reflection $U$ with $\det U = -1$ into a rotation with $\det = +1$), while leaving $H_a = U\operatorname{diag}(-\tfrac34, \tfrac14)U^{\mathsf T}$ unchanged?
>
> > [!success]- Answer
> > Moving spin $1$ past the coupled pair $(23)$ applies a swap phase $(-1)^{j_{23}}$ ($+1$ on $j_{23}=0$, $-1$ on $j_{23}=1$), multiplying column $2$ of $U$ by $-1$. Because $H_a = U D U^{\mathsf T}$ is invariant under right-multiplying $U$ by any diagonal sign matrix $\operatorname{diag}(\pm 1, \pm 1)$, $H_a$ is unchanged, while $U$ itself is fixed uniquely once the planar tree $((1(23))4)$ is specified.

**Specialising to the maximal torus $U(1)$ — bridge to sym-03.** Restricting from $SU(2)$ to its Abelian maximal torus $T = \{e^{-i\phi S^z}\} \cong U(1)$ collapses every irrep to $d_q = 1$. Every piece of the non-Abelian machinery simplifies at once:

- Fusion (2) reduces to scalar charge addition $m_1 + m_2 = M$ with trivial CG coefficient $1$.
- For bosonic (non-graded) charges, the associator (14) is trivial ($F = 1$): all parenthesised trees coincide.
- The weighted inner product (13) collapses to the ordinary Euclidean Frobenius product ($G = I$).

That $d_q = 1$ specialisation is audited in full library detail in sym-03 ([[docs/sym/03-abelian-block-sparse.md]]), where blocks are ordinary dense matrices protected by directional flux conservation. What $U(1)$ gives up is protection *across* $S^z$ sectors: the $2j+1$ degenerate partners of a single $SU(2)$ multiplet carry distinct $S^z$ eigenvalues and therefore sit in separate Abelian blocks with independent roundoff and truncation decisions, so a multiplet can still be sliced apart by dense SVD (nla-02, §5.1)—the defect closed structurally when the full $d_q > 1$ stack is lifted in sym-04.

## 6. Checks

`checks/sym/02-cg-and-recoupling.jl` uses only `LinearAlgebra` and `Printf` (no external symmetry library); its transcript is `checks/output/sym/02-cg-and-recoupling.txt`.

```bash
julia --project=checks checks/sym/02-cg-and-recoupling.jl > checks/output/sym/02-cg-and-recoupling.txt 2>&1
```

- §1 cross-checks the ladder recurrence (8)–(9) against an independent exact `Rational{BigInt}` Racah-formula oracle across $7$ sampled tensor products from $(\tfrac{1}{2},\tfrac{1}{2})$ through $(3,3)$: max oracle discrepancy $5.22\times 10^{-15}$, unitarity error $1.63\times 10^{-14}$, and intertwining error $2.41\times 10^{-14}$. It then tracks plain `Float64` ladder instability on the $M = 0$ column across $(j_1=j_2, J) \in \{(3,2), (10,6), (20,12), (30,18), (50,30)\}$ (max errors $3.89\times 10^{-16}$, $5.55\times 10^{-14}$, $7.02\times 10^{-10}$, $1.18\times 10^{-6}$, $7.74\times 10^{1}$ with column norm $225.9327$). At $j_1 = j_2 = 50, J = 30, M = 0$ with $m_1 = m_2 = 0$ (exact value $-1.149856561366\times 10^{-1}$), plain `Float64` ladder fails completely ($-4.908608\times 10^{1}$, error $4.90\times 10^{1}$) and naive `Float64` Racah loses eight digits ($1.46\times 10^{-8}$), whereas two-pass MGS re-orthogonalised ladder lowering ($4.16\times 10^{-17}$; full column max error $1.67\times 10^{-16}$) and the Schulten–Gordon inward recurrence ($2.78\times 10^{-17}$; full column max error $5.55\times 10^{-17}$) both recover full precision. Odd-$j$ full-column Schulten–Gordon checks confirm the diagonal sign $d(m) = 2j(j+1)-2m^2-J(J+1)$ to $0.00\text{e+00}$ at $(3, 2)$ and $6.94\times 10^{-17}$ at $(51, 30)$.
- §2 confirms $V_{1/2}\otimes V_{1/2} = \Lambda^2 \oplus \operatorname{Sym}^2$ to $0.000\text{e+00}$, verifies the singlet closed form (10) across $j = 0, \dots, 5$ to $1.11\times 10^{-16}$, and checks the weight-difference multiplicities (7) and operator counts $\dim\operatorname{End}_G$ vs. $\dim\operatorname{End}_T$ for $L = 2, 4, 6, 8$ ($L=4$: $14$ vs. $70$; $L=8$: $1430$ vs. $12870$).
- §3 constructs two nontrivial $SU(2)$-invariant operators $S$ and $T$ (both non-Hermitian: $\|S - S^*\| = 1.469694$, $\|T - T^*\| = 1.224745$) directly from $16$-dimensional spin operators on $V_{1/2}^{\otimes 4}$, extracts their reduced blocks $S_q, T_q$ via the full $16\times 16$ CG isometries ($\|W^*W - I\| = 1.49\times 10^{-15}$, invariance error $3.55\times 10^{-16}$, Schur block-diagonalisation error $4.62\times 10^{-16}$), and verifies the weighted trace identity (13) (`-3.4200000000` vs. `-3.4200000000`, error $5.33\times 10^{-15}$, versus unweighted `-1.7175000000`, discrepancy $1.702500$, and omitted-adjoint $\operatorname{Tr}(ST) = -4.3200000000$). It then confirms $\|B_{(12)(34)}^{\mathsf T} B_{(((12)3)4)} - I\| = 4.58\times 10^{-16}$, reproduces the $6j$ matrix $U = F^{1/2,1/2,1/2}_{1/2}$ of (15) to $4.00\times 10^{-16}$, verifies $H_a = U\operatorname{diag}(-\tfrac{3}{4}, \tfrac{1}{4})U^{\mathsf T}$ (16) to $4.23\times 10^{-16}$, and cross-checks fusion-tree $F$-matrices directly against an independent exact `Rational{BigInt}` Racah $6j$ evaluator for both $F^{1/2,1/2,1/2}_{1/2}$ ($1.92\times 10^{-16}$) and the nontrivial $3\times 3$ spin-$1$ matrix $F^{1,1,1}_1$ ($4.19\times 10^{-16}$, unitarity $7.80\times 10^{-16}$).

## 7. Summary

- Tensor products of $SU(2)$ irreps decompose unitarily and multiplicity-freely into $\bigoplus_{J=|j_1-j_2|}^{j_1+j_2} V_J$ via isometric splitting/fusion intertwiners $\iota_J, \pi_J = \iota_J^*$ satisfying (3).
- Multiplicity-freeness leaves a $\prod_J U(1)$ phase gauge fixed uniquely by Condon–Shortley (6) for ordered pairs; groups with outer multiplicity (such as $SU(3)$) widen the gauge to $U(m)$.
- Multiplicities follow from weight differences $d(J) - d(J+1)$ (7); the plain `Float64` ladder recurrence (8)–(9) is accurate only at small $j$ ($j \lesssim 10$) and blows up at large $j$ without re-orthogonalisation against $J' > J$, so large-$j$ CG evaluation requires exact rationals, re-orthogonalised lowering, or inward recurrences (Schulten–Gordon) rather than floating-point alternating Racah sums or plain lowering.
- Schur's lemma gives the reduced-block form $T = \bigoplus_q T_q \otimes I_{V_q}$ (12) and forces the $d_q$-weighted Frobenius inner product $\operatorname{Tr}(S^* T) = \sum_q d_q\operatorname{Tr}_{M_q}(S_q^* T_q)$ (13).
- Distinct fusion trees are orthonormal bases of $M_q$ linked by unitary $6j$ recoupling matrices (14); on four spins-$\tfrac{1}{2}$ in planar order $(12)(34) \leftrightarrow ((1(23))4)$, this fixes $U = \frac{1}{2}\begin{pmatrix}-1&\sqrt{3}\\\sqrt{3}&1\end{pmatrix}$ and gives $H_a = U\operatorname{diag}(-\tfrac34,\tfrac14)U^{\mathsf T}$ (16).
- Restricting to the maximal torus $U(1)$ sets $d_q = 1$, giving the Euclidean block-sparse algebra audited in sym-03.

---

**Links:** [[docs/sym/01-lie-algebras-and-irreps.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/sym/04-nonabelian-sweep-stack.md]] · [[docs/nla/02-svd.md]] · [[docs/nla/04-hermitian.md]]
