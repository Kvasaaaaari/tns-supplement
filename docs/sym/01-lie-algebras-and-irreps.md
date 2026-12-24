---
title: "Lie algebras and finite-dimensional irreducible representations"
tags:
  - numerical-linear-algebra
  - concept/symmetry
  - concept/lie-algebra
  - concept/representation-theory
  - track/sym
source: "Hall (2015), Lie Groups, Lie Algebras, and Representations; Georgi (1999); Sakurai & Napolitano (2020)"
status: draft
sr: passed
series: "TNs supplement"
track: "sym"
id: "sym-01"
aliases: ["sym-01"]
requires: ["nla-04"]
---

*Track Sym, sym-01 — Finite-dimensional representation theory of $U(1)$ and $SU(2)$ built directly from elementary calculus and finite-dimensional linear algebra. No tensor-network machinery appears here: this note establishes the Lie algebra, ladder classification, many-body coproduct, connectedness criterion, and quadratic Casimir consumed by sym-02, sym-03, and sym-04.*

> [!note] Where this chapter sits
> nla-04 (§1, §3) showed that a Hermitian operator commuting with a symmetry block-diagonalises into invariant subspaces. To turn continuous spin symmetry into block-sparse tensor storage, we first classify all finite-dimensional unitary representations of $U(1)$ and $SU(2)$ and fix the conventions that carry forward into sym-02 (Clebsch–Gordan recoupling and the reduced metric) and sym-04 (non-Abelian sweep solvers). Scope is strictly finite-dimensional bosonic $U(1)$ and $SU(2)$.

# Lie algebras and finite-dimensional irreducible representations

## 1. From Lie groups to tangent spaces

A matrix Lie group is a closed subgroup $G \subset GL(n, \mathbb C)$ that is simultaneously a smooth manifold. The two continuous symmetry groups used throughout this supplement are the Abelian circle group $U(1) = \{e^{i\phi} : \phi \in \mathbb R\}$ and the special unitary group of $2\times 2$ matrices,

$$
SU(2) = \bigl\{g \in \mathbb C^{2\times 2} : g^* g = I_2,\;\det g = 1\bigr\}.
\tag{1}
$$

Rather than solving nonlinear group constraints directly, representation theory linearises $G$ at the identity $I$. Let $g(t) \in SU(2)$ be a smooth curve with $g(0) = I_2$ and velocity $X := g'(0) \in \mathbb C^{2\times 2}$. Differentiating the unitarity condition $g(t)^* g(t) = I_2$ at $t = 0$ by the product rule yields

$$
X^* + X = 0 \qquad (\text{skew-Hermitian}),
\tag{2}
$$

and differentiating $\det g(t) = 1$ at $t = 0$ via Jacobi's formula $\left.\frac{d}{dt}\right|_{t=0}\det g(t) = \operatorname{tr}(g'(0))$ yields

$$
\operatorname{tr}(X) = 0 \qquad (\text{traceless}).
\tag{3}
$$

Conversely, for any $X \in \mathbb C^{2\times 2}$ satisfying (2) and (3), the matrix exponential $g(t) = \exp(tX)$ satisfies $g(t)^* g(t) = \exp(tX^*)\exp(tX) = \exp(-tX)\exp(tX) = I_2$ and $\det\exp(tX) = \exp(t\operatorname{tr}X) = 1$, so $g(t) \in SU(2)$ for all $t \in \mathbb R$. The tangent space at the identity is therefore the real three-dimensional vector space

$$
\mathfrak{su}(2) = \bigl\{X \in \mathbb C^{2\times 2} : X^* = -X,\;\operatorname{tr}X = 0\bigr\}.
\tag{4}
$$

**Reconciling mathematics and physics conventions.** Two bases of $\mathfrak{su}(2)$ appear in the literature, differing by a factor of $i$:

| convention | basis generators | Hermiticity | group element | commutator |
|---|---|---|---|---|
| mathematics (skew-Hermitian) | $X_a = -\tfrac{i}{2}\sigma_a$ | $X_a^* = -X_a$ | $g(\boldsymbol\theta) = \exp(\theta^a X_a)$ | $[X_a, X_b] = \varepsilon_{abc} X_c$ |
| physics (Hermitian) | $S_a = i X_a = \tfrac{1}{2}\sigma_a$ | $S_a^* = S_a$ | $g(\boldsymbol\theta) = \exp(-i\theta^a S_a)$ | $[S_a, S_b] = i\varepsilon_{abc} S_c$ |

Here $\sigma_x = \begin{pmatrix}0&1\\1&0\end{pmatrix}$, $\sigma_y = \begin{pmatrix}0&-i\\i&0\end{pmatrix}$, $\sigma_z = \begin{pmatrix}1&0\\0&-1\end{pmatrix}$ are the Pauli matrices and $\varepsilon_{abc}$ is the Levi-Civita symbol ($\varepsilon_{123} = +1$). Note that $S_a$ is not itself in $\mathfrak{su}(2)$ as a real vector space—$-iS_a \in \mathfrak{su}(2)$—but working with Hermitian $S_a$ lets us apply the finite-dimensional spectral theorem of nla-04, §1 directly to spin observables. Throughout Track Sym we write Hermitian spin generators $S^a \in \{S^x, S^y, S^z\}$ with $[S^a, S^b] = i\varepsilon_{abc} S^c$ and real rotation angles $\boldsymbol\theta \in \mathbb R^3$ in $U(\boldsymbol\theta) = \exp(-i\boldsymbol\theta\cdot\mathbf S)$.

For $U(1)$, differentiating $|e^{i\phi(t)}|^2 = 1$ at $t=0$ gives the one-dimensional real tangent space $\mathfrak{u}(1) = i\mathbb R$, with skew-Hermitian generator $X = -i$ and Hermitian charge $Q = iX = 1$.

## 2. The commutator as first-order non-commutativity

A Lie algebra is more than a tangent vector space: group multiplication induces a bilinear bracket capturing the failure of group elements to commute. For small $\varepsilon$ and any $X, Y \in \mathfrak g$, expanding the matrix exponential product $\exp(\varepsilon X)\exp(\varepsilon Y)$ through second order gives the leading Baker–Campbell–Hausdorff (BCH) relation

$$
\log\!\bigl(e^{\varepsilon X} e^{\varepsilon Y}\bigr) = \varepsilon(X + Y) + \frac{\varepsilon^2}{2}[X, Y] + O(\varepsilon^3),
\qquad
[X, Y] := XY - YX.
\tag{5}
$$

Two algebraic identities follow directly from the group structure:

1. **Closure ($[X, Y] \in \mathfrak g$).** For fixed $Y \in \mathfrak g$ and $g(t) = e^{tX} \in G$, the conjugate curve $h(t) = g(t)\,e^{sY}\,g(t)^{-1}$ stays inside $G$. Differentiating at $s = 0$ gives $g(t) Y g(t)^{-1} \in \mathfrak g$ for all $t$, and differentiating again at $t = 0$ yields $\left.\frac{d}{dt}\right|_{t=0} e^{tX} Y e^{-tX} = XY - YX = [X, Y] \in \mathfrak g$.
2. **Jacobi identity.** Because matrix multiplication is associative, expanding the cyclic sum cancels pairwise:

$$
[X, [Y, Z]] + [Y, [Z, X]] + [Z, [X, Y]] = 0.
\tag{6}
$$

**Abelian vs. non-Abelian contrast.** For $\mathfrak{u}(1) = i\mathbb R$, every pair of elements commutes: $[X, Y] = 0$, so all higher BCH terms vanish identically and $e^{tX} e^{sY} = e^{tX + sY}$. Charges simply add, which is why Abelian symmetry reduces to scalar flux arithmetic in sym-03. For $\mathfrak{su}(2)$, $[X_1, X_2] = X_3 \ne 0$: rotations around distinct axes fail to commute at $O(\varepsilon^2)$, and representations must preserve the full non-Abelian bracket (5)–(6).

## 3. Complexification and highest-weight classification

A **finite-dimensional unitary representation** of $G$ on a Hilbert space $V$ ($\dim V < \infty$) is a smooth group homomorphism $\rho : G \to U(V)$. Its differential $d\rho(X) := \left.\frac{d}{dt}\right|_{t=0}\rho(e^{tX})$ is a real-linear Lie-algebra homomorphism satisfying $d\rho([X,Y]) = [d\rho(X), d\rho(Y)]$ and $d\rho(X)^* = -d\rho(X)$. Writing Hermitian representatives $S^a := i\,d\rho(X_a)$ gives three Hermitian matrices on $V$ satisfying $[S^a, S^b] = i\varepsilon_{abc} S^c$.

Because $V$ is a complex vector space, $d\rho$ extends $\mathbb C$-linearly to the **complexification** $\mathfrak{su}(2)_{\mathbb C} := \mathfrak{su}(2) \otimes_{\mathbb R} \mathbb C = \mathfrak{sl}_2(\mathbb C)$ (all traceless $2\times 2$ complex matrices). Introducing the ladder operators $S^\pm := S^x \pm i S^y$ (satisfying $(S^+)^* = S^-$) transforms the commutation relations into the Cartan–Weyl form

$$
[S^z, S^\pm] = \pm S^\pm,
\qquad
[S^+, S^-] = 2 S^z.
\tag{7}
$$

A representation $(\rho, V)$ is **irreducible** (an *irrep*) if $V \ne \{0\}$ has no proper nonzero invariant subspace. Every finite-dimensional unitary representation of $SU(2)$ decomposes orthogonally into irreps (if $W \subset V$ is $G$-invariant, unitarity makes $W^\perp$ $G$-invariant as well). The complete classification of finite-dimensional irreps of $\mathfrak{su}(2)$ requires only six elementary steps of finite-dimensional linear algebra:

1. **Existence of a highest weight.** Since $S^z$ is Hermitian on finite-dimensional $V$, it is unitarily diagonalisable with real eigenvalues (nla-04, §1). Let $j := \max\sigma(S^z)$ be its largest eigenvalue and pick a unit eigenvector $|v_0\rangle \in V$ with $S^z|v_0\rangle = j|v_0\rangle$.
2. **Annihilation by $S^+$.** By (7), $S^z (S^+|v_0\rangle) = (S^+ S^z + S^+)|v_0\rangle = (j+1)S^+|v_0\rangle$. Because $j$ is maximal, $j+1$ cannot be an eigenvalue of $S^z$, so $S^+|v_0\rangle = 0$.
3. **Descending ladder.** Define $|v_k\rangle := (S^-)^k |v_0\rangle$ for $k = 0, 1, 2, \dots$. Induction using $S^z S^- = S^-(S^z - I)$ gives $S^z |v_k\rangle = (j - k)|v_k\rangle$. Nonzero $|v_k\rangle$ belong to distinct eigenvalues of Hermitian $S^z$ and are therefore mutually orthogonal.
4. **Action of $S^+$ and squared norms.** We claim by induction on $k \ge 1$ that $S^+|v_k\rangle = k(2j - k + 1)|v_{k-1}\rangle$. For $k = 1$, $S^+|v_1\rangle = (S^- S^+ + 2 S^z)|v_0\rangle = 2j|v_0\rangle$. Assuming the claim for $k$,

$$
S^+|v_{k+1}\rangle = (S^- S^+ + 2 S^z)|v_k\rangle = \bigl(k(2j - k + 1) + 2(j - k)\bigr)|v_k\rangle = (k+1)(2j - k)|v_k\rangle.
\tag{8}
$$

   Taking the inner product with $|v_k\rangle$ and using $(S^-)^* = S^+$ yields the norm recurrence

$$
\bigl\||v_k\rangle\bigr\|_2^2 = \langle v_{k-1} | S^+ S^- | v_{k-1}\rangle = k(2j - k + 1)\,\bigl\||v_{k-1}\rangle\bigr\|_2^2.
\tag{9}
$$

5. **Quantisation of $j$.** Because $\dim V < \infty$ and nonzero $|v_k\rangle$ are mutually orthogonal, there exists a least integer $n \ge 0$ such that $|v_n\rangle \ne 0$ and $|v_{n+1}\rangle = S^-|v_n\rangle = 0$. Setting $k = n + 1$ in (9) gives $0 = (n+1)(2j - n)\||v_n\rangle\|_2^2$. Since $n+1 > 0$ and $|v_n\rangle \ne 0$, we must have

$$
j = \frac{n}{2} \in \frac{1}{2}\mathbb Z_{\ge 0} = \Bigl\{0,\;\tfrac{1}{2},\;1,\;\tfrac{3}{2},\;2,\;\dots\Bigr\},
\qquad
d_j := \dim V_j = n + 1 = 2j + 1.
\tag{10}
$$

6. **Canonical orthonormal basis and uniqueness.** Normalising $|j, m\rangle := |v_{j-m}\rangle / \||v_{j-m}\rangle\|_2$ for $m = j, j-1, \dots, -j$ fixes the matrix elements completely (with the standard Condon–Shortley choice of nonnegative ladder entries):

$$
S^z|j,m\rangle = m|j,m\rangle,
\qquad
S^\pm|j,m\rangle = \sqrt{j(j+1) - m(m\pm 1)}\,|j, m\pm 1\rangle.
\tag{11}
$$

   The span $V_j = \operatorname{span}\{|j,m\rangle\}_{m=-j}^j$ is closed under $S^z, S^+, S^-$, hence under all of $\mathfrak{su}(2)$. Moreover $V_j$ is irreducible: any nonzero invariant subspace $W \subset V_j$ contains an $S^z$-eigenvector $|j,m\rangle$, acting with $(S^+)^{j-m}$ reaches $|j,j\rangle \in W$, and acting with $S^-$ regenerates all of $V_j$. Conversely, any irrep of highest weight $j$ carries the exact same matrix elements (11) and is therefore unitarily isomorphic to $V_j$. Because $SU(2)$ is simply connected, every Lie-algebra irrep integrates uniquely to a group irrep of $SU(2)$.

> [!question] Predict before reading on
> Why can a small $SU(2)$-invariant perturbation never lift the $(2j+1)$-fold degeneracy of an energy multiplet $V_j$, even though dense numerical SVD can split degenerate singular values (nla-02, §5.1)?
>
> > [!success]- Answer
> > Every **eigenspace** of an $SU(2)$-commuting operator $H$ is $SU(2)$-invariant and therefore decomposes as a direct sum of complete multiplets $V_j$ of discrete dimension $d_j = 2j+1$ (10); by Schur's lemma (sym-02, §5), $H$ acts as a scalar on each $V_j$ copy, so an $SU(2)$-invariant perturbation can shift a multiplet's eigenvalue (or mix isomorphic copies of $V_j$) but cannot split a single $V_j$. Dense SVD can still slice a multiplet both because floating-point roundoff perturbs the operator *outside* the $SU(2)$-invariant subspace and—even in exact arithmetic—whenever a rank cap cuts inside a degenerate multiplet (nla-02, §5.1).

For Abelian $U(1)$, every commutator vanishes, so commuting Hermitian generator $Q$ diagonalises into one-dimensional eigenspaces: all irreps of $U(1)$ are one-dimensional, $\rho_q(e^{i\phi}) = e^{iq\phi}$ ($q \in \mathbb Z$), with $d_q = 1$.

**Dual representations and the Frobenius–Schur indicator.** Reversing an arrow (bending a tensor leg from incoming to outgoing) replaces an irrep $(\rho_j, V_j)$ with its **dual (contragredient) representation** $\rho_j^*(g) := \rho_j(g^{-1})^{\mathsf T} = \overline{\rho_j(g)}$ (for unitary $\rho_j$), whose Lie-algebra generators act as $d\rho_j^*(S^a) = -(S^a)^{\mathsf T} = -\overline{S^a}$. Every $SU(2)$ irrep is self-dual ($V_j^* \cong V_j$) via the canonical unitary intertwiner $\varepsilon^{(j)} : V_j \xrightarrow{\sim} V_j^*$ with matrix elements

$$
\varepsilon^{(j)}_{m, m'} := (-1)^{j - m}\,\delta_{m, -m'},
\qquad
\varepsilon^{(j)}\,\bigl(-\overline{S^a}\bigr)\,(\varepsilon^{(j)})^{-1} = S^a \quad (a = x, y, z).
$$

Crucially, $\varepsilon^{(j)}$ is symmetric for integer spins and skew-symmetric for half-integer spins:

$$
\bigl(\varepsilon^{(j)}\bigr)^{\mathsf T} = (-1)^{2j}\,\varepsilon^{(j)},
\qquad
\bigl(\varepsilon^{(j)}\bigr)^2 = (-1)^{2j}\,I_{2j+1}.
$$

The sign $\chi_{\mathrm{FS}}(j) := (-1)^{2j} \in \{+1, -1\}$ is the **Frobenius–Schur indicator** ($+1$, orthogonal/real for integer $j$; $-1$, symplectic/pseudoreal for half-integer $j$). Bending a half-integer leg twice therefore introduces an intrinsic $-1$ phase that never appears on integer bonds—one of the key library-convention checks in sym-04, §8.

## 4. Many-body coproduct, connectedness, and the quadratic Casimir

On a composite quantum system with two subsystems carrying representations $(\rho_1, V_1)$ and $(\rho_2, V_2)$, the global group symmetry acts diagonally via the **tensor-product representation**

$$
(\rho_1 \otimes \rho_2)(g) := \rho_1(g) \otimes \rho_2(g), \qquad g \in G.
\tag{12}
$$

To find the induced action of the Lie algebra, set $g(t) = e^{tX}$ and differentiate at $t = 0$ by the Leibniz rule:

$$
\left.\frac{d}{dt}\right|_{t=0}\bigl(\rho_1(e^{tX}) \otimes \rho_2(e^{tX})\bigr)
= d\rho_1(X) \otimes I_{V_2} + I_{V_1} \otimes d\rho_2(X)
=: (\rho_1 \otimes \rho_2)(\Delta(X)).
\tag{13}
$$

The linear map $\Delta(X) := X \otimes 1 + 1 \otimes X$ is the **coproduct** (comultiplication) of the Lie algebra. It is a Lie-algebra homomorphism, $[\Delta(X), \Delta(Y)] = \Delta([X, Y])$, because cross-site operators commute: $[X\otimes I, I\otimes Y] = 0$. Iterating (13) across an $L$-site spin chain produces the total spin generators

$$
\Delta^{(L)}(S^a) = \sum_{i=1}^L S_i^a,
\qquad
S_i^a := I^{\otimes (i-1)} \otimes S^a \otimes I^{\otimes (L-i)},
\tag{14}
$$

which exponentiate back to the global product rotation $U(\boldsymbol\theta) = \bigotimes_{i=1}^L e^{-i\boldsymbol\theta\cdot\mathbf S_i} = \exp\!\bigl(-i\boldsymbol\theta\cdot\Delta^{(L)}(\mathbf S)\bigr)$.

**Connectedness and global invariance.** An operator $H$ on $V_1 \otimes \cdots \otimes V_L$ is globally $G$-invariant if $U(g) H U(g)^* = H$ for all $g \in G$. Differentiating along $g(t) = e^{tX}$ gives the infinitesimal condition $[H, d\rho(X)] = 0$ for all $X \in \mathfrak g$. Conversely, if $[H, d\rho(X)] = 0$, then $e^{t\,d\rho(X)} H e^{-t\,d\rho(X)} = H$ for all $t \in \mathbb R$ by power-series expansion of the exponential. Because $SU(2)$ is **connected** (in fact, every $g \in SU(2)$ is of the form $\exp(X)$ for some $X \in \mathfrak{su}(2)$), infinitesimal commutation $[H, \Delta^{(L)}(S^a)] = 0$ ($a = x, y, z$) is **necessary and sufficient** for global $SU(2)$-invariance.

**Disconnected counterexample ($O(2)$ vs. $SO(2)$).** Connectedness cannot be omitted. The orthogonal group $O(2) \cong U(1) \rtimes \mathbb Z_2$ has two connected components—the identity component $SO(2) \cong U(1)$ generated by $S^z_{\mathrm{tot}} = \Delta^{(L)}(S^z)$ via $U(\phi) = \exp(-i\phi S^z_{\mathrm{tot}})$ (equivalently with integer $U(1)$ charge $2 S^z_{\mathrm{tot}}$, or period $\phi \in [0, 4\pi)$ on odd $L$ where $U(2\pi) = -I$), and the reflection component containing the unitary global spin flip $F := \bigotimes_{i=1}^L (2 S_i^x) = \bigotimes_{i=1}^L \sigma_i^x$ (satisfying $F^* F = I$, $F^2 = I$, and $F\,U(\phi)\,F^* = U(-\phi)$)—that share the same Lie algebra $\mathfrak{so}(2) \cong \mathfrak{u}(1)$. On $L = 3$ spins-$\tfrac{1}{2}$, the total magnetisation

$$
H := S^z_{\mathrm{tot}} = \Delta^{(3)}(S^z) = \sum_{i=1}^3 S_i^z
\tag{15}
$$

commutes identically with the Lie-algebra generator ($[H, \Delta^{(3)}(S^z)] = 0$) and is invariant under the entire identity component $SO(2) \cong U(1)$ ($U(\phi) H U(\phi)^* = H$ for all $\phi \in \mathbb R$). Yet under the unitary reflection $F \in O(2) \setminus SO(2)$, conjugation flips $S_i^z \mapsto -S_i^z$, giving $F H F^* = -H \ne H$, with $\|F H F^* - H\|_F = 2\|H\|_F = 2\sqrt{6}$. Commuting with the Lie algebra certifies invariance only under the identity component $G_0$.

**Universal enveloping algebra and quadratic Casimir.** Products of Lie-algebra elements such as $(S^x)^2$ do not lie in $\mathfrak g$ itself; they live in the **universal enveloping algebra** $U(\mathfrak g)$, the associative algebra of non-commutative polynomials in the generators modulo the relation $XY - YX = [X, Y]$. Inside $U(\mathfrak{su}(2))$, the **quadratic Casimir** operator

$$
S^2 := (S^x)^2 + (S^y)^2 + (S^z)^2 = S^- S^+ + S^z(S^z + I)
\tag{16}
$$

commutes with every generator: $[S^2, S^a] = 0$ for $a = x, y, z$. Evaluating (16) on the highest-weight state $|j, j\rangle$ (where $S^+|j,j\rangle = 0$ and $S^z|j,j\rangle = j|j,j\rangle$) gives $S^2|j,j\rangle = j(j+1)|j,j\rangle$. Since $S^2$ commutes with $S^-$, every state in $V_j$ carries the same eigenvalue:

$$
\left.S^2\right|_{V_j} = j(j+1)\,I_{2j+1}.
\tag{17}
$$

Because $j \mapsto j(j+1)$ is strictly increasing for $j \ge 0$, the eigenvalues of the total Casimir $\Delta^{(L)}(S)^2$ separate inequivalent total-spin sectors cleanly in any composite space—giving the basis-independent projector used throughout sym-02 and sym-04 (and justifying the block-diagonal structure of nla-04, §3 on Hermitian Hamiltonians satisfying $[H, \Delta^{(L)}(S^a)] = 0$).

## 5. Checks

`checks/sym/01-lie-algebras-and-irreps.jl` uses only `LinearAlgebra` and `Printf`; its transcript is `checks/output/sym/01-lie-algebras-and-irreps.txt`.

```bash
julia --project=checks checks/sym/01-lie-algebras-and-irreps.jl > checks/output/sym/01-lie-algebras-and-irreps.txt 2>&1
```

- §1 verifies the tangent-space identities (2)–(4) (`0.000e+00` skew-Hermitian, trace, commutator, and Jacobi errors), confirms $\exp(A) \in SU(2)$ to $1.64\times 10^{-16}$ in unitarity and $2.78\times 10^{-17}$ in determinant, confirms the BCH residual (5) decays with cubic log-log slope $3.000109$ across $\varepsilon \in \{10^{-1}, 10^{-2}, 10^{-3}\}$, and verifies $U(1)$ exponential additivity to $1.24\times 10^{-16}$.
- §2 builds all $11$ finite-dimensional irreps $V_j$ for $j = 0, \tfrac{1}{2}, \dots, 5$ ($d_j = 1,\dots,11$) from (11) and verifies $\mathfrak{su}(2)$ commutation to $6.59\times 10^{-15}$, Casimir identity $S^2 = j(j+1)I_{2j+1}$ (17) to $6.15\times 10^{-15}$, $[S^2, S^a] = 0$ to $3.18\times 10^{-14}$, and the dual intertwiner $\varepsilon^{(j)}_{m,m'} = (-1)^{j-m}\delta_{m,-m'}$ with Frobenius–Schur indicator $(-1)^{2j}$ across both integer and half-integer spins $j \in \{0, \tfrac{1}{2}, 1, \tfrac{3}{2}, 2\}$.
- §3 checks the Leibniz coproduct (13) by central finite difference at $h = 10^{-6}$ ($2.36\times 10^{-13}$), confirms $[H, \Delta^{(4)}(S^a)] = 0$ ($0.000\text{e+00}$) and global rotation invariance $\|U(g)HU(g)^* - H\| = 1.21\times 10^{-15}$ on the $L=4$ OBC spin-$\tfrac{1}{2}$ Heisenberg chain, and verifies the $L=3$ $O(2)$ counterexample (15): $F = \bigotimes_{i=1}^3 (2 S_i^x)$ satisfies $\|F^* F - I\| = \|F^2 - I\| = \|F U(\phi) F^* - U(-\phi)\| = 0.000\text{e+00}$, $H = S^z_{\mathrm{tot}}$ satisfies $\|[H, \Delta^{(3)}(S^z)]\| = 0.000\text{e+00}$ and $\|U(\phi) H U(\phi)^* - H\| = 8.43\times 10^{-17}$, while explicit conjugation gives $\|F H F^* + H\| = 0.000\text{e+00}$, $\|H\|_F = 2.449490$ ($\sqrt{6}$), and $\|F H F^* - H\|_F = 4.898979$ ($2\sqrt{6}$).

## 6. Summary

- Differentiating $g^*g = I$ and $\det g = 1$ at the identity gives $\mathfrak{su}(2)$ (skew-Hermitian, traceless); physics uses Hermitian generators $S_a = i X_a = \sigma_a / 2$ so that $S^a$ diagonalises by nla-04, §1.
- The commutator $[X,Y]$ is the $O(\varepsilon^2)$ BCH obstruction to group commutativity; $\mathfrak{u}(1)$ has $[X,Y]=0$ (one-dimensional additive irreps), whereas $\mathfrak{su}(2)$ is non-Abelian.
- Complexifying to $\mathfrak{sl}_2(\mathbb C)$ and descending from a highest $S^z$ weight yields all finite-dimensional irreps $V_j$ ($j \in \tfrac{1}{2}\mathbb Z_{\ge 0}$, $d_j = 2j+1$) with unique matrix elements (11).
- The Leibniz rule on tensor products produces the coproduct $\Delta(S^a) = \sum_i S_i^a$. Because $SU(2)$ is connected, $[H, \Delta(S^a)] = 0$ is equivalent to global $SU(2)$-invariance—a property that fails on disconnected $O(2) = U(1) \rtimes \mathbb Z_2$ (shown by $H = S^z_{\mathrm{tot}}$ under the unitary spin flip $F = \prod_i (2 S_i^x)$).
- The quadratic Casimir $S^2$ acts on $V_j$ as $j(j+1)I_{2j+1}$ and separates irreps cleanly inside composite spaces.

---

**Links:** [[docs/nla/04-hermitian.md]] · [[docs/sym/02-cg-and-recoupling.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/sym/04-nonabelian-sweep-stack.md]]
