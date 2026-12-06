---
title: "QR factorization and Householder reflectors"
tags:
  - numerical-linear-algebra
  - method/qr
  - method/householder
  - review/part-i
source: "Trefethen & Bau, Numerical Linear Algebra, Lectures 7–10 and 16"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "I"
chapters: "1"
---

# QR factorization and Householder reflectors

*Part I, Chapter 1 of the numerical-linear-algebra review.*

> [!note] Where this chapter sits
> This review is a standalone study of the linear-solver stack used in the imaginary-time evolution project. Two operator classes organise the whole text (synthesised in Chapter 12, [[docs/12-synthesis.md]]): a Hermitian positive definite (HPD) implicit trapezoid system and a non-normal Gauss–Legendre collocation stage system. Both are too large to form explicitly in production, where the state is a matrix-product state (MPS) and the solve proceeds by projected, iterative local steps; dense direct solves appear only as small-$N$ references.
>
> This chapter builds the orthonormal-factorization vocabulary that every later chapter reuses: full and reduced QR, Gram–Schmidt and its orthogonal projector $P_j$ (which becomes the Arnoldi orthogonalisation step in Chapter 5, §1), Householder reflectors, backward stability, and linear least squares versus the normal equations. QR and Householder reflectors share one worked example and one stability argument, so they form one chapter; Section 5 bridges to both operator classes of Part II.

Every implicit trapezoid step of the source project solves a shifted linear system (Chapter 6, §1, Eq. (1); derivation and MPS realisation in [docs/trapezoid.md](../../imaginary_time_evo/docs/trapezoid.md))

$$
(a_0\hat I+a_1\hat H)|x\rangle=|b\rangle ,
$$

where $\hat H$ is a Hermitian Hamiltonian, $c=\Delta\tau/2$ is half the imaginary-time step $\Delta\tau$, $s$ is a spectral shift (fixed to the ground-state energy $E_0$ in safe benchmarks, or updated dynamically in thermal runs), and $a_0=1-cs$, $a_1=c$. A second path in the source project solves a coupled $p$-stage Gauss–Legendre collocation system whose operator is non-normal with complex eigenvalues ([docs/spectral.md](../../imaginary_time_evo/docs/spectral.md)). For a general dense $A$, the standard backward-stable direct solver is a **QR factorization**; when $A$ is HPD, Cholesky is cheaper by a factor of four. In the production MPS calculation $\hat H$ is an MPO and the global matrix is never formed, yet the QR machinery returns in two places: orthogonal projectors drive the local Krylov (Arnoldi/GMRES) basis, and local QR factorizations maintain the MPS canonical gauge.

The presentation follows Lectures 7–10 and 16 of Trefethen & Bau; equation numbers in parentheses are local, and references such as "Trefethen–Bau (10.5)" point to the book.

**Notation.** $A\in\mathbb C^{m\times n}$ with $m\ge n$; $A^*=\overline A^{\mathsf T}$ is the conjugate transpose; $\|x\|_2=(x^*x)^{1/2}$ is the Euclidean norm; $e_1=(1,0,\dots,0)^{\mathsf T}$ is the first canonical basis vector of the conformal dimension; $\varepsilon_{\mathrm{mach}}$ is unit roundoff; $\kappa_2(A)=\|A\|_2\|A^{-1}\|_2$ (for square nonsingular $A$, or $\sigma_1(A)/\sigma_n(A)$ for full-column-rank rectangular $A$) is the spectral condition number.

---

## 1. QR factorization

A **QR factorization** of $A\in\mathbb C^{m\times n}$ ($m\ge n$) writes

$$
A=QR,
\qquad
Q\in\mathbb C^{m\times m},\quad Q^*Q=I_m,
\qquad
R=\begin{bmatrix}\hat R\\ 0\end{bmatrix}\in\mathbb C^{m\times n},
\tag{1}
$$

where $R$ is upper triangular. The **reduced** (or thin) form keeps only the first $n$ columns of $Q$ and the first $n$ rows of $R$:

$$
A=\hat Q\hat R,
\qquad
\hat Q\in\mathbb C^{m\times n},\quad \hat Q^*\hat Q=I_n,
\qquad
\hat R\in\mathbb C^{n\times n}\ \text{upper triangular}.
\tag{2}
$$

Both forms carry the same information; the reduced one is convenient when $m\gg n$.

The defining property is not the matrix equation but the nested column spaces:

$$
\operatorname{span}\{q_1,\dots,q_j\}
=
\operatorname{span}\{a_1,\dots,a_j\},
\qquad j=1,\dots,n.
\tag{3}
$$

Here $a_j$ and $q_j$ are the columns of $A$ and $Q$. Equation (3) says that the first $j$ columns of $Q$ are an orthonormal basis of the space spanned by the first $j$ columns of $A$. It immediately explains the triangular shape: for $i>j$, $a_j$ lies in $\operatorname{span}\{q_1,\dots,q_j\}$, so $q_i^*a_j=0$. Since $Q^*Q=I_m$, the factor $R$ is recovered from $A$ by

$$
R=Q^*A,
\qquad
r_{ij}=q_i^*a_j\ \ (i\le j).
\tag{4}
$$

Every $A$ with $m\ge n$ has a full QR factorization; with full column rank the reduced factorization with $r_{jj}>0$ is unique (Trefethen–Bau Theorems 7.1, 7.2). Rank deficiency only makes some $r_{jj}$ zero; (3) survives when the inclusion $\operatorname{span}\{a_1,\dots,a_j\}\subseteq\operatorname{span}\{q_1,\dots,q_j\}$ is read for degenerate columns. Fixing the diagonal signs differently simply multiplies column $j$ of $Q$ and row $j$ of $R$ by the same unit-modulus scalar $e^{i\theta_j}$.

---

## 2. Gram–Schmidt in matrix form

The constructive proof of (3) is Gram–Schmidt. Suppose $q_1,\dots,q_{j-1}$ are already orthonormal. Remove from $a_j$ its components along them:

$$
v_j=a_j-\sum_{i=1}^{j-1}(q_i^*a_j)\,q_i,
\qquad
r_{ij}=q_i^*a_j,
\qquad
r_{jj}=\|v_j\|_2,
\qquad
q_j=\frac{v_j}{r_{jj}}.
\tag{5}
$$

Then $a_j=\sum_{i=1}^{j}r_{ij}q_i$, which is column $j$ of the factorized matrix:

$$
a_j=\sum_{i=1}^{j}r_{ij}q_i,
\qquad
r_{ij}=0\ \ (i>j).
\tag{6}
$$

This is **classical Gram–Schmidt** (CGS): about $2mn^2$ flops, mathematically correct, not backward stable. In CGS every inner product $r_{ij}=q_i^*a_j$ is taken against the unmodified input column $a_j$; when $a_j$ nearly lies in $\operatorname{span}\{a_1,\dots,a_{j-1}\}$, the residual vector $v_j$ is a small difference of large cancelling terms, and roundoff in the computed $q_i$ gives $v_j$ a large relative error and destroys orthogonality.

**Modified Gram–Schmidt** (MGS) computes each coefficient against the running residual $v$ and subtracts one component at a time,

$$
\begin{aligned}
v&=a_j,\\
r_{ij}&=q_i^*v, & v&\leftarrow v-r_{ij}q_i, & i&=1,\dots,j-1,\\
r_{jj}&=\|v\|_2, & q_j&=v/r_{jj},
\end{aligned}
\tag{7}
$$

The operations agree in exact arithmetic, but in floating point $v$ is orthogonalised against each *computed* $q_i$ sequentially. MGS loses orthogonality far more slowly than CGS (Trefethen–Bau, Figure 9.1) but is still not unconditionally stable: $\|\hat Q^*\hat Q-I_n\|_2$ grows as $O(\kappa_2(A)\varepsilon_{\mathrm{mach}})$. Householder QR avoids this dependence on $\kappa_2(A)$ by using unitary transformations instead of projections onto computed basis vectors.

**Projector form and the bridge to Arnoldi.** Let $Q_{j-1}=[q_1,\dots,q_{j-1}]\in\mathbb C^{m\times(j-1)}$ collect the orthonormal columns computed so far. The orthogonal projector onto $\operatorname{span}\{q_1,\dots,q_{j-1}\}^\perp$ has two algebraically identical representations:

$$
P_j
=
I_m - Q_{j-1}Q_{j-1}^*
=
(I_m - q_{j-1}q_{j-1}^*)\cdots(I_m - q_1q_1^*),
\qquad
P_j^*=P_j,\quad P_j^2=P_j.
\tag{8}
$$

The two expressions agree in exact arithmetic because $q_i^*q_k=\delta_{ik}$ kills every cross term in the product. In floating point they are distinct algorithms: CGS (5) applies the single rank-$(j-1)$ subtraction $v_j=(I_m-Q_{j-1}Q_{j-1}^*)a_j$ in one shot, whereas MGS (7) applies the sequence of rank-one projections $v_j=(I_m-q_{j-1}q_{j-1}^*)\cdots(I_m-q_1q_1^*)a_j$ successively. When the input column $a_j$ is replaced by the Krylov vector $Aq_j$, this projector step $w_j = P_{j+1}(Aq_j)$ becomes the **Arnoldi iteration** of Chapter 5, §1 ([[docs/05-krylov.md]]): MGS (with an optional second pass for reorthogonalisation) is how `KrylovKit` builds an orthonormal Krylov basis when $A$ is available only as a matrix–vector action and Householder reflectors cannot be applied to columns of $A$.

---

## 3. Householder reflectors

### 3.1 Reflection is twice projection

Let $v\in\mathbb C^m$ be nonzero and let $\mathcal H=\{y\in\mathbb C^m:v^*y=0\}$ be the hyperplane orthogonal to $v$. The orthogonal projection onto $\mathcal H$ is

$$
P=I-\frac{vv^*}{v^*v}.
\tag{9}
$$

Decompose $y=y_{\mathcal H}+y_v$ with $y_{\mathcal H}\in\mathcal H$ and $y_v=(v^*y/v^*v)v$; then $Py=y_{\mathcal H}$. A **reflection** across $\mathcal H$ keeps the component in $\mathcal H$ and reverses the normal component, $Fy=y_{\mathcal H}-y_v=2y_{\mathcal H}-y=(2P-I)y$, i.e.

$$
F=I-2\frac{vv^*}{v^*v}.
\tag{10}
$$

This is a **Householder reflector**. It is Hermitian and unitary:

$$
F^*=F,
\qquad
F^2=I,
\qquad
F^*F=I,
\tag{11}
$$

with eigenvalue $+1$ on the hyperplane $\mathcal H$ and $-1$ along $v$; hence $\det F=-1$ — a reflection, not a rotation. (A Givens rotation, the other elementary unitary, has determinant $+1$.)

![A Householder reflection|621](figures/householder-reflection.png)

*Figure 1. A Householder reflection: the unsigned map $Fx=\|x\|e_1$ with normal $v=\|x\|e_1-x$; the stable choice below reverses the sign and sends $x$ to $-s\|x\|e_1$. Reproduced from Trefethen & Bau, Fig. 10.1.*

### 3.2 Zeroing a column

At step $k$ of QR we want a reflector $F\in\mathbb C^{(m-k+1)\times(m-k+1)}$ that maps the current column tail $x\in\mathbb C^{m-k+1}$ to a multiple of $e_1$:

$$
Fx=\begin{bmatrix}\|x\|\\0\\\vdots\\0\end{bmatrix}
=\|x\|e_1.
\tag{12}
$$

For stability the book uses $Fx=-s\|x\|e_1$ with $s=\operatorname{sign}(x_1)$: the sign selects one of the two reflectors that zero the column, fixing the sign of the diagonal entry, and both choices give a valid factorization of the same $A$. Set

$$
\alpha=\|x\|_2,
\qquad
s=\operatorname{sign}(x_1)
\quad (s=1\ \text{if }x_1=0),
\qquad
v=x+s\alpha e_1.
\tag{13}
$$

For complex $x_1\ne0$ take $s=x_1/|x_1|$, so that $s^*x_1=|x_1|$; for real $x_1$ this is the usual sign. Then two elementary identities hold:

$$
v^*v
=\|x\|^2+\alpha\bigl(s^*x_1+x_1^*s\bigr)+\alpha^2
=2\alpha^2+2\alpha|x_1|
=2\alpha\bigl(\alpha+|x_1|\bigr),
\tag{14}
$$

$$
v^*x
=\|x\|^2+\alpha s^*x_1
=\alpha^2+\alpha|x_1|
=\alpha\bigl(\alpha+|x_1|\bigr).
\tag{15}
$$

Substituting (14) and (15) into (10) gives

$$
Fx
=x-2v\,\frac{v^*x}{v^*v}
=x-\frac{2v\,\alpha(\alpha+|x_1|)}{2\alpha(\alpha+|x_1|)}
=x-v
=-s\alpha e_1.
\tag{16}
$$

This is the whole step: **choose $v=x+s\|x\|e_1$ and the reflection sends $x$ to $-s\|x\|e_1$.**

### 3.3 Why the sign is chosen this way

The two sign choices give two different hyperplanes, shown in Figure 2. With $s=\operatorname{sign}(x_1)$,

$$
\|x+s\alpha e_1\|_2^2=2\alpha\bigl(\alpha+|x_1|\bigr)
\ge 2\alpha^2,
\tag{17}
$$

whereas the opposite choice has

$$
\|x-s\alpha e_1\|_2^2=2\alpha\bigl(\alpha-|x_1|\bigr).
\tag{18}
$$

The second expression can be arbitrarily small — if $x$ is nearly parallel to $e_1$ it is a difference of nearly equal vectors — and normalising it amplifies the rounding error in $x$ (e.g. the $1/v^* v$ term). The first choice satisfies $\|v\|_2\ge\sqrt2\,\|x\|_2>\|x\|_2$, so its normalisation is harmless: reflect the long way to avoid cancellation.

![The two possible reflections](figures/householder-two-reflections.png)

*Figure 2. The two possible reflections of $x$. The stable choice is the one that moves $x$ the larger distance, i.e. the one whose normal $v=x+s\|x\|e_1$ is long. Reproduced from Trefethen & Bau, Fig. 10.2.*

### 3.4 The QR algorithm

Apply the reflectors from the left, one column at a time. At step $k$, partition the current working matrix into its leading $(k-1)$ rows and columns ($A_{11}\in\mathbb C^{(k-1)\times(k-1)}$, $A_{12}\in\mathbb C^{(k-1)\times(n-k+1)}$) and trailing $(m-k+1)$ rows ($A_{21}\in\mathbb C^{(m-k+1)\times 1}$ is the active column tail $x=A[k:m,k]$, $A_{22}\in\mathbb C^{(m-k+1)\times(n-k)}$). Build $F_k$ from $x$ as in (13) and define the $m\times m$ unitary

$$
Q_k=\begin{bmatrix}I_{k-1}&0\\0&F_k\end{bmatrix},
\qquad
Q_kA=
\begin{bmatrix}
A_{11}&A_{12}\\
F_kA_{21}&F_kA_{22}
\end{bmatrix},
\tag{19}
$$

where $F_kA_{21}=-s\|x\|e_1$ has zeros below its first entry. Columns $1,\dots,k-1$ are untouched, and their below-diagonal entries are already zero. After $n$ steps the upper triangle is $R$:

$$
R=Q_nQ_{n-1}\cdots Q_1A,
\qquad
Q=Q_1Q_2\cdots Q_n,
\qquad
A=QR.
\tag{20}
$$

The order matters: $Q^*=Q_n\cdots Q_1$, not $Q_1\cdots Q_n$. Since each $Q_k$ is Hermitian, $Q_k^*=Q_k$, but the product is not commutative.

> **Algorithm 1.1 (Householder QR).**
>
> ```
> for k = 1:n
>     x = A[k:m, k];  alpha = ||x||;  s = sign(x_1)   # s = 1 if x_1 = 0
>     v = x + s*alpha*e_1;  v /= ||v||
>     A[k:m, k:n] -= 2*v*(v' * A[k:m, k:n])          # store v, overwrite A
> end
> ```
>
> On exit the upper triangle of $A$ is $R$; the $v_k$ live in the freed lower triangle. $Q$ is never formed.

### 3.5 A worked example

Take the full-rank $3\times3$ matrix (exact rational arithmetic throughout)

$$
A=
\begin{bmatrix}
3&-3&-6\\
4&1&2\\
0&4&5
\end{bmatrix}.
\tag{21}
$$

**Step 1.** $x=(3,4,0)^{\mathsf T}$, $\alpha=5$, $s=1$, so $v=(8,4,0)^{\mathsf T}\sim(2,1,0)^{\mathsf T}$. With $\hat v=(2,1,0)^{\mathsf T}/\sqrt5$,

$$
F_1=I-2\hat v\hat v^*
=
\begin{bmatrix}
-3/5&-4/5&0\\
-4/5&3/5&0\\
0&0&1
\end{bmatrix},
\qquad
F_1A=
\begin{bmatrix}
-5&1&2\\
0&3&6\\
0&4&5
\end{bmatrix}.
\tag{22}
$$

**Step 2.** On rows $2{:}3$, $x=(3,4)^{\mathsf T}$, again $\alpha=5$ and $v\sim(2,1)^{\mathsf T}$, so

$$
F_2=
\begin{bmatrix}
-3/5&-4/5\\
-4/5&3/5
\end{bmatrix},
\qquad
F_2
\begin{bmatrix}
3&6\\
4&5
\end{bmatrix}
=
\begin{bmatrix}
-5&-38/5\\
0&-9/5
\end{bmatrix}.
\tag{23}
$$

Embedding $F_2$ as $Q_2=\operatorname{diag}(1,F_2)$ and multiplying gives $R=Q_2F_1A$ and $Q=Q_1Q_2=F_1\operatorname{diag}(1,F_2)$:

$$
R=
\begin{bmatrix}
-5&1&2\\
0&-5&-38/5\\
0&0&-9/5
\end{bmatrix},
\qquad
Q=
\begin{bmatrix}
-3/5&12/25&16/25\\
-4/5&-9/25&-12/25\\
0&-4/5&3/5
\end{bmatrix}.
\tag{24}
$$

Checks: $Q^*Q=I$, $QR=A$, $\det Q=1$ (two reflectors, each $-1$), and $\det R=(-5)(-5)(-9/5)=-45=\det A$. The negative diagonal of $R$ is not an error: the signed choice (13) produces it, and flipping column $j$ of $Q$ and row $j$ of $R$ together makes $r_{jj}>0$ without changing $A$.

### 3.6 Applying $Q$, and the cost

For a linear solve we need $Q^*b$, not $Q$. Since $Q^*=Q_n\cdots Q_1$, apply the reflectors in the order $k=1,2,\dots,n$:

$$
b\leftarrow F_kb
\quad\Longleftrightarrow\quad
b[k:m]\leftarrow b[k:m]-2v_k\bigl(v_k^*b[k:m]\bigr).
\tag{25}
$$

For $Qx=Q_1\cdots Q_nx$, apply them in reverse, $k=n,\dots,1$. Each application costs $O(mn)$ flops; $Q$ is an implicit product of $n$ rank-one reflectors, and only the vectors $v_k$ are stored. Applying $F_k$ to the trailing $(m-k+1)\times(n-k+1)$ block costs about four flops per entry; summing over $k$ with $c=n-k+1$,

$$
4\sum_{k=1}^{n}(m-k+1)(n-k+1)
=
4\sum_{c=1}^{n}c\,(m-n+c)
=
2mn^2-\frac{2}{3}n^3+O(mn).
\tag{26}
$$

For a square matrix this is $4n^3/3+O(n^2)$, the same leading term Trefethen–Bau obtain geometrically in their (10.9).

---

## 4. Stability, least squares, and what QR guarantees

Householder QR is **backward stable**. Let $\hat v_k$ be the computed reflector vectors, let

$$
\hat Q=\hat F_1\hat F_2\cdots\hat F_n,
\qquad
\hat F_k=I-2\frac{\hat v_k\hat v_k^*}{\hat v_k^*\hat v_k},
\tag{27}
$$

and let $\hat R$ be the computed upper triangle. Because each $\hat F_k$ is exactly unitary in the algebra defining $\hat Q$ and $\|v_k\|_2\ge\|x\|_2$ avoids cancellation, rounding errors are norm-preserving rather than amplified by an element-growth factor.

> [!important] Backward stability of Householder QR (Trefethen–Bau, Theorem 16.1)
> For every $A\in\mathbb C^{m\times n}$ ($m\ge n$), the exact unitary $\hat Q$ generated by the computed reflectors $\hat v_k$ and the computed upper-triangular factor $\hat R$ satisfy
>
> $$
> \hat Q\hat R=A+\delta A,
> \qquad
> \frac{\|\delta A\|_2}{\|A\|_2}
> =O(\varepsilon_{\mathrm{mach}}),
> \tag{28}
> $$
>
> with no growth factor and no pivoting.

Backward stability does **not** make $\hat Q$ and $\hat R$ individually close to $Q$ and $R$. In Trefethen–Bau's Lecture 16 $50\times50$ experiment — constructed by multiplying a random orthogonal matrix $Q$ with a random upper-triangular matrix $R$ whose diagonal entries decay geometrically to produce a large condition number —

$$
\|\hat Q-Q\|_2=8.89\times10^{-3},
\qquad
\frac{\|\hat R-R\|_2}{\|R\|_2}=7.1\times10^{-4},
\qquad
\frac{\|A-\hat Q\hat R\|_2}{\|A\|_2}=1.432\times10^{-15}.
\tag{29}
$$

The factors are off by $10^{-3}$ while their product is exact to working precision: the errors are "diabolically correlated" and cancel in $\hat Q\hat R$. Use QR where the product is what matters; do not feed the computed $R$ into a sensitivity analysis that assumes exact factors.

Solving a square system $Ax=b$ factors $A=QR$, computes $y=Q^*b$ by (25), and back-substitutes $Rx=y$. Both applying $Q^*$ and triangular back-substitution are backward stable, so the whole solve obeys:

> [!important] Linear-solve accuracy via Householder QR (Trefethen–Bau, Theorem 16.2)
> The computed solution $\hat x$ of $Ax=b$ satisfies
>
> $$
> (A+\Delta A)\hat x=b,
> \quad
> \frac{\|\Delta A\|_2}{\|A\|_2}=O(\varepsilon_{\mathrm{mach}}),
> \qquad
> \frac{\|\hat x-x\|_2}{\|x\|_2}
> \le C\,\kappa_2(A)\,\varepsilon_{\mathrm{mach}},
> \tag{30}
> $$
>
> where $C$ is a modest low-degree polynomial in $n$.

The accuracy of the solve is thus governed by the conditioning of $A$, not by the QR algorithm — which is where the discussion becomes problem-specific (Chapter 3).

### 4.1 Least squares versus the normal equations

For an overdetermined system $Ax\approx b$ with $A\in\mathbb C^{m\times n}$ ($m\ge n$, full column rank) and $b\in\mathbb C^m$, the reduced QR factorization $A=\hat Q\hat R$ turns the Euclidean residual into an orthogonal sum. Since $\hat Q\hat Q^*$ projects orthogonally onto $\operatorname{col}(A)$ and $I_m-\hat Q\hat Q^*$ onto $\operatorname{col}(A)^\perp$, decomposing $b=\hat Q\hat Q^*b+(I_m-\hat Q\hat Q^*)b$ gives

$$
\|Ax-b\|_2^2
=
\|\hat Q(\hat Rx-\hat Q^*b)-(I_m-\hat Q\hat Q^*)b\|_2^2
=
\|\hat Rx-\hat Q^*b\|_2^2+\|(I_m-\hat Q\hat Q^*)b\|_2^2,
\qquad
\hat Rx=\hat Q^*b.
\tag{31}
$$

The second term does not depend on $x$, so the unique least-squares minimiser solves the upper-triangular system $\hat Rx=\hat Q^*b$. Geometrically, $A x=\hat Q\hat Rx=\hat Q\hat Q^*b$ is the orthogonal projection of $b$ onto $\operatorname{col}(A)$.

Multiplying $\hat Rx=\hat Q^*b$ on the left by $\hat R^*=A^*\hat Q$ yields the **normal equations** $A^*Ax=A^*b$. Algebraically the two systems have the same unique solution; numerically they do not. Because the singular values of $A^*A$ are the squares of the singular values of $A$, forming $A^*A$ squares the spectral condition number:

> [!important] Normal-equations conditioning penalty
> For full-column-rank $A\in\mathbb C^{m\times n}$,
>
> $$
> A^*Ax=A^*b,
> \qquad
> \kappa_2(A^*A)=\kappa_2(A)^2.
> \tag{32}
> $$
>
> Solving $A^*Ax=A^*b$ via Cholesky incurs forward error governed by $\kappa_2(A)^2\varepsilon_{\mathrm{mach}}$ and loses up to twice as many digits as Householder QR (which works directly on $A$, with forward error governed by $\kappa_2(A)\varepsilon_{\mathrm{mach}}$ when the residual is small).

Chapters 2 (§6, for the `"recursive"` $A^*A$ SVD fallback) and 4 (§1 and §3, for linear solves) measure this $\kappa_2^2$ degradation directly.

### 4.2 The price of QR

For a square $n\times n$ matrix the leading-order costs are:

| operation | flops |
|---|---:|
| LU factorization (Gaussian elimination) | $2n^3/3$ |
| Householder QR factorization | $4n^3/3$ |
| Cholesky factorization (Hermitian positive definite) | $n^3/3$ |
| triangular solve with an existing factor | $n^2$ |

QR costs twice LU and four times Cholesky; it buys unconditional backward stability without pivoting decisions.

---

## 5. Bridge to the rest of the review

The source project generates two linear-system classes of different character (synthesised in Chapter 12, [[docs/12-synthesis.md]]). The first is the implicit trapezoid step (Chapter 6, §1, Eq. (1)):

$$
A\,|x\rangle=|b\rangle,
\qquad
A=a_0\hat I+a_1\hat H=\hat I+c\bigl(\hat H-s\hat I\bigr),
\qquad
a_0=1-cs,\quad a_1=c=\frac{\Delta\tau}{2}.
\tag{33}
$$

Because $\hat H$ is Hermitian with ground-state energy $E_0=\lambda_{\min}(\hat H)$ and spectral bandwidth $\Delta E=\lambda_{\max}(\hat H)-E_0$, the operator $A$ is Hermitian with eigenvalues $1+c(\lambda_i-s)$. When the shift satisfies $s\le E_0$, every eigenvalue lies in $[1,1+c(\lambda_{\max}(\hat H)-s)]$, so $A$ is Hermitian positive definite and, at $s=E_0$,

$$
\kappa_2(A)
=
\frac{1+c(\lambda_{\max}(\hat H)-s)}{1+c(\lambda_{\min}(\hat H)-s)}
\;\xrightarrow{\,s=E_0\,}\;
1+c\,\Delta E .
\tag{34}
$$

Well-posedness is **not** unconditional in the shift $s$. Two distinct thresholds govern (33) (Chapter 6, §2, Eq. (10) and §3, Eq. (13)):

$$
A\ \text{is HPD}\iff s<E_0+\frac{1}{c}=E_0+\frac{2}{\Delta\tau},
\qquad
|g(\lambda)|\le 1\ \text{for all}\ \lambda\ge E_0 \iff s\le E_0,
\tag{35}
$$

where $g(\lambda)=\bigl(1-c(\lambda-s)\bigr)/\bigl(1+c(\lambda-s)\bigr)$ is the trapezoid amplification factor. Fixed-$s=E_0$ benchmarks sit safely at $\lambda_{\min}(A)=1$, whereas a dynamic Rayleigh-quotient shift $s=E[\psi]>E_0$ (used in thermal METTS runs) remains positive definite only while $s<E_0+2/\Delta\tau$; at $c(s-E_0)=1$ the matrix is singular, and above it $A$ is indefinite. Even inside the HPD window, $\kappa_2(A)$ grows linearly in $c\,\Delta E$, so "nonsingular" and "well conditioned" remain distinct statements.

The second operator class in Table 2.4 is the $p$-stage Gauss–Legendre collocation system (`src/spectral.jl:455-637`, and Chapter 7, §1). Even though $\hat H$ is Hermitian, coupling $\hat H$ to the non-normal stage matrices produces a **non-normal** operator with a complex spectrum and an indefinite symmetric part in the coefficient basis. Cholesky and conjugate gradients do not apply there; GMRES (built on the Arnoldi projector (8)) is mandatory.

For a small dense $\hat H$, Cholesky is the natural solver of (33) when $s<E_0+1/c$ and Householder QR is the general fallback for both operator classes; the dense path appears in the source project only as a small-$N$ reference. At large $N$ the global matrix is never formed: $|x\rangle$ is an MPS, $\hat H$ is an MPO, and the solve is a two-site DMRG sweep of local projected problems, each solved iteratively (GMRES) and split by a truncated SVD. The Householder lesson — **implicit $Q$ and orthonormal local updates** — survives structurally: no global $Q$ is ever formed, and every gauge move uses local orthonormal factorizations via `ITensors.factorize` (`~/.julia/packages/ITensors/rRwEF/src/tensor_operations/matrix_decomposition.jl:761-877`, dispatching to `factorize_qr` at `572-589` when no truncation is requested and `ortho != "none"`, `816-817`) called by `ITensorMPS.orthogonalize!` (`~/.julia/packages/ITensorMPS/Ebt09/src/abstractmps.jl:1609-1659`, lines `1628` and `1649`) to hold the canonical gauge (Chapter 8, §2). Chapters 3–5 turn (8) and (34) into conditioning, attainable-accuracy, and Krylov language; Chapters 6–9 follow both operator classes into production; Chapters 10–12 cover eigensolvers, exponentiation/TDVP, and the synthesis.

---

## 6. Checks

Chapter 1 carries no standalone Julia script in `checks/`; its quantitative statements have two traceable sources:

- **Worked $3\times 3$ example (Eqs. (21)–(24)).** Exact rational arithmetic, verifiable directly by hand: $Q^*Q=I_3$, $QR=A$, $\det Q=(-1)^2=1$, and $\det R=(-5)(-5)(-9/5)=-45=\det A$.
- **$50\times 50$ backward-stability vs. factor-error experiment (Eq. (29)).** Quoted verbatim from Trefethen & Bau, Lecture 16 (pp. 117–118), for a $50\times 50$ product $A=QR$ of a random orthogonal $Q$ and an exponentially graded upper-triangular $R$ in IEEE double precision. The $\kappa_2(A)^2$ normal-equations loss of Eq. (32) is verified numerically in this vault in `checks/02-svd.jl` (Chapter 2, §6) and `checks/03-conditioning.jl` (Chapter 3, §3).

---

## 7. Summary

- Full and reduced QR ($A=QR=\hat Q\hat R$) encode the nested column spaces $\operatorname{span}\{q_1,\dots,q_j\}=\operatorname{span}\{a_1,\dots,a_j\}$; with full column rank and $r_{jj}>0$ the reduced factorization is unique.
- CGS and MGS implement the same orthogonal projector $P_j=I_m-Q_{j-1}Q_{j-1}^*=\prod_{i=1}^{j-1}(I_m-q_iq_i^*)$ in exact arithmetic, but behave differently in floating point; MGS loses orthogonality at rate $O(\kappa_2(A)\varepsilon_{\mathrm{mach}})$ and reappears directly as the Arnoldi orthogonalisation step $w_j=P_{j+1}(Aq_j)$ in Chapter 5.
- Householder reflectors $F=I-2vv^*/(v^*v)$ with the long-way sign choice $v=x+\operatorname{sign}(x_1)\|x\|_2e_1$ satisfy $\|v\|_2\ge\sqrt2\|x\|_2$, making QR unconditionally backward stable ($\|\delta A\|_2/\|A\|_2=O(\varepsilon_{\mathrm{mach}})$) without pivoting at cost $2mn^2-\frac{2}{3}n^3$ ($4n^3/3$ square), with $Q$ applied implicitly in $O(mn)$ flops.
- Backward stability guarantees a small product residual $A-\hat Q\hat R$, not small individual factor errors $\hat Q-Q$ or $\hat R-R$.
- Reduced QR solves full-rank least squares via $\hat Rx=\hat Q^*b$ with sensitivity $\kappa_2(A)$, avoiding the $\kappa_2(A)^2$ conditioning penalty of the normal equations $A^*Ax=A^*b$.
- In the source stack, the trapezoid operator is HPD only under the safe-shift condition $s<E_0+2/\Delta\tau$ (with $\kappa_2=1+c\Delta E$ at $s=E_0$), while the Gauss–Legendre stage operator is non-normal with complex spectrum; the Householder principle survives locally via QR-based `orthogonalize!`.

Next: [[docs/02-svd.md]] (singular values, Eckart–Young, and MPS truncation), then [[docs/05-krylov.md]] (where the projector $P_j$ drives Arnoldi and GMRES). Hub: [[000_Index_MOC.md]].

---

## References and figure credits

- L. N. Trefethen and D. Bau III, *Numerical Linear Algebra*, SIAM, 1997, Lectures 7–10 and 16; Figures 1–2 reproduce their Figs. 10.1–10.2.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., 2013, §5.1–5.3 (Householder QR and its stability).
- LAPACK `geqrf` (Householder QR) and `ormqr` (implicit $Q$).
- Installed package anchors (ITensors 0.9.32, ITensorMPS 0.4.2): `ITensors/rRwEF/src/tensor_operations/matrix_decomposition.jl:572-589,761-877`; `ITensorMPS/Ebt09/src/abstractmps.jl:1609-1659`.
- Source-project context: [docs/trapezoid.md](../../imaginary_time_evo/docs/trapezoid.md), [docs/spectral.md](../../imaginary_time_evo/docs/spectral.md), [ref/custom_linsolver.md](../../imaginary_time_evo/ref/custom_linsolver.md), [test/mps_bench/README.md](../../imaginary_time_evo/test/mps_bench/README.md), [AGENTS.md](../../imaginary_time_evo/AGENTS.md).
