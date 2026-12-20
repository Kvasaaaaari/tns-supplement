---
title: "QR factorization and Householder reflectors"
tags:
  - numerical-linear-algebra
  - method/qr
  - method/householder
  - track/nla
source: "Trefethen & Bau, Numerical Linear Algebra, Lectures 7–10 and 16"
status: final
sr: passed
sr_basis: "6735e42@docs/01-qr-householder.md"
series: "TNs supplement"
track: "nla"
id: "nla-01"
aliases: ["nla-01"]
requires: []
---

# QR factorization and Householder reflectors

*Track NLA, nla-01 of the numerical-linear-algebra review.*

> [!note] Where this chapter sits
> This review is a standalone study of the numerical linear algebra inside tensor-network sweep algorithms. Its core is organised by five classes of local problems that sweeps hand to dense linear algebra (§5): Hermitian eigenproblems, Hermitian positive definite (HPD) and Hermitian indefinite shifted systems, non-normal auxiliary-leg Kronecker-sum systems, and matrix exponentials. At realistic sizes none of these operators is formed explicitly: states are matrix-product states (MPS), problems are solved by projected local iterations, and dense factorisations serve as small-$N$ references.
>
> This chapter builds the orthonormal-factorization vocabulary reused throughout the review: full and reduced QR, Gram–Schmidt and its orthogonal projector $P_j$ (which becomes the Arnoldi orthogonalisation step in nla-05, §1), Householder reflectors, backward stability, and linear least squares versus the normal equations.

In MPS computations global matrices are never formed, yet QR returns in two places: orthogonal projectors build local Krylov (Arnoldi/GMRES) bases, and local QR factorisations maintain the MPS canonical gauge (detailed in §5 and tn-01). The presentation follows Lectures 7–10 and 16 of Trefethen & Bau; equation numbers in parentheses are local unless explicitly prefixed by "Trefethen–Bau".

**Notation.** $A\in\mathbb C^{m\times n}$ with $m\ge n$; $A^*=\overline A^{\mathsf T}$ is the conjugate transpose; $\|x\|_2=(x^*x)^{1/2}$ is the Euclidean norm; $e_1=(1,0,\dots,0)^{\mathsf T}$ is the first canonical basis vector of the conformal dimension; $\varepsilon_{\mathrm{mach}}$ is unit roundoff; $\kappa_2(A)=\|A\|_2\|A^{-1}\|_2$ (for square nonsingular $A$, or $\sigma_1(A)/\sigma_n(A)$ for full-column-rank rectangular $A$) is the spectral condition number.

---

## 1. QR factorization

Solving dense linear systems and least-squares problems stably requires rewriting $A$ in an orthonormal basis without squaring its condition number. A QR factorization of $A\in\mathbb C^{m\times n}$ ($m\ge n$) writes

$$
A=QR,
\qquad
Q\in\mathbb C^{m\times m},\quad Q^*Q=I_m,
\qquad
R=\begin{bmatrix}\hat R\\ 0\end{bmatrix}\in\mathbb C^{m\times n},
\tag{1}
$$

where $R$ is upper triangular. The reduced (or thin) form keeps only the first $n$ columns of $Q$ and the first $n$ rows of $R$:

$$
A=\hat Q\hat R,
\qquad
\hat Q\in\mathbb C^{m\times n},\quad \hat Q^*\hat Q=I_n,
\qquad
\hat R\in\mathbb C^{n\times n}\ \text{upper triangular}.
\tag{2}
$$

Both forms carry the same information; the reduced one is convenient when $m\gg n$.

Its geometric content is the nested sequence of column spaces:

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

This is classical Gram–Schmidt (CGS): about $2mn^2$ flops, mathematically correct, not backward stable. In CGS every inner product $r_{ij}=q_i^*a_j$ is taken against the unmodified input column $a_j$; when $a_j$ nearly lies in $\operatorname{span}\{a_1,\dots,a_{j-1}\}$, the residual vector $v_j$ is a small difference of large cancelling terms, and roundoff in the computed $q_i$ gives $v_j$ a large relative error and destroys orthogonality.

**Modified Gram–Schmidt** (MGS) computes each coefficient against the running residual $v$ and subtracts one component at a time,

$$
\begin{aligned}
v&=a_j,\\
r_{ij}&=q_i^*v, & v&\leftarrow v-r_{ij}q_i, & i&=1,\dots,j-1,\\
r_{jj}&=\|v\|_2, & q_j&=v/r_{jj},
\end{aligned}
\tag{7}
$$

The operations agree in exact arithmetic, but in floating point $v$ is orthogonalised against each *computed* $q_i$ sequentially. Orthogonality still degrades with conditioning, though far less severely than in CGS: $\|\hat Q^*\hat Q-I_n\|_2$ grows as $O(\kappa_2(A)\varepsilon_{\mathrm{mach}})$ for MGS versus $O(\kappa_2(A)^2\varepsilon_{\mathrm{mach}})$ for CGS (Trefethen–Bau, Figure 9.1). Householder QR eliminates this $\kappa_2(A)$ dependence by applying unitary triangularisation from the left instead of projecting columns onto previously computed basis vectors.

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

The two expressions agree in exact arithmetic because $q_i^*q_k=\delta_{ik}$ kills every cross term in the product. In floating point they are distinct algorithms: CGS (5) applies the single rank-$(j-1)$ subtraction $v_j=(I_m-Q_{j-1}Q_{j-1}^*)a_j$ in one shot, whereas MGS (7) applies the sequence of rank-one projections $v_j=(I_m-q_{j-1}q_{j-1}^*)\cdots(I_m-q_1q_1^*)a_j$ successively. When the input column $a_j$ is replaced by the Krylov vector $Aq_j$, this projector step $w_j = P_{j+1}(Aq_j)$ becomes the Arnoldi iteration of nla-05, §1 ([[docs/nla/05-krylov.md]]): MGS (with an optional second pass for reorthogonalisation) is how `KrylovKit` builds an orthonormal Krylov basis when $A$ is available only as a matrix–vector action and Householder reflectors cannot be applied to columns of $A$.

---

## 3. Householder reflectors

### 3.1 Reflection is twice projection

Instead of orthogonalising columns sequentially via Gram–Schmidt, Householder QR reduces $A$ to upper-triangular form by multiplying on the left with unitary reflectors $F_k$, keeping orthogonality at $O(\varepsilon_{\mathrm{mach}})$ independent of $\kappa_2(A)$. Let $v\in\mathbb C^m$ be nonzero and let $\mathcal H=\{y\in\mathbb C^m:v^*y=0\}$ be the hyperplane orthogonal to $v$. The orthogonal projection onto $\mathcal H$ is

$$
P=I-\frac{vv^*}{v^*v}.
\tag{9}
$$

Decompose $y=y_{\mathcal H}+y_v$ with $y_{\mathcal H}\in\mathcal H$ and $y_v=(v^*y/v^*v)v$; then $Py=y_{\mathcal H}$. A reflection across $\mathcal H$ keeps the component in $\mathcal H$ and reverses the normal component, $Fy=y_{\mathcal H}-y_v=2y_{\mathcal H}-y=(2P-I)y$, i.e.

$$
F=I-2\frac{vv^*}{v^*v}.
\tag{10}
$$

This is a Householder reflector. It is Hermitian and unitary:

$$
F^*=F,
\qquad
F^2=I,
\qquad
F^*F=I,
\tag{11}
$$

with eigenvalue $+1$ on the hyperplane $\mathcal H$ and $-1$ along $v$, so $\det F=-1$ (a reflection, whereas a Givens rotation has determinant $+1$).

![A Householder reflection|621](../figures/householder-reflection.png)

*Figure 1. A Householder reflection: the unsigned map $Fx=\|x\|e_1$ with normal $v=\|x\|e_1-x$; the stable choice below reverses the sign and sends $x$ to $-s\|x\|e_1$. Reproduced from Trefethen & Bau, Fig. 10.1.*

### 3.2 Zeroing a column

At step $k$ of QR we want a reflector $F\in\mathbb C^{(m-k+1)\times(m-k+1)}$ that maps the current column tail $x\in\mathbb C^{m-k+1}$ to a multiple of $e_1$:

$$
Fx=\begin{bmatrix}\|x\|\\0\\\vdots\\0\end{bmatrix}
=\|x\|e_1.
\tag{12}
$$

For numerical stability we choose $Fx=-s\|x\|e_1$ with $s=\operatorname{sign}(x_1)$: the sign picks whichever of the two reflectors moves $x$ farther, fixing the diagonal sign while yielding a valid factorization of $A$. Set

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

This is the whole step: choose $v=x+s\|x\|e_1$ and the reflection sends $x$ to $-s\|x\|e_1$.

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

When $x$ is nearly parallel to $e_1$, the second choice subtracts two nearly equal vectors, causing catastrophic cancellation in $v_1 = x_1 - s\alpha$ that destroys the relative directional accuracy of $v$ before normalisation. The first choice guarantees $\|v\|_2\ge\sqrt2\,\|x\|_2>\|x\|_2$, avoiding cancellation altogether: reflect the long way.

![The two possible reflections](../figures/householder-two-reflections.png)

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

> **Algorithm nla-01.1 (Householder QR).**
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

An algorithm is backward stable if its computed result is the exact answer to a nearby problem $A+\delta A$ with $\|\delta A\|_2/\|A\|_2 = O(\varepsilon_{\mathrm{mach}})$ (formalised in nla-03, §3). Unlike Gaussian elimination without pivoting, which can suffer exponential element growth, Householder QR is unconditionally backward stable. Let $\hat v_k$ be the computed reflector vectors, let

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

Backward stability does not make $\hat Q$ and $\hat R$ individually close to $Q$ and $R$. In Trefethen–Bau's Lecture 16 $50\times50$ experiment — constructed by multiplying a random orthogonal matrix $Q$ with a random upper-triangular matrix $R$ whose diagonal entries decay geometrically to produce a large condition number —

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
> where $C$ is a low-degree polynomial in $m, n$ (typically $O(mn)$ in worst-case bounds).

Solve accuracy is therefore set by the conditioning of $A$, which nla-03 analyses in detail.

### 4.1 Least squares versus the normal equations

For an overdetermined system $Ax\approx b$ with $A\in\mathbb C^{m\times n}$ ($m\ge n$, full column rank), forming the textbook normal equations $A^*Ax=A^*b$ squares the spectral condition number ($\kappa_2(A^*A)=\kappa_2(A)^2$) and loses up to half the working digits. Working directly on $A$ via reduced QR ($A=\hat Q\hat R$) avoids forming $A^*A$ by splitting the Euclidean residual orthogonally: since $\hat Q\hat Q^*$ projects onto $\operatorname{col}(A)$ and $I_m-\hat Q\hat Q^*$ onto $\operatorname{col}(A)^\perp$, decomposing $b=\hat Q\hat Q^*b+(I_m-\hat Q\hat Q^*)b$ gives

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

Because the second term is independent of $x$, the unique least-squares minimiser solves the upper-triangular system $\hat Rx=\hat Q^*b$, projecting $b$ orthogonally onto $\operatorname{col}(A)$. Multiplying on the left by $\hat R^*=A^*\hat Q$ recovers the normal equations $A^*Ax=A^*b$, which agree algebraically while squaring the sensitivity numerically:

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
> Solving $A^*Ax=A^*b$ via Cholesky incurs forward error governed by $\kappa_2(A)^2\varepsilon_{\mathrm{mach}}$, whereas Householder QR works directly on $A$ and stays governed by $\kappa_2(A)\varepsilon_{\mathrm{mach}}$ whenever the residual satisfies $\|b-Ax\|_2/(\|A\|_2\|x\|_2)\lesssim 1/\kappa_2(A)$ (for larger residuals, the problem's own $\kappa_2(A)^2\tan\theta$ sensitivity enters).

nla-02 (§6, for the `"recursive"` $A^*A$ SVD fallback) and nla-04 (§1 and §3, for linear solves) measure this $\kappa_2^2$ degradation directly.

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

## 5. Bridge: the local problems the review solves

Tensor-network sweeps reduce every global task to a sequence of small local problems on one or two sites (tn-01, §3). Five classes of local problem recur, and the class, not the application, decides which guarantees and which Krylov method apply (nla-05):

| class | local problem | spectral structure | Krylov method |
|---|---|---|---|
| E | $H\theta=E\theta$, $H$ Hermitian | real, variational | Lanczos |
| L+ | $(a_0 I+a_1 H)x=b$, Hermitian positive definite | real, positive | CG |
| L± | $(a_0 I+a_1 H)x=b$, Hermitian indefinite | real, both signs | MINRES (GMRES fallback) |
| L~ | $(A\otimes I+B\otimes H)x=b$, small dense non-normal $A,B$ | complex, non-normal | GMRES |
| X | $e^{-\tau H}b$, $H$ Hermitian | function of a real spectrum | Lanczos exponential |

The shifted family behind L+ and L± is

$$
A\,|x\rangle=|b\rangle,
\qquad
A=a_0\hat I+a_1\hat H=\hat I+c\bigl(\hat H-s\hat I\bigr),
\qquad
a_0=1-cs,\quad a_1=c>0,
\tag{33}
$$

with shift $s$. It arises from implicit time integrators (a trapezoid or Crank–Nicolson step has $c=\Delta\tau/2$) and from shift-and-invert spectral transformations (nla-04, §5). Because $\hat H$ is Hermitian with ground-state energy $E_0=\lambda_{\min}(\hat H)$ and spectral bandwidth $\Delta E=\lambda_{\max}(\hat H)-E_0$, the operator $A$ is Hermitian with eigenvalues $1+c(\lambda_i-s)$. When $s\le E_0$, every eigenvalue lies in $[1,1+c(\lambda_{\max}(\hat H)-s)]$, so $A$ is HPD and, at $s=E_0$,

$$
\kappa_2(A)
=
\frac{1+c(\lambda_{\max}(\hat H)-s)}{1+c(\lambda_{\min}(\hat H)-s)}
\;\xrightarrow{\,s=E_0\,}\;
1+c\,\Delta E .
\tag{34}
$$

Definiteness is not unconditional in the shift:

$$
A\ \text{is HPD}\iff s<E_0+\frac{1}{c},
\qquad
A\ \text{is singular at}\ s=E_0+\frac1c\ \text{and Hermitian indefinite above it}.
\tag{35}
$$

An adaptive shift such as the Rayleigh quotient $s=E[\psi]\ge E_0$ therefore moves the problem from class L+ to class L± as soon as $E[\psi]-E_0\ge 1/c$, with no warning from the linear solver. Even inside the HPD window, $\kappa_2(A)$ grows linearly in $c\,\Delta E$, so "nonsingular" and "well conditioned" remain distinct statements.

Class L~ couples a small dense $p\times p$ structure to $\hat H$. On each eigenvector of $\hat H$ with eigenvalue $\lambda$ the operator reduces to the $p\times p$ block $A+\lambda B$; when $A$ and $B$ are non-normal (implicit Runge–Kutta stage matrices are the standard example), the blocks have complex eigenvalues and an indefinite symmetric part in the natural coordinates even though $\hat H$ is Hermitian. Cholesky and conjugate gradients do not apply; GMRES, built on the Arnoldi projector (8), is the default. tn-01, §5.1 shows how such operators are stored as an MPO with one extra channel.

For small dense $\hat H$, Cholesky solves (33) when $s<E_0+1/c$ and Householder QR serves as the general fallback for small-$N$ references. At realistic chain lengths global matrices are never formed: $|x\rangle$ is an MPS, $\hat H$ is an MPO, and each solve runs two-site sweeps with local Krylov solves and truncated SVD retractions. The Householder principle—implicit $Q$ and orthonormal local updates—carries over directly: `ITensorMPS.orthogonalize!` delegates gauge moves to local QR via `ITensors.factorize` whenever no truncation is requested (tn-01, §2).

---

## 6. Checks

nla-01 carries no standalone Julia script in `checks/`; its quantitative statements have two traceable sources:

- **Worked $3\times 3$ example (Eqs. (21)–(24)).** Exact rational arithmetic, verifiable directly by hand: $Q^*Q=I_3$, $QR=A$, $\det Q=(-1)^2=1$, and $\det R=(-5)(-5)(-9/5)=-45=\det A$.
- **$50\times 50$ backward-stability vs. factor-error experiment (Eq. (29)).** Quoted verbatim from Trefethen & Bau, Lecture 16 (pp. 117–118), for a $50\times 50$ product $A=QR$ of a random orthogonal $Q$ and an exponentially graded upper-triangular $R$ in IEEE double precision. The $\kappa_2(A)^2$ normal-equations loss of Eq. (32) is verified numerically in `checks/nla/02-svd.jl` (nla-02, §6) and `checks/nla/03-conditioning.jl` (nla-03, §3).

---

## 7. Summary

- Full and reduced QR ($A=QR=\hat Q\hat R$) encode the nested column spaces $\operatorname{span}\{q_1,\dots,q_j\}=\operatorname{span}\{a_1,\dots,a_j\}$; with full column rank and $r_{jj}>0$ the reduced factorization is unique.
- CGS and MGS implement the same orthogonal projector $P_j=I_m-Q_{j-1}Q_{j-1}^*=\prod_{i=1}^{j-1}(I_m-q_iq_i^*)$ in exact arithmetic, but behave differently in floating point; MGS loses orthogonality at rate $O(\kappa_2(A)\varepsilon_{\mathrm{mach}})$ and reappears directly as the Arnoldi orthogonalisation step $w_j=P_{j+1}(Aq_j)$ in nla-05.
- Householder reflectors $F=I-2vv^*/(v^*v)$ with the long-way sign choice $v=x+\operatorname{sign}(x_1)\|x\|_2e_1$ satisfy $\|v\|_2\ge\sqrt2\|x\|_2$, making QR unconditionally backward stable ($\|\delta A\|_2/\|A\|_2=O(\varepsilon_{\mathrm{mach}})$) without pivoting at cost $2mn^2-\frac{2}{3}n^3$ ($4n^3/3$ square), with $Q$ applied implicitly in $O(mn)$ flops.
- Backward stability guarantees a small product residual $A-\hat Q\hat R$, not small individual factor errors $\hat Q-Q$ or $\hat R-R$.
- Reduced QR solves full-rank least squares via $\hat Rx=\hat Q^*b$ with sensitivity $\kappa_2(A)$, avoiding the $\kappa_2(A)^2$ conditioning penalty of the normal equations $A^*Ax=A^*b$.
- Five local-problem classes organise the review (E, L+, L±, L~, X). The shifted operator $I+c(H-sI)$ is HPD only for $s<E_0+1/c$ (with $\kappa_2=1+c\Delta E$ at $s=E_0$), while auxiliary-leg Kronecker sums with non-normal $A,B$ have complex spectra; the Householder principle survives locally via QR-based `orthogonalize!`.

Next: [[docs/nla/02-svd.md]] (singular values, Eckart–Young, and MPS truncation), then [[docs/nla/05-krylov.md]] (where the projector $P_j$ drives Arnoldi and GMRES). Index: [[000_Index_MOC.md]].

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §5: `ITensorMPS 0.4.2`, `src/abstractmps.jl:1609-1659`
- §5: `ITensors 0.9.32`, `src/tensor_operations/matrix_decomposition.jl:572-589, 761-877`

---

## References and figure credits

- L. N. Trefethen and D. Bau III, *Numerical Linear Algebra*, SIAM, 1997, Lectures 7–10 and 16; Figures 1–2 reproduce their Figs. 10.1–10.2.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., 2013, §5.1–5.3 (Householder QR and its stability).
- LAPACK `geqrf` (Householder QR) and `ormqr` (implicit $Q$).
- Package source anchors: `ITensors 0.9.32` (`src/tensor_operations/matrix_decomposition.jl:572-589,761-877`); `ITensorMPS 0.4.2` (`src/abstractmps.jl:1609-1659`).
