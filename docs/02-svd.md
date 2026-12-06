---
title: "Singular value decomposition, truncation, and perturbation"
tags:
  - numerical-linear-algebra
  - method/svd
  - concept/eckart-young
  - concept/truncation
  - review/part-i
source: "Trefethen & Bau, Lecture 4; Golub & Van Loan, §2.4–2.6; Oseledets (2011); ITensors 0.9.32 sources"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "I"
chapters: "2"
---

# Singular value decomposition, truncation, and perturbation

*Part I, Chapter 2 of the numerical-linear-algebra review.*

> [!note] Where this chapter sits
> Chapter 1 produced an orthonormal basis by elimination: $A=QR$, with $Q$ isometric and $R$ triangular. That factorization is about *span*, not about *gain*. This chapter is about gain: the SVD gives the directions in which a matrix stretches, the factors by which it stretches them, and the optimal way to throw away the smallest of those factors. Everything the review later says about bond truncation, about Schmidt coefficients, and about discarded weight is a special case of the material below.
>
> The chapter is deliberately scoped. It states Eckart–Young precisely enough to see that it does **not** justify a truncation sweep, and it states the perturbation bounds precisely enough to see what a near-degeneracy breaks.

## 1. The factorization

For $A\in\mathbb C^{m\times n}$ there exist unitary $U\in\mathbb C^{m\times m}$, $V\in\mathbb C^{n\times n}$ and a rectangular diagonal $\Sigma\in\mathbb R^{m\times n}$ with $\sigma_1\ge\sigma_2\ge\dots\ge\sigma_{\min(m,n)}\ge0$ such that

$$
A = U\Sigma V^{*},
\qquad
\sigma_i = \Sigma_{ii}.
\tag{1}
$$

Only the first $r=\min(m,n)$ columns of $U$ and $V$ matter; with $u_i=U_{:,i}$, $v_i=V_{:,i}$,

$$
A = \sum_{i=1}^{r}\sigma_i\,u_i v_i^{*},
\qquad
Av_i=\sigma_i u_i,\qquad A^{*}u_i=\sigma_i v_i .
\tag{2}
$$

The *compact* form keeps $U_r\in\mathbb C^{m\times r}$, $\Sigma_r\in\mathbb R^{r\times r}$, $V_r\in\mathbb C^{n\times r}$; the *full* form appends orthonormal bases of the null spaces. The two are the same operator; the difference is which subspace is carried explicitly.

Three readings are used below:

- **Geometry.** $A$ maps the unit sphere to an ellipsoid whose semi-axis lengths are $\sigma_1,\dots,\sigma_r$ in the directions $u_i$, and the preimages of those axes are $v_i$. Figure 1 shows this for a $2\times2$ matrix that is positive definite but not symmetric, so that $u_i\ne v_i$.
- **Rank.** $\operatorname{rank}A$ is the number of nonzero $\sigma_i$. In floating point "nonzero" needs a threshold; §2's worked example has a computed $\sigma_3=2.4\times10^{-16}$ against $\sigma_1=8.71$, and calling that a rank-3 matrix would make $\kappa_2=3.6\times10^{16}$.
- **Subspaces.** $\operatorname{range}A=\operatorname{span}\{u_i:\sigma_i>0\}$, $\operatorname{null}A=\operatorname{span}\{v_i:\sigma_i=0\}$, and likewise for $A^{*}$ with the roles of $U$ and $V$ exchanged.

![Figure 1](figures/svd-unit-ball.png)

*Figure 1. The unit circle and its image under $B=\begin{bmatrix}2&1\\0&1\end{bmatrix}$ ($\sigma_1=2.2882$, $\sigma_2=0.8740$, computed). The dashed arrows are the right singular vectors $v_i$ on the circle; the solid arrows are $\sigma_i u_i$, the semi-axes of the ellipse. Redrawn for this review from the data in `checks/output/02-svd.txt`; the construction follows Trefethen–Bau, Lecture 4.*

The four fundamental subspaces are therefore read off the same factorization: $A$ is one-to-one on $\operatorname{span}\{v_1,\dots,v_r\}$ and zero on $\operatorname{span}\{v_{r+1},\dots,v_n\}$; its range is $\operatorname{span}\{u_1,\dots,u_r\}$ and its left null space is $\operatorname{span}\{u_{r+1},\dots,u_m\}$.

## 2. A worked example

Take

$$
A=\begin{bmatrix}1&2&3\\2&4&6\\1&1&2\end{bmatrix}.
\tag{3}
$$

The second row is twice the first, so $\operatorname{rank}A\le2$; the $2\times2$ minors are nonzero, so the rank is exactly $2$. Expanding $AA^{*}$ in the orthonormal basis $w_1=(1,2,0)^{\mathsf T}/\sqrt5$ and $w_2=(0,0,1)^{\mathsf T}$ for $(\operatorname{null}A^{*})^{\perp}$ yields the nonzero $2\times2$ compression $\begin{bmatrix}70&9\sqrt5\\9\sqrt5&6\end{bmatrix}$, whose trace is $\|A\|_F^2=76$ and whose determinant is $\sigma_1^2\sigma_2^2=420-405=15$. The nonzero eigenvalues of $A^{*}A$ (and $AA^{*}$) are therefore the roots of $\lambda^2-76\lambda+15=0$:

$$
\sigma_1^2=38+\sqrt{1429},\qquad \sigma_2^2=38-\sqrt{1429},\qquad
\sigma_1\sigma_2=\sqrt{15}.
\tag{4}
$$

The computed values (double precision, `svd` from LAPACK `gesdd`) are

| quantity | value | reference |
|---|---|---|
| $\sigma_1$ | $8.706441083638689$ | $\sqrt{38+\sqrt{1429}}=8.70644108\ldots$ |
| $\sigma_2$ | $4.448411594360408\times10^{-1}$ | $\sqrt{38-\sqrt{1429}}=0.44484116\ldots$ |
| $\sigma_3$ | $2.437259\times10^{-16}$ | zero to working precision |
| $\kappa_2$ at rank 2 | $19.572$ | $\sigma_1/\sigma_2=(38+\sqrt{1429})/\sqrt{15}$ |
| $\kappa_2$ at "rank 3" | $3.57\times10^{16}$ | $\sigma_1/\sigma_3$ |

The relative errors $|\hat\sigma_i-\sigma_i|/\sigma_i$ for $\sigma_1,\sigma_2$ against (4) are $2.0\times10^{-16}$ and $1.1\times10^{-15}$: the computed factorization is accurate to working precision, and $\sigma_3$ is at the level of $\varepsilon_{\mathrm{mach}}\|A\|_2$, where $\varepsilon_{\mathrm{mach}}=2^{-52}\approx2.22\times10^{-16}$ denotes `Float64` unit roundoff.

**Subspaces.** Solving $Ax=0$ gives $v_3=(-1,-1,1)^{\mathsf T}/\sqrt3$; solving $A^{*}y=0$ gives the left null vector $u_3=(-2,1,0)^{\mathsf T}/\sqrt5$. The computed residuals are $\|Av_3\|=2.4\times10^{-15}$ and $\|A^{*}u_3\|=7.1\times10^{-16}$.

**Least squares.** With $b=(1,0,0)^{\mathsf T}$ the minimum-norm least-squares solution is $x^{+}=A^{+}b$; the residual is $\|b-Ax^{+}\|=0.8944272=2/\sqrt5$, and its normal-equation residual is $\|A^{*}(b-Ax^{+})\|=4.5\times10^{-15}$. The residual is orthogonal to $\operatorname{range}A$, so its norm equals the component of $b$ along the left null vector $u_3$, $|u_3^{\mathsf T}b|=2/\sqrt5$. The pseudoinverse, defined next, makes this statement quantitative.

## 3. Rank, pseudoinverse, and least squares

For $A=U\Sigma V^{*}$ the Moore–Penrose pseudoinverse is

$$
A^{+}=V\Sigma^{+}U^{*},\qquad
\Sigma^{+}=\operatorname{diag}\!\left(\frac{1}{\sigma_1},\dots,
\frac{1}{\sigma_r},0,\dots,0\right),
\tag{5}
$$

with the zeros in the positions of the numerically zero singular values. Partitioning $U=[U_r\ U_\perp]$ and $V=[V_r\ V_\perp]$ around $\operatorname{rank}A=r$ and using unitary invariance of $\|\cdot\|_2$ separates range and null-space components cleanly:

$$
\|Ax-b\|_2^2=\|\Sigma_r(V_r^{*}x)-U_r^{*}b\|_2^2+\|U_\perp^{*}b\|_2^2,
\qquad
\|x\|_2^2=\|V_r^{*}x\|_2^2+\|V_\perp^{*}x\|_2^2.
$$

Two properties follow immediately:

- Every minimiser of $\|Ax-b\|_2$ satisfies $V_r^{*}x=\Sigma_r^{-1}U_r^{*}b$ (leaving minimal residual $\|U_\perp^{*}b\|_2$), and choosing $V_\perp^{*}x=0$ yields the unique minimiser $x^{+}=V_r\Sigma_r^{-1}U_r^{*}b=A^{+}b$ of smallest Euclidean norm.
- $\|A^{+}\|_2=1/\sigma_r$, so the sensitivity of the least-squares solution to a perturbation of $b$ is governed by $1/\sigma_r$, and the sensitivity to a perturbation of $A$ by $1/\sigma_r^2$ through the normal equations (Chapter 3 derives the conditioning bounds for both).

The second point is why the *normal equations* $A^{*}Ax=A^{*}b$ are a poor computational route even though they are algebraically correct: they square the condition number and lose half the digits. §6 makes this concrete on the computed SVD.

## 4. Eckart–Young, and what it actually says

Let $A_k=\sum_{i\le k}\sigma_i u_iv_i^{*}$ truncate (2) after $k$ terms.

> [!important] Eckart–Young (1936)
> For $1\le k<r$,
> $$
> \min_{\operatorname{rank}B\le k}\|A-B\|_2=\sigma_{k+1},
> \qquad
> \min_{\operatorname{rank}B\le k}\|A-B\|_F
> =\Big(\sum_{i>k}\sigma_i^2\Big)^{1/2},
> \tag{6}
> $$
> and both minima are attained by $A_k$. For the Frobenius norm, $A_k$ is the unique minimiser whenever $\sigma_k>\sigma_{k+1}$; for the 2-norm, any rank-$k$ matrix $B=\sum_{i\le k}\tilde\sigma_i u_i v_i^{*}$ with $|\sigma_i-\tilde\sigma_i|\le\sigma_{k+1}$ also attains $\|A-B\|_2=\sigma_{k+1}$ (and when $\sigma_k=\sigma_{k+1}$, any orthonormal basis of the shared singular subspace is equally optimal in both norms).

*Proof.* Let $B$ have rank $\le k$. Then $\dim\operatorname{null}B\ge n-k$, so $\operatorname{null}B\cap\operatorname{span}\{v_1,\dots,v_{k+1}\}$ contains a unit vector $x$. For that $x$, $Bx=0$ and $\|Ax\|^2=\sum_{i\le k+1}\sigma_i^2\langle v_i,x\rangle^2\ge\sigma_{k+1}^2$, hence $\|A-B\|_2\ge\|(A-B)x\|=\|Ax\|\ge\sigma_{k+1}$. The bound is attained by $A_k$, whose error on the same subspace is $\sigma_{k+1}u_{k+1}$.

For the Frobenius norm, let $A-B=\sum_{j\ge 1}\sigma_j(A-B)\hat u_j\hat v_j^{*}$ be an SVD of $A-B$. For every $i\ge 1$, the matrix $B_{k+i-1}=B+\sum_{j=1}^{i-1}\sigma_j(A-B)\hat u_j\hat v_j^{*}$ has rank at most $k+i-1$, so the 2-norm bound gives $\sigma_i(A-B)=\|A-B_{k+i-1}\|_2\ge\sigma_{k+i}(A)$. Summing squares yields $\|A-B\|_F^2=\sum_{i\ge 1}\sigma_i(A-B)^2\ge\sum_{i>k}\sigma_i(A)^2$, with equality at $B=A_k$. $\square$

For the example of §2: $\|A-A_1\|_2=\|A-A_1\|_F=\sigma_2=0.4448412$, and $\|A-A_2\|_2=5.8\times10^{-15}$, which is roundoff in the reconstruction, not $\sigma_3=2.4\times10^{-16}$; the difference is the accuracy of the computed factors, not a failure of the theorem.

**The scope clause.** Equation (6) is a statement about one matrix and one norm. It does not say any of the following, and each omission matters later:

1. **One bond at a time.** In an MPS the matrix $A$ of (6) is the coefficient tensor reshaped across *one* cut. Optimality holds for that cut with everything else held fixed. It does not survive truncating a second cut: after the first truncation the object being truncated has changed.
2. **Only at the orthogonality centre.** The reshape of an MPS tensor is the Schmidt matrix of the state only when the tensors on the other side of the cut are isometric (canonical form). Away from the centre, the SVD of a site tensor is an SVD of a factor, not of the state.
3. **Sequential truncation is quasi-optimal at best.** For an $N$-site tensor train (which has $N-1$ internal cuts), truncating the cuts one after another (what a sweep does) gives an error bounded by

   $$
   \|x-x_{\mathrm{TT}}\|_F\le\sqrt{N-1}\,\|x-x_{\mathrm{best}}\|_F ,
   \tag{7}
   $$
   where $x_{\mathrm{best}}$ is the best tensor train of the same ranks (Oseledets 2011; the constant inside the square root is $N-1$, the number of cuts). The bound is the price of doing the cuts independently.

Section 7 measures both effects on 4-site tensors ($N=4$, so $\sqrt{N-1}=\sqrt3$): the measured ratio of the sequential error to the best single-bond Eckart–Young error is $1.35$ on average and $2.06$ in the worst of 60 random four-site tensors: the sweep is *not* the one-bond optimum, and it is not claimed to be.

## 5. Perturbation theory

Let $A$ and $A+E$ have singular values $\sigma_i$ and $\tilde\sigma_i$, both in decreasing order. Applying the 2-norm Eckart–Young theorem (6) to $A+E$ against any rank-$(i-1)$ matrix $B$ gives $\sigma_i(A+E)\le\|(A+E)-B\|_2\le\|A-B\|_2+\|E\|_2$; minimising over $B$ yields $\sigma_i(A+E)\le\sigma_i(A)+\|E\|_2$, and reversing the roles of $A$ and $A+E$ with $-E$ gives the lower bound:

> [!important] Weyl (1912)
> $$
> |\tilde\sigma_i-\sigma_i|\le\|E\|_2 \qquad\text{for every } i.
> \tag{8}
> $$

Weyl's bound is unconditional and sharp; it says singular values are well-conditioned *absolutely*, never relatively: a $\sigma_i$ of size $10^{-8}$ perturbed by $\|E\|_2=10^{-8}$ can move by 100% of itself. This is the first reason a "rank" is a numerical decision.

Subspaces are a different matter. Projecting $(A+E)\tilde V_k$ onto the orthogonal complement $U_\perp$ of $U_k=\operatorname{span}\{u_1,\dots,u_k\}$ moves components across the cut by at most $\|E\|_2$, while the singular values above and below the cut are separated by the gap $\delta=\sigma_k-\sigma_{k+1}>0$, giving an angular sensitivity proportional to $\|E\|_2/\delta$:

> [!important] Wedin (1972)
> $$
> \|\sin\Theta(U_k,\tilde U_k)\|_2 \le \frac{\|E\|_2}{\delta},
> \qquad
> \|\sin\Theta(V_k,\tilde V_k)\|_2 \le \frac{\|E\|_2}{\delta},
> \tag{9}
> $$
> where $\Theta$ is the matrix of principal angles.

Two consequences are used in later chapters. First, the *subspace* error degrades like $1/\delta$ while the *singular values* degrade like $\|E\|_2$; a truncation error (a singular-value statement) can be small while the retained basis is largely wrong. Second, when $\delta\to0$ the bound is vacuous and the basis really is unstable: for $\sigma_k=\sigma_{k+1}$ any orthonormal pair in the two-dimensional eigenspace is as good as any other, so a perturbation chooses one arbitrarily.

The measurements in `checks/output/02-svd.txt` show both regimes:

| experiment | quantity | value |
|---|---|---|
| Weyl, random $E$, $\|E\|_2=10^{-3}$ | $\max_i \lvert\tilde\sigma_i-\sigma_i\rvert$ | $4.08\times10^{-4}$ (ratio 0.41 to the bound) |
| Wedin, gap $\delta=0.58$, $\|E\|_2=10^{-6}$ | $\sin\Theta(U_2,\tilde U_2)$ | $4.55\times10^{-7}$ ($\le\|E\|/\delta=1.72\times10^{-6}$) |
| degeneracy, $\sigma_1=\sigma_2=1$, $\|E\|_2=10^{-8}$ | $\max_i \lvert\tilde\sigma_i-\sigma_i\rvert$ | $3.12\times10^{-9}$ |
| same | angle between $u_1$ and $\tilde u_1$ | $0.167$ rad ($9.6^\circ$) |

The last two rows are the caveat in one line: a perturbation of $10^{-8}$ moves the singular *values* by $10^{-8}$ and rotates the singular *vectors* by $10^\circ$. The truncation error is well defined; the truncated basis is not.

## 6. Computing the SVD, and the three ITensors routes

Direct algorithms reduce $A$ to bidiagonal form by unitary transformations on both sides (Golub–Kahan), then iterate on the bidiagonal. LAPACK's drivers are `gesvd` (QR iteration on the bidiagonal) and `gesdd` (divide and conquer); both cost $O(mn^2)$ flops for $m\ge n$ and both are backward stable. ITensors exposes three choices, and the fallback chain is worth knowing because it is a silent accuracy change, not an error:

| `alg` | LAPACK path | note |
|---|---|---|
| `"divide_and_conquer"` (default) | `gesdd` | fastest; the default of Julia's `svd` |
| `"qr_iteration"` | `gesvd` | slower, sometimes more robust |
| `"recursive"` | eigendecomposition of $A^{*}A$, then QR | documented as slow; **squares $\kappa$** |

The claim about $\kappa$ is elementary. If $A=U\Sigma V^{*}$ then $A^{*}A=V\Sigma^2V^{*}$, so the eigenvalues of $A^{*}A$ are $\sigma_i^2$ and

$$
\kappa_2(A^{*}A)=\kappa_2(A)^2 .
\tag{10}
$$

Extracting $\sigma_i$ from an eigenvalue of $A^{*}A$ therefore inherits an absolute error of order $\varepsilon_{\mathrm{mach}}\sigma_1^2$, i.e. a relative error of order $\varepsilon_{\mathrm{mach}}\kappa_2(A)^2$ in $\sigma_i$. The measured effect (constructed matrices with prescribed $\sigma$, orthogonal $U,V$, so the true values are known):

| $\kappa_2(A)$ | rel. error of $\sigma_{\min}$, `gesdd` | rel. error of $\sigma_{\min}$, $\sqrt{\mathrm{eig}(A^{*}A)}$ |
|---|---|---|
| $10^4$ | $6.4\times10^{-14}$ | $6.8\times10^{-10}$ |
| $10^6$ | $4.1\times10^{-12}$ | $7.6\times10^{-7}$ |
| $10^8$ | $2.9\times10^{-10}$ | $6.9\times10^{-2}$ |

At $\kappa=10^8$ the recursive route has lost the smallest singular value entirely, and the $\kappa$ estimate reconstructed from the eigenvalues is $6.7\times10^7$ instead of $10^8$. The fallback chain in `~/.julia/packages/ITensors/rRwEF/NDTensors/src/linearalgebra/linearalgebra.jl:91-100` fires the recursive path only when the other two fail, so this is a last-resort degradation rather than a default; but a numerical claim that depends on $\sigma_{\min}$ must state which path produced it.

In the source project the SVD is never called directly: every truncation goes through `svd` inside `replacebond!` or `truncate!`, so the default `gesdd` is what the results use. Julia's `svd` binds to `gesdd`; `svd(A; alg=...)` is not the ITensors interface, and the ITensors `alg` keyword is only visible when calling `ITensors.svd` on an ITensor.

## 7. Truncation in an MPS: weight, amplitude, and the cutoff

A two-site tensor $M$ with bond indices of dimension $\chi$ and physical dimensions $d_1,d_2$ is reshaped to a matrix $M\in\mathbb C^{\chi d_1\times d_2\chi}$; its SVD is the Schmidt decomposition across that cut. Keeping the largest $k$ singular values is (6) at that bond. The code keeps a singular value while the *discarded weight* stays below the cutoff:

$$
w_{\mathrm{disc}}=\frac{\sum_{i>k}\sigma_i^2}{\sum_{i\le r}\sigma_i^2}
\;\le\;\texttt{cutoff},
\qquad
\|x-x_{\mathrm{trunc}}\|_2=\Big(\sum_{i>k}\sigma_i^2\Big)^{1/2}
=\sqrt{w_{\mathrm{disc}}}\,\|x\|_2 .
\tag{11}
$$

Equation (11) is the whole conversion. `cutoff` is a *weight*, and the state error is its *square root*: $\texttt{cutoff}=10^{-10}$ means an amplitude error of $10^{-5}$, not $10^{-10}$. The implementation is in `~/.julia/packages/ITensors/rRwEF/NDTensors/src/lib/RankFactorization/src/truncate_spectrum.jl:29-106`: the entries of `P` are the squared singular values $\sigma_i^2$, `scale=sum(P)`, `truncerr` accumulates discarded weights and is divided by `scale` at the end, so a weight threshold `cutoff` corresponds to an amplitude threshold $\sqrt{\texttt{cutoff}}$.

![Figure 2](figures/truncation-weight-vs-amplitude.png)

*Figure 2. The cutoff is a weight, so the amplitude threshold is its square root. At `cutoff = 1e-10` the code discards singular values below $\sqrt{10^{-10}}=10^{-5}$.*

**Measured.** Four-site chain, bond dimension 2, state $|0000\rangle+\eta|1100\rangle$ normalised (labelled `ε` in the transcript). The reshaped matrix across the first cut has singular values $(1,\eta)/\sqrt{1+\eta^2}$, so the discarded weight is $\eta^2/(1+\eta^2)$ and the amplitude error is $\eta/\sqrt{1+\eta^2}$:

| $\eta$ | reported `truncerr` | measured $\|x-x_{\mathrm{trunc}}\|_2$ | amplitude / $\sqrt{\text{weight}}$ |
|---|---|---|---|
| $10^{-3}$ | $9.99999\times10^{-7}$ | $9.999995\times10^{-4}$ | $1.0000$ |
| $10^{-5}$ | $1.000000\times10^{-10}$ | $1.000000\times10^{-5}$ | $1.0000$ |
| $10^{-6}$ | $1.000000\times10^{-12}$ | $1.000000\times10^{-6}$ | $1.0000$ |

With `cutoff = 1e-10` and no bond cap, $\eta=10^{-4}$ is kept (discarded weight $10^{-8}$, no error) and $\eta=10^{-6}$ is discarded (weight $10^{-12}$, error $10^{-6}$). Because the truncation criterion keeps the remaining tail weight $\le\texttt{cutoff}$, any single discarded state amplitude error is at most $\sqrt{\texttt{cutoff}}=10^{-5}$.

In canonical form the sequential truncation sweep is one line per bond:

> **Algorithm 2.1 (MPS truncation, one bond at a time).**
>
> ```
> orthogonalize!(psi, last)                 # sites left of `last` left-orthogonal
> for j = last, last-1, ..., first+1
>     U, S, V = svd(psi[j])                 # bond (j-1, j)
>     keep = largest n <= maxdim with sum(sigma[n+1:end].^2) <= cutoff*sum(sigma.^2)
>     psi[j]   = U[:, keep]
>     psi[j-1] = psi[j-1] * (S*V)[keep, :]
> end
> ```
>
> Each step is the one-bond Eckart–Young optimum *for the state as it stands*, and the error committed there is the discarded weight; the amplitude error is its square root, which is the point of the table above. Because the state changes after each step, the sweep is quasi-optimal rather than optimal, with the bound (7).

**Measured, sequential versus optimal.** For 60 random four-site tensors with $d=2$ truncated to rank 1 everywhere, compared against the best rank-1 product state found by alternating least squares (12 random starts of 60 sweeps each):

| quantity | mean over 60 |
|---|---|
| sequential (full sweep) error | $0.69337$ |
| best product-state error (alternating least squares) | $0.67610$ |
| single-bond Eckart–Young error at cut 1 | $0.52441$ |
| sequential / single-bond | $1.3452$ (worst $2.0602$) |
| sequential / best product state | $1.0008$–$1.1202$, bound $\sqrt3=1.7321$ |

So the sweep is $35\%$ worse than the one-bond optimum on average, and only $1$–$12\%$ worse than the best product state in this ensemble; the $\sqrt3$ bound was never violated. The lesson is not "the sweep is bad" but "the one-bond theorem cannot be quoted for the sweep".

**Scope boundary with Part III.** How `ITensorMPS.truncate!`, canonical gauge, and `replacebond!` execute Algorithm 2.1 across MPS tensors is audited in Chapter 8; how `trapezoid_rhs` truncation (`cutoff = 1e-10`, putting a $10^{-5}$ amplitude floor ahead of a `tol = 1e-12` solve) interacts with the sweep error budget belongs to Chapter 9.

## 8. Schmidt spectrum, Rényi entropy, and rank bounds

Consider any unit-norm matrix $A\in\mathbb C^{m\times n}$ ($\|A\|_F^2=1$) with singular values $\sigma_1\ge\sigma_2\ge\dots\ge\sigma_r\ge0$. Its normalised squared singular values $p_k=\sigma_k^2$ form a probability distribution, $\sum_{k=1}^r p_k=1$, equal to the eigenvalues of the positive semidefinite Gram matrix $\rho_A=AA^{*}$. Define the **von Neumann entropy** $S_1$ and, for $0<\alpha<1$, the **Rényi entropy** $S_\alpha$:

$$
S_1(\rho_A)=-\sum_{k=1}^r p_k\ln p_k,
\qquad
S_\alpha(\rho_A)=\frac{1}{1-\alpha}\ln\!\left(\sum_{k=1}^r p_k^\alpha\right)
\qquad (0<\alpha<1),
\tag{12}
$$

with $0\ln 0:=0$. What governs whether $A$ is accurately approximated at rank $\chi<r$ is the discarded weight $\epsilon^2=\sum_{k>\chi}p_k$. Write $Z_\alpha=\sum_{k=1}^r p_k^\alpha=e^{(1-\alpha)S_\alpha(\rho_A)}$. Since $p_k\le p_\chi$ for every $k>\chi$ and $1-\alpha>0$,

$$
\epsilon^2=\sum_{k>\chi}p_k
\le p_\chi^{1-\alpha}\sum_{k>\chi}p_k^\alpha
\le p_\chi^{1-\alpha} Z_\alpha .
\tag{13}
$$

Meanwhile $\chi\, p_\chi^\alpha\le\sum_{k=1}^\chi p_k^\alpha\le Z_\alpha$, so $p_\chi\le(Z_\alpha/\chi)^{1/\alpha}$. Substituting this into (13) gives $\epsilon^2\le\chi^{-(1-\alpha)/\alpha} Z_\alpha^{1/\alpha}=\chi^{-(1-\alpha)/\alpha}e^{\frac{1-\alpha}{\alpha}S_\alpha(\rho_A)}$; taking logarithms and dividing by $(1-\alpha)/\alpha>0$ yields:

> [!important] Rényi–rank truncation bound (Verstraete–Cirac 2006; Schuch et al. 2008)
> For any unit-norm matrix $A$ ($\|A\|_F=1$) with $\rho_A=AA^{*}$ and any $0<\alpha<1$, truncating to the largest $\chi$ singular values so that the discarded squared weight is at most $\epsilon^2$ satisfies
> $$
> \ln\chi \;\le\; S_\alpha(\rho_A) + \frac{\alpha}{1-\alpha}\ln\!\left(\frac{1}{\epsilon^2}\right).
> \tag{14}
> $$

As $\alpha\to 1^{-}$, $S_\alpha(\rho_A)\to S_1(\rho_A)$ while the second term $\frac{\alpha}{1-\alpha}\ln(1/\epsilon^2)$ blows up: **a small von Neumann entropy $S_1$ does not bound $\chi$**, because a weak algebraic or flat tail can keep $S_1$ bounded while requiring an arbitrarily large rank to capture fraction $1-\epsilon^2$ of the weight. Conversely, for any fixed $0<\alpha<1$, $S_\alpha$ tightly constrains $\ln\chi$ (and hence $\chi\le e^{S_\alpha}\epsilon^{-2\alpha/(1-\alpha)}$).

**Computed.** Both regimes are verified in `checks/output/02-svd.txt` (§7):

- **Exponential spectrum ($p_k\propto e^{-0.4(k-1)}$, $D=1024$):** $S_1=1.922931$, $S_{1/2}=2.305911$. For $\epsilon^2=10^{-4}$ the exact minimal rank is $\chi=24$ ($\ln\chi=3.178\le 11.52$ from (14) at $\alpha=1/2$); for $\epsilon^2=10^{-8}$ it is $\chi=47$ ($\ln\chi=3.850\le 20.73$).
- **Heavy-tail counterexample ($p_1=1-\eta$, $p_2=\dots=p_D=\eta/(D-1)$ with $\eta=0.5/\ln D$ and $\epsilon^2=10^{-2}$, $\alpha=1/2$):**

| $D$ | $\eta$ | $S_1$ | $S_{1/2}$ | exact minimal $\chi$ | $\ln\chi$ | bound (14) |
|---|---|---|---|---|---|---|
| $10^2$ | $0.1086$ | $0.8424$ | $2.881$ | $91$ | $4.511$ | $7.486$ |
| $10^4$ | $0.05429$ | $0.7109$ | $6.379$ | $8159$ | $9.007$ | $10.98$ |
| $10^6$ | $0.03619$ | $0.6556$ | $10.51$ | $723691$ | $13.49$ | $15.11$ |

As $D$ grows by four orders of magnitude, $S_1$ actually *decreases* from $0.8424$ to $0.6556$, yet the required rank $\chi$ grows linearly with $D$ from $91$ to $723\,691$; $S_{1/2}$ tracks $\ln\chi$ faithfully up to the additive $\ln(1/\epsilon^2)=\ln 100\approx 4.605$ offset of (14). In Part III (Chapter 8), $A$ is the matricised wave function across an MPS cut and (14) governs how physical critical entanglement and stage-space mixing determine $\chi(\tau)$.

## 9. What this chapter does not cover

- **Eigen-decomposition of a Hermitian matrix** is Chapter 4; the SVD of a Hermitian matrix is $A=V|\Lambda|V^{*}$, which is a corollary, not a substitute: the eigenvalue perturbation theory is different (absolute for Hermitian, §5 above; relative and Jordan-sensitive for non-normal).
- **Conditioning of the solve** is Chapter 3. The $\kappa$ in (10) is the matrix's, not the algorithm's; the two are related but distinct (a stable algorithm solves an ill-conditioned problem accurately in the backward sense).
- **Krylov methods for the truncated problem** are Chapter 5. Truncation is a projection; whether iterating inside the projected problem helps depends on the spectrum, which is Chapter 5's subject.

## 10. Checks

The transcript is `checks/output/02-svd.txt`, produced by

```
julia --project=checks checks/02-svd.jl > checks/output/02-svd.txt 2>&1
```

and the figures by `python3 checks/02-figures.py`. Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, seed 20261029. Every number in the text appears there; the four checks that a reader should reproduce first are

- $\sigma_3=2.44\times10^{-16}$ against $\sigma_1=8.706$, with $\|A-A_2\|_2=5.8\times10^{-15}$;
- the 1.0000 ratio of amplitude to $\sqrt{\text{weight}}$ in the three MPS truncations;
- the $6.9\times10^{-2}$ relative error of $\sigma_{\min}$ from the $\sqrt{\mathrm{eig}(A^{*}A)}$ route at $\kappa=10^8$;
- the heavy-tail Rényi check ($S_1=0.6556$, $S_{1/2}=10.51$, $\chi=723691$ at $D=10^6$, $\epsilon^2=10^{-2}$).

## 11. Summary

- $A=U\Sigma V^{*}$; the singular values are gains, the singular vectors are directions, and the pseudoinverse inverts the gains.
- Eckart–Young is exact for one matrix and one norm; at a bond it holds only with the orthogonality centre there, and a sweep is quasi-optimal with the $\sqrt{N-1}$ factor.
- Perturbations move singular values absolutely (Weyl) and subspaces like $\|E\|_2/\delta$ (Wedin); a degeneracy makes the basis arbitrary while leaving the error well defined.
- The computed SVD is backward stable through `gesdd`; the `"recursive"` fallback squares $\kappa$ and can lose the smallest singular value.
- `cutoff` is a discarded weight; the state error is at most $\sqrt{\text{cutoff}}$. This single conversion explains most of the tolerance confusion in the source stack.
- Truncated rank is bounded by the $\alpha<1$ Rényi entropy via (14), not by the von Neumann entropy $S_1$.

Next: [[docs/03-conditioning.md]] (conditioning, $\varepsilon$-pseudospectra, and attainable accuracy), then [[docs/04-hermitian.md]] (the variational principle and projection). The link back to the factorization chapter is [[docs/01-qr-householder.md]].
