---
title: "Singular value decomposition, truncation, and perturbation"
tags:
  - numerical-linear-algebra
  - method/svd
  - concept/eckart-young
  - concept/truncation
  - track/nla
source: "Trefethen & Bau, Lecture 4; Golub & Van Loan, §2.4–2.6; Oseledets (2011); ITensors 0.9.32 sources"
status: final
sr: passed
sr_basis: "6735e42@docs/02-svd.md"
series: "TNs supplement"
track: "nla"
id: "nla-02"
aliases: ["nla-02"]
requires: ["nla-01"]
---

# Singular value decomposition, truncation, and perturbation

*Track NLA, nla-02 of the TNs supplement.*

> [!note] Where this chapter sits
> nla-01 built orthonormal bases by elimination ($A=QR$), exposing column spaces without separating large and small stretching directions. The singular value decomposition (SVD) exposes those gains directly, establishes when rank-$k$ truncation is optimal (and why sequential MPS sweeps are only quasi-optimal), and quantifies how perturbations rotate singular subspaces near degeneracies.

## 1. The factorization

Where QR reveals the column span of $A$, the SVD simultaneously diagonalises its action between orthonormal input and output bases. For $A\in\mathbb C^{m\times n}$ there exist unitary $U\in\mathbb C^{m\times m}$, $V\in\mathbb C^{n\times n}$ and a rectangular diagonal $\Sigma\in\mathbb R^{m\times n}$ with $\sigma_1\ge\sigma_2\ge\dots\ge\sigma_{\min(m,n)}\ge0$ such that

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

![Figure 1](../figures/svd-unit-ball.png)

*Figure 1. The unit circle and its image under $B=\begin{bmatrix}2&1\\0&1\end{bmatrix}$ ($\sigma_1=2.2882$, $\sigma_2=0.8740$, computed). The dashed arrows are the right singular vectors $v_i$ on the circle; the solid arrows are $\sigma_i u_i$, the semi-axes of the ellipse. Redrawn for this review from the data in `checks/output/nla/02-svd.txt`; the construction follows Trefethen–Bau, Lecture 4.*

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

When $A$ is rank-deficient, the upper-triangular factor $\hat R$ of nla-01's QR least-squares solve is singular and minimisers of $\|Ax-b\|_2$ are non-unique. For $A=U\Sigma V^{*}$, the Moore–Penrose pseudoinverse resolves both issues by inverting only the nonzero singular values:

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
- $\|A^{+}\|_2=1/\sigma_r$, so the sensitivity of the least-squares solution to a perturbation of $b$ is governed by $1/\sigma_r$, and the sensitivity to a perturbation of $A$ by $1/\sigma_r^2$ through the normal equations (nla-03 derives the conditioning bounds for both).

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

For the example of §2, $\|A-A_1\|_2=\|A-A_1\|_F=\sigma_2=0.4448412$, while $\|A-A_2\|_2=5.8\times10^{-15}$ reflects reconstruction roundoff in the computed factors above $\sigma_3=2.4\times10^{-16}$.

**Where single-bond optimality stops.** Equation (6) governs one matrix in one norm, which introduces three limits in MPS algorithms:

1. **One bond at a time.** In an MPS, $A$ is the state reshaped across a single cut with all other tensors fixed; truncating a second bond acts on a modified tensor, breaking global optimality.
2. **Only at the orthogonality centre.** Reshaping a site tensor produces the global Schmidt matrix only when all tensors on the opposite side of the cut are isometric (canonical form); away from the centre, an SVD truncates a local factor in a distorted metric.
3. **Sequential truncation is quasi-optimal.** For an $N$-site tensor train with $N-1$ internal cuts, sequential bond-by-bond truncation satisfies
   $$
   \|x-x_{\mathrm{TT}}\|_F\le\sqrt{N-1}\,\|x-x_{\mathrm{best}}\|_F ,
   \tag{7}
   $$
   where $x_{\mathrm{best}}$ is the optimal tensor train of the same ranks (Oseledets 2011).

Section 7 tests (7) on 60 random 4-site tensors ($N=4$, $\sqrt{N-1}=\sqrt3$): sequential sweep error averages $1.35\times$ the best single-bond Eckart–Young error (worst case $2.06\times$), confirming that single-bond optimality does not carry over to a full sweep.

## 5. Perturbation theory

In iterative and tensor-network algorithms, the matrix passed to `svd` is always perturbed by roundoff, prior truncations, or finite solver residuals, yielding $A+E$ with singular values $\tilde\sigma_i$ in decreasing order. Applying the 2-norm Eckart–Young theorem (6) to $A+E$ against any rank-$(i-1)$ matrix $B$ gives $\sigma_i(A+E)\le\|(A+E)-B\|_2\le\|A-B\|_2+\|E\|_2$; minimising over $B$ yields $\sigma_i(A+E)\le\sigma_i(A)+\|E\|_2$, and reversing the roles of $A$ and $A+E$ with $-E$ gives the lower bound:

> [!important] Weyl (1912)
> $$
> |\tilde\sigma_i-\sigma_i|\le\|E\|_2 \qquad\text{for every } i.
> \tag{8}
> $$

Weyl's bound is unconditional and sharp, bounding singular values *absolutely* while leaving small singular values relatively sensitive: when $\sigma_i \approx \|E\|_2 = 10^{-8}$, the relative change can reach 100%, which is why numerical rank requires a threshold.

Subspaces are more sensitive still. Projecting $(A+E)\tilde V_k$ onto the orthogonal complement $U_\perp$ of $U_k=\operatorname{span}\{u_1,\dots,u_k\}$ moves components across the cut by at most $\|E\|_2$, while singular values across the cut are separated by the **cross-gap** $\delta = \sigma_k(A) - \sigma_{k+1}(A+E) > 0$ (or symmetrically $\tilde\sigma_k - \sigma_{k+1} > 0$; by Weyl (8), $\delta \ge \delta_0 - \|E\|_2$ where $\delta_0 = \sigma_k(A) - \sigma_{k+1}(A)$ is the unperturbed gap), giving an angular sensitivity proportional to $\|E\|_2/\delta$:

> [!important] Wedin (1972)
> If $\delta := \sigma_k(A) - \sigma_{k+1}(A+E) > 0$ (in particular, whenever $\delta_0 - \|E\|_2 > 0$, since $\delta \ge \delta_0 - \|E\|_2$, giving $\le 2\|E\|_2/\delta_0$ whenever $\|E\|_2 \le \delta_0/2$), then
> $$
> \|\sin\Theta(U_k,\tilde U_k)\|_2 \le \frac{\|E\|_2}{\delta},
> \qquad
> \|\sin\Theta(V_k,\tilde V_k)\|_2 \le \frac{\|E\|_2}{\delta},
> \tag{9}
> $$
> where $\Theta$ is the matrix of principal angles.

Subspace error therefore scales as $\|E\|_2/\delta$ while singular-value error scales as $\|E\|_2$. When $\delta \lesssim \|E\|_2$, principal angles reach $\sin\Theta = O(1)$ (an $O(1)\text{ rad}$ rotation of the retained basis) even while the truncation error remains small; at exact degeneracy ($\sigma_k=\sigma_{k+1}$), any orthonormal basis of the shared subspace is valid and an arbitrary perturbation selects one.

The measurements in `checks/output/nla/02-svd.txt` show both regimes:

| experiment | quantity | value |
|---|---|---|
| Weyl, random $E$, $\lVert E\rVert_2=10^{-3}$ | $\max_i \lvert\tilde\sigma_i-\sigma_i\rvert$ | $4.08\times10^{-4}$ (ratio 0.41 to the bound) |
| Wedin, gap $\delta=0.58$, $\lVert E\rVert_2=10^{-6}$ | $\sin\Theta(U_2,\tilde U_2)$ | $4.55\times10^{-7}$ ($\le\lVert E\rVert/\delta=1.72\times10^{-6}$) |
| degeneracy, $\sigma_1=\sigma_2=1$, $\lVert E\rVert_2=10^{-8}$ | $\max_i \lvert\tilde\sigma_i-\sigma_i\rvert$ | $3.12\times10^{-9}$ |
| same | angle between $u_1$ and $\tilde u_1$ | $0.167$ rad ($9.6^\circ$) |

At $\sigma_1=\sigma_2=1$, a $10^{-8}$ perturbation shifts the singular values by $3.1\times 10^{-9}$ while rotating the singular vectors by $9.6^\circ$: the truncation error stays well defined even when the truncated basis does not.

### 5.1 Degenerate spectra and dense multiplet slicing

> [!question] Predict before reading on
> A $4\times4$ matrix has singular values $(1,10^{-5},10^{-5},10^{-5})$. Two copies differ by independent perturbations of norm $10^{-16}$, and both are truncated to rank $k$. For $k=1$, $2$ and $4$, how far apart are the two truncated matrices in Frobenius norm?
>
> > [!success]- Answer
> > $k=1$ and $k=4$ give $O(10^{-16})$: each cut sits in a gap, so Wedin's bound keeps the roundoff small. $k=2$ cuts inside the triplet, where the gap is zero, and the two copies keep different directions within the triplet. They differ by $1.19\times10^{-5}$, the size of the degenerate singular value. The table below shows the measured values.

When a truncated rank $k$ cuts *inside* an exact or near-exact degenerate multiplet ($\sigma_k = \sigma_{k+1} = \sigma_{\mathrm{deg}}$, so the Wedin gap $\delta = 0$), two representations of the same state differing only by machine roundoff $\|E\|_2 = O(10^{-16})$ select completely different orthogonal subspaces inside the degenerate block. Because the kept and discarded vectors carry amplitude $\sigma_{\mathrm{deg}}$, the two truncated approximations diverge by $O(\sigma_{\mathrm{deg}}) = O(\sqrt{\texttt{cutoff}})$ even while their global energies match. Measured on a $4\times 4$ matrix with singular values $(1, 10^{-5}, 10^{-5}, 10^{-5})$ under two independent $10^{-16}$ perturbations (`checks/output/nla/02-svd.txt`, §8):

| truncation cut | Frobenius difference $\lVert A_1 - A_2\rVert_F$ | mechanism |
|---|---:|---|
| $k = 2$ (slices inside degenerate triplet) | $1.186\times 10^{-5}$ | Wedin gap $\delta = 0$: amplifies $10^{-16} \to O(\sigma_{\mathrm{deg}})$ |
| $k = 1$ (below triplet, $\delta \approx 1$) | $5.880\times 10^{-16}$ | separated spectral gap |
| $k = 4$ (full triplet retained) | $7.238\times 10^{-16}$ | intact multiplet |

The same mechanism appears inside dense MPS sweeps on states with exact spin multiplets, such as $SU(2)$ singlet-dimer states: two roundoff-equivalent solvers that both truncate inside a degenerate multiplet return states that differ by $O(\sqrt{\texttt{cutoff}})$ at identical energy. The discrepancy disappears once a tighter `cutoff` keeps the whole multiplet, or once symmetry-protected block-sparse storage (sym-03) or non-Abelian multiplets (sym-04) keep complete multiplets together.

## 6. Computing the SVD, and the three ITensors routes

Direct algorithms reduce $A$ to bidiagonal form by two-sided unitary transformations (Golub–Kahan) and iterate on the bidiagonal. LAPACK's drivers `gesvd` (QR iteration) and `gesdd` (divide and conquer) both cost $O(mn^2)$ flops for $m\ge n$ and are backward stable. ITensors exposes three algorithms whose fallback chain can silently degrade accuracy:

| `alg` | LAPACK path | note |
|---|---|---|
| `"divide_and_conquer"` (default) | `gesdd` | fastest; default of Julia's `svd` |
| `"qr_iteration"` | `gesvd` | slower; fallback when `gesdd` fails to converge on graded bidiagonals |
| `"recursive"` | eigendecomposition of $A^{*}A$, then QR | documented as slow; **squares $\kappa$** |

The $\kappa^2$ loss is elementary: $A=U\Sigma V^{*}$ gives $A^{*}A=V\Sigma^2V^{*}$ with eigenvalues $\sigma_i^2$ and

$$
\kappa_2(A^{*}A)=\kappa_2(A)^2 .
\tag{10}
$$

Extracting $\sigma_i$ from an eigenvalue of $A^{*}A$ therefore incurs an absolute error of order $\varepsilon_{\mathrm{mach}}\sigma_1^2$, i.e. a relative error of order $\varepsilon_{\mathrm{mach}}\kappa_2(A)^2$ in $\sigma_i$. Measured on constructed matrices with prescribed $\sigma$ and orthogonal $U,V$:

| $\kappa_2(A)$ | rel. error of $\sigma_{\min}$, `gesdd` | rel. error of $\sigma_{\min}$, $\sqrt{\mathrm{eig}(A^{*}A)}$ |
|---|---|---|
| $10^4$ | $6.4\times10^{-14}$ | $6.8\times10^{-10}$ |
| $10^6$ | $4.1\times10^{-12}$ | $7.6\times10^{-7}$ |
| $10^8$ | $2.9\times10^{-10}$ | $6.9\times10^{-2}$ |

At $\kappa=10^8$, the recursive route loses accuracy on the smallest singular value (producing an unclamped estimate $\kappa \approx 1.07\times 10^8$; clamping eigenvalues of $A^*A$ at `eps()` in the check script caps the printed estimate at $6.7\times 10^7$). In `ITensors 0.9.32`, the fallback chain invokes `"recursive"` only if both `gesdd` and `gesvd` fail; any claim depending on $\sigma_{\min}$ should still record which path ran.

In `ITensorMPS`, `replacebond!` and `truncate!` delegate to `ITensors.factorize`, which selects among three factorisations by `cutoff` and `ortho`:

| `factorize` condition | dispatched backend | numerical consequence |
|---|---|---|
| untruncated (`cutoff === nothing`, `ortho != "none"`) | `"qr"` (including block-sparse `NDTensors.qx`) | backward stable $O(mn^2)$; note that `factorize`'s docstring (`lines 740-742`) is stale and still claims block-sparse tensors fall back to `"svd"` |
| truncated with `cutoff <= 1e-12` | `"svd"` (`gesdd`, fallback `gesvd`) | backward stable, preserves $\sigma_{\min}$ to $O(\varepsilon_{\mathrm{mach}}\kappa_2)$ |
| truncated with `cutoff > 1e-12` | `"eigen"` on $AA^*$ or $A^*A$ | faster on square matrices, **squares $\kappa_2$** as in (10) |

Measured on a $\kappa_2 = 10^6$ test matrix (`checks/output/nla/02-svd.txt`, §8), `which_decomp = "eigen"` loses five digits on $\sigma_{\min}$ (relative error $6.23\times 10^{-6}$) relative to `"svd"` ($3.27\times 10^{-11}$), while untruncated `factorize` achieves $1.94\times 10^{-16}$ reconstruction error on dense tensors and $0.00$ on a QN block-sparse tensor via block-sparse QR (sym-03, §3). At a typical `cutoff = 1e-10` (above the `1e-12` threshold), `replacebond!` therefore routes through `eigen` unless `"svd"` is explicitly requested, which is benign only because discarded singular values below $\sqrt{10^{-10}} = 10^{-5}$ sit well above the $\sqrt{\varepsilon_{\mathrm{mach}}} \sim 10^{-8}$ Gram-matrix floor.

## 7. Truncation in an MPS: weight, amplitude, and the cutoff

A two-site tensor $M$ with bond dimensions $\chi$ and physical dimensions $d_1,d_2$ is reshaped to a matrix $M\in\mathbb C^{\chi d_1\times d_2\chi}$; its SVD is the Schmidt decomposition across that cut. Retaining the largest $k$ singular values enforces the *discarded-weight* criterion:

$$
w_{\mathrm{disc}}=\frac{\sum_{i>k}\sigma_i^2}{\sum_{i\le r}\sigma_i^2}
\;\le\;\texttt{cutoff},
\qquad
\|x-x_{\mathrm{trunc}}\|_2=\Big(\sum_{i>k}\sigma_i^2\Big)^{1/2}
=\sqrt{w_{\mathrm{disc}}}\,\|x\|_2 .
\tag{11}
$$

Because `cutoff` bounds a squared weight while state error scales with its square root, $\texttt{cutoff}=10^{-10}$ permits a state amplitude error up to $10^{-5}$. In `ITensors 0.9.32`, `P` stores the squared singular values $\sigma_i^2$, `scale=sum(P)`, and `truncerr` accumulates discarded weights divided by `scale`.

![Figure 2](../figures/truncation-weight-vs-amplitude.png)

*Figure 2. The cutoff is a weight, so the amplitude threshold is its square root. At `cutoff = 1e-10` the code discards singular values below $\sqrt{10^{-10}}=10^{-5}$.*

**Measured.** On a 4-site chain with normalised state $|0000\rangle+\eta|1100\rangle$, the Schmidt values across the first cut are $(1,\eta)/\sqrt{1+\eta^2}$, giving discarded weight $\eta^2/(1+\eta^2)$ and amplitude error $\eta/\sqrt{1+\eta^2}$:

| $\eta$ | reported `truncerr` | measured $\lVert x-x_{\mathrm{trunc}}\rVert_2$ | amplitude / $\sqrt{\text{weight}}$ |
|---|---|---|---|
| $10^{-3}$ | $9.99999\times10^{-7}$ | $9.999995\times10^{-4}$ | $1.0000$ |
| $10^{-5}$ | $1.000000\times10^{-10}$ | $1.000000\times10^{-5}$ | $1.0000$ |
| $10^{-6}$ | $1.000000\times10^{-12}$ | $1.000000\times10^{-6}$ | $1.0000$ |

With `cutoff = 1e-10` and no bond cap, $\eta=10^{-4}$ is kept (discarded weight $10^{-8}$) and $\eta=10^{-6}$ is dropped (weight $10^{-12}$, error $10^{-6}$). Because the remaining tail weight stays $\le\texttt{cutoff}$, the single-bond amplitude error is bounded by $\sqrt{\texttt{cutoff}}=10^{-5}$.

In canonical form the sequential truncation sweep is one line per bond:

> **Algorithm nla-02.1 (MPS truncation, one bond at a time).**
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
> Each step is the one-bond Eckart–Young optimum for the current state, committing discarded weight `truncerr` and amplitude error $\sqrt{\texttt{truncerr}}$. Because each cut alters the remaining tensor, the full sweep is quasi-optimal with bound (7).

**Measured, sequential versus optimal.** For 60 random four-site tensors with $d=2$ truncated to rank 1 everywhere, compared against the best rank-1 product state found by alternating least squares (12 random starts of 60 sweeps each):

| quantity | mean over 60 |
|---|---|
| sequential (full sweep) error | $0.69337$ |
| best product-state error (alternating least squares) | $0.67610$ |
| single-bond Eckart–Young error at cut 1 | $0.52441$ |
| sequential / single-bond | $1.3452$ (worst $2.0602$) |
| sequential / best product state | $1.0008$–$1.1202$, bound $\sqrt3=1.7321$ |

In this ensemble, the sequential sweep stays within $1$–$12\%$ of the best product state (well inside the $\sqrt 3$ Oseledets bound) while averaging $35\%$ above the single-bond optimum—confirming that single-bond Eckart–Young cannot be cited as a global guarantee for a sweep. tn-01 audits how `ITensorMPS.truncate!`, canonical gauge, and `replacebond!` execute Algorithm nla-02.1, and alg-02 analyses how pre-solve `trapezoid_rhs` truncation (`cutoff = 1e-10`) interacts with the sweep error budget.

## 8. Schmidt spectrum, Rényi entropy, and rank bounds

Predicting whether an MPS can accurately represent a quantum state at tractable bond dimension $\chi$ requires bounding $\chi$ in terms of entanglement entropy. Although von Neumann entropy $S_1$ is the standard entanglement diagnostic, a small $S_1$ still allows a weak flat tail that yields only an *exponential* upper bound $\chi_{\min} < \exp(S_1/\epsilon^2)$ in $1/\epsilon^2$ (since $\epsilon^2 < \sum_{k\ge\chi_{\min}} p_k$ with $p_k \le 1/\chi_{\min}$ gives $S_1 \ge \sum_{k\ge\chi_{\min}} p_k\ln\chi_{\min} > \epsilon^2\ln\chi_{\min}$) rather than a polynomial bound in $1/\epsilon$; obtaining a polynomial-in-$1/\epsilon$ rank bound requires Rényi entropies $S_\alpha$ with $0<\alpha<1$.

For any unit-norm matrix $A\in\mathbb C^{m\times n}$ ($\|A\|_F^2=1$) with singular values $\sigma_1\ge\sigma_2\ge\dots\ge\sigma_r\ge0$, the squared singular values $p_k=\sigma_k^2$ form a probability distribution equal to the eigenvalues of $\rho_A=AA^{*}$. Define

$$
S_1(\rho_A)=-\sum_{k=1}^r p_k\ln p_k,
\qquad
S_\alpha(\rho_A)=\frac{1}{1-\alpha}\ln\!\left(\sum_{k=1}^r p_k^\alpha\right)
\qquad (0<\alpha<1),
\tag{12}
$$

with $0\ln 0:=0$, and let $\epsilon^2=\sum_{k>\chi}p_k$ be the discarded weight at rank $\chi<r$. Writing $Z_\alpha=\sum_{k=1}^r p_k^\alpha=e^{(1-\alpha)S_\alpha(\rho_A)}$ and using $p_k\le p_\chi$ for $k>\chi$ with $1-\alpha>0$ gives

$$
\epsilon^2=\sum_{k>\chi}p_k
\le p_\chi^{1-\alpha}\sum_{k>\chi}p_k^\alpha
\le p_\chi^{1-\alpha} Z_\alpha .
\tag{13}
$$

Since $\chi\, p_\chi^\alpha\le\sum_{k=1}^\chi p_k^\alpha\le Z_\alpha$, we have $p_\chi\le(Z_\alpha/\chi)^{1/\alpha}$. Substituting into (13) gives $\epsilon^2\le\chi^{-(1-\alpha)/\alpha}e^{\frac{1-\alpha}{\alpha}S_\alpha(\rho_A)}$; taking logarithms yields:

> [!important] Rényi–rank truncation bound (Verstraete–Cirac 2006; Schuch et al. 2008)
> For any unit-norm matrix $A$ ($\|A\|_F=1$) with $\rho_A=AA^{*}$ and any $0<\alpha<1$, if $\epsilon_\chi^2 = \sum_{k>\chi} p_k > 0$ is the exact discarded squared weight at rank $\chi$, then
> $$
> \ln\chi \;\le\; S_\alpha(\rho_A) + \frac{\alpha}{1-\alpha}\ln\!\left(\frac{1}{\epsilon_\chi^2}\right).
> \tag{14}
> $$
> Equivalently, the **minimal** rank $\chi_{\min}$ achieving discarded squared weight at most $\epsilon^2$ (so $\epsilon_{\chi_{\min}-1}^2 > \epsilon^2$) satisfies $\ln(\chi_{\min} - 1) < S_\alpha(\rho_A) + \frac{\alpha}{1-\alpha}\ln(1/\epsilon^2)$.

As $\alpha\to 1^{-}$, $S_\alpha(\rho_A)\to S_1(\rho_A)$ while $\frac{\alpha}{1-\alpha}\ln(1/\epsilon^2)$ diverges, reflecting why $S_1$ alone yields no polynomial-in-$1/\epsilon$ upper bound on $\chi$ (only the much weaker $\chi_{\min} < e^{S_1/\epsilon^2}$, which grows exponentially when $\epsilon^2 \sim 1/N$). For any fixed $0<\alpha<1$, (14) yields an explicit polynomial-in-$1/\epsilon$ bound $\chi_{\min} - 1 < e^{S_\alpha}\epsilon^{-2\alpha/(1-\alpha)}$ that can be conservative on fast-decaying exponential spectra yet faithfully tracks $\ln\chi$ scaling (up to the additive $\frac{\alpha}{1-\alpha}\ln(1/\epsilon^2)$ offset) on heavy-tailed spectra.

**Computed.** Both regimes are verified in `checks/output/nla/02-svd.txt` (§7):

- **Exponential spectrum ($p_k\propto e^{-0.4(k-1)}$, $D=1024$):** $S_1=1.922931$, $S_{1/2}=2.305911$. For $\epsilon^2=10^{-4}$ the exact minimal rank is $\chi=24$ ($\ln\chi=3.178\le 11.52$ from (14) at $\alpha=1/2$); for $\epsilon^2=10^{-8}$ it is $\chi=47$ ($\ln\chi=3.850\le 20.73$).
- **Heavy-tail counterexample ($p_1=1-\eta$, $p_2=\dots=p_D=\eta/(D-1)$ with $\eta=0.5/\ln D$ and $\epsilon^2=10^{-2}$, $\alpha=1/2$):**

| $D$ | $\eta$ | $S_1$ | $S_{1/2}$ | exact minimal $\chi$ | $\ln\chi$ | bound (14) |
|---|---|---|---|---|---|---|
| $10^2$ | $0.1086$ | $0.8424$ | $2.881$ | $91$ | $4.511$ | $7.486$ |
| $10^4$ | $0.05429$ | $0.7109$ | $6.379$ | $8159$ | $9.007$ | $10.98$ |
| $10^6$ | $0.03619$ | $0.6556$ | $10.51$ | $723691$ | $13.49$ | $15.11$ |

As $D$ grows by four orders of magnitude, $S_1$ actually *decreases* from $0.8424$ to $0.6556$, yet the required rank $\chi$ grows linearly with $D$ from $91$ to $723\,691$; $S_{1/2}$ tracks $\ln\chi$ faithfully up to the additive $\ln(1/\epsilon^2)=\ln 100\approx 4.605$ offset of (14). In Track TN (tn-01), $A$ is the matricised wave function across an MPS cut and (14) governs how physical critical entanglement and stage-space mixing determine $\chi(\tau)$.

## 9. Related topics in downstream chapters

- **Hermitian eigendecomposition** is treated in nla-04: while a Hermitian matrix has SVD $A=V|\Lambda|V^{*}$, eigenvalue perturbation theory depends on normality (absolute for Hermitian vs. Jordan-sensitive for non-normal matrices).
- **Linear-system conditioning** is treated in nla-03, separating the matrix condition number $\kappa(A)$ in (10) from algorithm backward stability.
- **Krylov iteration on projected problems** is treated in nla-05, where convergence depends on the spectrum and pseudospectrum of the projected operator.

## 10. Checks

The transcript is `checks/output/nla/02-svd.txt`, produced by

```
julia --project=checks checks/nla/02-svd.jl > checks/output/nla/02-svd.txt 2>&1
```

and the figures by `python3 checks/nla/02-figures.py`. Environment: Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, seed 20261029. Every number in the text appears there; the four checks that a reader should reproduce first are

- $\sigma_3=2.44\times10^{-16}$ against $\sigma_1=8.706$, with $\|A-A_2\|_2=5.8\times10^{-15}$;
- the 1.0000 ratio of amplitude to $\sqrt{\text{weight}}$ in the three MPS truncations;
- the $6.9\times10^{-2}$ relative error of $\sigma_{\min}$ from the $\sqrt{\mathrm{eig}(A^{*}A)}$ route at $\kappa=10^8$, plus the `factorize` $\kappa=10^6$ contrast ($6.23\times 10^{-6}$ for `"eigen"` vs. $3.27\times 10^{-11}$ for `"svd"`) and multiplet-slicing jump ($1.19\times 10^{-5}$ at $k=2$ vs. $5.88\times 10^{-16}$ at $k=1$);
- the heavy-tail Rényi check ($S_1=0.6556$, $S_{1/2}=10.51$, $\chi=723691$ at $D=10^6$, $\epsilon^2=10^{-2}$).

## 11. Summary

- $A=U\Sigma V^{*}$; the singular values are gains, the singular vectors are directions, and the pseudoinverse inverts the gains.
- Eckart–Young is exact for one matrix and one norm; at a bond it holds only with the orthogonality centre there, and a sweep is quasi-optimal with the $\sqrt{N-1}$ factor.
- Perturbations move singular values absolutely (Weyl) and subspaces like $\|E\|_2/\delta$ (Wedin); a degeneracy makes the basis arbitrary while leaving the error well defined.
- The computed SVD is backward stable through `gesdd`; the `"recursive"` fallback squares $\kappa$ and can lose the smallest singular value.
- `cutoff` is a discarded squared weight, so state amplitude error scales as $\sqrt{\texttt{cutoff}}$ (e.g. `cutoff = 1e-10` sets a $10^{-5}$ amplitude floor, far above a `tol = 1e-12` linear solver tolerance).
- Minimal truncated rank is bounded polynomially in $1/\epsilon$ by the $\alpha<1$ Rényi entropy via (14), whereas von Neumann entropy $S_1$ alone yields only an exponential bound $\chi_{\min} < e^{S_1/\epsilon^2}$.

Next: [[docs/nla/03-conditioning.md]] (conditioning, $\varepsilon$-pseudospectra, and attainable accuracy), then [[docs/nla/04-hermitian.md]] (the variational principle and projection). The link back to the factorization chapter is [[docs/nla/01-qr-householder.md]].

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §6: `NDTensors/src/linearalgebra/linearalgebra.jl:91-100`
- §6: `ITensors 0.9.32`, `src/tensor_operations/matrix_decomposition.jl:740-877`
- §7: `NDTensors/src/lib/RankFactorization/src/truncate_spectrum.jl:29-106`
