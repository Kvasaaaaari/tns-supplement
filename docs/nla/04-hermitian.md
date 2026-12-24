---
title: "Hermitian eigenproblems, variational principles, and Galerkin projection"
tags:
  - numerical-linear-algebra
  - method/hermitian-eigen
  - concept/rayleigh-ritz
  - concept/galerkin
  - concept/shift-and-invert
  - track/nla
source: "Golub & Van Loan, §8.1; Parlett (1980); Saad, §4; Davis & Kahan (1970); Bauer & Fike (1960)"
status: final
sr: passed
sr_basis: "6735e42@docs/04-hermitian.md"
series: "TNs supplement"
track: "nla"
id: "nla-04"
aliases: ["nla-04"]
requires: ["nla-02", "nla-03"]
---

# Hermitian eigenproblems, variational principles, and Galerkin projection

*Track NLA, nla-04 of the TNs supplement.*

> [!note] Where this chapter sits
> nla-02 decomposed a general matrix into gains and directions (`SVD`), and nla-03 established norms, $\kappa_2(A)$, backward error, and formal $\varepsilon$-pseudospectra $\Lambda_\varepsilon(A)$. Hermitian eigenproblems carry an extra structural guarantee: they are *variational*. Extreme eigenvalues bound every Rayleigh quotient, and eigenvalues of an isometric subspace compression interlace those of the full operator, keeping isometric projections at least as well conditioned as $A$ itself. That bracket underpins power iteration, shift-and-invert, and local Krylov solves.
>
> The chapter closes with the contrast that separates the local-problem classes of nla-01, §5: for a non-normal operator such as a class-L~ Kronecker sum with non-normal $A,B$, none of the variational guarantees survive.

## 1. The spectral theorem

An operator $A\in\mathbb C^{n\times n}$ is Hermitian when $A^{*}=A$. Then there exist a unitary matrix $U=[u_1,\dots,u_n]$ ($U^{*}U=I_n$) and a real diagonal eigenvalue matrix $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$, ordered $\lambda_1\le\lambda_2\le\dots\le\lambda_n$ with spectrum set $\sigma(A)=\{\lambda_1,\dots,\lambda_n\}$, such that

$$
A=U\Lambda U^{*},\qquad Au_i=\lambda_i u_i,\qquad U^{*}U=I_n .
\tag{1}
$$

The eigenvalues are real, eigenvectors belonging to distinct eigenvalues are orthogonal, and eigenvectors sharing one eigenvalue span an invariant subspace on which $A$ acts as a scalar — any orthonormal basis of that eigenspace is as valid as any other. Three consequences are used repeatedly below (using the unitary invariance of nla-03, §1):

- $\|A\|_2=\max_i|\lambda_i|$ and $\|A\|_F=\|\lambda\|_2$;
- for invertible Hermitian $A$, $\kappa_2(A)=|\lambda|_{\max}/|\lambda|_{\min}$ (and for Hermitian positive definite $A$, $\kappa_2(A)=\lambda_n/\lambda_1$);
- by nla-03, Eq. (13), the resolvent is controlled identically by distance to the spectrum, $\|(A-zI)^{-1}\|_2=1/\operatorname{dist}(z,\sigma(A))$, so $\Lambda_\varepsilon(A)=\sigma(A)+\Delta_\varepsilon$ — a property that fails completely for non-normal matrices (§6).

**Computed.** For the Hermitian $3\times 3$ matrix

$$
A=\begin{bmatrix}2&1&0\\1&2&0\\0&0&1\end{bmatrix}
\tag{2}
$$

the exact eigenvalues are $1,1,3$ (the pair at $1$ is degenerate, spanned by $(0,0,1)^{\mathsf T}$ and $(1,-1,0)^{\mathsf T}/\sqrt2$; the third eigenvector is $(1,1,0)^{\mathsf T}/\sqrt2$). The computed eigenvectors satisfy $\|U^{*}U-I\|_2=3.20\times10^{-16}$ and $\max_i\|Au_i-\lambda_i u_i\|_2=5.66\times10^{-16}$: diagonalisation is backward stable (nla-03), with residual at the level of $\varepsilon_{\mathrm{mach}}\|A\|_2$.

The degeneracy already illustrates the central subspace theme of this review: the *invariant subspace* is well defined, whereas individual *vectors* inside a degenerate eigenspace are not.

## 2. The variational characterisation

For large Hamiltonians where full diagonalisation is infeasible, extreme eigenvalues must be characterised by scalar optimisation over subspaces. For any nonzero $x\in\mathbb C^n$, define the Rayleigh quotient

$$
R(x)=\frac{x^{*}Ax}{x^{*}x}.
\tag{3}
$$

Expanding $x=\sum_{i=1}^n c_i u_i$ in the orthonormal eigenbasis of (1) gives $R(x)=\sum_i\lambda_i|c_i|^2/\sum_i|c_i|^2$, a convex combination of the eigenvalues. Hence

$$
\lambda_1\le R(x)\le\lambda_n,
\tag{4}
$$

with equality exactly at eigenvectors for $\lambda_1$ or $\lambda_n$. The min–max theorem of Courant and Fischer converts every eigenvalue into a subspace optimisation problem:

> [!important] Courant–Fischer min–max theorem
> For $k=1,\dots,n$,
> $$
> \lambda_k
> =\min_{\substack{\mathcal S\subset\mathbb C^n\\ \dim\mathcal S=k}}
>  \ \max_{\substack{x\in\mathcal S\\ x\ne0}} R(x)
> =\max_{\substack{\mathcal T\subset\mathbb C^n\\ \dim\mathcal T=n-k+1}}
>  \ \min_{\substack{x\in\mathcal T\\ x\ne0}} R(x).
> \tag{5}
> $$

*Proof.* For the min–max form, taking $\mathcal S=\operatorname{span}\{u_1,\dots,u_k\}$ gives $\max_{x\in\mathcal S\setminus\{0\}}R(x)=\lambda_k$, so the minimum over all $k$-dimensional subspaces is at most $\lambda_k$. Conversely, any $k$-dimensional $\mathcal S$ intersects $\operatorname{span}\{u_k,\dots,u_n\}$ (dimension $n-k+1$) in at least one nonzero vector $x$, and $R(x)\ge\lambda_k$ on that span. Applying the same argument to $-A$ gives the max–min characterisation. $\square$

Equation (5) yields three corollaries used across Tracks TN, Sym, and Alg:

1. **Monotonicity.** If $A\le B$ in the Loewner order ($x^*Ax\le x^*Bx$ for all $x$), then $R_A(x)\le R_B(x)$, so $\lambda_k(A)\le\lambda_k(B)$ for every $k$.
2. **Inclusion.** Let $\mathcal V\subset\mathbb C^n$ be any $k$-dimensional subspace with orthonormal basis $V\in\mathbb C^{n\times k}$ ($V^*V=I_k$). Because every unit vector in $\mathcal V$ has the form $x=Vy$ with $\|y\|_2=1$ and $R(Vy)=y^*(V^*AV)y$, applying (4) over $y\in\mathbb C^k\setminus\{0\}$ immediately brackets every eigenvalue $\theta_j$ of $V^*AV$ inside $[\lambda_1,\lambda_n]$. Section 3 sharpens inclusion to full interlacing.
3. **Second-order accuracy of the Rayleigh quotient.** Let $u$ be a unit eigenvector ($Au=\lambda u$) and let $x=u+\eta w$ with $\|w\|_2=1$ and $w\perp u$. Expanding numerator and denominator gives $R(x)=\frac{\lambda+\eta^2 w^*Aw}{1+\eta^2}=\lambda+\eta^2\big(R(w)-\lambda\big)+O(\eta^4)$: an $O(\eta)$ state error induces only an $O(\eta^2)$ eigenvalue error. This is why variational eigensolvers report energies roughly twice as many digits accurate as the eigenvector itself.

**Computed.** For (2), 5000 random unit vectors give $\min R=1.000000$ and $\max R=2.998907$: no sample leaves $[1,3]$. Testing Courant–Fischer at $k=2$ with 400 random 2-dimensional subspaces yields $\max_{\mathcal S}\min_{x\in\mathcal S}R(x)=1.000000$ (from below) and $\min_{\mathcal S}\max_{x\in\mathcal S}R(x)=1.005198$ (from above), meeting at $\lambda_2=1$.

## 3. Interlacing, symmetry sectors, and isometric conditioning

A recurring question in local subspace methods (and in MPS canonical gauge, tn-01) is whether restricting a Hermitian operator to a smaller subspace can worsen its spectrum or condition number. Deleting one row and the corresponding column of $A$ produces a principal $(n-1)\times(n-1)$ submatrix $A_r$ with eigenvalues $\mu_1\le\dots\le\mu_{n-1}$. Applying Courant–Fischer (5) inside the coordinate subspace $\mathcal C\cong\mathbb C^{n-1}$ gives both directions at once: every $k$-dimensional $\mathcal S\subset\mathcal C$ is also in $\mathbb C^n$ (hence $\mu_k\ge\lambda_k$), and every $(n-k)$-dimensional $\mathcal T\subset\mathcal C$ gives $\mu_k\le\max_{\mathcal T}\dots\le\lambda_{k+1}$:

> [!important] Cauchy interlacing
> $$
> \lambda_1\le\mu_1\le\lambda_2\le\mu_2\le\cdots\le\mu_{n-1}\le\lambda_n .
> \tag{6}
> $$

Completing any isometric basis $V\in\mathbb C^{n\times k}$ ($V^*V=I_k$) to a unitary matrix $Q=[V\ V_\perp]$ leaves the spectrum of $Q^*AQ$ equal to that of $A$ while expressing $A_{\mathcal V}=V^*AV$ as a leading $k\times k$ principal submatrix of $Q^*AQ$. Iterating Cauchy interlacing (6) $n-k$ times — deleting one row and column at a time — proves the general subspace form:

> [!important] General $k$-dimensional Rayleigh–Ritz interlacing
> Let $\mathcal V\subset\mathbb C^n$ be any $k$-dimensional subspace with orthonormal basis $V\in\mathbb C^{n\times k}$ ($V^*V=I_k$), and let $\theta_1\le\theta_2\le\dots\le\theta_k$ be the eigenvalues of the compression $A_{\mathcal V}=V^*AV$. Then
> $$
> \lambda_i\le\theta_i\le\lambda_{i+n-k},\qquad i=1,\dots,k .
> \tag{7}
> $$

Equation (6) is the $k=n-1$ special case of (7). An immediate consequence for Hermitian positive definite (HPD) linear systems ($\lambda_1>0$) is that an isometric projection can *never* worsen the spectral condition number: since $\lambda_1\le\theta_1\le\theta_k\le\lambda_n$,

> [!important] Isometric conditioning preservation
> For any HPD matrix $A\in\mathbb C^{n\times n}$ and any orthonormal basis $V\in\mathbb C^{n\times k}$ ($V^*V=I_k$),
> $$
> \kappa_2(V^*AV)=\frac{\theta_k}{\theta_1}\le\frac{\lambda_n}{\lambda_1}=\kappa_2(A).
> \tag{8}
> $$
> If instead a non-isometric basis $W=VT$ is used ($G=W^*W=T^*T\ne I_k$), Galerkin projection produces the generalised eigenvalue problem $(W^*AW)y=\theta Gy$: the pencil eigenvalues still equal $\theta_i$ and satisfy (7), whereas the unpreconditioned compressed matrix $W^*AW=T^*(V^*AV)T$ can suffer arbitrary gauge inflation up to $\kappa_2(W^*AW)\le\kappa_2(G)\kappa_2(A)$.

Equation (8) is the exact matrix-level theorem behind canonical gauge in Track TN (tn-01): when left and right environments are isometric, the local operator cannot be worse conditioned than the global operator; out of canonical gauge, $G\ne I$ inflates the local matrix condition number by $\kappa_2(G)$.

**Computed on (2) and on dense $N=4$ Heisenberg.** For the $3\times 3$ matrix (2), `eigen(A)` yields $\lambda_2=1.0000000000000004$ due to roundoff in the degenerate pair. Deleting row/column 3 gives $\begin{bmatrix}2&1\\1&2\end{bmatrix}$ with eigenvalues $1,3$, satisfying $1\le1\le1.0000000000000004\le3\le3$; deleting row/column 2 gives $\begin{bmatrix}2&0\\0&1\end{bmatrix}$ with eigenvalues $1,2$, satisfying $1\le1\le1.0000000000000004\le2\le3$.

For a nontrivial $n=16$ test of the shifted family (nla-01, Eq. (33)), treat the 4-site open spin-$\tfrac12$ Heisenberg Hamiltonian $H_4$ as a dense $16\times 16$ Hermitian matrix (`checks/output/nla/04-hermitian.txt`, §5), and form the shifted HPD operator $A_4=I+5(H_4-E_0 I)$ ($\kappa_2(A_4)=12.8301$, exact $1+5\Delta E$). Projecting onto a random 6-dimensional orthonormal basis $V_6\in\mathbb R^{16\times 6}$ and rescaling to a non-isometric basis $W_6=V_6\operatorname{diag}(1,10^{-1},10^{-2},10^{-2},10^{-3},10^{-3})$ ($\kappa_2(G_6)=10^6$) gives:

| test on dense $16\times 16$ $A_4$ | measured result | reference bound |
|---|---|---|
| $k=6$ interlacing $\lambda_i\le\theta_i\le\lambda_{i+10}$ | $0$ violations ($\theta_1=5.9063\in[1.0,11.3657]$) | Eq. (7) |
| isometric compression $\kappa_2(V_6^*A_4V_6)$ | $2.0887$ | $\le\kappa_2(A_4)=12.8301$ (ratio $0.1628$) |
| non-isometric $\kappa_2(W_6^*A_4W_6)$ vs. pencil | $1.381\times 10^6$ (naive $\kappa$) | pencil $\max\lvert\theta_{\mathrm{pencil}}-\theta\rvert=7.11\times 10^{-15}$ |

**Symmetry sectors and degeneracy under perturbation.** If a Hermitian operator $A$ commutes with another Hermitian operator $Q_{\mathrm{sym}}$ ($[A,Q_{\mathrm{sym}}]=0$, such as total magnetisation $\hat S^z$ in spin chains), $A$ block-diagonalises across the eigenspaces (symmetry sectors) of $Q_{\mathrm{sym}}$. Restricting a solve to one sector eliminates couplings to all other sectors and can remove near-degeneracies *between* distinct sectors. Inside a *single* degenerate sector, however, no perturbation gap protects individual eigenvectors: perturbing (2) by $tE$ with $E=e_1e_3^{\mathsf T}+e_3e_1^{\mathsf T}$ splits the degenerate pair at $\lambda=1$ into $1\mp t/\sqrt2$ (total split $\sqrt2\,t$):

| $t$ | computed eigenvalues near $1$ | split |
|---|---|---|
| $10^{-4}$ | $0.99992929,\ 1.00007071$ | $1.41\times10^{-4}$ |
| $10^{-6}$ | $0.99999929,\ 1.00000071$ | $1.41\times10^{-6}$ |

The *projector* onto the 2-dimensional pair is well conditioned (gap $2$ to $\lambda=3$), whereas individual eigenvectors inside it rotate arbitrarily under $O(t)$ perturbations — the Hermitian specialisation of Wedin's theorem (nla-02, Eq. (9)). sym-03 shows how `ITensors.jl` enforces Abelian block-diagonalisation structurally via flux-conserving `QNIndex` storage so truncation and Krylov updates cannot leak amplitude across sectors.

## 4. Rayleigh–Ritz, residuals, and Galerkin

When an iterative solver builds a $k$-dimensional subspace $\mathcal V$ with orthonormal basis $V\in\mathbb C^{n\times k}$ ($V^{*}V=I_k$), Rayleigh–Ritz extracts approximate eigenpairs by diagonalising the small compressed matrix $A_{\mathcal V}=V^{*}AV$ and certifies their accuracy through the residual norm:

$$
A_{\mathcal V}=V^{*}AV,\qquad A_{\mathcal V}y_j=\theta_j y_j,\qquad
x_j=Vy_j,\qquad j=1,\dots,k ,
\tag{9}
$$

calling $\theta_j$ the Ritz values and $x_j$ the Ritz vectors. Let $R_{\mathrm{res}}=AV-VA_{\mathcal V}$ be the subspace residual matrix; then the residual vector $r_j=Ax_j-\theta_j x_j$ satisfies

$$
\|Ax_j-\theta_j x_j\|_2=\|R_{\mathrm{res}}y_j\|_2\le\|R_{\mathrm{res}}\|_2 .
\tag{10}
$$

To see why a small residual locates an eigenvalue, expand the unit vector $x_j$ in the eigenbasis (1) of $A$, $x_j=\sum_{i=1}^n \alpha_i u_i$ with $\sum_i|\alpha_i|^2=1$: then $\|Ax_j-\theta_j x_j\|_2^2=\sum_i|\lambda_i-\theta_j|^2|\alpha_i|^2\ge\min_i|\lambda_i-\theta_j|^2$. When the Ritz cluster is separated from the remainder of $\sigma(A)$ by a gap $\delta>0$, projecting into that complement divides by $\delta$ (Davis–Kahan):

> [!important] Ritz eigenvalue and subspace bounds
> For each Ritz pair $(\theta_j,x_j)$ with residual $r_j=Ax_j-\theta_j x_j$, there exists $\lambda\in\sigma(A)$ such that
> $$
> |\theta_j-\lambda|\le\|r_j\|_2\le\|R_{\mathrm{res}}\|_2 ,
> \tag{11}
> $$
> and if $\{\theta_1,\dots,\theta_k\} \subset [\alpha,\beta]$ is separated from the remaining eigenvalues $\sigma(A)\setminus\hat\Lambda$ by an interval gap $\delta > 0$ (i.e. $(\sigma(A)\setminus\hat\Lambda)\cap(\alpha-\delta,\beta+\delta)=\varnothing$), the principal angles $\Theta(\mathcal V,\hat{\mathcal U})$ to the matching invariant subspace $\hat{\mathcal U}$ satisfy
> $$
> \|\sin\Theta(\mathcal V,\hat{\mathcal U})\|_2\le\frac{\|R_{\mathrm{res}}\|_2}{\delta}.
> \tag{12}
> $$
> (In Frobenius norm constant $1$ holds for arbitrary set distance $\delta$ without interval separation; in spectral norm, interleaved spectra replace constant $1$ by $\pi/2$.)

Inequality (11) is the *a posteriori* eigenvalue certificate printed by iterative eigensolvers; (12) is its subspace form for invariant/Schmidt bases.

**Computed.** Taking a Hermitian $4\times4$ matrix with spectrum $\{1,2,3,4\}$ and generic eigenvectors, and forming $\mathcal V$ by perturbing $u_1,u_2$ at scale $10^{-2}$:

| quantity | value |
|---|---|
| Ritz values $\theta_1,\theta_2$ | $1.0000653,\ 2.0004921$ |
| residual norm $\lVert R_{\mathrm{res}}\rVert_2$ | $3.417\times10^{-2}$ |
| $\max_j \operatorname{dist}(\theta_j,\sigma(A))$ | $4.92\times10^{-4}$ |
| $\sin\Theta(\mathcal V,\operatorname{span}\{u_1,u_2\})$ | $1.637\times10^{-2}$ |
| Davis–Kahan bound $\lVert R_{\mathrm{res}}\rVert_2/\delta$, $\delta = \lambda_3 - \theta_2 = 0.9995$ | $3.419\times10^{-2}$ |

Consistent with §2 Corollary 3, the eigenvalue error ($4.92\times 10^{-4}$) is quadratic in the $O(10^{-2})$ subspace perturbation, while $\sin\Theta$ ($1.637\times10^{-2}$) is linear and stays within a factor of $2.1$ below the rigorous Davis–Kahan bound $\|R_{\mathrm{res}}\|_2/\delta = 3.419\times10^{-2}$.

### 4.1 Galerkin for linear systems and Céa's lemma

Applying the same residual-orthogonality principle to a linear system $Ax=b$ gives the Galerkin condition, requiring $Ax_{\mathcal V}-b$ to be orthogonal to $\mathcal V$:

$$
V^{*}(Ax_{\mathcal V}-b)=0
\quad\Longleftrightarrow\quad
(V^{*}AV)\,y=V^{*}b,\qquad x_{\mathcal V}=Vy .
\tag{13}
$$

When $A$ is HPD, it defines the energy inner product $\langle u,v\rangle_A=v^{*}Au$ and norm $\|u\|_A=\sqrt{u^{*}Au}$. For any $v\in\mathcal V$, notice that $\langle x-x_{\mathcal V},\,x_{\mathcal V}-v\rangle_A=(x_{\mathcal V}-v)^{*}(b-Ax_{\mathcal V})=0$ by (13), so Pythagoras in the $A$-inner product gives $\|x-v\|_A^2=\|x-x_{\mathcal V}\|_A^2+\|x_{\mathcal V}-v\|_A^2$:

> [!important] Céa's lemma (HPD Galerkin optimality)
> For HPD $A$, the Galerkin solution $x_{\mathcal V}$ of (13) is the unique $A$-orthogonal projection of $x=A^{-1}b$ onto $\mathcal V$:
> $$
> \|x-x_{\mathcal V}\|_A=\min_{v\in\mathcal V}\|x-v\|_A .
> \tag{14}
> $$
> In particular, enlarging $\mathcal V$ never increases $\|x-x_{\mathcal V}\|_A$.

*Computed.* For $P=\begin{bmatrix}4&1&0.5\\1&3&0.2\\0.5&0.2&2\end{bmatrix}$, $b=(1,-1,0.5)^{\mathsf T}$ and a random 2-dimensional subspace $\mathcal V$, both sides of (14) give $\|x-x_{\mathcal V}\|_P=0.6425064$ with relative difference $0.0$. Céa's lemma is the source of CG's monotone $A$-norm error (nla-05) and monotone local convergence on HPD problems when $\mathcal V$ is fixed; bond truncation alters $\mathcal V$ and removes global monotonicity.

### 4.2 Petrov–Galerkin

Allowing the test space $\mathcal W$ to differ from the trial space $\mathcal V$ replaces (13) with $W^{*}(AVy-b)=0$. For non-Hermitian $A$ this flexibility becomes necessary when $0 \in W(A)$, where standard Galerkin projection $V^*AV$ can become singular or produce oscillating residuals. Petrov–Galerkin drops the $A$-norm minimisation principle and allows Ritz values outside the convex hull of $\sigma(A)$; nla-05 derives GMRES by choosing $\mathcal W=A\mathcal V$, which restores monotone residual minimisation in $\|\cdot\|_2$.

## 5. Power iteration, shift-and-invert, and what local solvers inherit

### 5.1 Power iteration, inverse iteration, and shift-and-invert

If $A$ has eigenvalues ordered by magnitude $|\mu_1|>|\mu_2|\ge\dots\ge|\mu_n|$ and unit starting vector $x^{(0)}=\sum_i \alpha_i u_i$ with $\alpha_1\ne 0$, repeated multiplication power iteration $x^{(k)}=A^k x^{(0)}/\|A^k x^{(0)}\|_2$ yields

$$
x^{(k)}\propto u_1 + \sum_{i\ge 2}\frac{\alpha_i}{\alpha_1}\left(\frac{\mu_i}{\mu_1}\right)^k u_i ,
$$

so the state error $\sin\theta(x^{(k)},u_1)$ shrinks linearly at rate $|\mu_2/\mu_1|^k$, and by §2 Corollary 3 the Rayleigh quotient $R(x^{(k)})$ converges at twice the rate $|\mu_2/\mu_1|^{2k}$. When $|\mu_2/\mu_1|\approx 1$ (small spectral gap relative to total bandwidth, typical of extensive Hamiltonians), direct power iteration is slow.

**Shift-and-invert** accelerates convergence around any target shift $s\notin\sigma(A)$ by replacing $A$ with its resolvent filter:

$$
g_s(A)=(A-sI)^{-1},
\qquad
\text{eigenvector error }\sim\left|\frac{\lambda_{\mathrm{near}}-s}{\lambda_{\mathrm{next}}-s}\right|^k,
\qquad
\text{Rayleigh error }\sim\left|\frac{\lambda_{\mathrm{near}}-s}{\lambda_{\mathrm{next}}-s}\right|^{2k},
\tag{15}
$$

which maps the eigenvalue $\lambda_{\mathrm{near}}$ closest to $s$ to the largest eigenvalue of $g_s(A)$ (inverse iteration is the special case $s=0$; Rayleigh-quotient iteration updates $s_k=R(x^{(k)})$ at each step to achieve cubic convergence for Hermitian matrices). The implicit trapezoid propagator satisfies the exact rational identity $(I+c(H-sI))^{-1}(I-c(H-sI)) = -I + 2(I+c(H-sI))^{-1}$, linking a class-L+ solve directly to the shifted resolvent (15).

**Computed on dense $16\times 16$ $H_4$ (`checks/output/nla/04-hermitian.txt`, §5).** For $H_4$ ($E_0=-1.616025$, $E_1=-0.957107$, $E_{\max}=0.75$), power iteration on $M=(E_{\max}+1)I-H_4$ has spectral contraction ratio $\mu_2/\mu_1=0.80424$, whereas shift-and-invert $(H_4-sI)^{-1}$ at $s=E_0-0.1$ has contraction ratio $|(\lambda_1-s)/(\lambda_2-s)|=0.1318$:

| method & step $k$ | energy error $R(x^{(k)})-E_0$ | angle $\sin\theta(x^{(k)},u_1)$ |
|---|---|---|
| power iteration, $k=5$ | $6.16\times 10^{-1}$ | $9.30\times 10^{-1}$ |
| power iteration, $k=10$ | $2.66\times 10^{-1}$ | $6.34\times 10^{-1}$ |
| power iteration, $k=20$ | $5.61\times 10^{-3}$ | $9.23\times 10^{-2}$ |
| shift-and-invert, $k=2$ | $1.40\times 10^{-2}$ | $1.34\times 10^{-1}$ |
| shift-and-invert, $k=4$ | $3.19\times 10^{-6}$ | $2.19\times 10^{-3}$ |
| shift-and-invert, $k=6$ | $9.44\times 10^{-10}$ | $3.78\times 10^{-5}$ |

Six shifted solves beat twenty unshifted multiplications by more than six orders of magnitude in energy error, and in every row $R(x^{(k)})-E_0$ scales as $\sin^2\theta$.

### 5.2 What the local block solvers inherit

In two-site DMRG (tn-01–tn-02, sym-03, and alg-01–alg-02), the local effective operator is $A_{\mathrm{loc}}=P_{\mathrm{blk}}^{*}HP_{\mathrm{blk}}$, where $P_{\mathrm{blk}}$ is the product basis of $[\text{left bond}]\otimes[\text{site}]\otimes[\text{site}]\otimes[\text{right bond}]$. The `ITensorMPS 0.4.2` eigensolve call runs Krylov Rayleigh–Ritz (nla-05) inside that compressed block:

- **when the block basis is isometric** (canonical gauge, tn-01), (7)–(8) guarantee that local eigenvalues interlace $\sigma(H)$ and, for HPD shifted operators, $\kappa_2(A_{\mathrm{loc}})\le\kappa_2(A)$;
- **exact local solves** satisfy (11) (eigenproblem) or (14) (HPD linear solve), but across sweeps SVD truncation alters the subspace $\mathcal V$ and invalidates global monotonicity;
- **for non-Hermitian local operators** (class L~, nla-01, §5), (4)–(14) do not exist: eigenvalues can be complex and Ritz values can escape the spectrum.

## 6. The non-Hermitian contrast

For a general square matrix $A$, the unitary Schur decomposition replaces (1):

$$
A=QTQ^{*},\qquad T \text{ upper triangular},\qquad \sigma(A)=\{\,T_{11},\dots,T_{nn}\,\},
\tag{16}
$$

with $Q$ unitary. $A$ is normal iff $T$ is diagonal; otherwise the strictly upper-triangular part of $T$ (the *departure from normality*) causes three characteristic failures, all grounded in nla-03's $\varepsilon$-pseudospectrum $\Lambda_\varepsilon(A)$ (nla-03, Eq. (12)):

**Eigenvalue conditioning.** If $x_j$ is a right and $y_j$ a left eigenvector for a simple eigenvalue $\lambda_j$ ($y_j^{*}x_j\ne 0$), the **eigenvalue condition number** is

$$
\kappa(\lambda_j)=\frac{\|y_j\|_2\|x_j\|_2}{|y_j^{*}x_j|}
\tag{17}
$$

(equal to $1/|y_j^{*}x_j|$ when $\|x_j\|_2=\|y_j\|_2=1$), measuring the first-order sensitivity of $\lambda_j$ to perturbations of $A$ (eigenvector sensitivity additionally divides by the spectral separation $\min_{i\ne j}|\lambda_j - \lambda_i|$). For the $2\times 2$ Jordan-perturbed family ($\zeta>0$)

$$
J(\zeta)=\begin{bmatrix}1&1\\ \zeta&1\end{bmatrix},
\qquad
\lambda_\pm=1\pm\sqrt{\zeta},\quad
x_\pm=\begin{pmatrix}1\\ \pm\sqrt{\zeta}\end{pmatrix},
\tag{18}
$$

the angle between $x_+$ and $x_-$ is $2\arctan\sqrt\zeta$ and $\kappa_2(X)\approx 1/\sqrt\zeta$ (exact $\kappa(\lambda_\pm)\sim 1/(2\sqrt\zeta)$, eigenvectors nearly parallel):

| $\zeta$ | eigenvalues | eigenvector angle | $\kappa_2(X)$ |
|---|---|---|---|
| $10^{-4}$ | $0.99,\ 1.01$ | $1.146^\circ$ | $100$ |
| $10^{-8}$ | $0.9999,\ 1.0001$ | $0.01146^\circ$ | $10^4$ |

The two-dimensional invariant subspace is well conditioned, whereas its eigenvector basis $X$ collapses as $\zeta\to 0$.

**Bauer–Fike (1960).** For diagonalisable $A=X\Lambda X^{-1}$ and any perturbation $E$,

$$
\sigma(A+E)\subset\bigcup_{i=1}^n
\Bigl\{\,z\in\mathbb C:|z-\lambda_i|\le\kappa_2(X)\|E\|_2\,\Bigr\} ,
\tag{19}
$$

so $\Lambda_\varepsilon(A)$ can expand to radius $\kappa_2(X)\varepsilon$ around $\sigma(A)$ rather than Weyl's $\varepsilon$. Testing `J(ζ)` against random $E=10^{-8}\cdot\texttt{randn}(2,2)$ (`checks/output/nla/04-hermitian.txt`, §4) confirms this scaling:
- at $\zeta=10^{-4}$ ($\kappa_2(X)=100$, $\|E\|_2=1.64\times 10^{-8}$), the Bauer–Fike bound $1.64\times 10^{-6}$ brackets the observed shift $3.10\times 10^{-7}$;
- at $\zeta=10^{-8}$ ($\kappa_2(X)=10^4$, $\|E\|_2=1.42\times 10^{-8}$), the bound $1.42\times 10^{-4}$ brackets the observed shift $1.58\times 10^{-5}$.

**Ritz values outside the spectrum.** Take $M=\begin{bmatrix}1&100\\0&2\end{bmatrix}$ and $v=(1,0.1)^{\mathsf T}/\sqrt{1.01}$. Then $R(v)=10.91089$, far outside $\sigma(M)=\{1,2\}$, even though the relative residual $\|Mv-R(v)v\|_2/\|M\|_2$ is $8.91\times10^{-3}$. Equivalently, $R(v)=10.91\in\Lambda_\varepsilon(M)$ at $\varepsilon\lesssim \|Mv-R(v)v\|_2$, showing directly how nla-03's pseudospectrum contains bogus Ritz values excluded from $[\lambda_1,\lambda_n]$ when $A$ is Hermitian.

This Hermitian/non-normal split directly separates the local-problem classes of nla-01, §5: a class-L+ shifted operator is HPD for $s<E_0+1/c$, so (7), (8), and (14) hold, whereas a class-L~ Kronecker sum $A\otimes I+B\otimes H$ has mode blocks $A+\lambda B$; for the unpreconditioned mixed Gauss–Legendre pair $A=V$, $B=\frac h2 S$ (blocks $M(\lambda)=V+\frac{h}{2}(\lambda-s)S$), these have complex eigenvalues for every $p\ge 2$ and every shift $s$ (while the modal form $K_{\mathrm{leg}}$ has complex eigenvalues for every $\lambda \ne s$ and reduces to $I_p$ at $\lambda = s$), eliminating variational bounds and requiring GMRES (nla-05).

## 7. Checks

Transcript: `checks/output/nla/04-hermitian.txt`, from

```
julia --project=checks checks/nla/04-hermitian.jl > checks/output/nla/04-hermitian.txt 2>&1
```

Julia 1.13.2, BLAS 4 threads, seed 20261029. Reproduce first:

| claim | check |
|---|---|
| $\lVert U^{*}U-I\rVert_2$ and residual for (2) | $3.20\times10^{-16}$, $5.66\times10^{-16}$ (§1) |
| Rayleigh quotient stays in $[1,3]$ | $0$ violations in 5000 samples (§1) |
| interlacing chains for (2) | $1\le1\le1.0000000000000004\le3\le3$ and $\le2\le3$ (§2) |
| Ritz eigenvalue error vs. $\lVert R_{\mathrm{res}}\rVert_2$ | $4.92\times10^{-4}$ vs. $3.42\times10^{-2}$ (§3) |
| Céa equality | relative difference $0.0$ (§3) |
| $N=4$ Heisenberg ($k=6$): interlacing & $\kappa_2(V^*A_4V)\le\kappa_2(A_4)$ | $0$ violations; $\kappa_2=2.09\le 12.83$ vs. $1.381\times 10^{6}$ non-isometric (§5) |
| power vs. shift-and-invert on $H_4$ | $5.61\times 10^{-3}$ (step 20) vs. $9.44\times 10^{-10}$ (step 6) (§5) |
| Jordan angle, $\kappa_2(X)$, Bauer–Fike | $2\arctan\sqrt\zeta$, $1/\sqrt\zeta$, $1.64\times 10^{-6}$ / $1.42\times 10^{-4}$ (§4) |
| Ritz outlier outside $\sigma(M)$ | $10.91\notin[1,2]$ with relative residual $8.91\times10^{-3}$ (§4) |

## 8. Summary

- Hermitian matrices admit real spectra and unitary diagonalisation (1); eigenvalues satisfy Courant–Fischer (5), and Rayleigh quotients achieve second-order accuracy in state errors.
- General $k$-dimensional isometric compressions $V^*AV$ interlace $\sigma(A)$ (7) and satisfy $\kappa_2(V^*AV)\le\kappa_2(A)$ (8); non-isometric bases yield a generalised pencil and inflate $\kappa_2(W^*AW)$ by up to $\kappa_2(W^*W)$.
- On HPD problems, Galerkin projection satisfies Céa's lemma (14); for any Hermitian problem, shift-and-invert (15) turns local spectral gaps around a target shift into fast geometric convergence.
- For non-normal matrices, Bauer–Fike (19) replaces Weyl, eigenvectors collapse while invariant subspaces stay stable, and small residuals can produce Ritz values inside $\Lambda_\varepsilon(A)$ far from $\sigma(A)$.

Next: [[docs/nla/05-krylov.md]] for the Krylov subspace algorithms (`GMRES`, `CG`, Lanczos, and $f(A)b$) built directly on these projections. Back: [[docs/nla/01-qr-householder.md]], [[docs/nla/02-svd.md]], and [[docs/nla/03-conditioning.md]].

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §5.2: `src/dmrg.jl:236-250`
