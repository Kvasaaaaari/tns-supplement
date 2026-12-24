---
title: "Krylov subspaces and the f(A)b principle"
tags:
  - method/krylov
  - method/arnoldi
  - method/gmres
  - method/lanczos
  - method/cg
  - concept/fab
  - track/nla
source: "Trefethen & Bau, Lectures 32–40; Saad (2003); Paige, Rozložník & Strakoš (2006); Liesen & Strakoš (2013); Güttel (2013); KrylovKit 0.10.4"
status: final
sr: passed
sr_basis: "6735e42@docs/05-krylov.md"
series: "TNs supplement"
track: "nla"
id: "nla-05"
aliases: ["nla-05"]
requires: ["nla-01", "nla-03", "nla-04"]
---

# Krylov subspaces and the $f(A)b$ principle

*Track NLA, nla-05 of the TNs supplement.*

> [!note] Where this chapter sits
> nla-01 constructed orthonormal bases via the orthogonal projector $P_j$, nla-03 supplied $\kappa(A)$, normwise backward error $\eta(\hat x)$, and $\varepsilon$-pseudospectra $\Lambda_\varepsilon(A)$, and nla-04 established variational Rayleigh–Ritz projection and shift-and-invert. Here all three converge into Krylov subspace methods: every linear solve, eigensolve, and matrix exponential in the stack reduces to projecting an operator $A$ (accessed solely through matrix–vector products $v\mapsto Av$) onto a low-dimensional Krylov subspace and applying a scalar function $f$ there.
>
> nla-01, §5 sorted the local problems into five classes (E, L+, L±, L~, X), alg-02 runs `linsolve` inside two-site sweeps, alg-01 runs Lanczos `eigsolve`, and alg-03 runs Krylov `exponentiate`. All four inherit their solvers, complexity, backward stability, and stopping traps from this chapter.

## 1. The Krylov subspace, Arnoldi, and Lanczos

When $A$ is too large to assemble or factor densely and is accessible only through matrix–vector products $v\mapsto Av$, simple power iteration discards every prior iterate and stalls at small spectral gaps. Retaining the entire span of past products defines the order-$k$ Krylov subspace for $A\in\mathbb C^{n\times n}$ and $b\in\mathbb C^n\setminus\{0\}$:

$$
\mathcal{K}_k(A,b)=\operatorname{span}\{b,Ab,\dots,A^{k-1}b\}
=\big\{\,p(A)b : p\in\mathcal{P}_{k-1}\,\big\},
$$

where $\mathcal{P}_{m}$ denotes complex polynomials of degree at most $m$. Starting from $v_1=b/\|b\|_2$ and building an orthonormal basis $V_k=[v_1\ \cdots\ v_k]$ step by step applies nla-01's orthogonal projector $P_{j+1}=I_n-V_jV_j^{*}$ to each new vector $Av_j$: $w_j=P_{j+1}(Av_j)=Av_j-\sum_{i=1}^j h_{ij}v_i$ with $h_{ij}=v_i^{*}Av_j$, and $v_{j+1}=w_j/h_{j+1,j}$ when $h_{j+1,j}=\|w_j\|_2>0$. Collecting columns $j=1,\dots,k$ gives the Arnoldi relation:

$$
AV_k = V_{k+1}\,\bar H_k, \qquad V_k^{*}V_k=I_k,\quad
\bar H_k\in\mathbb{C}^{(k+1)\times k}\ \text{upper Hessenberg},
\tag{1}
$$

with $H_k=V_k^{*}AV_k\in\mathbb C^{k\times k}$ its leading $k\times k$ square block. On the $8\times 8$ random non-normal test matrix in `checks/nla/05-krylov.jl` (§1, $k=6$), $V_k$ is orthonormal to $\|V_{k+1}^*V_{k+1}-I_7\|_2=5.49\times 10^{-16}$ and (1) holds to $\|AV_k-V_{k+1}\bar H_k\|_2=9.16\times 10^{-16}$.

> **Algorithm nla-05.1 (Arnoldi, modified Gram–Schmidt).**
>
> ```
> v1 = b/||b||;  beta = ||b||
> for j = 1, 2, ...
>     w = A*v[j]
>     for i = 1:j
>         h[i,j] = v[i]'*w;  w = w - h[i,j]*v[i]
>     end
>     h[j+1,j] = ||w||
>     if h[j+1,j] == 0: stop        # breakdown: the Krylov space is invariant
>     v[j+1] = w/h[j+1,j]
> end
> ```
>
> One matrix–vector product and $j$ inner products per step give $O(k^2 n)$ orthogonalisation work and $O(kn)$ storage after $k$ steps; column $j$ of $\bar H_k$ is what pass $j$ writes. Two failure modes matter: a zero $h_{j+1,j}$ (*happy breakdown* — $\mathcal K_j(A,b)$ is $A$-invariant and contains the exact solution), and loss of orthogonality among $v_1,\dots,v_k$ when $A$ is ill-conditioned or far from normal, repaired in dense drivers by reorthogonalising each new vector twice.

**The Hermitian specialisation: Lanczos.** When $A=A^{*}$, $H_k=V_k^{*}AV_k$ is both upper Hessenberg and Hermitian, hence Hermitian tridiagonal $T_k=\operatorname{tridiag}(\beta_{j-1},\alpha_j,\beta_j)$ ($h_{ij}=0$ for $i<j-1$):

$$
\beta_j v_{j+1} = Av_j - \alpha_j v_j - \beta_{j-1}v_{j-1},
\qquad
AV_k = V_k T_k + \beta_k v_{k+1}e_k^{\mathsf T},
\tag{2}
$$

with $\alpha_j=v_j^{*}Av_j\in\mathbb R$, $\beta_0v_0:=0$, and $\beta_j=\|Av_j-\alpha_jv_j-\beta_{j-1}v_{j-1}\|_2\ge 0$. Because only the two preceding vectors appear in (2), Lanczos reduces orthogonalisation cost to $O(kn)$ flops and fixed $O(n)$ vector storage per step (though finite precision eventually breaks short-recurrence orthogonality, §5). Only the Hermitian projection $T_k$ carries the variational interlacing guarantees of nla-04. For non-Hermitian $A$ (such as a class-L~ Kronecker sum, nla-01, §5), $\bar H_k$ remains full upper Hessenberg at $O(k^2n)$ work and $O(kn)$ storage.

The projected matrix $H_k=V_k^{*}AV_k$ compresses $A$ onto the Krylov directions excited by $b$. By nla-04, Eq. (8), whenever $A$ is HPD the condition number satisfies $\kappa_2(H_k)\le\kappa_2(A)$ and can be substantially smaller if $b$ has negligible weight along extreme eigenvectors — an operator-space restriction distinct from the spatial block projection $A_{\mathrm{loc}}$ of tn-01.

## 2. Two ways to choose the coefficients: Galerkin and least squares

Given $V_k$ with $\beta=\|b\|_2$ and $b=\beta V_{k+1}e_1$, choosing $x_k=V_k y\in\mathcal K_k(A,b)$ splits along two projection conditions: Galerkin projection solves a square $k\times k$ system that can break down if $H_k$ is singular, whereas least-squares projection minimises the residual norm over the $(k+1)\times k$ Hessenberg factor and avoids breakdown.

*Galerkin (FOM).* Require the residual $r_k=b-AV_ky$ to be orthogonal to $\mathcal K_k(A,b)$, i.e. $V_k^{*}(b-AV_k y)=0$. Using (1) gives the $k\times k$ square system (the full orthogonalization method):

$$
H_k\,y=\beta e_1,\qquad x_k^{\mathrm{FOM}}=V_ky .
\tag{3}
$$

*Least squares (GMRES).* Require $r_k\perp A\mathcal K_k(A,b)$ instead, which is a Petrov–Galerkin condition (nla-04, §4.2) choosing $y_k$ to minimise $\|b-AV_ky\|_2$. Using $b-AV_k y = V_{k+1}(\beta e_1 - \bar H_k y)$ together with the unitary invariance of the 2-norm ($V_{k+1}^{*}V_{k+1}=I_{k+1}$, nla-03, Eq. (2)) reduces the $n\times k$ least-squares problem to dimension $(k+1)\times k$:

$$
y_k=\arg\min_{y\in\mathbb C^k}\ \|b-AV_k y\|_2
   =\arg\min_{y\in\mathbb C^k}\ \|\beta e_1-\bar H_k y\|_2 ,
\qquad x_k^{\mathrm{GMRES}}=V_k y_k .
\tag{4}
$$

Rewriting $x_k^{\mathrm{GMRES}}=x_0+q_{k-1}(A)r_0$ with $r_0=b-Ax_0\in\mathbb C^n$ and $q_{k-1}\in\mathcal P_{k-1}$ sets $p_k(z)=1-zq_{k-1}(z)$:

> [!important] GMRES residual polynomial optimality
> Starting from $r_0=b-Ax_0$, step $k$ of exact-arithmetic GMRES produces $r_k=p_k(A)r_0$ with norm
> $$
> \|r_k\|_2 = \min_{\substack{p\in\mathcal{P}_k\\ p(0)=1}}\ \|p(A)r_0\|_2 .
> \tag{5}
> $$

Because FOM also lies in $x_0+\mathcal K_k(A,r_0)$, GMRES is never worse in the 2-norm: $\|r_k^{\mathrm{GMRES}}\|_2\le\|r_k^{\mathrm{FOM}}\|_2$, and GMRES cannot suffer pivot breakdown when $H_k$ is singular. On a random $20\times 20$ right-half-plane system (`checks/nla/05-krylov.jl`, §5):

| $k$ | FOM residual / $\lVert b\rVert_2$ | GMRES residual / $\lVert b\rVert_2$ |
|----:|-----------------------:|-------------------------:|
| 3 | $2.87\times 10^{-1}$ | $2.53\times 10^{-1}$ |
| 5 | $1.54\times 10^{-1}$ | $1.17\times 10^{-1}$ |
| 8 | $4.82\times 10^{-2}$ | $3.32\times 10^{-2}$ |
| 12 | $3.15\times 10^{-3}$ | $2.50\times 10^{-3}$ |

Even in exact arithmetic, restarted GMRES has non-increasing residuals ($\|r_{k+1}\|_2\le\|r_k\|_2$ across restart boundaries): restarts can cause stagnation at a plateau, never residual growth. In floating point, by contrast, orthogonality loss and recursive residual updates can produce residual spikes and premature stopping (§5).

> **Algorithm nla-05.2 (GMRES, with restarts).**
>
> ```
> x = x0;  r = b - A*x0
> repeat                                 # one restart cycle
>     beta = ||r||;  if beta <= tol: stop
>     v[1] = r/beta
>     for j = 1:k
>         Arnoldi step  ->  h[:,j], v[j+1]
>         apply the previous Givens rotations to column j
>         build the new rotation annihilating h[j+1,j];  apply it
>         update the residual estimate gamma[j+1]
>     end
>     y = back-substitution on the triangular factor
>     x = x + V_k*y;  r = b - A*x         # true residual, recomputed
> until the restart budget is exhausted
> ```
>
> Successive Givens rotations triangularise $\bar H_k$ incrementally at $O(k)$ work per step, exposing the predicted residual norm $|\gamma_{j+1}|$ without forming $x_j$ (where $\gamma_{j+1}$ is the $(j+1)$-st entry of the rotated vector $\beta e_1$). That $|\gamma_{j+1}|$ is the *recursive residual*, whereas $r=b-Ax$ at the end of a cycle is the *true residual*; §5 measures how far the two can drift apart. A restart clears $V_k$ after `krylovdim` Arnoldi steps ($k$) and begins a new cycle from $x$. In `KrylovKit 0.10.4`, `maxiter` counts restart cycles and `info.numiter` reports how many cycles ran, so `krylovdim = 10, maxiter = 1` (alg-02) executes one unrestarted cycle of at most ten matvecs.

### 2.1 Hand-checkable $3\times 3$ worked example: non-normal vs. symmetrised

A $3\times 3$ test isolates two contrasts directly: full Hessenberg reduction on a non-normal matrix versus tridiagonal reduction on its symmetrisation, and GMRES versus CG residual norms before termination. Take $A_3=\begin{bmatrix}2&1&2\\0&3&1\\0&0&4\end{bmatrix}$, its HPD symmetric part $A_{\mathrm{sym}}=\tfrac{1}{2}(A_3+A_3^{\mathsf T})$, and $b_3=(0,0,1)^{\mathsf T}$ (`checks/nla/05-krylov.jl`, §7).

Running Algorithm nla-05.1 on $(A_3,b_3)$ starts with $v_1=(0,0,1)^{\mathsf T}$ and $A_3 v_1=(2,1,4)^{\mathsf T}$, giving $h_{11}=4$, $h_{21}=\sqrt5\approx 2.23607$, and $v_2=(2,1,0)^{\mathsf T}/\sqrt5$. A second step computes $A_3 v_2=(5,3,0)^{\mathsf T}/\sqrt5$, giving $h_{12}=0$, $h_{22}=13/5=2.6$, $w_2=(-1,2,0)^{\mathsf T}/(5\sqrt5)$, and $h_{32}=1/5=0.2$:

$$
\bar H_2(A_3,b_3)=\begin{bmatrix}4 & 0\\ \sqrt5 & 13/5\\ 0 & 1/5\end{bmatrix},
\qquad
T_3(A_{\mathrm{sym}},b_3)=\begin{bmatrix}
4 & \sqrt5/2 & 0\\
\sqrt5/2 & 2.6 & 0.7\\
0 & 0.7 & 2.4
\end{bmatrix},
$$

matching the measured $|T_{13}|=0.0$ in `checks/output/nla/05-krylov.txt` (§7). Measured residuals $\|r_k\|_2$ across $k=1,2,3$:

| case & method | $k=1$ | $k=2$ | $k=3$ |
|---|---:|---:|---:|
| $A_3$ non-normal, GMRES | $4.880\times 10^{-1}$ | $4.284\times 10^{-2}$ | $9.19\times 10^{-34}$ |
| $A_{\mathrm{sym}}$ HPD, GMRES | $2.692\times 10^{-1}$ | $8.152\times 10^{-2}$ | $4.31\times 10^{-33}$ |
| $A_{\mathrm{sym}}$ HPD, CG | $2.795\times 10^{-1}$ | $8.553\times 10^{-2}$ | $1.24\times 10^{-16}$ |

On $A_{\mathrm{sym}}$, GMRES is slightly lower than CG in Euclidean residual at $k=1,2$ because GMRES minimises $\|r_k\|_2$ directly whereas CG minimises the $A_{\mathrm{sym}}$-norm error (§4), and both solve the $3\times 3$ system by $k=3$.

## 3. The $f(A)b$ principle, Gauss quadrature, and the polynomial–rational fork

When $H_k$ is invertible, FOM (3) computes $x_k=V_k H_k^{-1}V_k^{*}b$, evaluating $f(z)=z^{-1}$ on the projected matrix $H_k$. For any function $f$ analytic on a domain containing $\sigma(A)$, the general Krylov $f(A)b$ approximation is

$$
f(A)b \;\approx\; V_k\,f(H_k)\,V_k^{*}b ,
\tag{6}
$$

with $f(z)=z^{-1}$ for FOM, $f(z)=e^{-\tau z}$ for the Krylov propagator of alg-03, and $f(z)=(1+cz)^{-1}$ or $g(z)=(1-cz)/(1+cz)$ for an implicit trapezoid step (class L+, nla-01, §5). Every vector in $\mathcal K_k(A,b)$ equals $p(A)b$ for some $p\in\mathcal P_{k-1}$, and induction on (1) yields $V_k p(H_k) V_k^* b = p(A)b$ whenever $\deg p < k$. Because the Ritz values $\sigma(H_k)$ lie inside the convex hull of $\sigma(A)$ rather than on $\sigma(A)$ itself, bounding $\|f(A)b - V_k f(H_k)V_k^*b\|_2$ via any $p \in \mathcal P_{k-1}$ requires uniform approximation over the **convex hull** $[\lambda_{\min}, \lambda_{\max}]$ when $A$ is Hermitian (constant $2$):

$$
\|f(A)b - V_k f(H_k)V_k^{*}b\|_2
\;\le\; 2\,\min_{p\in\mathcal{P}_{k-1}}\ \max_{\lambda\in[\lambda_{\min},\,\lambda_{\max}]}
|f(\lambda)-p(\lambda)|\,\|b\|_2 .
\tag{7}
$$

(For general normal $A$, $\sigma(H_k)$ lies inside the field of values $W(A) = \operatorname{conv}\sigma(A)$, and Crouzeix–Palencia gives the analogous bound on $W(A)$ with constant $1 + (1 + \sqrt{2})$ in place of $2$.)

**Gauss–Christoffel quadrature interpretation.** For Hermitian $A$ with Lanczos tridiagonal factor $T_k=S\Theta S^{*}$ ($S^*S=I_k$, $\Theta=\operatorname{diag}(\theta_1,\dots,\theta_k)$), projecting (6) against $b$ turns matrix functional evaluation into a $k$-point Gaussian quadrature rule with Ritz nodes $\theta_j$ and weights $\omega_j=|e_1^{\mathsf T}s_j|^2$:

$$
b^{*}V_k f(T_k)V_k^{*}b = \|b\|_2^2 \sum_{j=1}^k |e_1^{\mathsf T}s_j|^2\,f(\theta_j),
\tag{8}
$$

which reproduces $b^{*}p(A)b$ exactly for all polynomials $p\in\mathcal P_{2k-1}$. Measured in `checks/output/nla/05-krylov.txt` (§5, §8) for $f(z)=e^{-z}$:
- **2-level ($H_2=\operatorname{diag}(0,4)$, $b_2=(1,1)^{\mathsf T}/\sqrt2$):** (8) gives $0.1353$ at $k=1$ (exact $0.5092$, $73\%$ error) and zero error at $k=2$.
- **4-level rotated ($\sigma(H_q)=\{0,1,5,10\}$):** relative quadrature error drops across $k=1,2,3,4$ as $9.47\times 10^{-1} \to 2.97\times 10^{-1} \to 2.24\times 10^{-2} \to 1.29\times 10^{-15}$ (matching vector error $7.37\times 10^{-16}$ at $k=4$).
- **30-level ($\sigma=\{1,\dots,30\}$):** relative vector error of (6) falls as $4.29\times 10^{-1}$ ($k=5$), $2.63\times 10^{-2}$ ($k=10$), $1.76\times 10^{-7}$ ($k=20$), and $3.74\times 10^{-11}$ ($k=25$).

### 3.1 Polynomial Krylov versus rational and Padé approximation

Comparing (5) and (7) separates polynomial Krylov methods ($p_{k-1}(A)b$) from rational / Padé propagators ($r_p(A)b$) for the imaginary-time propagator $e^{-\tau\hat H_s}$ on a stiff extensive spectrum $\sigma(\hat H_s)\subset[0,\Delta E]$ ($\Delta E\propto N$):

- **Polynomial Krylov ($V_k e^{-\tau T_k}V_k^*b$, alg-03)** uses only matvecs $\hat H_s v$ with no linear solves. However, polynomial approximation of $e^{-\tau z}$ on $[0,\Delta E]$ requires $k=O(\sqrt{\tau\Delta E})$ steps before superlinear decay begins (Hochbruck & Lubich 1997; 2010), growing as $\sqrt{N}$ or forcing small substeps when $\tau\Delta E$ is large.
- **Rational and Padé methods (Güttel 2013)** trade bare matvecs for shifted linear solves $(I+\gamma\hat H_s)^{-1}$, i.e. class-L+ or class-L~ local problems. Because $A$-stable rational functions remain bounded across unbounded $[0,\infty)$ at fixed degree, the $[1/1]$ trapezoid and $[p/p]$ Gauss–Legendre propagators remain unconditionally $A$-stable at large $\tau\Delta E$ (with $|r(\infty)| = 1$; actual stiff-mode damping $|r(\infty)| = 0$ requires $L$-stable subdiagonal Padé / collocation schemes), provided MPS bond dimensions stay bounded and local $\kappa_2$ permits convergence within `krylovdim` steps.

## 4. The Hermitian positive-definite case: CG

When $A$ is Hermitian positive definite (HPD), FOM (3) solves $T_k y=\beta e_1$ via short recurrences because $T_k$ is tridiagonal and positive definite. The resulting conjugate gradient (CG) method inherits nla-04's Céa lemma (nla-04, Eq. (14)):

> [!important] CG variational optimality and Chebyshev bound
> For HPD $A$ and exact arithmetic, iterate $x_k$ minimises the $A$-norm error over the Krylov space, decreasing monotonically with $k$:
> $$
> x_k=\arg\min_{x\in x_0+\mathcal{K}_k(A,r_0)}\ \|x-A^{-1}b\|_A ,
> \qquad \|e\|_A^2=e^{*}Ae .
> \tag{9}
> $$
> Minimising the Chebyshev polynomial $T_k$ shifted to $[\lambda_1,\lambda_n]$ gives the worst-case bound (written for $x_0 = 0$; in general replace $\|A^{-1}b\|_A$ by $\|x_0 - A^{-1}b\|_A$)
> $$
> \frac{\|x_k-A^{-1}b\|_A}{\|A^{-1}b\|_A}
> \;\le\; 2\left(\frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}\right)^{k},
> \qquad \kappa=\kappa_2(A).
> \tag{10}
> $$

Equation (10) is the *only* place in this review where a Krylov rate depends on $\kappa$ alone, and even here it is loose when eigenvalues cluster. Measured on $200\times 200$ SPD matrices with log-spaced spectra (`checks/nla/05-krylov.jl`, §3):

| $\kappa$ | iterations to $\lVert r\rVert/\lVert b\rVert<10^{-10}$ | bound (10) at that $k$ | realized $A$-norm error |
|---------:|-------------------------------------:|----------------------:|------------------------:|
| $10^2$ | $95$ | $1.05\times 10^{-8}$ | $2.17\times 10^{-10}$ |
| $10^4$ | $534$ | $4.60\times 10^{-5}$ | $1.19\times 10^{-9}$ |

Raising $\kappa$ by $10^2$ ($\sqrt{\kappa}$ by $10$) multiplied iteration count by $534/95\approx 5.62$ rather than $10$, and realized error beats (10) by orders of magnitude. Note also that when $A$ is Hermitian indefinite, the short-recurrence analogue that preserves a three-term recurrence and monotone residuals is MINRES (Paige & Saunders 1975), choosing least-squares coefficients on (2) instead of Galerkin.

> **Algorithm nla-05.3 (CG).**
>
> ```
> x = x0;  r = b - A*x0;  p = r;  rho = r'*r
> for k = 1, 2, ...
>     if ||r|| <= tol: stop
>     q = A*p;  alpha = rho/(p'*q)
>     x = x + alpha*p
>     r = r - alpha*q                    # recursive residual
>     rho_new = r'*r;  beta = rho_new/rho;  rho = rho_new
>     p = r + beta*p
> end
> ```
>
> One matrix–vector product and four vectors of $O(n)$ storage per step, independent of $k$. Because $r$ is updated recursively rather than recomputed from $b-Ax$, the norm tested at line 3 can diverge from the true residual near stagnation (§5).

Side by side:

| method | matvecs/step | storage | recurrence | optimality criterion |
|---|---:|---|---|---|
| FOM | $1$ | $V_k, H_k$ ($O(kn)$) | long (Hessenberg) | Galerkin (3) |
| GMRES | $1$ | $V_k, \bar H_k$ ($O(kn)$) | long, restarted | $\min \lVert r_k\rVert_2$ (4) |
| MINRES | $1$ | $5$ vectors ($O(n)$) | short (Hermitian) | $\min \lVert r_k\rVert_2$ on $T_k$ |
| CG | $1$ | $4$ vectors ($O(n)$) | short (HPD) | $\min \lVert x_k-x\rVert_A$ (9) |

## 5. Finite precision: residual drift and MGS-GMRES backward stability

In floating point, CG loses global orthogonality among $r_j$ after $O(\sqrt{\kappa})$ steps and its recursive residual $r_k$ decouples from the true residual $b-Ax_k$. Even in exact arithmetic, CG minimises the *$A$-norm error* (9) rather than the Euclidean residual norm $\|r_k\|_2$, which can rise transiently between steps; in floating point at $\kappa=10^{10}$, finite-precision stagnation and orthogonality loss prevent the solve from ever reaching machine residual (`checks/output/nla/05-krylov.txt`, §4):

| case & iter $k$ | recursive $\lVert r_k\rVert/\lVert b\rVert$ | true $\lVert b-Ax_k\rVert/\lVert b\rVert$ | $A$-norm error |
|---:|---:|---:|---:|
| $\kappa=10^{4}$, $400$ | $1.57\times 10^{-13}$ | $1.56\times 10^{-13}$ | $3.14\times 10^{-12}$ |
| $\kappa=10^{4}$, $800$ | $4.98\times 10^{-33}$ | $1.15\times 10^{-15}$ | $6.62\times 10^{-15}$ |
| $\kappa=10^{4}$, $1600$ | $7.07\times 10^{-69}$ | $1.15\times 10^{-15}$ | $6.62\times 10^{-15}$ |
| $\kappa=10^{10}$, $1000$ | $2.15\times 10^{-7}$ | $2.15\times 10^{-7}$ | $5.35\times 10^{-5}$ |
| $\kappa=10^{10}$, $2000$ | $1.41\times 10^{-6}$ | $1.41\times 10^{-6}$ | $2.31\times 10^{-5}$ |
| $\kappa=10^{10}$, $3000$ | $7.16\times 10^{-8}$ | $7.16\times 10^{-8}$ | $1.14\times 10^{-5}$ |

At $\kappa=10^{4}$, recursive residual underflows across 69 orders of magnitude while the true residual stalls at $1.15\times 10^{-15}$. At $\kappa=10^{10}$, the attainable accuracy scale is $\kappa\varepsilon_{\mathrm{mach}}=2.22\times 10^{-6}$ (nla-03, §4): the $A$-norm error decreases monotonically ($5.35\times 10^{-5} \to 2.31\times 10^{-5}\to 1.14\times 10^{-5}$) even across the step $1000\to 2000$ residual bump, and stalls near $\kappa\varepsilon_{\mathrm{mach}}$.

### 5.1 MGS-GMRES backward stability (Paige–Rozložník–Strakoš)

Since Householder orthogonalisation costs more storage/work in inner loops, practical GMRES implementations build $V_k$ with modified Gram–Schmidt (MGS); `KrylovKit 0.10.4` defaults to `ModifiedGramSchmidt2` (MGS with one reorthogonalisation pass). Even *without* reorthogonalisation, plain single-pass MGS-GMRES is backward stable despite losing orthogonality:

> [!important] Normwise backward stability of MGS-GMRES (Paige, Rozložník & Strakoš 2006)
> Running single-pass MGS-GMRES without reorthogonalisation loses orthogonality as $\|I_k-V_k^{*}V_k\|_2$ grows inversely with the **backward error** $\varepsilon_{\mathrm{mach}}/\eta(x_k)$ (rather than $\varepsilon_{\mathrm{mach}}/\|r_k\|_2$); nevertheless, the algorithm remains normwise backward stable in the sense of nla-03, Eq. (6): $\eta(x_k)=\|b-Ax_k\|_2/(\|A\|_2\|x_k\|_2+\|b\|_2)$ still reaches $O(\varepsilon_{\mathrm{mach}})$ right as $\|I_k-V_k^{*}V_k\|_2$ reaches $O(1)$.

Measuring single-pass MGS-GMRES (no reorthogonalisation) on a $50\times 50$ matrix with $\kappa_2=10^{14}$ and unit random $b$ (`checks/output/nla/05-krylov.txt`, §9):

| $k$ | orthogonality loss $\lVert V_k^{*}V_k-I_k\rVert_2$ | recursive $\lvert\gamma_{k+1}\rvert/\lVert b\rVert$ | true $\lVert b-Ax_k\rVert/\lVert b\rVert$ | backward error $\eta(x_k)$ |
|---:|---:|---:|---:|---:|
| $10$ | $8.02\times 10^{-14}$ | $7.61\times 10^{-1}$ | $7.61\times 10^{-1}$ | $6.71\times 10^{-4}$ |
| $30$ | $1.30\times 10^{-8}$ | $4.28\times 10^{-1}$ | $4.28\times 10^{-1}$ | $9.80\times 10^{-10}$ |
| $40$ | $7.91\times 10^{-6}$ | $2.52\times 10^{-1}$ | $2.52\times 10^{-1}$ | $1.14\times 10^{-12}$ |
| $50$ | $5.98\times 10^{-2}$ | $4.94\times 10^{-5}$ | $2.78\times 10^{-4}$ | $3.66\times 10^{-17}$ |
| $55$ | $1.00$ | $4.12\times 10^{-6}$ | $3.48\times 10^{-4}$ | $4.59\times 10^{-17}$ |

At $k=55$, orthogonality has collapsed ($\|V_k^{*}V_k-I_k\|_2=1.00$) and the recursive Givens estimate ($4.12\times 10^{-6}$) understates the true residual ($3.48\times 10^{-4}$) by nearly two orders of magnitude. Even so, $\eta(x_{50})=3.66\times 10^{-17}$ already reached machine backward stability before rank collapse. To prevent premature stopping when recursive Givens estimates drift, GMRES implementations recompute true residuals at restarts (Algorithm nla-05.2). In addition, practical Arnoldi drivers—such as hand-written reference local solvers—pair modified Gram–Schmidt with one reorthogonalisation pass (Daniel–Gragg–Kaufman–Stewart, "twice is enough"), restoring $\|I_k - V_k^* V_k\|_2 = O(\varepsilon_{\mathrm{mach}})$ while guarding three edge cases: dynamic real-to-complex scalar promotion when a complex operator acts on a real right-hand side, nonzero initial guesses with $b = 0$ (avoiding premature zero-RHS short-circuiting), and happy-breakdown / Krylov-singularity exits.

## 6. Symmetric indefinite: MINRES is absent, and solver dispatch

An adaptive shift such as the Rayleigh quotient can reach $s \ge E_0 + 1/c$ and make the shifted operator (nla-01, Eq. (33)) Hermitian indefinite (nla-01, Eq. (35)). Theory assigns Hermitian indefinite systems to MINRES, which is absent from `KrylovKit 0.10.4`:

- `KrylovKit.linsolve` selects `CG` only when `ishermitian && isposdef`; otherwise it falls back to `GMRES`, carrying the explicit source comment `# TODO: implement MINRES for symmetric but not posdef; for now use GRMES`.
- Calling CG on an indefinite problem breaks down: for $A=\operatorname{diag}(1,-1)$, $b=(1,1)^{\mathsf T}$, the first search direction has $p^{*}Ap=0$ and CG returns `NaN` (with KrylovKit warning `norm of residual = NaN`), whereas `GMRES` solves both this $2\times 2$ test and an indefinite $3\times 3$ test `diag(1,-2,3)` to machine zero (`5.44e-16` / `0.0`, §6).

Across the linear-system classes of nla-01, §5, solver eligibility splits into three cases:

1. **Class L+, HPD shifted system ($A=a_0\hat I+a_1\hat H$ with $s<E_0+1/c$, nla-01, Eq. (35)):** Both $A$ and its isometric two-site block projection $A_{\mathrm{loc}}=P^{*}AP$ are HPD (nla-04, Eq. (8)). `KrylovKit` CG (`ishermitian = true, isposdef = true`) is mathematically valid and applicable, though `ITensorMPS.linsolve` leaves both flags `false` by default unless `updater_kwargs` overrides them (alg-02, §2).
2. **Class L±, Hermitian indefinite shifted system ($s\ge E_0+1/c$):** $A_{\mathrm{loc}}$ becomes Hermitian indefinite. CG breaks down (`NaN`), MINRES is absent in `KrylovKit 0.10.4`, and GMRES is the only available fallback.
3. **Class L~, Kronecker sum with non-normal $A,B$:** The operator is non-Hermitian and non-normal with complex eigenvalues (for example the mixed Gauss–Legendre pair $A=V$, $B=\frac h2 S$ for every $p\ge 2$ and every shift $s$, and the modal form $A=I_p, B=\frac h2\tilde S$ on every eigenmode $\lambda \ne s$); neither CG nor MINRES applies in any regime, so GMRES is mandatory.

## 7. What `ITensorMPS.linsolve` actually calls

Understanding the two stopping traps of alg-02—absolute `tol` scaling and silent non-convergence under `maxiter = 1`—requires tracing the call stack of a sweep linear solve:

```
ITensorMPS.linsolve(M, b, x0, α, β; updater_kwargs = (; krylovdim, maxiter, tol, verbosity))
  → KrylovKit.linsolve(operator, b, x0, α, β; ...)      # ReducedLinearProblem
  → alternating_update(...)                              # one sweep of local solves
  → linsolve_updater(problem, init; ...)                 # per-bond solve
  → KrylovKit.linsolve(A_local, b_local; krylovdim, maxiter, tol, ishermitian, ...)
```

Typical calls pass `maxiter = 1` with a small `krylovdim` (10–20) and a tight absolute `tol` such as `1e-12`. See `ITensorMPS 0.4.2` for the sweep updater architecture and `KrylovKit 0.10.4` for the inner drivers.

Two interface properties govern diagnostics in alg-02:

1. **`tol` is absolute (nla-03, §4.1).** `KrylovKit.linsolve` interprets `tol` strictly as an absolute residual threshold, so its relative stringency scales with $1/\|b_{\mathrm{local}}\|_2$.
2. **`maxiter = 1` with silent non-convergence.** Setting `maxiter = 1` caps each local solve at one unrestarted cycle of `krylovdim` matvecs (Algorithm nla-05.2), making it a bounded Krylov sweep rather than a fully converged inverse, while `linsolve_updater` discards `info.converged` without warning.

## 8. Non-normal convergence: field of values and pseudospectra

On a normal matrix, (5) reduces to polynomial approximation on $\sigma(A)$. For non-normal $A$ that reduction fails completely: eigenvalues do not capture either Jordan chains or ill-conditioned eigenvector bases (`checks/nla/05-krylov.jl`, §2), where $J_8(1)=I_8+\operatorname{diag}_1(1)$ is the $8\times 8$ Jordan block at $1$:

| matrix | spectrum $\sigma(A)$ | GMRES residuals at $k=1,\dots,8$ |
|--------|----------|----------------------------|
| Jordan block $J_8(1)$ | $\{1\}$ | $0.174, 0.124, 0.101, 0.088, 0.078, 0.071, 0.066, 1.17\times 10^{-32}$ |
| Hermitian $\operatorname{diag}(1,\dots,8)$ | $\{1,\dots,8\}$ | $1.28, 0.717, 0.406, 0.213, 0.097, 0.035, 8.82\times 10^{-3}, 3.91\times 10^{-34}$ |
| $X\operatorname{diag}(1,\dots,8)X^{-1}$, $\kappa_2(X)=5.35\times 10^{5}$ | $\{1,\dots,8\}$ | $2.72, 2.61, 2.50, 2.29, 2.27, 1.15, 0.811, 4.01\times 10^{-28}$ |

Two tools replace $\sigma(A)$ in non-normal GMRES analysis (neither yielding a simple $\kappa$-rate without domain geometry):

1. **Field of values $W(A)$.** Define the convex compact set $W(A)=\{\,v^{*}Av : v\in\mathbb C^n,\,\|v\|_2=1\,\}$. Whenever $0\notin W(A)$ with distance $\nu(W(A))=\min_{z\in W(A)}|z|>0$, Eisenstat–Elman–Schultz (1983) guarantees geometric reduction

   $$
   \frac{\|r_k\|_2}{\|r_0\|_2}\;\le\;\left(1-\frac{\nu(W(A))^2}{\|A\|_2^2}\right)^{k/2},
   \tag{11}
   $$

   and Crouzeix–Palencia (2017) gives $\|r_k\|_2/\|r_0\|_2\le (1+\sqrt2)\min_{p\in\mathcal P_k,\,p(0)=1}\max_{z\in W(A)}|p(z)|$.
2. **$\varepsilon$-Pseudospectrum $\Lambda_\varepsilon(A)$ (nla-03, Eq. (12)).** By the Cauchy integral representation of $p(A)$ around $\partial\Lambda_\varepsilon(A)$ (Trefethen & Embree 2005):

> [!important] Pseudospectral contour bound for GMRES
> Let $\varepsilon>0$ and let $L_\varepsilon$ be the arc length of the boundary $\partial\Lambda_\varepsilon(A)$ enclosing $\sigma(A)$. Then
> $$
> \|p(A)\|_2\;\le\;\frac{L_\varepsilon}{2\pi\varepsilon}\max_{z\in\partial\Lambda_\varepsilon(A)}|p(z)|,
> \qquad
> \frac{\|r_k\|_2}{\|r_0\|_2}
> \;\le\;\frac{L_\varepsilon}{2\pi\varepsilon}\min_{\substack{p\in\mathcal{P}_k\\ p(0)=1}}
> \max_{z\in\partial\Lambda_\varepsilon(A)}|p(z)|.
> \tag{12}
> $$

Unlike (7), both (11) and (12) replace $\sigma(A)$ with a larger domain ($W(A)$ or $\Lambda_\varepsilon(A)$) weighted by geometry-dependent constants; when $0\in W(A)$ or $\Lambda_\varepsilon(A)$ encloses the origin (typical of non-normal matrices with large $\kappa_2(X)$), no fast decay rate is guaranteed until $k$ reaches the dimension of the Jordan block or ill-conditioned non-normal invariant subspace. This is why class-L~ systems with non-normal $A,B$ cannot be analysed with CG or eigenvalue-only intuition.

## 9. Checks

Transcript: `checks/output/nla/05-krylov.txt`, from

```
julia --project=checks checks/nla/05-krylov.jl > checks/output/nla/05-krylov.txt 2>&1
```

Julia 1.13.2, KrylovKit 0.10.4, BLAS 4 threads, seed 20261029. Reproduce first:

| claim | check |
|---|---|
| Arnoldi $\bar H_k$ and orthogonality on $8\times 8$ non-normal | $\lVert V'V-I\rVert=5.49\times 10^{-16}$, residual $9.16\times 10^{-16}$ (§1) |
| $3\times 3$ non-normal $\bar H_2$ & symmetrised $T_3$ | $\bar H_{:,2}=[0.0, 2.6, 0.2]$, $\lvert T_{13}\rvert=0.0$ (§7) |
| 4-level $\{0,1,5,10\}$ Gauss–Christoffel $\exp(-z)$ | rel. error $1.29\times 10^{-15}$ at $k=4$ (§8) |
| CG Chebyshev bound vs. realized ($\kappa=10^2, 10^4$) | $95$ iters ($2.17\times 10^{-10}$), $534$ iters ($1.19\times 10^{-9}$) (§3) |
| CG recursive vs. true residual drift ($\kappa=10^4, 10^{10}$) | $4.98\times 10^{-33}$ vs. $1.15\times 10^{-15}$ at iter $800$ (§4) |
| MGS-GMRES without reorth ($\kappa=10^{14}$, $n=50$) | $\lVert V'V-I\rVert=1.00$, rec $4.12\times 10^{-6}$ vs. true $3.48\times 10^{-4}$, $\eta=4.59\times 10^{-17}$ (§9) |
| `KrylovKit.linsolve` on $\operatorname{diag}(1,-1)$ | `isposdef=true` $\to$ `NaN`; `ishermitian=true` $\to$ $0.0$ (§6) |

## 10. Summary

- Every Krylov method projects $A$ onto $\mathcal K_k(A,b)$ via nla-01's orthogonal projector $P_{j+1}$, yielding the Arnoldi relation (1) and, for Hermitian $A$, the three-term Lanczos recurrence (2).
- Galerkin gives FOM (3) and least squares gives GMRES (4)–(5); exact-arithmetic restarted GMRES is monotone non-increasing, while MGS-GMRES achieves normwise backward stability even as orthogonality collapses (Paige–Rozložník–Strakoš).
- Matrix functions unify via $f(A)b\approx V_kf(H_k)V_k^*b$ (6) and Gauss–Christoffel quadrature (8), contrasting $O(\sqrt{\tau\Delta E})$ polynomial barriers against rational/Padé propagators.
- For HPD $A$, CG is the unique variational instance with Chebyshev rate (10); in finite precision, recursive residuals decouple from true residuals near $\kappa\varepsilon_{\mathrm{mach}}$.
- `KrylovKit 0.10.4` lacks MINRES: CG applies to class L+ (if flagged), whereas class L± and class L~ both execute GMRES, governed on non-normal operators by $W(A)$ (11) and $\Lambda_\varepsilon(A)$ (12).

Next: Track TN opens with [[docs/tn/01-mps-geometry.md]] (MPS/MPO geometry and the projected local problem). Back: [[docs/nla/01-qr-householder.md]], [[docs/nla/02-svd.md]], [[docs/nla/03-conditioning.md]], [[docs/nla/04-hermitian.md]].

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §2: `linsolve.jl:60,94`
- §6: `KrylovKit 0.10.4`, `src/linsolve/linsolve.jl:126-152`
- §7: `src/solvers/linsolve.jl`, `src/solvers/alternating_update.jl`
- §7: `src/linsolve/gmres.jl`, `src/linsolve/linsolve.jl:50-66,118-152`, `src/eigsolve/lanczos.jl`, `src/matrixfun/exponentiate.jl`
- §7: `linsolve.jl:50-66`
- §7: `ITensorMPS/src/solvers/linsolve.jl:3-13`
