---
title: "Non-normal stage systems, preconditioning, and reconstruction conditioning"
tags:
  - method/collocation
  - concept/non-normal
  - concept/conditioning
  - concept/preconditioning
  - track/case-a
source: "imaginary_time_evo: src/spectral.jl, src/trapezoid.jl, docs/spectral.md, docs/benchmarks_paper_L100.md; Hairer & Wanner (1996)"
status: final
sr: passed
sr_basis: "6735e42@docs/A2-stage-systems.md"
series: "TNs supplement"
track: "cases"
id: "case-a-02"
aliases: ["case-a-02"]
requires: ["nla-03", "nla-04", "nla-05", "tn-01", "sym-03", "alg-02", "case-a-01"]
---

# Non-normal stage systems, preconditioning, and reconstruction conditioning

*Case A, case-a-02 of the TNs supplement.*

> [!note] Where this chapter sits
> case-a-01 established the implicit imaginary-time propagators: the $[1/1]$ Padé trapezoid rule (Hermitian positive definite for $s < E_0 + 2/\Delta\tau$) and the $[p/p]$ Padé Gauss–Legendre collocation scheme (plus the $L$-stable Radau IIA variant). This chapter analyses the non-normal collocation stage operator (synthesised alongside the HPD trapezoid and TDVP paths in case-a-03, §1): its complex spectrum, exact tridiagonal Legendre modal form $\tilde S = V^{-1}S$ and $W$-metric vs. Euclidean coercivity, why complex eigendecomposition, Real Schur (`:schur`), and stage normal equations fail, and how `:quadrature`, Hairer–Wanner (`:hw`), `:modal`, and Radau IIA endpoint completions separate $h\Delta E$ post-solve amplification from asymptotic $L$-damping.

## 1. What kind of operator is the stage system?

Unlike the Hermitian trapezoid step of case-a-01 Eq. (1), the $p$-stage Gauss–Legendre collocation step couples all $p$ stages across a stiff panel ($h\Delta E \gg 1$) through a non-normal matrix, ruling out every solver that relies on real spectra. The unpreconditioned collocation matrix of case-a-01, Eq. (2) on a panel of width $h$ (with $c=h/2$ and shift $s$) is the Kronecker sum

$$
K=V\otimes\hat I+\frac h2\,S\otimes(\hat H-s\hat I).
\tag{1}
$$

Its spectral structure separates one Hamiltonian eigenmode at a time: for an eigenstate of $\hat H$ with eigenvalue $\lambda$, the $p\times p$ stage block is

$$
M(\lambda)=V+\frac h2(\lambda-s)\,S ,
\qquad
\sigma(K)=\bigcup_{\lambda\in\sigma(\hat H)}\sigma\!\left(M(\lambda)\right).
\tag{2}
$$

With $z=h(\lambda-s)$, $M(\lambda)=V+\frac z2S$ is the denominator matrix of case-a-01's Padé stability function $R_p(z)$. Several structural properties, all measured in `checks/output/cases/case-a-implicit-ite/02-stage-systems.txt` (§1), fix which solvers can work:

**$V$, $S$, and $\tilde S=V^{-1}S$ are non-normal.** At $p=4$ and $p=8$:

| $p$ | matrix | $\kappa_2(\cdot)$ | departure $\lVert MM^{\mathsf T}-M^{\mathsf T}M\rVert_F/\lVert M\rVert_F^2$ |
|---:|---|---:|---:|
| $4$ | $V$ | $2.935$ | $0.487$ |
| $4$ | $S$ | $34.613$ | $1.351$ |
| $4$ | $\tilde S=V^{-1}S$ | $21.645$ | $0.966$ |
| $8$ | $V$ | $4.608$ | $0.437$ |
| $8$ | $S$ | $150.251$ | $1.349$ |
| $8$ | $\tilde S=V^{-1}S$ | $78.434$ | $0.935$ |

Non-normality is inherited directly from the Gauss Runge–Kutta matrix $A=\frac12 SV^{-1}$ (case-a-01, Eq. (4)), which is non-normal for every $p\ge 2$.

**$M(\lambda)$ has complex eigenvalues straddling the origin.** At $p=4$, $h=5$, $s=0$:

| $\lambda$ | $\kappa_2(M(\lambda))$ | $\kappa_2(\tilde M(\lambda))$ | range of $\operatorname{Re}$ | $\max\lvert\operatorname{Im}\rvert$ |
|----------:|---------------------:|---------------------:|-----------------------------:|--------------------------:|
| $0$ | $2.94$ | $1.00$ | $[-0.67,\,0.99]$ | $0.91$ |
| $2$ | $15.16$ | $7.36$ | $[-2.42,\,1.38]$ | $2.87$ |
| $4$ | $21.12$ | $11.28$ | $[-4.02,\,1.64]$ | $4.63$ |

Across all tested $\lambda$ (including $\lambda = s$, where $M(s) = V$ already has complex eigenvalues straddling $0$ while the preconditioned modal matrix simplifies to $\tilde M(s) = I_p$), complex conjugate eigenvalue pairs of $M(\lambda)$ sit in both half-planes. No solver built on real spectra (CG, MINRES, Chebyshev polynomials) applies here.

**Basis-dependent indefiniteness vs. $B^{1/2}$ coercivity.** To separate intrinsic collocation stability from coordinate artefacts, let $B=\operatorname{diag}(b_1,\dots,b_p)$ hold the Gauss quadrature weights $b_j=w_j/2$ (case-a-01, Eq. (4)), and write the nodal operator on $\boldsymbol\psi=(V\otimes\hat I)\mathbf c$ as $K_{\mathrm{node}} = K(V^{-1}\otimes\hat I) = I_p\otimes\hat I + \frac{h}{2}Q\otimes(\hat H-s\hat I)$. Scaling the nodal stage leg by $B^{1/2}$ produces

> [!important] Diagonal $B^{1/2}$-weighted coercivity of Gauss collocation
> Writing $\hat K=(B^{1/2}\otimes\hat I)\,K_{\mathrm{node}}\,(B^{-1/2}\otimes\hat I)$ with $\hat c=B^{-1/2}b$ ($\|\hat c\|_2^2=\sum_j b_j=1$), the Gauss–Legendre algebraic-stability identity $BA+A^{\mathsf T}B=bb^{\mathsf T}$ (verified to $1.52\times 10^{-15}$ at $p=4$ and $1.09\times 10^{-15}$ at $p=8$) yields
> $$
> \operatorname{Sym}\hat K=\hat I+\frac h2\,\hat c\,\hat c^{\mathsf T}\otimes(\hat H-s\hat I),
> \tag{3}
> $$
> whose eigenvalues span $[1,\,1+\frac h2(\lambda_{\max}-s)]$ whenever $s\le E_0$, matching the trapezoid operator at $c=h/2$.

Indefiniteness therefore belongs to the unweighted coordinate basis rather than the collocation method itself: in $\hat K$, the field of values $W(\hat K)$ excludes $0$, guaranteeing convergence of restarted GMRES at any restart length (nla-05, Eq. (11)). Production `src/spectral.jl` does not adopt $\hat K$ because reweighting the stage leg by $\sqrt{b_j}$ distorts the unweighted SVD truncation metric in MPS sweeps; instead it resolves the mixed-basis defect by aligning both legs in the Legendre basis.

### 1.1 What does Legendre mode preconditioning buy?

In (1), the ket vector $\mathbf c$ stores Legendre mode coefficients $\mu\in\{0,\dots,p-1\}$, whereas the bra rows enforce collocation at Gauss nodes $x_i$ ($i=1,\dots,p$). When a compressed MPS solver truncates the `(Stage, Site 1)` bond to rank $r<p$ with left singular vectors $U^{[0]}\in\mathbb R^{p\times r}$ spanning low-degree Legendre modes, one-sided orthogonal projection forms $(U^{[0]})^{\mathsf T} V U^{[0]}$—applying a modal projector onto nodal Gauss rows. This inconsistent Petrov–Galerkin basis mismatch corrupts the reduced stage matrix and stalls $p\ge 6$ at a rank-1 fixed point (`docs/spectral.md`, §4.3). Production `src/spectral.jl:67,169,199` eliminates this mismatch by left-multiplying (1) by $V^{-1}\otimes\hat I$ (`S_leg = V \ S` and $V^{-1}\mathbf 1 = e_1$):

$$
K_{\mathrm{leg}}=(V^{-1}\otimes\hat I)K
=\left(I_p-\frac h2 s\,\tilde S\right)\otimes\hat I + \frac h2\tilde S\otimes\hat H,
\qquad
K_{\mathrm{leg}}\mathbf c = e_1\otimes|\psi_a\rangle ,
\qquad \tilde S=V^{-1}S.
\tag{4}
$$

Because $P_p(x_i) = 0$ vanishes at every Gauss–Legendre node, $S_{i,p-1} = -V_{i,p-2}/(2p-1)$ has zero degree-$p$ spillover, so $\tilde S = V^{-1}S$ collapses from a dense matrix into an exact rational tridiagonal spectral integration matrix (verified to $1.58\times 10^{-15}$ at $p=4$ and $1.38\times 10^{-15}$ at $p=8$):

$$
\tilde S = V^{-1}S =
\begin{pmatrix}
1 & -\tfrac{1}{3} & 0 & \cdots & 0 \\
1 & 0 & -\tfrac{1}{5} & \ddots & \vdots \\
0 & \tfrac{1}{3} & 0 & \ddots & 0 \\
\vdots & \ddots & \ddots & \ddots & -\tfrac{1}{2p-1} \\
0 & \cdots & 0 & \tfrac{1}{2p-3} & 0
\end{pmatrix}_{p\times p}.
$$

With both ket and bra legs aligned in the Legendre basis, projecting onto the first $r$ modes simply extracts the principal $r\times r$ leading submatrix of $\tilde S$—exact for degree-$(r-1)$ polynomials and permitting late-time collapse back to $\mu=0$ rank $1$.

**$W$-metric coercivity vs. unweighted Euclidean indefiniteness.** Let $W = \operatorname{diag}(2, \frac{2}{3}, \frac{2}{5}, \dots, \frac{2}{2p-1})$ be the Legendre $L^2$-norm diagonal matrix. By exactness of $p$-point Gauss–Legendre quadrature up to degree $2p-1$, $V^{\mathsf T}(2B)V = W$ (verified to $7.14\times 10^{-15}$ at $p=4$ and $1.18\times 10^{-14}$ at $p=8$), and all off-diagonal entries of $W\tilde S$ become skew-symmetric:

$$
W\tilde S + (W\tilde S)^{\mathsf T} = \operatorname{diag}(4, 0, \dots, 0) = 4\,e_1 e_1^{\mathsf T} \succeq 0,
$$

verified to $1.38\times 10^{-15}$ ($p=4$) and $6.31\times 10^{-16}$ ($p=8$). This is the exact Legendre-modal image of the nodal algebraic-stability identity $BA + A^{\mathsf T}B = bb^{\mathsf T}$ behind (3): it proves all eigenvalues of $I_p + \frac{z}{2}\tilde S$ lie in $\operatorname{Re}\mu > 0$ for every $z \ge 0$. Crucially, however, $W$-metric coercivity does not imply Euclidean positive definiteness. In the unweighted Euclidean inner product used by `KrylovKit` GMRES and unweighted MPS SVD, $\operatorname{Sym}\tilde S$ is already indefinite at $p = 2$ ($\lambda_{\min}(\operatorname{Sym}\tilde S) = (3 - \sqrt{13})/6 \approx -0.1009 < 0$, and $-0.1331$ at $p = 4$), so $\operatorname{Sym}K_{\mathrm{leg}}$ crosses zero at large $h$. Rescaling to orthonormal Legendre polynomials $\hat P_\mu(x) = \sqrt{(2\mu+1)/2}\,P_\mu(x)$ applies $\tilde S_{\mathrm{ortho}} = W^{1/2}\tilde S W^{-1/2}$, which satisfies $\tilde S_{\mathrm{ortho}} + \tilde S_{\mathrm{ortho}}^{\mathsf T} = 2\,e_1 e_1^{\mathsf T}$ directly in the Euclidean inner product; because $Q_W = (2B)^{1/2} V W^{-1/2}$ is orthogonal ($Q_W^{\mathsf T} Q_W = I_p$), $K_{\mathrm{ortho}} = I_p\otimes\hat I + \frac{h}{2}\tilde S_{\mathrm{ortho}}\otimes\hat H_s$ is orthogonally similar to $\hat K$ of (3) and attains identical Euclidean $\kappa_2$ and coercivity $\operatorname{Sym}K_{\mathrm{ortho}} \succeq I$. On the dense $N=4$ Heisenberg chain (`H_s = H - E_0 I`, `checks/output/cases/case-a-implicit-ite/02-stage-systems.txt`, §1):

| $p$, $h$ | $\kappa_2(K)$ (mixed) | $\kappa_2(K_{\mathrm{leg}})$ (modal) | $\kappa_2(\hat K) = \kappa_2(K_{\mathrm{ortho}})$ | $\kappa_2(I+\frac{h}{2}\hat H_s)$ | $\min\lambda(\operatorname{Sym}K)$ vs. $\operatorname{Sym}K_{\mathrm{leg}}$ vs. $\operatorname{Sym}K_{\mathrm{ortho}}$ |
|---|---:|---:|---:|---:|---|
| $p=4$, $h=5$ | $23.23$ | $9.55$ | $8.23$ | $6.915$ | $-7.56$ vs. $+0.21$ vs. $1.00$ |
| $p=4$, $h=50$ | $211.53$ | $85.90$ | $75.96$ | $60.151$ | $-74.07$ vs. $-6.87$ vs. $1.00$ |
| $p=8$, $h=5$ | $36.05$ | $9.69$ | $8.23$ | $6.915$ | $-10.94$ vs. $+0.21$ vs. $1.00$ |
| $p=8$, $h=50$ | $328.77$ | $85.90$ | $75.96$ | $60.151$ | $-104.81$ vs. $-6.87$ vs. $1.00$ |

Modal preconditioning removes the $p$-dependent growth of $\kappa_2(V)$, reducing $\kappa_2$ by $3.8\times$ at $p=8, h=50$ ($328.77 \to 85.90$). Although $K_{\mathrm{ortho}}$ restores strict Euclidean coercivity ($\min\lambda(\operatorname{Sym}K_{\mathrm{ortho}}) = 1.0000$ vs. $-6.87$ for $K_{\mathrm{leg}}$), rescaling higher modes by $1/\sqrt{2\mu+1}$ causes earlier unweighted MPS SVD truncation of those modes and degrades trajectory peak error by $2.6$–$3.5\times$, so production `src/spectral.jl` retains unnormalized $\tilde S$.

### 1.2 How are the stages packed into one MPS?

Production `spectral_step` solves (4) as one auxiliary-leg Kronecker-sum system on an $(L+1)$-site MPS with the stage index at position 0 (tn-01, §5.1, Eqs. (10)–(11)), built by `combined_mpo`; in the notation of this chapter $\chi_{\mathrm{stage}} \equiv \chi_{\mathrm{ext}}$ and $r_{\mathrm{mode}} \equiv r$ is the number of linearly independent Legendre mode states. On this extended chain, truncation behaviour and bond rank are controlled by three mechanisms (measured in `checks/tn/01-mps-geometry.jl` §5 and `checks/sym/03-abelian-block-sparse.jl` §4):

1. **`(Stage, Site 1)` cutoff misalignment.** The boundary bond `(Stage, Site 1)` carries rank $\le p$, whereas interior physical bonds carry the physical entanglement rank $\chi_{\mathrm{stage}}$. Applying one uniform relative `cutoff` across every bond gives $|c_0\rangle$ no extra protection over higher modes $|c_{\mu\ge 1}\rangle$, even though `:quadrature` reconstructs $|\psi_b\rangle = |\psi_a\rangle - h(\hat H-s)|c_0\rangle$ from $|c_0\rangle$ alone (Eq. (9)) and amplifies any truncation error in $|c_0\rangle$ by $h(\hat H - s)$.
2. **Legendre mode-basis collapse ($r_{\mathrm{mode}} \to 1$).** Preconditioning the stage operator by $V^{-1}$ ($\tilde S = V^{-1} S$, case-a-02 Eq. (4)) places both ket and bra stage legs in the orthogonal Legendre polynomial basis $\{P_\mu\}$. As $|\psi(\tau)\rangle$ relaxes toward an eigenstate at late $\tau$, $|c_{\mu \ge 1}\rangle \to 0$ and the stage-cut singular values collapse onto $|c_0\rangle$. Measured on $N=8, p=4, h=1.0$ (`cutoff = 1e-12`):

| regime | $S_{\mathrm{stage}}$ | $r_{\mathrm{mode}}$ ($\sigma_\mu/\sigma_1 > 10^{-3}$) | $\sigma_\mu / \sigma_1$ on `(Stage, Site 1)` |
|---|---:|---:|---|
| early (Néel, $\tau=0$) | $4.00\times 10^{-1}$ | 4 | $[1.00,\; 3.76\times 10^{-1},\; 6.76\times 10^{-2},\; 9.19\times 10^{-3}]$ |
| mid ($\tau=1.0$) | $9.26\times 10^{-2}$ | 4 | $[1.00,\; 1.36\times 10^{-1},\; 1.51\times 10^{-2},\; 1.21\times 10^{-3}]$ |
| late ($\tau=16.0$) | $3.00\times 10^{-6}$ | 1 | $[1.00,\; 4.26\times 10^{-4}]$ |

3. **Zero-charge $U(1)$ symmetry pruning (`QN()`).** When $\hat H$ conserves $S^z_{\mathrm{tot}}$, `combined_mpo` and `spectral_step` assign zero $U(1)$ charge to every stage basis state (`t = Index([QN() => p], "Stage"; dir = ITensors.Out)`) and zero charge to the prepended identity channel in $M^{[1]},\dots,M^{[L]}$ (block-sparse arrow and insertion-order mechanics are derived in sym-03, §5.1). Because all $p$ stage states carry `QN(0)`, block-sparse SVD enforces exact $S^z_{\mathrm{tot}} = 0$ across every physical bond and eliminates $S^z_{\mathrm{tot}}\ne 0$ floating-point roundoff singular-value tails. Measured on $N=8, p=4, \tau=1.0$ with `cutoff = 0.0`: dense stage `linsolve` fills the centre bond to the full unpruned product rank $4\times 2^3 = 32$ (`[4, 8, 16, 32, 16, 8, 4, 2]`), whereas zero-charge `QN()` pruning caps the exact symmetry-allowed centre rank at 28 (`[4, 8, 16, 28, 16, 8, 4, 2]`). QN and dense `spectral_step` agree (`checks/output/sym/03-abelian-block-sparse.txt`, §4): on $N = 8, p = 4, h = 1.0, \texttt{cutoff} = 0.0$, QN and dense `spectral_step` agree on $|c_0\rangle$ to $|E_{\mathrm{QN}} - E_{\mathrm{dense}}| = 2.58\times 10^{-14}$ and infidelity $2.22\times 10^{-16}$, while structural $S^z = 0$ blocking prunes the centre bond from `32` (`[4, 8, 16, 32, 16, 8, 4, 2]`) to `28` (`[4, 8, 16, 28, 16, 8, 4, 2]`).

## 2. Why do decoupled stage solves fail?

Solving (4) as one coupled $(L+1)$-site MPS expands physical bond dimensions by up to $r_{\mathrm{mode}} \le p$ (tn-01, §5.1). A natural attempt to avoid that stage-bond inflation is to decouple the $p\times p$ stage matrix into scalar or $2\times 2$ blocks. Because $V$ is invertible, each mode block factors into nodal $Q=SV^{-1}$ (case-a-01, Eq. (4)) or modal $\tilde S=V^{-1}S=V^{-1}QV$:

$$
M(\lambda)=V\Bigl(I_p+\frac h2(\lambda-s)\tilde S\Bigr),
\qquad \tilde S=V^{-1}S .
\tag{5}
$$

**Complex eigendecomposition.** Diagonalising $\tilde S=U_{\mathrm{leg}}\Lambda_{\mathrm{leg}} U_{\mathrm{leg}}^{-1}$ (or nodal $Q=U_Q\Lambda_{\mathrm{leg}} U_Q^{-1}$) decouples the stage solve into $p$ scalar complex-shifted systems:

$$
\mathbf c = U_{\mathrm{leg}}\Bigl(I_p+\frac h2(\hat H-s\hat I)\otimes\Lambda_{\mathrm{leg}}\Bigr)^{-1}(U_{\mathrm{leg}}^{-1}e_1\otimes|\psi_a\rangle) .
\tag{6}
$$

Measured across $p=2,\dots,10$ (`checks/output/cases/case-a-implicit-ite/02-stage-systems.txt`, §2):

| $p$ | $\kappa_2(V)$ | $\kappa_2(\tilde S)$ | $\kappa_2(U_Q)$ (nodal $Q$) | $\max\lvert U_Q^{-1}\mathbf 1\rvert$ | $\kappa_2(U_{\mathrm{leg}})$ (modal $\tilde S$) | $\max\lvert U_{\mathrm{leg}}^{-1}e_1\rvert$ | $\kappa_2(Z_{\mathrm{Schur}})$ |
|----:|------------:|------------:|------------:|-------------------------:|------------:|-------------------------:|------------:|
| $2$ | $1.73$ | $6.17$ | $3.73$ | $2.00$ | $4.39$ | $2.00$ | $1.00$ |
| $4$ | $2.94$ | $21.64$ | $45.58$ | $21.20$ | $53.78$ | $15.41$ | $1.00$ |
| $6$ | $3.85$ | $45.68$ | $602.65$ | $249.10$ | $682.78$ | $144.43$ | $1.00$ |
| $8$ | $4.61$ | $78.43$ | $8.14\times 10^{3}$ | $3.04\times 10^{3}$ | $8.96\times 10^{3}$ | $1.50\times 10^{3}$ | $1.00$ |
| $10$ | $5.28$ | $119.91$ | $1.11\times 10^{5}$ | $3.80\times 10^{4}$ | $1.20\times 10^{5}$ | $1.66\times 10^{4}$ | $1.00$ |

Complex eigendecomposition breaks down for two reasons. First, the eigenvalues of $\tilde S$ occur in complex conjugate pairs ($0.5\pm 0.289i$ at $p=2$), forcing complex arithmetic on real Hamiltonians and doubling real MPO matvec work ($2p$ vs. $p$ in `spectral_step`). Second, $\kappa_2(U)$ grows exponentially as $\approx e^{1.3p}$, jumping $13\times$ per two stages ($178\times$ from $p=4$ to $p=8$, exceeding $10^5$ by $p=10$) and amplifying MPS truncation errors before reconstruction.

### 2.1 Real Schur decoupling (`solver = :schur`)

Replacing $U_{\mathrm{leg}}$ with an orthogonal Real Schur factorisation (nla-04, Eq. (16)) eliminates eigenvector ill-conditioning:

$$
\tilde S = Z T Z^{\mathsf T},
\qquad
Z^{\mathsf T}Z=I_p\ \ (\kappa_2(Z)=1),
\tag{7}
$$

where $T$ is real quasi-upper-triangular with $1\times 1$ and $2\times 2$ diagonal blocks. Setting $\mathbf y=(Z^{\mathsf T}\otimes\hat I)\mathbf c$ keeps all solves real under an orthogonal stage transform and sweeps backward from block $p$ down to block $1$.

Under compressed MPS evolution, however, `solver = :schur` degrades severely (`../imaginary_time_evo/reports/paper-L100-ablations-2026-12-04.md`: error `6.80e-2` at $\tau=1$, `χ_state = 200`, `558.5 s`). Back-substituting an upper block requires forming its coupled right-hand side explicitly:

$$
\mathbf r_{\mathrm{blk}}
=(Z^{\mathsf T}e_1)_{\mathrm{blk}}\otimes|\psi_a\rangle
-\frac h2\sum_{k>b}\bigl(T_{\mathrm{blk},k}\otimes(\hat H-s\hat I)\bigr)|y_k\rangle
$$

via `apply(H, y_blocks[k])` and compressed MPS addition. Because each trailing block $|y_k\rangle$ carries $\sim\sqrt{\texttt{cutoff}}$ truncation noise, multiplying by $\frac{h}{2}(T_{\mathrm{blk},k}\otimes\hat H_s)$ injects an explicit $O(c\Delta E)$ perturbation into $\mathbf r_{\mathrm{blk}}$ before truncation. On the dense $N=4$ chain with $p=4$ partitioned into two $2\times 2$ blocks (`checks/output/cases/case-a-implicit-ite/02-stage-systems.txt`, §2), injecting a $\delta_{y_2}=10^{-5}$ high-energy perturbation into the trailing block amplifies the relative right-hand-side error in block 1 by $1.13\times$ at $h=5$ ($c\Delta E=5.92$), $6.29\times$ at $h=20$ ($c\Delta E=23.66$, yielding solution error $3.77\times 10^{-5}$), and $4.47\times$ at $h=50$. In an MPS with `densitymatrix` addition, subtracting $O(c\Delta E)$-scaled terms also inflates discarded weights and saturates bond dimension.

By contrast, `solver = :coupled` keeps all $\hat H_s$ couplings *implicit* inside the combined MPO inverse without explicitly multiplying trailing block solutions by $\hat H_s$.

### 2.2 Multi-MPS decoupled stage sweeps (Block-Jacobi and Block-Gauss–Seidel)

A third architectural route avoids the $(r_{\mathrm{mode}}\chi_{\mathrm{state}})^3$ cubic stage-bond inflation of the coupled $(L+1)$-site MPS by storing the $p$ Legendre coefficient states $|c_0\rangle,\dots,|c_{p-1}\rangle$ as $p$ separate length-$L$ MPSs (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §2.3), reducing bulk contraction work from $(r_{\mathrm{mode}}\chi_{\mathrm{state}})^3$ to linear $p\,\chi_{\mathrm{state}}^3$ while solving each stage via outer block-Jacobi or block-Gauss–Seidel sweeps against off-diagonal couplings $-\frac{h}{2}\sum_{\nu\ne\mu}\tilde S_{\mu\nu}\hat H_s|c_\nu\rangle$.

Because the exact tridiagonal matrix $\tilde S = V^{-1}S$ of §1.1 has zero diagonal entries $\tilde S_{\mu\mu} = 0$ for all $\mu \ge 2$, a scalar $1\times 1$ stage-by-stage splitting leaves diagonal blocks $I + \frac{h}{2}\tilde S_{\mu\mu}\hat H_s = I$ completely unpreconditioned against $O(h\Lambda)$ off-diagonal couplings. Partitioning the $p=4$ mode block $M(z) = I_4 + \frac{z}{2}\tilde S$ on $N=4$ shifted Heisenberg ($\Delta E = 2.366$) into $1\times 1$ stage blocks versus $2\times 2$ paired blocks (`checks/output/cases/case-a-implicit-ite/02-stage-systems.txt`, §5) quantifies both regimes:

| $h$ | $z_{\max} = h\Delta E$ | $1\times 1$ $\rho(\mathrm{BJ})$ | $1\times 1$ $\rho(\mathrm{BGS})$ | $2\times 2$ $\rho(\mathrm{BJ})$ (max over spec) | $2\times 2$ $\rho(\mathrm{BGS})$ (max over spec) |
|---:|---:|---:|---:|---:|---:|
| $0.5$ | $1.18$ | $0.315$ | $0.0992$ | $0.147$ | $0.0215$ |
| $1.0$ | $2.37$ | $0.566$ | $0.320$ | $0.272$ | $0.0739$ |
| $2.0$ | $4.73$ | $0.999$ | $0.999$ | $0.455$ | $0.207$ |
| $5.0$ | $11.83$ | **$2.16$** | **$4.66$** | $0.659$ | $0.434$ |
| $20.0$ | $47.32$ | **$7.67$** | **$58.82$** | $0.667$ | $0.444$ |

Two obstructions rule out naive Multi-MPS decoupling on stiff logarithmic panels. First, $1\times 1$ stage-by-stage Block-Jacobi and Block-Gauss–Seidel diverge unconditionally as soon as $h\Delta E \gtrsim 4.7$ ($\rho(\mathrm{BGS}) = 58.82$ at $h=20$). Second, although $2\times 2$ paired blocks remain contractive across all $z \ge 0$ ($\sup_{z\ge 0}\rho(\mathrm{BJ}) \approx 0.670$, $\sup_{z\ge 0}\rho(\mathrm{BGS}) \approx 0.449$, attained at intermediate modes rather than at $z_{\max}$ because the $2\times 2$ radii are non-monotone in $z$), every outer iteration must still form explicit off-diagonal couplings $-\frac{h}{2}\tilde S_{23}\hat H_s|c_3\rangle$ via `apply(H, ...)` and compressed MPS addition—re-entering the same $O(c\Delta E)$ cancellation trap that falsified `:schur` in §2.1.

## 3. Which Krylov solver, and why not the normal equations?

The structural differences between the HPD trapezoid operator and the non-normal stage operator dictate Krylov solver eligibility (synthesised in case-a-03, §1):

| property | trapezoid (case-a-01, Eq. (1)) | stage (case-a-02, Eq. (4)) |
|---|---|---|
| Hermitian | yes | no |
| positive definite | yes iff $s<E_0+2/\Delta\tau$ | no: indefinite in mixed/`K_leg` at large $h$, coercive after (3) |
| spectrum | real, in $[1,\,1+\frac{\Delta\tau}{2}\Delta E]$ | complex in the open right half-plane $\operatorname{Re}\mu > 0$ for $s \le E_0$ (whereas unpreconditioned mixed $K$ of Eq. (1) straddles $0$) |
| natural Krylov solver | CG (MINRES if indefinite) | GMRES only |
| production call (`maxiter=1`) | GMRES, `nsweeps=1, krylovdim=10, gmres_tol=1e-12` (`src/trapezoid.jl:257-269`) | GMRES, `nsweeps=4, krylovdim=20, gmres_tol=1e-12` (`src/spectral.jl:585-615,700-720`) |

BiCGStab exists in KrylovKit, but lacks monotone residual reduction and fails to give a reliable stopping test under sweep truncation (alg-02). MINRES is absent from `KrylovKit 0.10.4` (nla-05, §6) and does not apply to non-normal $K_{\mathrm{leg}}$.

### 3.1 `GMRES(A)` versus the stage normal equations `GMRES(A^*A)`

An alternative way to remove non-normality is to solve the symmetric positive definite normal equations for $K_{\mathrm{leg}}$:

$$
(K_{\mathrm{leg}}^{\mathsf T}K_{\mathrm{leg}})\,\mathbf c = K_{\mathrm{leg}}^{\mathsf T}\mathbf r_{\mathrm{leg}},
\qquad
\kappa_2(K_{\mathrm{leg}}^{\mathsf T}K_{\mathrm{leg}})=\kappa_2(K_{\mathrm{leg}})^2 .
\tag{8}
$$

This approach loses on both conditioning and operator cost:
1. Squaring the condition number ($\kappa\to\kappa^2$, nla-03, §1) raises SPD Krylov iteration counts from $O(\sqrt{\kappa})$ to $O(\kappa)$ (slower than direct GMRES governed by $W(K_{\mathrm{leg}})$) and degrades attainable accuracy to $\kappa^2\varepsilon_{\mathrm{mach}}$ (nla-03, §4).
2. Applying $K_{\mathrm{leg}}^{\mathsf T}(K_{\mathrm{leg}}\mathbf v)$ doubles MPO–MPS contractions per Krylov vector and doubles inner truncation work if formed as an MPO.

Measured on $N=4, p=4$ with `KrylovKit` (`ishermitian = false`, production `krylovdim = 20, maxiter = 1`, `checks/output/cases/case-a-implicit-ite/02-stage-systems.txt`, §3):

| $h$ | $\kappa_2(K_{\mathrm{leg}})$ | $\kappa_2(K_{\mathrm{leg}}^{\mathsf T}K_{\mathrm{leg}})$ | `GMRES(K_leg)` rel. err ($k=20$) | `GMRES(KᵀK)` rel. err ($k=20$) | ratio NE / GMRES |
|---:|---:|---:|---:|---:|---:|
| $1.0$ | $2.60$ | $6.8$ | $3.08\times 10^{-13}$ | $1.06\times 10^{-12}$ | $3.4\times$ |
| $5.0$ | $9.55$ | $91.1$ | $1.54\times 10^{-8}$ | $2.73\times 10^{-6}$ | $177\times$ |
| $20.0$ | $34.73$ | $1205.9$ | $1.43\times 10^{-4}$ | $2.65\times 10^{-2}$ | $185\times$ |
| $50.0$ | $85.90$ | $7378.6$ | $2.11\times 10^{-3}$ | $5.08\times 10^{-1}$ | $241\times$ |

At $h=50$ ($h\Delta E=118.3$, still milder than $L=100$ logarithmic panels), twenty iterations of normal-equation GMRES leave a $50.8\%$ solution error, while direct `GMRES(K_leg)` reaches $2.11\times 10^{-3}$ (and $3.36\times 10^{-14}$ by $k=40$). Among the evaluated Krylov and decoupling candidates, direct coupled GMRES on (4) is the only viable path.

## 4. How is the endpoint reconstructed, and where does truncation enter?

### 4.1 Which endpoint completion, and which initial guess?

Because all $p$ Gauss–Legendre collocation nodes lie strictly inside $(-1, 1)$, solving (4) produces interior polynomial coefficients $\mathbf c = (|c_0\rangle, \dots, |c_{p-1}\rangle)^{\mathsf T}$ rather than the right panel boundary $|\psi_b\rangle = |\psi(\tau_b)\rangle$ needed to start the next panel. The source stack implements three completions for Gauss–Legendre plus the stiffly accurate Radau IIA node option, cleanly separating *post-solve $h\hat H_s$ amplification* from *asymptotic $L$-stability*:

$$
\text{quadrature (\_quadrature\_endpoint):}\qquad
|\psi_b^{\mathrm{quad}}\rangle = |\psi_a\rangle + hs|c_0\rangle - h\hat H|c_0\rangle ,
\tag{9}
$$

$$
\text{modal (\_modal\_endpoint):}\qquad
|\psi_b^{\mathrm{modal}}\rangle = \sum_{m=0}^{p-1} P_m(+1)|c_m\rangle = \sum_{m=0}^{p-1} |c_m\rangle ,
\tag{10}
$$

$$
\text{Hairer–Wanner (\_hw\_endpoint):}\qquad
|\psi_b^{\mathrm{HW}}\rangle = (-1)^p|\psi_a\rangle + 2\sum_{\substack{0\le m\le p-1 \\ m\equiv p-1\pmod 2}} |c_m\rangle
= (-1)^p|\psi_a\rangle + |\psi(+1)\rangle - (-1)^p|\psi(-1)\rangle .
\tag{11}
$$

Their algebraic and numerical properties decouple the two mechanisms (`docs/spectral.md` §4.1):

- **`:quadrature` (9)** integrates the collocation residual over $[-1,1]$ and recovers the $[p/p]$ diagonal Padé propagator $R_p(z)=P_p(-z)/P_p(z)$ of classical order $2p$ ($6.52\times 10^{-14}$ error at $p=6, z=1$). On stiff truncated MPS panels, however, evaluating $-h\hat H|c_0\rangle$ multiplies high-energy error in $|c_0\rangle$ by up to $h\Delta E$, requiring $\delta < \sqrt{\texttt{cutoff}}/(h\Delta E)$ ($\approx 1.4\times 10^{-8}$ at $L=100, h=10$), and inherits diagonal Padé's lack of $L$-damping ($R_4(100)=+0.670$, $R_6(100)=+0.432$).
- **`:hw` (11)** eliminates $h\hat H_s|c_0\rangle$ algebraically by inverting (4) via $\tilde S^{-1}$ (Hairer & Wanner 1996, Eq. IV.8.2b in the Legendre modal basis). In exact arithmetic it is identical to `:quadrature` to machine precision ($5.34\times 10^{-16}$ at $p=6, h=1$; $8.38\times 10^{-14}$ at $p=6, h=50$), retaining full order $2p$ and $|R_p(\infty)| = 1$, while removing the post-solve $\hat H$ application and holding truncation noise gain at $O(1)$ ($0.00$ for $|c_0\rangle$ perturbations at even $p$ because $|c_0\rangle$ is skipped; $2.00$ worst-case on odd modes, independent of $h\Delta E$).
- **`:modal` (10)** evaluates the internal degree-$(p-1)$ Legendre expansion at $x=+1$ without multiplying by $\hat H$ or $h$. Its transfer function $R_p^{\mathrm{modal}}(z)=\mathbf 1^{\mathsf T}(I_p+\frac{z}{2}\tilde S)^{-1}e_1 = O(1/z)$ holds noise gain at $1.00$ (worst-case $\le\sqrt{p}$) and adds $L$-damping ($R_4^{\mathrm{modal}}(100)=-0.150$, $R_6^{\mathrm{modal}}(100)=-0.228$), at the price of order reduction $2p\to p-1$ (making $p=1$ inconsistent and breaking imaginary-axis $A$-stability at $p=2$).
- **Stiffly accurate Radau IIA (`collocation = :radau_iia`):** Pinning the rightmost collocation node to $x_p = +1$ modifies $\tilde S$ only by a rank-$1$ bottom-right update, $\tilde S_{\mathrm{Radau}} = \tilde S + \frac{1}{2p-1}e_p e_p^{\mathsf T}$. Because $x_p = +1$ is a node, `:modal` (10) becomes algebraically identical to `:quadrature`, restoring order $2p-1$ ($1.56\times 10^{-12}$ at $p=6, z=1$) alongside $(p+1)\times$ stronger $L$-damping ($R_6^{\mathrm{Radau}}(100) = -2.94\times 10^{-2}$) and $1.00$ noise gain.

Measured in `checks/output/cases/case-a-implicit-ite/02-stage-systems.txt` (§4) on scalar $z\in\{1,100\}$ and dense $N=4$ Heisenberg ($\Delta E=2.366$, injecting $10^{-5}\|\mathbf c\|_2$ high-energy error in $|c_0\rangle$ and, for `:hw`'s worst-case bound, in $|c_1\rangle$):

| $N=4$ panel ($p$, $h$, $h\Delta E$) | err (`:quad` / `:hw`) | err (`:modal`) | err (`Radau IIA`) | noise gain (`:quad` vs. `:hw` $c_0/c_1$ vs. `:modal` / `Radau`) |
|---|---:|---:|---:|---|
| $p=4$, $h=1.0$ ($h\Delta E=2.37$) | $1.53\times 10^{-5}$ | $1.11\times 10^{-2}$ | $9.10\times 10^{-5}$ | $2.37$ vs. $0.00/2.00$ vs. $1.00$ |
| $p=4$, $h=10.0$ ($h\Delta E=23.66$) | $6.79\times 10^{-1}$ | $1.34$ | $2.09\times 10^{-1}$ | $23.66$ vs. $0.00/2.00$ vs. $1.00$ |
| $p=6$, $h=1.0$ ($h\Delta E=2.37$) | $1.92\times 10^{-9}$ | $1.38\times 10^{-4}$ | $1.76\times 10^{-8}$ | $2.37$ vs. $0.00/2.00$ vs. $1.00$ |
| $p=6$, $h=50.0$ ($h\Delta E=118.3$) | $2.19$ | $1.45$ | $1.79\times 10^{-1}$ | $118.30$ vs. $0.00/2.00$ vs. $1.00$ |

Production `src/spectral.jl` encodes this hierarchy in two automatic selectors:
- **Adaptive endpoint:** `:auto` switches from `:quadrature` to `:modal` when `(p >= 6 && c*stiff_scale > 1.0)`, `chi_stage >= maxdim`, or `c*stiff_scale > 100.0`; `:hw_auto` runs stiffness-free order-$2p$ `:hw` across early-to-mid panels and switches to $L$-damped `:modal` only once `chi_stage >= maxdim` or `c*stiff_scale > 100.0` (avoiding `:modal`'s early-panel defect while damping late stiff truncation tails; see §4.4).
- **Stiffness-guarded `init_guess`:** `:auto` uses Legendre–Euler when $c\,\Lambda_{\mathrm{eff}}\le 1$, uncontaminated `copy(rhs)` ($e_1\otimes|\psi_a\rangle$) on evolved stiff states ($\chi_{\mathrm{in}}>1$), and damped Euler ($c_{\mathrm{eff}}=c/(1+c\,\Lambda_{\mathrm{eff}})$) on stiff rank-1 product states ($\chi_{\mathrm{in}}=1$) to avoid both $O(c\Delta E)$ initial contamination and rank-1 sweep stagnation.

### 4.2 Where does truncation enter before and after the solve?

The trapezoid and stage paths also trigger MPO–MPS SVD truncation at opposite ends of the step (`src/trapezoid.jl:55-144` vs. `src/spectral.jl:573-615,700-810`):

- **Trapezoid right-hand side:** applies $\hat H|\psi\rangle$ via `alg="densitymatrix"`, adds $(1+cs)|\psi\rangle$ (using `directsum` plus `truncate` for dense states, or adaptive `add_cutoff = cutoff / max(1, trace_scale)` in QN `densitymatrix` addition when `shift != 0` on an unshifted MPO; pre-distributing $-E_0/L$ into $\hat H_s$ eliminates $\operatorname{Tr}(\rho_1+\rho_2)$ inflation altogether, case-a-01, §3.1), and truncates $|b\rangle$ *before* `linsolve`. At `cutoff = 1e-10`, each bond truncation contributes up to $10^{-5}$ local amplitude error (accumulating across bonds by Oseledets' bound, tn-01 Eq. (9)) into $|b\rangle$, while `nsweeps = 1, krylovdim = 10, gmres_maxiter = 1, gmres_tol = 1e-12` govern only the subsequent solve.
- **Stage right-hand side and endpoint:** `_stage_mps` forms $e_1\otimes|\psi_a\rangle$ at the input physical bond dimension with zero pre-solve truncation error. Extra $\hat H$ application occurs *after* the solve only when `:quadrature` (9) is selected; `:hw` (11), `:modal` (10), and `:radau_iia` avoid post-solve $\hat H$ multiplication completely.
- **Stage solver defaults:** production defaults use `collocation = :gauss_legendre, nsweeps = 4, nsweeps_1site = 0, krylovdim = 20, gmres_maxiter = 1, gmres_tol = 1e-12` (with optional looser first-sweep `tol_sweep1` and trailing 1-site polish sweeps `nsweeps_1site`). alg-02, §5 shows why tightening `gmres_tol` below the `cutoff` floor gives no accuracy gain, §4.4 benchmarks 2-site + 1-site hybrid polishing, and §1.2 analyses stage bond growth ($r_{\mathrm{mode}}$ modes) and `QN()` pruning inside MPS geometry.

### 4.3 How many sweeps does a stage solve need?

The generic sweep-1 lag of alg-02, §4.1 is sharper on the stage MPS, which is why coupled `Spectral` requires `nsweeps >= 3–4` and at least two 2-site sweeps before 1-site polishing (alg-02, §8; §4.4). In the $(L+1)$-site stage MPS, the `Stage` site sits at position `1` while the uncontaminated `:rhs` initial guess $\mathbf e_1\otimes|\psi_a\rangle$ has rank 1 on bond `(Stage, Site 1)`. Discovering the remaining $p - 1$ Legendre mode states $|c_1\rangle,\dots,|c_{p-1}\rangle$ and propagating their spatial entanglement across all $L$ physical bonds via two-site sweeps requires multiple full passes. Locking bond dimensions after only one two-site sweep (`1×2s + 2×1s`) freezes an under-expanded stage bond profile.

Measured on $N = 6, p = 6, h = 4.0$ starting from the rank-1 Néel state (`:coupled / :rhs / :hw`, `maxdim = 64, cutoff = 1e-10, tol = 1e-8`, `checks/alg/02-dmrg-linsolve.jl` §9):

| sweep schedule | state error | direct stage residual | $\chi_{\mathrm{stage}}$ | $\chi_{\mathrm{state}}$ |
|---|---:|---:|---:|---:|
| `1×2s + 0×1s` | `8.057e-2` | `5.582e-2` | 10 | 8 |
| `1×2s + 2×1s` (premature lock) | `7.296e-2` | `2.925e-2` | 10 | 8 |
| `2×2s + 0×1s` | **`2.828e-3`** | **`6.736e-9`** | **14** | 8 |
| `2×2s + 1×1s` (hybrid polish) | **`2.828e-3`** | **`6.736e-9`** | **14** | 8 |
| `3×2s + 0×1s` / `4×2s + 0×1s` | `2.828e-3` | `6.735e-9` | 14 | 8 |

Prematurely locking bond ranks after one 2-site sweep traps `χ_stage = 10` (instead of `14`) and leaves a `25.8×` larger error (`7.30e-2` vs. `2.83e-3`), matching the $L = 16$ prototype (`1×2s + 2×1s` failing at `1.96e-2` vs. `2×2s + 1×1s` holding `1.71e-4`) and $L = 100$ cluster run (`2×2s + 1×1s` with loose first-sweep `tol_sweep1 = 1e-4` and `gmres_tol = 1e-6` reaching `220.96 s`, `peak χ_stage = 145`, `1.05e-4` final; `../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §3.2 Trap 4).

**Local Krylov budget on stage sweeps.** The class-L~ penalties of alg-02, §6.3 combine with a temporal one: on the same panel of width $h = n\Delta\tau$, `Spectral` faces a temporal multiplier $n\times$ larger than `Trapezoid` ($4\times$–$16\times$ larger $h\Lambda_{\mathrm{loc}}$). Consequently, coupled stage solves require `krylovdim` roughly $1.5\times\text{–}2.5\times$ larger than `Trapezoid` (`15–25` vs. `10` for $p = 4\text{–}6$, growing with $p$; `../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §1.2).

### 4.4 What happens when `maxdim` saturates on stiff panels?

On the non-normal Gauss–Legendre stage system, §2–§4.1 showed why unguarded `:euler` initial guesses, `:quadrature` endpoints, and Real Schur back-substitution inject $O(h\Delta E)$ perturbations. Inside a two-site sweep with active `maxdim` saturation on stiff panels ($c\Delta E \gg 1$, $c = h/2$), those perturbations couple into a feedback loop because diagonal Padé reflects stiff modes ($R_p(\infty) = (-1)^p$, case-a-01). Four production controls govern this regime:

1. **Initial guess:** `:euler` scales high-energy components by $c\Delta E$ and injects artificial ultraviolet (UV) rank into $|\Psi_{\mathrm{init}}\rangle$ before sweeps begin; `:auto` switches to `:rhs` ($\mathbf e_1 \otimes |\psi_a\rangle$) when $c\Lambda > 1$ and $\chi > 1$, or `:damped` ($c_{\mathrm{eff}} = c / (1 + c\Lambda)$) on rank-1 product states.
2. **Endpoint hierarchy (`:quadrature` vs. `:hw` vs. `:modal` and `Radau IIA`, `src/spectral.jl:419-544`):** under `maxdim` truncation, `:quadrature` multiplies error in $|c_0\rangle$ by $h\Delta E$; Hairer–Wanner (`:hw`, Eq. (11)) eliminates the post-solve $\hat H$ application at full order $2p$ while keeping $|R_p(\infty)|=1$; `:modal` adds $O(1/z)$ $L$-damping at order $p-1$ (combined adaptively in `:hw_auto`); and opt-in `collocation = :radau_iia` makes `:modal` exact at order $2p-1$ with stronger $L$-damping.
3. **Hybrid two-site expansion plus one-site polishing:** running a small number of two-site sweeps establishes the optimal bond-rank profile organically, after which fixed-rank one-site Galerkin sweeps (`nsite = 1`, QR gauge shift without $O(\chi^3 d^3)$ two-site SVDs) polish the tensor coefficients at reduced contraction cost.
4. **Solver choice (`:coupled` vs. `:schur`, `src/spectral.jl:815-895`):** `:schur` back-substitution re-introduces explicit $-c T_{12}\hat H_s|y_2\rangle$ cancellation inside block right-hand sides (§2.1).

To isolate how `maxdim` saturation separates `:quadrature`, `:hw`, `:modal`, Radau IIA, and hybrid `2+2` polishing, we run small-$N$ stage sweeps (`N = 4, 6`, $p=4$, stiff panel $h=4.0$, starting from a $\tau=0.5$ Néel state against exact dense $e^{-h(\hat H-E_0)}|\psi\rangle$, `checks/alg/02-dmrg-linsolve.jl` §8):

| setup | `solver / init / endpoint` | state error | direct stage residual | peak $\chi_{\mathrm{stage}}$ | $\chi_{\mathrm{state}}$ |
|---|---|---:|---:|---:|---:|
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / euler / quadrature` | `2.8347e-1` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / quadrature` | `2.8347e-1` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / hw` | **`3.4655e-2`** | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / modal` | `6.4147e-2` | `1.5579e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `radau / auto / modal` | `3.7230e-2` | `1.4396e-1` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `coupled / auto / hw (2+2)` | `4.7254e-2` | `8.7124e-2` | 6 | 6 |
| $N=6, \texttt{maxdim}=6$ (saturated) | `schur / auto / modal` | `5.8809e-2` | `6.1827e-2` | 6 | 6 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / quadrature` | `9.0139e-3` | `5.7520e-13` | 14 | 12 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / hw` | `9.0139e-3` | `5.7520e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / hw (2+2)` | `9.0139e-3` | `5.7188e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `coupled / auto / modal` | `5.7399e-2` | `5.7520e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `radau / auto / modal` | **`5.9663e-3`** | `7.6057e-13` | 14 | 8 |
| $N=6, \texttt{maxdim}=64$ (untruncated) | `schur / auto / modal` | `5.7399e-2` | `2.5326e-12` | 8 | 13 |

Three clean separations emerge. First, when `maxdim = 6` binds ($\chi_{\mathrm{stage}} = 6$), `:quadrature`, `:hw`, and `:modal` share the identical stage residual (`1.558e-1`), yet `:hw` drops error $8.2\times$ below `:quadrature` (`3.47e-2` vs. `2.83e-1`) and $1.85\times$ below `:modal` (`6.41e-2`) by eliminating $h\Delta E$ post-solve amplification without forfeiting order $2p$. Second, once `maxdim = 64` removes saturation, `:hw` and hybrid `2+2` polishing (`nsweeps = 2, nsweeps_1site = 2`) match `:quadrature` to all five digits (`9.0139e-3`) while reducing final state bond dimension from $12$ to $8$ by avoiding `apply(H, c0)`. Third, stiffly accurate `radau / auto / modal` reaches `5.97e-3` at `maxdim = 64` (outperforming order-$2p$ GL on this single stiff $h=4$ panel through $L$-damping) and `3.72e-2` when saturated.

Same-node cluster trajectories at $L = 100$ (`maxdim = 200, cutoff = 1e-10`, `../imaginary_time_evo/docs/benchmarks_paper_L100.md` §2.1–§2.4) confirm this structure at scale. With pre-shifted $\hat H_s$ and `gmres_tol = 1e-6`, `GL (p=6, hw_auto)` (`3+0` sweeps, `krylovdim = 15`) keeps `peak χ_stage = 161` below `maxdim`, achieves the lowest peak error (`6.93e-4`, `6.7×` below pure `p=6 modal`'s `4.64e-3` and `3.4×` below `Trap n=16`'s `2.39e-3`), and finishes in `299.58 s` (`3.14×` faster than `Trap n=16`). In the dedicated Radau IIA comparison (§2.4), `Radau IIA (p=6, sw=3)` cuts pure-`:modal` peak error `3.7×` (`4.64e-3 -> 1.25e-3`) and beats `GL (p=4, hw_auto)` at $p=4$ (`4.12e-3` in `182.88 s` vs. `5.79e-3` in `197.74 s`), whereas `GL (p=6, hw_auto)` retains the lowest overall peak error (`6.93e-4` vs. `1.25e-3`) because even-$p$ `:hw` anchors directly to uncorrupted $|\psi_a\rangle$ on early high-decay panels while switching to `:modal` once $c\Lambda > 100$.

## 5. Checks

Transcript: `checks/output/cases/case-a-implicit-ite/02-stage-systems.txt`, from

```
julia --project=checks checks/cases/case-a-implicit-ite/02-stage-systems.jl > checks/output/cases/case-a-implicit-ite/02-stage-systems.txt 2>&1
```

Julia 1.13.2, KrylovKit 0.10.4, BLAS 4 threads, seed 20261029 (shared $p=2\dots 10$ collocation checks also appear in `checks/output/cases/case-a-implicit-ite/01-time-stepping.txt`). Reproduce first:

| claim | check |
|---|---|
| algebraic stability $\lVert BA+A^{\mathsf T}B-bb^{\mathsf T}\rVert_F$ | $1.52\times 10^{-15}$ ($p=4$), $1.09\times 10^{-15}$ ($p=8$) (§1) |
| tridiagonal $\tilde S$ & $W$-metric $\lVert W\tilde S+(W\tilde S)^{\mathsf T}-4e_1e_1^{\mathsf T}\rVert_F$ | $1.58\times 10^{-15}$ & $1.38\times 10^{-15}$ ($p=4$); $\lambda_{\min}(\operatorname{Sym}\tilde S)=-0.1331$ (§1) |
| $\kappa_2(K)$ vs. $\kappa_2(K_{\mathrm{leg}})$ vs. $\kappa_2(\hat K)=\kappa_2(K_{\mathrm{ortho}})$ ($N=4, h=50, p=8$) | $328.77$ vs. $85.90$ vs. $75.96$ ($\operatorname{Sym}K_{\mathrm{leg}}$ min $-6.87$ vs. $\operatorname{Sym}K_{\mathrm{ortho}}$ min $1.0000$) (§1) |
| Complex eigendecomposition $\kappa_2(U_Q)$ growth ($p=2,4,6,8,10$) | $3.73$, $45.58$, $602.65$, $8.14\times 10^{3}$, $1.11\times 10^{5}$ (§2) |
| Real Schur $\delta_{y_2}=10^{-5}$ RHS gain at $h=20$ ($c\Delta E=23.66$) | RHS rel. err $6.29\times 10^{-5}$ ($6.29\times$), $y_1$ err $3.77\times 10^{-5}$ (§2) |
| `GMRES(K_leg)` vs. `GMRES(KᵀK)` at $k=20$, $h=50$ | $2.11\times 10^{-3}$ vs. $5.08\times 10^{-1}$ ($\kappa=85.90$ vs. $7378.6$) (§3) |
| scalar $z=100$ ($p=6$, $e^{-100}=3.72\times 10^{-44}$): `:quad`/`:hw` vs. `:modal` vs. `Radau IIA` | $+0.432$ vs. $-0.228$ vs. $-2.94\times 10^{-2}$ (`hw_diff` $= 5.34\times 10^{-16}$ at $h=1$) (§4) |
| $N=4$ endpoint gain $\lVert\delta\psi_b\rVert/\lVert\delta\mathbf c\rVert$ at $p=6, h=50$ | $118.30$ (`:quad`) vs. $0.00/2.00$ (`:hw` $c_0/c_1$) vs. $1.00$ (`:modal`/`Radau`) (§4) |
| Multi-MPS $p=4$ Block-Gauss–Seidel spectral radius ($h=20, z_{\max}=47.32$) | $1\times 1$ $\rho = 58.82$ (divergent) vs. $2\times 2$ $\rho = 0.444$ max over spectrum ($\sup_{z\ge 0} = 0.449$) (§5) |

## 6. Summary

- The stage operator (1) is non-normal with complex mode spectra and mixed nodal–modal coordinates; left-multiplying by $V^{-1}\otimes\hat I$ (4) collapses $\tilde S = V^{-1}S$ to an exact rational tridiagonal matrix and cuts $\kappa_2$ nearly fourfold ($328.77 \to 85.90$ at $p=8, h=50$).
- $W\tilde S + (W\tilde S)^{\mathsf T} = 4 e_1 e_1^{\mathsf T}$ is the modal image of $B^{1/2}$ algebraic stability (3), proving coercivity in the $W$-weighted norm (and Euclidean coercivity in the orthonormal Legendre basis $K_{\mathrm{ortho}}$), whereas unweighted $\operatorname{Sym}K_{\mathrm{leg}}$ remains indefinite at large $h$ ($\min = -6.87$).
- Complex eigendecomposition (`κ(U) ≈ e^{1.3p}`, complex solves) fails by exponential eigenvector ill-conditioning, Real Schur (`:schur`, (7)) degrades under compressed MPS by explicitly evaluating $c(T_{\mathrm{blk},k}\otimes\hat H_s)|y_k\rangle$, and normal equations (`GMRES(A^*A)`, (8)) square $\kappa$ and degrade 20-step accuracy up to $241\times$, leaving direct coupled `GMRES(K_leg)` as the viable solver path.
- Endpoint selection separates two effects cleanly: `:hw` (11) removes `:quadrature`'s (9) $h\Delta E$ post-solve amplification while keeping exact order $2p$ ($|R_p(\infty)|=1$); `:modal` (10) adds $O(1/z)$ $L$-damping at order $p-1$; and Radau IIA ($\tilde S + \frac{1}{2p-1}e_p e_p^{\mathsf T}$) merges `:modal` and `:quadrature` at order $2p-1$ with strong $L$-damping.

Track TN opens in [[docs/tn/01-mps-geometry.md]] with the MPS/MPO geometry, canonical gauge, tangent vs. two-site subspaces, and entanglement scaling that realise both operator classes without forming global matrices.

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §1.1: `../imaginary_time_evo/ref/radau_iia_bench.jl`
- §1.2: `src/spectral.jl:219-302, 770-810`
- §1.2: `src/spectral.jl:236-248, 780`
- §2.1: `src/spectral.jl:815-895`
- §2.1: `src/spectral.jl:838-852`
- §3: `KrylovKit/src/linsolve/bicgstab.jl:1`
- §4.1: `src/spectral.jl:419-493`
- §4.1: `src/spectral.jl:135-146,181-204`
- §4.1: `src/spectral.jl:132,184-199`
- §4.1: `_resolve_endpoint_kind`, `src/spectral.jl:520-544`
- §4.1: `_resolve_init_mode`, `src/spectral.jl:495-518`
- §4.2: `_trapezoid_rhs_with_norm`, `src/trapezoid.jl:55-142`
- §4.2: `spectral_step`, `src/spectral.jl:700-810`
- §4.2: `src/spectral.jl:573-615,700-720`
- §4.4: `src/spectral.jl:419-895`
- §4.4: `init_guess = :auto`, `src/spectral.jl:495-518`
- §4.4: `nsweeps_1site`, `src/spectral.jl:573-615`

---

**Links:** [[docs/cases/case-a-implicit-ite/01-time-stepping.md]] · [[docs/nla/05-krylov.md]] ·
[[docs/nla/03-conditioning.md]] · [[docs/tn/01-mps-geometry.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/cases/case-a-implicit-ite/03-synthesis.md]]
