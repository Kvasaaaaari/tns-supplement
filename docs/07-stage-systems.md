---
title: "Non-normal stage systems, preconditioning, and reconstruction conditioning"
tags:
  - method/collocation
  - concept/non-normal
  - concept/conditioning
  - concept/preconditioning
  - review/part-ii
source: "imaginary_time_evo: src/spectral.jl, src/trapezoid.jl, docs/spectral.md, docs/benchmarks_paper_L100.md; Hairer & Wanner (1996)"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "II"
chapters: "7"
---

# Non-normal stage systems, preconditioning, and reconstruction conditioning

*Part II, Chapter 7 of the numerical-linear-algebra review.*

> [!note] Where this chapter sits
> Chapter 6 established both discrete imaginary-time propagators: the $[1/1]$ Padé trapezoid rule (Hermitian positive definite for safe shifts $s < E_0 + 2/\Delta\tau$) and the $[p/p]$ Padé Gauss–Legendre collocation scheme. This chapter analyses the second operator class of the two-class split (synthesised in Chapter 12): why the stage operator is non-normal with complex spectrum, how Legendre mode-basis preconditioning ($\tilde S = V^{-1}S$) removes mixed-basis stagnation, why stage normal equations (`GMRES(A^*A)`), eigen-diagonalisation (Option 2), and Real Schur (`:schur`) all fail, and how `:modal` vs. `:quadrature` endpoint reconstruction governs truncation amplification.

## 1. The stage system: non-normality, modal preconditioning, and $B^{1/2}$ coercivity

The unpreconditioned collocation matrix of Chapter 6, Eq. (2) on a panel of width $h$ (with $c=h/2$ and shift $s$) is the Kronecker sum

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

With $z=h(\lambda-s)$, $M(\lambda)=V+\frac z2S$ is the denominator matrix of Chapter 6's Padé stability function $R_p(z)$. Several structural properties, all measured in `checks/output/07-stage-systems.txt` (§1), fix which solvers can work:

**$V$, $S$, and $\tilde S=V^{-1}S$ are non-normal.** At $p=4$ and $p=8$:

| $p$ | matrix | $\kappa_2(\cdot)$ | departure $\|MM^{\mathsf T}-M^{\mathsf T}M\|_F/\|M\|_F^2$ |
|---:|---|---:|---:|
| $4$ | $V$ | $2.935$ | $0.487$ |
| $4$ | $S$ | $34.613$ | $1.351$ |
| $4$ | $\tilde S=V^{-1}S$ | $21.645$ | $0.966$ |
| $8$ | $V$ | $4.608$ | $0.437$ |
| $8$ | $S$ | $150.251$ | $1.349$ |
| $8$ | $\tilde S=V^{-1}S$ | $78.434$ | $0.935$ |

Non-normality is inherited directly from the Gauss Runge–Kutta matrix $A=\frac12 SV^{-1}$ (Chapter 6, Eq. (4)), which is non-normal for every $p\ge 2$.

**$M(\lambda)$ has complex eigenvalues straddling the origin.** At $p=4$, $h=5$, $s=0$:

| $\lambda$ | $\kappa_2(M(\lambda))$ | $\kappa_2(\tilde M(\lambda))$ | range of $\operatorname{Re}$ | $\max\lvert\operatorname{Im}\rvert$ |
|----------:|---------------------:|---------------------:|-----------------------------:|--------------------------:|
| $0$ | $2.94$ | $1.00$ | $[-0.67,\,0.99]$ | $0.91$ |
| $2$ | $15.16$ | $7.36$ | $[-2.42,\,1.38]$ | $2.87$ |
| $4$ | $21.12$ | $11.28$ | $[-4.02,\,1.64]$ | $4.63$ |

For every $\lambda\ne s$, complex conjugate eigenvalue pairs sit in both half-planes; at $\lambda=s$, $M(s)=V$ and $\tilde M(s)=I_p$, independent of $h$. No solver built on real spectra (CG, MINRES, Chebyshev polynomials) applies here.

**Basis-dependent indefiniteness vs. $B^{1/2}$ coercivity.** Let $B=\operatorname{diag}(b_1,\dots,b_p)$ hold the Gauss quadrature weights $b_j=w_j/2$ (Chapter 6, Eq. (4)), and let $K_{\mathrm{node}}=(V^{-1}\otimes\hat I)$ applied nodally represent the same operator on node states $\boldsymbol\psi=(V\otimes\hat I)\mathbf c$. Scaling the nodal stage leg by $B^{1/2}$ produces

> [!important] Diagonal $B^{1/2}$-weighted coercivity of Gauss collocation
> Writing $\hat K=(B^{1/2}\otimes\hat I)\,K_{\mathrm{node}}\,(B^{-1/2}\otimes\hat I)$ with $\hat c=B^{-1/2}b$ ($\|\hat c\|_2^2=\sum_j b_j=1$), the Gauss–Legendre algebraic-stability identity $BA+A^{\mathsf T}B=bb^{\mathsf T}$ (verified to $1.52\times 10^{-15}$ at $p=4$ and $1.09\times 10^{-15}$ at $p=8$) yields
> $$
> \operatorname{Sym}\hat K=\hat I+\frac h2\,\hat c\,\hat c^{\mathsf T}\otimes(\hat H-s\hat I),
> \tag{3}
> $$
> whose eigenvalues span $[1,\,1+\frac h2(\lambda_{\max}-s)]$ whenever $s\le E_0$ — identically matching the trapezoid operator at $c=h/2$.

Consequently, the stage indefiniteness belongs to the *coordinate basis*, not to the collocation method itself: in $\hat K$ the field of values $W(\hat K)$ excludes $0$ (guaranteeing convergence of restarted GMRES at any restart length by Chapter 5, Eq. (11)). However, adopting $\hat K$ would reweight the stage index by $\sqrt{b_j}$ and change the unweighted SVD truncation metric in MPS sweeps, so production `src/spectral.jl` does not use the $B^{1/2}$ basis.

### 1.1 Legendre mode-basis preconditioning ($\tilde S=V^{-1}S$)

In (1), the ket stage vector $\mathbf c$ stores **Legendre mode coefficients** $\mu\in\{0,\dots,p-1\}$, whereas the bra equations enforce collocation at **Gauss nodes** $x_i$ ($i=1,\dots,p$). When a compressed MPS solver truncates the `(Stage, Site 1)` bond to rank $r<p$, one-sided orthogonal projection mixes nodal rows with modal columns and stalls $p\ge 6$ at a rank-1 fixed point (`docs/spectral.md`, §4.3). Current production code (`src/spectral.jl:61-68,150-164,543-549`) left-multiplies (1) by $V^{-1}\otimes\hat I$ (using `S_leg = V \ S` and $V^{-1}\mathbf 1 = e_1$):

$$
K_{\mathrm{leg}}=(V^{-1}\otimes\hat I)K
=\left(I_p-\frac h2 s\,\tilde S\right)\otimes\hat I + \frac h2\tilde S\otimes\hat H,
\qquad
K_{\mathrm{leg}}\mathbf c = e_1\otimes|\psi_a\rangle ,
\qquad \tilde S=V^{-1}S.
\tag{4}
$$

Now both ket and bra stage indices share the ordered Legendre basis: high modes ($\mu\gg 1$) stay cleanly decoupled at small residual norm under SVD truncation and allow late-time collapse back to $\mu=0$ rank $1$. On the dense $N=4$ Heisenberg chain (`H_s = H - E_0 I`, `checks/output/07-stage-systems.txt`, §1):

| $p$, $h$ | $\kappa_2(K)$ (mixed) | $\kappa_2(K_{\mathrm{leg}})$ (modal) | $\kappa_2(\hat K)$ ($B^{1/2}$) | $\kappa_2(I+\frac{h}{2}\hat H_s)$ | $\min\lambda(\operatorname{Sym}K)$ vs. $\operatorname{Sym}K_{\mathrm{leg}}$ vs. $\operatorname{Sym}\hat K$ |
|---|---:|---:|---:|---:|---|
| $p=4$, $h=5$ | $23.23$ | $9.55$ | $8.23$ | $6.915$ | $-7.56$ vs. $+0.21$ vs. $1.00$ |
| $p=4$, $h=50$ | $211.53$ | $85.90$ | $75.96$ | $60.151$ | $-74.07$ vs. $-6.87$ vs. $1.00$ |
| $p=8$, $h=5$ | $36.05$ | $9.69$ | $8.23$ | $6.915$ | $-10.94$ vs. $+0.21$ vs. $1.00$ |
| $p=8$, $h=50$ | $328.77$ | $85.90$ | $75.96$ | $60.151$ | $-104.81$ vs. $-6.87$ vs. $1.00$ |

Modal preconditioning eliminates the $p$-dependent growth of $\kappa_2(V)$ ($328.77 \to 85.90$ at $p=8, h=50$), cutting conditioning nearly fourfold; at high stiffness ($h=50$), $\operatorname{Sym}K_{\mathrm{leg}}$ still crosses zero ($\min=-6.87$), whereas $\operatorname{Sym}\hat K$ remains strictly $\ge 1$.

## 2. Why the decoupled variants fail: Option 2 and Real Schur (`:schur`)

Because $V$ is invertible, each mode block factors into either nodal $Q=SV^{-1}$ (Chapter 6, Eq. (4)) or modal $\tilde S=V^{-1}S=V^{-1}QV$:

$$
M(\lambda)=V\Bigl(I_p+\frac h2(\lambda-s)\tilde S\Bigr),
\qquad \tilde S=V^{-1}S .
\tag{5}
$$

**Option 2: complex eigen-diagonalisation.** Diagonalising $\tilde S=U_{\mathrm{leg}}\Lambda_{\mathrm{leg}} U_{\mathrm{leg}}^{-1}$ (or nodal $Q=U_Q\Lambda_{\mathrm{leg}} U_Q^{-1}$) decouples the stage solve into $p$ scalar complex-shifted systems:

$$
\mathbf c = U_{\mathrm{leg}}\Bigl(I_p+\frac h2(\hat H-s\hat I)\otimes\Lambda_{\mathrm{leg}}\Bigr)^{-1}(U_{\mathrm{leg}}^{-1}e_1\otimes|\psi_a\rangle) .
\tag{6}
$$

Measured across $p=2,\dots,10$ (`checks/output/07-stage-systems.txt`, §2):

| $p$ | $\kappa_2(V)$ | $\kappa_2(\tilde S)$ | $\kappa_2(U_Q)$ (nodal $Q$) | $\max\lvert U_Q^{-1}\mathbf 1\rvert$ | $\kappa_2(U_{\mathrm{leg}})$ (modal $\tilde S$) | $\max\lvert U_{\mathrm{leg}}^{-1}e_1\rvert$ | $\kappa_2(Z_{\mathrm{Schur}})$ |
|----:|------------:|------------:|------------:|-------------------------:|------------:|-------------------------:|------------:|
| $2$ | $1.73$ | $6.17$ | $3.73$ | $2.00$ | $4.39$ | $2.00$ | $1.00$ |
| $4$ | $2.94$ | $21.64$ | $45.58$ | $21.20$ | $53.78$ | $15.41$ | $1.00$ |
| $6$ | $3.85$ | $45.68$ | $602.65$ | $249.10$ | $682.78$ | $144.43$ | $1.00$ |
| $8$ | $4.61$ | $78.43$ | $8.14\times 10^{3}$ | $3.04\times 10^{3}$ | $8.96\times 10^{3}$ | $1.50\times 10^{3}$ | $1.00$ |
| $10$ | $5.28$ | $119.91$ | $1.11\times 10^{5}$ | $3.80\times 10^{4}$ | $1.20\times 10^{5}$ | $1.66\times 10^{4}$ | $1.00$ |

Option 2 fails on two counts: (i) the eigenvalues of $\tilde S$ occur in complex conjugate pairs ($p=2$: $0.5\pm 0.289i$), forcing complex arithmetic even for real $\hat H$ and doubling matvec work ($2p$ real MPO applies vs. $p$ in `spectral_step`); and (ii) $\kappa_2(U)$ grows exponentially as $\approx e^{1.3p}$ ($\times 13$ per two stages, $\times 178$ from $p=4$ to $p=8$, passing $10^5$ at $p=10$), amplifying MPS truncation errors before reconstruction.

### 2.1 Real Schur decoupling (`solver = :schur`)

A natural fix for $\kappa_2(U)$ is to replace $U_{\mathrm{leg}}$ with an orthogonal **Real Schur** factorisation (Chapter 4, Eq. (16)):

$$
\tilde S = Z T Z^{\mathsf T},
\qquad
Z^{\mathsf T}Z=I_p\ \ (\kappa_2(Z)=1),
\tag{7}
$$

where $T$ is real quasi-upper-triangular with $1\times 1$ and $2\times 2$ diagonal blocks (`src/spectral.jl:566-626`). Setting $\mathbf y=(Z^{\mathsf T}\otimes\hat I)\mathbf c$ keeps all solves real with a unitary stage transform ($\kappa_2(Z)=1$), and sweeps backward from block $p$ down to block $1$.

Yet `solver = :schur` is **falsified in compressed MPS production** (`docs/benchmarks_paper_L100.md` §2.4: `err = 6.80e-2` at $\tau=1$, `χ_state = 200`, `558.5 s`). Back-substituting an upper block requires explicitly forming the coupled right-hand side of block $b$:

$$
\mathbf r_{\mathrm{blk}}
=(Z^{\mathsf T}e_1)_{\mathrm{blk}}\otimes|\psi_a\rangle
-\frac h2\sum_{k>b}\bigl(T_{\mathrm{blk},k}\otimes(\hat H-s\hat I)\bigr)|y_k\rangle
$$

via `apply(H, y_blocks[k])` and compressed MPS addition (`src/spectral.jl:585-599`). Because each block solution $|y_k\rangle$ already carries $\sim\sqrt{\texttt{cutoff}}$ truncation noise, subtracting $\frac h2(T_{\mathrm{blk},k}\otimes\hat H_s)|y_k\rangle$ injects an explicit $O(c\Delta E)$ perturbation directly into $\mathbf r_{\mathrm{blk}}$ *before* truncation:

- **Dense $N=4$ verification (`checks/output/07-stage-systems.txt`, §2):** partitioning $p=4$ Real Schur into two $2\times 2$ blocks and injecting a $\delta_{y_2}=10^{-5}$ high-energy perturbation into the trailing block amplifies the relative RHS error in block 1 by $1.13\times$ ($1.13\times 10^{-5}$) at $h=5$ ($c\Delta E=5.92$), by **$6.29\times$** ($6.29\times 10^{-5}$, solution error $3.77\times 10^{-5}$) at $h=20$ ($c\Delta E=23.66$), and by $4.47\times$ ($4.47\times 10^{-5}$) at $h=50$. In an MPS with `densitymatrix` addition, cancelling $O(c\Delta E)$ norms also inflates truncation weights, explaining why `:schur` saturates bond dimension and fails early.

By contrast, `solver = :coupled` keeps all $\hat H_s$ couplings *implicit* inside the combined MPO inverse without explicitly multiplying trailing block solutions by $\hat H_s$.

## 3. Solver choice and why stage normal equations fail

Comparing the two operator classes (synthesised in Chapter 12):

| property | trapezoid (Chapter 6, Eq. (1)) | stage (Chapter 7, Eq. (4)) |
|---|---|---|
| Hermitian | yes | no |
| positive definite | yes iff $s<E_0+2/\Delta\tau$ | no: indefinite in mixed/`K_leg` at large $h$, coercive after (3) |
| spectrum | real, in $[1,\,1+\frac{\Delta\tau}{2}\Delta E]$ | complex, straddling $0$ for $\lambda\ne s$ |
| natural Krylov solver | CG (MINRES if indefinite) | GMRES only |
| production call (`maxiter=1`) | GMRES, `nsweeps=1, krylovdim=10, gmres_tol=1e-12` (`src/trapezoid.jl:187-200`) | GMRES, `nsweeps=4, krylovdim=20, gmres_tol=1e-12` (`src/spectral.jl:499-516`) |

BiCGStab exists in KrylovKit (`KrylovKit/src/linsolve/bicgstab.jl:1`), but lacks monotone residual reduction and fails to give a reliable stopping test under sweep truncation (Chapter 9). MINRES is absent from `KrylovKit 0.10.4` (Chapter 5, §6), and does not apply to non-normal $K_{\mathrm{leg}}$.

### 3.1 `GMRES(A)` versus the stage normal equations `GMRES(A^*A)`

Could non-normality be eliminated by solving the symmetric positive definite normal equations for $K_{\mathrm{leg}}$ instead:

$$
(K_{\mathrm{leg}}^{\mathsf T}K_{\mathrm{leg}})\,\mathbf c = K_{\mathrm{leg}}^{\mathsf T}\mathbf r_{\mathrm{leg}},
\qquad
\kappa_2(K_{\mathrm{leg}}^{\mathsf T}K_{\mathrm{leg}})=\kappa_2(K_{\mathrm{leg}})^2 \ ?
\tag{8}
$$

This route fails on three fronts simultaneously:
1. It squares the spectral condition number ($\kappa\to\kappa^2$, Chapter 3, §1), slowing polynomial Krylov convergence from $O(\kappa)$ / $W(A)$-governed degrees toward $O(\kappa^2)$ and compressing attainable accuracy down to $\kappa^2\varepsilon_{\mathrm{mach}}$ (Chapter 3, §4).
2. Each step applies $K_{\mathrm{leg}}^{\mathsf T}(K_{\mathrm{leg}}\mathbf v)$, doubling MPO–MPS contractions per Krylov vector and doubling inner truncation work if formed as an MPO.
3. With `KrylovKit` called via `ishermitian = false` (`GMRES` on $A$ vs. `GMRES` on $A^{\mathsf T}A$ at production `krylovdim = 20, maxiter = 1`, `checks/output/07-stage-systems.txt`, §3, $N=4, p=4$):

| $h$ | $\kappa_2(K_{\mathrm{leg}})$ | $\kappa_2(K_{\mathrm{leg}}^{\mathsf T}K_{\mathrm{leg}})$ | `GMRES(K_leg)` rel. err ($k=20$) | `GMRES(KᵀK)` rel. err ($k=20$) | ratio NE / GMRES |
|---:|---:|---:|---:|---:|---:|
| $1.0$ | $2.60$ | $6.8$ | $3.08\times 10^{-13}$ | $1.06\times 10^{-12}$ | $3.4\times$ |
| $5.0$ | $9.55$ | $91.1$ | $1.54\times 10^{-8}$ | $2.73\times 10^{-6}$ | $177\times$ |
| $20.0$ | $34.73$ | $1205.9$ | $1.43\times 10^{-4}$ | $2.65\times 10^{-2}$ | $185\times$ |
| $50.0$ | $85.90$ | $7378.6$ | $2.11\times 10^{-3}$ | $5.08\times 10^{-1}$ | $241\times$ |

At $h=50$ ($h\Delta E=118.3$, still gentler than $L=100$ logarithmic panels), twenty iterations of normal-equation GMRES leave a **$50.8\%$ solution error** while direct `GMRES(K_leg)` reaches $2.11\times 10^{-3}$ (and reaches $3.36\times 10^{-14}$ by $k=40$). Thus direct GMRES on the modal-preconditioned system (4) is the sole viable solver path.

## 4. Endpoint reconstruction, stiff initial guesses, and truncation boundaries

### 4.1 `:quadrature` versus `:modal` endpoints and `init_guess` policy

Once (4) yields $\mathbf c=(|c_0\rangle,\dots,|c_{p-1}\rangle)^{\mathsf T}$, the source stack provides two ways to extract the panel right endpoint $|\psi_b\rangle$:

$$

\text{quadrature (\_quadrature\_endpoint):}\qquad

|\psi_b^{\mathrm{quad}}\rangle = |\psi_a\rangle + hs|c_0\rangle - h\hat H|c_0\rangle ,

\tag{9}

$$

$$

\text{modal (\_modal\_endpoint):}\qquad

|\psi_b^{\mathrm{modal}}\rangle = \sum_{m=0}^{p-1} P_m(+1)|c_m\rangle = \sum_{m=0}^{p-1} |c_m\rangle .

\tag{10}

$$

Their mathematical trade-off (`src/spectral.jl:303-340,368-376`, `docs/spectral.md` §4.1) is sharp:

- **`:quadrature` (9)** integrates the collocation residual over $[-1,1]$, giving the $[p/p]$ diagonal Padé propagator $R_p(z)=P_p(-z)/P_p(z)$ of **classical order $2p$** (exact to $6.52\times 10^{-14}$ at $p=6, z=1$). However, on stiff truncated MPS panels (`c0` carrying error $\delta\sim\sqrt{\texttt{cutoff}}=10^{-5}$), evaluating $-h\hat H|c_0\rangle$ multiplies high-energy error in $|c_0\rangle$ by up to $h\Delta E$, forcing $\delta < \sqrt{\texttt{cutoff}}/(h\Delta E)$ ($\approx 1.4\times 10^{-8}$ at $L=100, h=10$) and failing to $L$-damp stiff modes ($R_p(z)\to (-1)^p$: $R_4(100)=+0.670$, $R_6(100)=+0.432$).
- **`:modal` (10)** evaluates the internal degree-$(p-1)$ Legendre expansion at $x=+1$ directly, without multiplying by $h$ or applying $\hat H$, so its scalar transfer function is $R_p^{\mathrm{modal}}(z)=\mathbf 1^{\mathsf T}(I_p+\frac{z}{2}\tilde S)^{-1}e_1 = O(1/z)$. Noise in $\mathbf c$ transfers at **$O(1)$ gain** ($\le\sqrt{p}$; $1.0$ along a high-energy mode in $|c_0\rangle$) and stiff modes are $L$-damped ($R_4^{\mathrm{modal}}(100)=-0.150$, $R_6^{\mathrm{modal}}(100)=-0.228$), at the price of **classical order reduction $2p\to p-1$** (so $p=1$ is inconsistent and $p=2$ loses $A$-stability on the imaginary axis; high accuracy requires $p\ge 4$–$6$).

Measured in `checks/output/07-stage-systems.txt` (§4) on scalar $z\in\{1,100\}$ and dense $N=4$ Heisenberg ($\Delta E=2.366$, injecting high-energy error $10^{-5}\|\mathbf c\|_2$ in $|c_0\rangle$):

| $N=4$ panel ($p$, $h$, $h\Delta E$) | noiseless err (`:quad`) | noiseless err (`:modal`) | noise gain $\|\delta\psi_b\|/\|\delta\mathbf c\|$ (`:quad` vs. `:modal`) |
|---|---:|---:|---:|
| $p=4$, $h=1.0$ ($h\Delta E=2.37$) | $1.53\times 10^{-5}$ | $1.11\times 10^{-2}$ | $2.37$ vs. $1.00$ |
| $p=4$, $h=10.0$ ($h\Delta E=23.66$) | $6.79\times 10^{-1}$ | $1.34$ | $23.66$ vs. $1.00$ |
| $p=6$, $h=1.0$ ($h\Delta E=2.37$) | $1.92\times 10^{-9}$ | $1.38\times 10^{-4}$ | $2.37$ vs. $1.00$ |
| $p=6$, $h=50.0$ ($h\Delta E=118.3$) | $2.19$ | $1.45$ | $118.30$ vs. $1.00$ |

This explains the exact production policies in `src/spectral.jl`:
- **`:auto` endpoint (`_use_modal_endpoint`, `src/spectral.jl:368-376`):** selects `:modal` when `(p >= 6 && c*abs(shift) > 1.0)`, `chi_stage >= maxdim`, or `c*abs(shift) > 100.0`, retaining order-$2p$ `:quadrature` on un-truncated low-$p$ panels while switching to `:modal` once stiffness or bond saturation triggers the $h\Delta E$ cancellation hump.
- **Stiffness-guarded `init_guess` (`_resolve_init_mode`, `src/spectral.jl:344-360`):** `:auto` uses Legendre–Euler when $c|s|\le 1$, uncontaminated `copy(rhs)` ($e_1\otimes|\psi_a\rangle$) on evolved stiff states ($\chi_{\mathrm{in}}>1$), and damped Euler ($c_{\mathrm{eff}}=c/(1+c|s|)$) on stiff rank-1 product states ($\chi_{\mathrm{in}}=1$) to avoid both $O(c\Delta E)$ initial contamination and rank-1 sweep stagnation.

### 4.2 Pre-solve vs. post-solve truncation and call-site defaults

The two Table 2.4 paths also trigger MPO–MPS SVD truncation at opposite ends of the step (`src/trapezoid.jl:54-144` vs. `src/spectral.jl:455-637`):

- **Trapezoid right-hand side (`_trapezoid_rhs_with_norm`, `src/trapezoid.jl:93-131`):** applies $\hat H|\psi\rangle$ (`alg="densitymatrix"`), adds $(1+cs)|\psi\rangle$ (using `directsum` + `truncate` for dense states, or adaptive `add_cutoff = cutoff / max(1, trace_scale)` in QN `densitymatrix` addition when `shift != 0` to prevent $\operatorname{Tr}(\rho_1+\rho_2)$ inflation), and truncates $|b\rangle$ *before* `linsolve`. Thus `maxdim` and `cutoff=1e-10` inject a $\le 10^{-5}$ pre-solve amplitude error into the input $|b\rangle$, whereas `nsweeps=1`, `krylovdim=10`, `gmres_maxiter=1`, and `gmres_tol=1e-12` govern only the subsequent solve.
- **Stage right-hand side and endpoint (`spectral_step`, `src/spectral.jl:499-637`):** $e_1\otimes|\psi_a\rangle$ (`_stage_mps`) preserves the physical bond dimension with **zero pre-solve truncation error**; the extra $\hat H$ apply and truncation occur *after* the solve only if `:quadrature` (9) is active (`:modal` avoids $\hat H$ completely).
- **Snapshot vs. current defaults:** early campaign runs used `nsweeps = 10, krylovdim = 30`, whereas current `src/spectral.jl:505-513` defaults to `nsweeps = 4, nsweeps_1site = 0, krylovdim = 20, gmres_maxiter = 1, gmres_tol = 1e-12` (with optional loose first-sweep `tol_sweep1`); Chapter 9 shows why tightening `gmres_tol` below the `cutoff` floor yields zero accuracy gain, and Chapter 8 analyses the stage bond growth ($r_{\mathrm{mode}}$ modes) and `QN()` pruning inside MPS geometry.

## 5. Checks

Transcript: `checks/output/07-stage-systems.txt`, from

```
julia --project=checks checks/07-stage-systems.jl > checks/output/07-stage-systems.txt 2>&1
```

Julia 1.13.2, KrylovKit 0.10.4, BLAS 4 threads, seed 20261029 (shared $p=2\dots 10$ collocation checks also appear in `checks/output/06-time-stepping.txt`). Reproduce first:

| claim | check |
|---|---|
| algebraic stability $\|BA+A^{\mathsf T}B-bb^{\mathsf T}\|_F$ | $1.52\times 10^{-15}$ ($p=4$), $1.09\times 10^{-15}$ ($p=8$) (§1) |
| $\kappa_2(K)$ vs. $\kappa_2(K_{\mathrm{leg}})$ vs. $\kappa_2(\hat K)$ ($N=4, h=5, p=4$) | $23.23$ vs. $9.55$ vs. $8.23$ ($\operatorname{Sym}\hat K\in[1.0000,6.9151]$) (§1) |
| Option 2 $\kappa_2(U_Q)$ growth ($p=2,4,6,8,10$) | $3.73$, $45.58$, $602.65$, $8.14\times 10^{3}$, $1.11\times 10^{5}$ (§2) |
| Real Schur $\delta_{y_2}=10^{-5}$ RHS gain at $h=20$ ($c\Delta E=23.66$) | RHS rel. err $6.29\times 10^{-5}$ ($6.29\times$), $y_1$ err $3.77\times 10^{-5}$ (§2) |
| `GMRES(K_leg)` vs. `GMRES(KᵀK)` at $k=20$, $h=50$ | $2.11\times 10^{-3}$ vs. $5.08\times 10^{-1}$ ($\kappa=85.90$ vs. $7378.6$) (§3) |
| `:quadrature` vs. `:modal` scalar $z=100$ ($p=6$, $e^{-100}=3.72\times 10^{-44}$) | $+0.432$ vs. $-0.228$ ($L$-damped) (§4) |
| $N=4$ endpoint gain $\|\delta\psi_b\|/\|\delta\mathbf c\|$ at $p=6, h=50$ | $118.30$ (`:quad`) vs. $1.00$ (`:modal`) (§4) |

## 6. Summary

- The stage operator (1) is non-normal with complex mode spectra and mixed nodal–modal coordinates; $B^{1/2}$ weighting (3) proves coercivity on weighted node coordinates, while left-multiplying by $V^{-1}\otimes\hat I$ (4) aligns modal bra/ket spaces cleanly (`κ(K): 36.05 -> 9.69` at $p=8, h=5$).
- Option 2 (`κ(U) ≈ e^{1.3p}`, complex solves) fails by exponential eigenvector ill-conditioning, and Real Schur (`:schur`, (7)) fails under compressed MPS by explicitly evaluating $c(T_{\mathrm{blk},k}\otimes\hat H_s)|y_k\rangle$ inside coupled block RHSs.
- Solving normal equations (`GMRES(A^*A)`, (8)) squares $\kappa$ and degrades 20-step accuracy by up to $241\times$ while doubling operator cost, leaving direct coupled `GMRES(K_leg)` as the only viable path.
- `:quadrature` reconstruction (9) attains $2p$ order at small $h\Delta E$ but amplifies $|c_0\rangle$ truncation noise by $h\Delta E$; `:modal` reconstruction (10) holds noise gain at $1.0$ and $L$-damps stiff modes at classical order $p-1$.

Part III opens in [[docs/08-mps-geometry.md]] with the MPS/MPO geometry, canonical gauge, tangent vs. two-site subspaces, and entanglement scaling that realise both operator classes without forming global matrices.

---

**Links:** [[docs/06-time-stepping.md]] · [[docs/05-krylov.md]] ·
[[docs/03-conditioning.md]] · [[docs/08-mps-geometry.md]] · [[docs/09-dmrg-linsolve.md]]
