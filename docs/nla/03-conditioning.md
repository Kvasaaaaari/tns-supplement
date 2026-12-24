---
title: "Conditioning, backward error, pseudospectra, and attainable accuracy"
tags:
  - numerical-linear-algebra
  - concept/conditioning
  - concept/backward-error
  - concept/residual
  - concept/pseudospectra
  - track/nla
source: "Trefethen & Bau, Lectures 12–16, 24; Higham (2002); Golub & Van Loan, §2.7 and §3.5; Trefethen & Embree (2005); van der Sluis (1969)"
status: final
sr: passed
sr_basis: "6735e42@docs/03-conditioning.md"
series: "TNs supplement"
track: "nla"
id: "nla-03"
aliases: ["nla-03"]
requires: ["nla-01", "nla-02"]
---

# Conditioning, backward error, pseudospectra, and attainable accuracy

*Track NLA, nla-03 of the TNs supplement.*

> [!note] Where this chapter sits
> nla-01 and nla-02 built factorizations and low-rank approximations (`QR` and `SVD`) and stated backward stability for Householder reduction and `gesdd`, without yet separating an *unstable algorithm* from a *sensitive problem*. This chapter supplies the sensitivity language needed before nla-04 turns to Hermitian eigenproblems and before Track Alg solves shifted systems inside sweeps: induced norms and unitary invariance, the condition number $\kappa(A)$, normwise and componentwise backward error, attainable accuracy, tolerance scales (`tol`, `rtol`, `cutoff`), direct vs. energy-form residual measurement, and formal $\varepsilon$-pseudospectra $\Lambda_\varepsilon(A)$.
>
> It is the chapter that governs how the rest of the review reads a convergence log. A residual of $10^{-12}$ says something about the algorithm; it says nothing about the solution unless $\kappa$, the tolerance scale, and (for non-normal operators) $\Lambda_\varepsilon(A)$ are known.

## 1. Norms, unitary invariance, and the condition number

For $x\in\mathbb C^n$ and $1\le p\le\infty$, $\|x\|_p$ denotes the vector $p$-norm ($\|x\|_2=(x^{*}x)^{1/2}$, $\|x\|_\infty=\max_i|x_i|$). Each vector norm induces an operator norm on $A\in\mathbb C^{m\times n}$:

$$
\|A\|_p=\max_{x\neq 0}\frac{\|Ax\|_p}{\|x\|_p}=\max_{\|x\|_p=1}\|Ax\|_p ,
\tag{1}
$$

which is automatically submultiplicative ($\|AB\|_p\le\|A\|_p\|B\|_p$). Two matrix norms dominate numerical linear algebra: the spectral 2-norm $\|A\|_2=\sigma_1(A)$ and the Frobenius norm $\|A\|_F=\big(\sum_{i,j}|A_{ij}|^2\big)^{1/2}=\big(\sum_i\sigma_i^2\big)^{1/2}$. Because a unitary factor preserves the Euclidean vector norm ($\|Qx\|_2=\|x\|_2$ for $Q^{*}Q=I$), both norms are unaffected by orthogonal/unitary changes of basis (nla-01 and nla-02):

> [!important] Unitary invariance
> For any $A\in\mathbb C^{m\times n}$, any $U\in\mathbb C^{p\times m}$ with orthonormal columns ($U^* U = I_m$), and any $V\in\mathbb C^{n\times q}$ with orthonormal rows ($V V^* = I_n$, equivalently $V^*$ has orthonormal columns),
> $$
> \|UAV\|_2=\|A\|_2=\sigma_1(A),
> \qquad
> \|UAV\|_F=\|A\|_F .
> \tag{2}
> $$

Unitary invariance is why Householder transformations (nla-01) and SVD factors (nla-02) do not amplify perturbations in norm.

For an invertible $A\in\mathbb C^{n\times n}$ and a consistent norm, the condition number is

$$
\kappa(A)=\|A\|\,\|A^{-1}\| .
\tag{3}
$$

When $Ax=b$, $\kappa(A)$ is the worst-case amplification from relative input perturbation to relative solution error—equivalently, the product of the maximum forward gain $\|A\|$ and maximum inverse gain $\|A^{-1}\|$, or the ratio between the largest stretching $\|A\|$ and smallest stretching $1/\|A^{-1}\|$. In the spectral norm, $\kappa_2(A)=\sigma_1(A)/\sigma_n(A)$. Three basic properties follow directly from (2) and (3):

- $\kappa(A)\ge 1$, with equality for unitary multiples of the identity;
- $\kappa_2$ is invariant under unitary transformations by (2), $\kappa_2(UAV)=\kappa_2(A)$ for square unitary $U,V$;
- $\kappa$ depends on the norm and on non-unitary rescaling of the matrix: a diagonal scaling can change $\kappa$ by orders of magnitude (§6).

**Computed.** Hilbert matrices $H_{ij}=1/(i+j-1)$, whose $\kappa_2$ grows like $e^{3.5n}$:

| $n$ | $\kappa_2(H_n)$ | $\kappa_2(H_n^{*}H_n)$ |
|---|---|---|
| 4 | $1.55\times10^{4}$ | $2.41\times10^{8}$ |
| 6 | $1.50\times10^{7}$ | $2.24\times10^{14}$ |
| 8 | $1.53\times10^{10}$ | $2.33\times10^{20}$ |
| 10 | $1.60\times10^{13}$ | $2.57\times10^{26}$ |

The second column is $\kappa_2(H_n)^2$ (nla-02, Eq. (10)), and it is the reason the normal equations are unusable beyond $n\approx6$: at $n=10$, $\varepsilon_{\mathrm{mach}}\kappa_2(H_{10}^{*}H_{10})\gg1$ (where $\varepsilon_{\mathrm{mach}}=2^{-52}\approx2.22\times10^{-16}$ is `Float64` unit roundoff), so no digit of the solution survives.

### 1.1 Tunable-gap $2\times2$ example: QR versus normal equations

Before turning to large systems, a $2\times2$ family shows the $\kappa^2$ cliff directly by hand. Consider

$$
A(\delta)=\begin{bmatrix}1&1\\1&1+\delta\end{bmatrix},
\qquad
x_{\mathrm{ex}}=\begin{pmatrix}1\\-1\end{pmatrix},
\qquad
b=A(\delta)x_{\mathrm{ex}}=\begin{pmatrix}0\\-\delta\end{pmatrix},
\qquad 0<\delta\ll 1.
$$

Its determinant is $\delta$ and its Frobenius norm squared is $4+2\delta+\delta^2$, so $\sigma_1\approx 2$, $\sigma_2\approx\delta/2$, and $\kappa_2(A(\delta))\approx 4/\delta$. Forming $A^{\mathsf T}A=\begin{bmatrix}2&2+\delta\\2+\delta&2+2\delta+\delta^2\end{bmatrix}$ squares the condition number to $\kappa_2(A^{\mathsf T}A)\approx 16/\delta^2$: once $\delta\lesssim\sqrt{\varepsilon_{\mathrm{mach}}}\approx1.5\times10^{-8}$, $\delta^2$ falls below working precision against the $O(1)$ diagonal entries of $A^{\mathsf T}A$ and the second column is annihilated by cancellation. Measured in `Float64` (`checks/output/nla/03-conditioning.txt`, §7):

| $\delta$ | $\kappa_2(A)$ | $\kappa_2(A^{\mathsf T}A)$ | QR rel. error | normal eqs rel. error |
|---|---|---|---|---|
| $10^{-4}$ | $4.00\times10^{4}$ | $1.60\times10^{9}$ | $2.15\times10^{-12}$ | $6.36\times10^{-8}$ |
| $10^{-7}$ | $4.00\times10^{7}$ | $1.60\times10^{15}$ | $2.27\times10^{-9}$ | $2.52\times10^{-2}$ |
| $10^{-8}$ | $4.00\times10^{8}$ | $1.60\times10^{17}$ | $1.06\times10^{-8}$ | $1.50$ |

Householder QR loses $\log_{10}(4/\delta)$ digits ($\sim 8$ digits left at $\delta=10^{-8}$), whereas the normal equations lose twice as many digits and produce $150\%$ error at $\delta=10^{-8}$.

### 1.2 Conditioning of a shifted Hermitian operator

Turning from the $2\times 2$ toy matrix to the shifted family of nla-01, Eq. (33) (class L+), consider $A=I+\frac{\Delta\tau}{2}(H-E_0 I)$, the operator of an implicit trapezoid step of size $\Delta\tau$, where $H$ is the open spin-$\tfrac12$ Heisenberg Hamiltonian and $E_0$ is its ground energy (so every eigenvalue $\lambda$ of $H$ satisfies $\lambda\ge E_0$). The eigenvalues of $A$ span $[1,1+\frac{\Delta\tau}{2}\Delta E]$ with spectral bandwidth $\Delta E=E_{\max}-E_0\ge 0$. Because $A$ is Hermitian positive definite (nla-04), its spectral condition number equals the ratio of extreme eigenvalues:

$$
\kappa_2(A)=1+\frac{\Delta\tau}{2}\,\Delta E .
\tag{4}
$$

Measured on the exact open spin-$\tfrac12$ Heisenberg chain ($J=1$):

| $N$ | $E_0$ | $\Delta E$ | $\kappa$ at $\Delta\tau=1$ | $\kappa$ at $\Delta\tau=10$ |
|---|---|---|---|---|
| 4 | $-1.616025$ | $2.366025$ | $2.183$ | $12.83$ |
| 5 | $-1.927886$ | $2.927886$ | $2.464$ | $15.64$ |
| 6 | $-2.493577$ | $3.743577$ | $2.872$ | $19.72$ |
| 7 | $-2.836240$ | $4.336240$ | $3.168$ | $22.68$ |
| 8 | $-3.374933$ | $5.124933$ | $3.562$ | $26.62$ |

The ferromagnetic state gives $E_{\max}=(N-1)/4$, while the antiferromagnetic ground energy scales as $E_0/N\to 1/4-\ln 2\approx -0.4431$ in the $J=1$ normalisation, so $\Delta E/N\to\ln 2\approx0.6931$ as $N$ grows. Because $\Delta E$ is the full spectral bandwidth of an extensive local Hamiltonian rather than an excitation gap, this linear growth holds even on a gapless chain, yielding $\kappa\approx1+0.347\,N\Delta\tau$.

## 2. How $\kappa$ bounds the error

Let $Ax=b$ and $(A+\delta A)\hat x=b+\delta b$. Subtracting $Ax=b$ gives $A(\hat x-x)=\delta b-\delta A\hat x$, so for $\|\delta A\|<1/\|A^{-1}\|$ (guaranteeing $I+A^{-1}\delta A$ is invertible by the Neumann series):

> [!important] Perturbation bound for linear systems
> For $\|\delta A\|<1/\|A^{-1}\|$ (equivalently $\kappa(A)\|\delta A\|/\|A\|<1$),
> $$
> \frac{\|\hat x-x\|}{\|x\|}
> \le
> \frac{\kappa(A)}{1-\kappa(A)\|\delta A\|/\|A\|}
> \left(
> \frac{\|\delta A\|}{\|A\|}+\frac{\|\delta b\|}{\|b\|}
> \right).
> \tag{5}
> $$

The bound (5) is sharp: for every $\kappa_2$ there are $A$, $b$, $\delta b$ attaining equality, with $\delta b$ aligned along the left singular vector $u_n$ of smallest singular value (nla-02). Measured for Hilbert matrices with $\|\delta b\|_2/\|b\|_2=10^{-10}$:

| $n$ | $\lVert\delta x\rVert_2/\lVert x\rVert_2$ | bound $\kappa_2\lVert\delta b\rVert_2/\lVert b\rVert_2$ |
|---|---|---|
| 4 | $5.51\times10^{-7}$ | $1.55\times10^{-6}$ |
| 6 | $4.75\times10^{-4}$ | $1.50\times10^{-3}$ |
| 8 | $4.57\times10^{-1}$ | $1.53$ |

The realized error is within a factor of four of the bound in each case: the worst case is not exotic, and a $10^{-10}$ perturbation of the data is amplified to $O(1)$ in the solution at $n=8$.

**Perturbing the matrix** follows the same bound with $\delta A$ in place of $\delta b$; the denominator vanishes precisely at $\|\delta A\|_2=1/\|A^{-1}\|_2=\sigma_n(A)$, the spectral-norm distance from $A$ to the nearest singular matrix. Moreover, (5) is a normwise bound calibrated to $\|A\|$ and $\|b\|$; when entries of $A$ or $b$ span many orders of magnitude, a small relative entrywise perturbation can leave a large normwise bound pessimistic, motivating componentwise measures.

## 3. Backward error: what a stable algorithm guarantees

In practice the true solution $x$ is unknown, so forward error $\|\hat x-x\|/\|x\|$ cannot be measured directly, while an unnormalised residual $\|b-A\hat x\|$ ignores matrix and solution scaling. Backward error resolves this by asking for the smallest relative data perturbation that makes $\hat x$ exact: by the Rigal–Gaches theorem, the smallest $\eta$ satisfying $(A+\Delta A)\hat x = b+\Delta b$ with $\|\Delta A\|\le\eta\|A\|$ and $\|\Delta b\|\le\eta\|b\|$ equals

$$
\eta(\hat x)=
\frac{\|b-A\hat x\|}{\|A\|\,\|\hat x\|+\|b\|}
\tag{6}
$$

exactly in any consistent vector norm (if only $A$ is perturbed with $\Delta b=0$, the exact denominator is $\|A\|\|\hat x\|$).

A componentwise version, which respects the scaling of individual rows and entries of the data (Skeel 1979), is

$$
\eta_{\mathrm{cw}}(\hat x)=
\max_i\frac{|r_i|}{(|A|\,|\hat x|+|b|)_i},\qquad r=b-A\hat x .
\tag{7}
$$

As nla-01 cited (Trefethen–Bau Theorems 16.1–16.2), Householder QR is normwise backward stable ($\eta(\hat x)=O(\varepsilon_{\mathrm{mach}})$ without pivoting), while for LU with partial pivoting and QR in practice on well-scaled systems $\eta_{\mathrm{cw}}\lesssim n\varepsilon_{\mathrm{mach}}$ regardless of $\kappa$. Combining backward stability with (5) gives the fundamental decoupling:

> [!important] Separation of solver stability and problem conditioning
> If $\hat x$ solves $(A+\Delta A)\hat x=b$ with backward error $\|\Delta A\|/\|A\|\le\eta\ll 1/\kappa(A)$, then
> $$
> \frac{\|\hat x-x\|}{\|x\|}\lesssim \kappa(A)\,\eta .
> \tag{8}
> $$

Equation (8) separates the algorithm's job ($\eta$ small, independent of $\kappa$) from the problem's ($\kappa$ large, independent of the algorithm).

**Computed.** Hilbert $n=10$ ($\kappa_2=1.60\times10^{13}$), $x=(1,\dots,1)^{\mathsf T}$:

| method | $\lVert\hat x-x\rVert_2/\lVert x\rVert_2$ | $\lVert r\rVert_2/\lVert b\rVert_2$ | $\eta_{\mathrm{cw}}$ |
|---|---|---|---|
| LU with partial pivoting | $2.07\times10^{-4}$ | $7.5\times10^{-17}$ | $1.1\times10^{-16}$ |
| Householder QR | $1.58\times10^{-3}$ | $3.8\times10^{-16}$ | $2.9\times10^{-16}$ |
| normal equations | $8.02$ | $4.2\times10^{-9}$ | $2.1\times10^{-9}$ |

The table illustrates three patterns that recur in Tracks TN, Sym, and Alg:

1. LU and QR reach machine-precision residuals, and even the normal equations reach $4.2\times10^{-9}$ while their forward error is $8.02$—the residual understates the solution error by nine orders of magnitude.
2. $\eta_{\mathrm{cw}}$ stays at $O(\varepsilon_{\mathrm{mach}})$ for LU ($1.1\times10^{-16}$) and QR ($2.9\times10^{-16}$), but degrades to $2.1\times10^{-9}\approx 0.14\sqrt{\varepsilon_{\mathrm{mach}}}$ for the normal equations because forming $A^{*}A$ squares the condition number.
3. The realized errors ($2.07\times10^{-4}$, $1.58\times10^{-3}$) sit below the worst-case bound $\kappa_2\varepsilon_{\mathrm{mach}}\approx3.6\times10^{-3}$ because $x=(1,\dots,1)^{\mathsf T}$ does not align solely with the smallest right singular vector; an error can lie below the upper bound and still be $\kappa$-limited.

## 4. Attainable accuracy and tolerance semantics

Rounding the inputs $A$ and $b$ into working precision already introduces backward error $\|\Delta A\|/\|A\|\sim\varepsilon_{\mathrm{mach}}$. Applying (5) sets the worst-case attainable accuracy floor in working precision:

$$
\frac{\|\hat x-x\|}{\|x\|}\gtrsim \kappa(A)\,\varepsilon_{\mathrm{mach}}
\quad\text{(worst case over right-hand sides)},
\tag{9}
$$

which iterative refinement cannot overcome for the *unrounded* problem: even when the residual is evaluated in extended precision, refinement drives the error against the exact solution of the *stored* Float64 system $(A_{\mathrm{fl}}, b_{\mathrm{fl}})$ down to working precision ($\sim 10^{-17}$), while leaving the **input data error** from rounding $(A, b)$ into Float64 capped at $O(\kappa\varepsilon_{\mathrm{mach}})$.

**Computed, refinement with an exact (BigFloat) residual.** Starting from a solution perturbed by $10^{-2}$ and refining $x\leftarrow x+LU^{-1}(b-Ax)$ on a symmetric positive definite (SPD) $30\times30$ matrix ($\kappa_2=10^6$) and on Hilbert $n=10$ (compared against the unrounded exact solution $x_{\mathrm{exact}} = \mathbf 1$, while $b = \mathrm{fl}(A_{\mathrm{fl}}\mathbf 1)$ carries Float64 data rounding), with the residual evaluated in 256-bit `BigFloat` arithmetic:

| problem | initial error | after 2 steps | after 4 steps | $\kappa_2\varepsilon_{\mathrm{mach}}$ |
|---|---|---|---|---|
| SPD, $\kappa=10^{6}$ | $1.14\times10^{-2}$ | $1.59\times10^{-11}$ | $1.59\times10^{-11}$ | $2.2\times10^{-10}$ |
| Hilbert $n=10$, $\kappa=1.6\times10^{13}$ | $8.38\times10^{-3}$ | $2.80\times10^{-4}$ | $2.80\times10^{-4}$ | $3.6\times10^{-3}$ |

Both cases eliminate algorithmic backward error to residual $\sim10^{-17}$ (matching the exact solution of the stored Float64 system to machine precision), yet the forward error against the unrounded problem stalls at the Float64 input-data error ($2.80\times10^{-4}$ on Hilbert $n=10$): thirteen orders of magnitude of residual reduction cannot undo $O(\kappa\varepsilon_{\mathrm{mach}})$ input perturbation, which directly limits what a small residual in a linear-solver log can certify.

### 4.1 Tolerance semantics: absolute `tol`, relative `rtol`, and weight `cutoff`

Reading solver logs requires distinguishing three tolerance parameters that live on incommensurable scales and are never interchangeable without explicit conversion:

| parameter | quantity constrained | scaling under rescaling $b\mapsto\alpha b$ or truncation |
|---|---|---|
| absolute `tol` | residual norm $\lVert b-A\hat x\rVert_2\le\texttt{tol}$ | scales linearly with $\lVert b\rVert_2$ (unscaled) |
| relative `rtol` | relative residual $\lVert b-A\hat x\rVert_2\le\texttt{rtol}\,\lVert b\rVert_2$ | invariant under scaling of $b$; forward error $\le\kappa\,\texttt{rtol}$ |
| weight `cutoff` | discarded squared weight $\sum_{i>k}\sigma_i^2/\sum_i\sigma_i^2\le\texttt{cutoff}$ | state amplitude error $\le\sqrt{\texttt{cutoff}}$ (nla-02, Eq. (11)) |

In `KrylovKit 0.10.4`, `tol` bounds the absolute residual $\|b-A\hat x\|_2$, overriding any `rtol` default unless the caller scales `tol` by $\|b\|_2$. Conversely, `ITensors`'s SVD `cutoff` (`truncate_spectrum.jl:29-106`, nla-02) bounds a *relative squared weight*, so `cutoff = 1e-10` admits a relative amplitude error up to $10^{-5}$.

Comparing a solver tolerance of $10^{-12}$ directly against `cutoff = 1e-10` without converting scales (and without multiplying residual bounds by $\kappa$) therefore mixes an unnormalised residual with a squared state amplitude. Iterative stopping tests based on *recursive* residuals differ from both and are analysed in nla-05.

## 5. Measuring the residual: the energy-form trap

A residual norm can be computed in two ways. The direct one computes the difference $r=b-A\hat x$ and takes $\|r\|_2$. The energy form expands

$$
\|r\|_2^2=\hat x^{*}A^{*}A\hat x-2\operatorname{Re}(\hat x^{*}A^{*}b)+b^{*}b ,
\tag{10}
$$

which is identical in exact arithmetic and is the algebraic pattern behind monitoring any variance $\langle H^2\rangle-\langle H\rangle^2$ as a difference of expectations. In floating point, however, (10) subtracts quantities of size $\|A\|_2^2\|\hat x\|_2^2+\|b\|_2^2$ whose result may be many orders of magnitude smaller: cancelling digits leaves rounding error of size $\varepsilon_{\mathrm{mach}}(\|A\|_2^2\|\hat x\|_2^2+\|b\|_2^2)$ inside the square of $\|r\|_2$. Taking the square root gives a resolution floor of

$$
\|r\|_{\mathrm{floor}}\approx\sqrt{\varepsilon_{\mathrm{mach}}}\,\big(\|A\|_2\,\|\hat x\|_2+\|b\|_2\big).
\tag{11}
$$

Because taking the square root halves the available digits, double precision ($\sqrt{\varepsilon_{\mathrm{mach}}}\approx 1.49\times10^{-8}$) cannot resolve residuals below $\sqrt{\varepsilon_{\mathrm{mach}}}(\|A\|_2\|\hat x\|_2+\|b\|_2)$ via (10)—which can sit far above $10^{-8}\|b\|_2$ whenever $\|A\|_2\|\hat x\|_2 \gg \|b\|_2$.

> [!question] Predict before reading on
> An SPD $40\times40$ matrix has $\kappa_2=10^6$, and $\hat x$ is the exact solution perturbed by $10^{-9}$ per entry. The direct residual $\|b-A\hat x\|_2$ is about $10^{-3}$. What does the energy form (10) return in `Float64`?
>
> > [!success]- Answer
> > Exactly `0.0`. The floor (11) is at least $\sqrt{\varepsilon_{\mathrm{mach}}}\|b\|_2=2.4\times10^{-2}$, which is above the true residual $9.78\times10^{-4}$, so the subtraction cancels every significant digit and leaves zero (or a negative number clipped to zero). `BigFloat` recovers $9.78\times10^{-4}$.

**Computed.** First, on an SPD $40\times40$ matrix with $\kappa_2=10^{6}$ and $\hat x=x+10^{-9}\xi$ (where $\xi$ has i.i.d. standard normal entries, `checks/output/nla/03-conditioning.txt`, §5):

| quantity | value |
|---|---|
| $\lVert b-A\hat x\rVert_2$ direct | $9.78\times10^{-4}$ |
| energy form in `Float64` | $0.0$ |
| energy form in `BigFloat` | $9.78\times10^{-4}$ |
| $\sqrt{\varepsilon_{\mathrm{mach}}}\,\lVert b\rVert_2$ | $2.43\times10^{-2}$ |

Second, directly on the $N=4$ shifted Heisenberg operator $A=I+0.1(H-E_0I)$ ($\Delta\tau=0.2$, right-hand side $b=\mathbf 1/4$, `checks/output/nla/03-conditioning.txt`, §8, with floor $\sqrt{\varepsilon_{\mathrm{mach}}}\|b\|_2=1.49\times10^{-8}$):

| state $\hat x$ | direct $\lVert b-A\hat x\rVert_2$ | `Float64` energy form | `BigFloat` energy form |
|---|---|---|---|
| direct solve $\hat x=A\backslash b$ | $2.78\times10^{-17}$ | $0.0$ | $7.24\times10^{-17}$ |
| perturbed $\hat x=x+10^{-9}\xi/\lVert\xi\rVert_2$ | $1.13\times10^{-9}$ | $0.0$ | $1.13\times10^{-9}$ |

In both experiments the `Float64` energy form returns `0.0` even when the true residual is $9.78\times10^{-4}$ or $1.13\times10^{-9}$, because subtraction below the floor (11) wipes out every significant digit. Avoiding this trap requires forming the residual vector directly as $r=b-A\hat x$ before taking norms (or using extended precision when only scalar inner products exist), and recording how every reported variance or residual was evaluated. alg-02 and alg-01 revisit this exact trap in DMRG variance and eigensolver residual checks.

## 6. What $\kappa$ does not say, and $\varepsilon$-pseudospectra

Before extending conditioning to non-normal operators, note three limits of $\kappa(A)$:

1. **$\kappa$ is not intrinsic to the operator equation.** It depends on the norm and on non-unitary row/column scaling: $\kappa_2(\operatorname{diag}(1,10^{-8}))=10^{8}$ for a system that is a rescaled identity. Measured for $A=\begin{bmatrix}1&2\\3&4\end{bmatrix}$: $\kappa_2(A)=14.93$, $\kappa_2(DA)=26.21$, $\kappa_2(AD)=50.98$ with $D=\operatorname{diag}(1,0.1)$. Equilibration can remove artificial scaling, and only the condition number in the physical norm matches the error bound.
2. **$\kappa$ is a worst case over right-hand sides.** The bound (5) is a worst case over $b$: realized forward error can be orders of magnitude smaller when $b$ has weak projection onto the smallest left singular vectors (typical of a smooth initial state, atypical of random noise).
3. **$\kappa$ does not determine Krylov convergence on non-normal matrices.** For HPD solves CG convergence scales with $\sqrt{\kappa}$ (nla-05, §4), whereas for general non-normal systems (such as the class-L~ Kronecker sums of nla-01, §5) eigenvalue sensitivity and iterative behaviour depend on eigenvector geometry and pseudospectra, defined next.

### 6.1 The $\varepsilon$-pseudospectrum $\Lambda_\varepsilon(A)$

For a non-normal square matrix $A\in\mathbb C^{n\times n}$, the spectrum $\sigma(A)$ can radically understate how $A$ responds to perturbations $\Delta A$ and where $(zI-A)^{-1}$ is large. What replaces $\sigma(A)$ as a quantitative tool is the $\varepsilon$-pseudospectrum (Trefethen & Embree 2005):

> [!important] $\varepsilon$-Pseudospectrum
> For any $\varepsilon>0$, the $\varepsilon$-pseudospectrum of $A\in\mathbb C^{n\times n}$ is
> $$
> \Lambda_\varepsilon(A)
> =\Bigl\{\,z\in\mathbb C:\|(zI-A)^{-1}\|_2\ge\varepsilon^{-1}\,\Bigr\}
> =\bigcup_{\|E\|_2\le\varepsilon}\sigma(A+E),
> \tag{12}
> $$
> with the convention $\|(zI-A)^{-1}\|_2=\infty$ when $z\in\sigma(A)$.

Why the two definitions coincide is a one-line singular-value fact: $z$ is an eigenvalue of $A+E$ for some $\|E\|_2\le\varepsilon$ if and only if $zI-A$ can be made singular by a perturbation of spectral norm $\le\varepsilon$, which (§2 and nla-02) holds if and only if $\sigma_{\min}(zI-A)=1/\|(zI-A)^{-1}\|_2\le\varepsilon$.

When $A$ is normal ($A=U\Lambda U^{*}$ with $U$ unitary, which covers all Hermitian matrices in nla-04), unitary invariance (2) gives $\|(zI-A)^{-1}\|_2=\|(zI-\Lambda)^{-1}\|_2=1/\operatorname{dist}(z,\sigma(A))$, so

$$
\Lambda_\varepsilon(A)=\sigma(A)+\Delta_\varepsilon
=\Bigl\{\,z\in\mathbb C:\operatorname{dist}(z,\sigma(A))\le\varepsilon\,\Bigr\}
\qquad(A \text{ normal}).
\tag{13}
$$

For normal matrices, $\Lambda_\varepsilon(A)$ is exactly the closed $\varepsilon$-neighbourhood of the spectrum: an $\|E\|_2\le\varepsilon$ perturbation moves eigenvalues by at most $\varepsilon$ (the Hermitian case of Weyl's bound). For non-normal matrices, however, the resolvent norm can be arbitrarily larger than $1/\operatorname{dist}(z,\sigma(A))$, so $\Lambda_\varepsilon(A)$ bulges far into the complex plane and perturbations of size $\varepsilon$ produce eigenvalue shifts of size $\varepsilon^{1/m}$ or $\kappa(X)\varepsilon$.

**Computed (`checks/output/nla/03-conditioning.txt`, §9).** Probing at $z=1+0.2i$ (distance $0.2$ from eigenvalue $1$, so normal resolvent norm $1/0.2=5$) under perturbation scale $\varepsilon=10^{-4}$ (both a structured lower-left corner perturbation $E=\varepsilon e_n e_1^{\mathsf T}$ and the maximum over 20 random perturbations with $\|E\|_2=\varepsilon$):

| matrix | spectrum $\sigma(A)$ | $\lVert(zI-A)^{-1}\rVert_2$ at $1+0.2i$ | corner $\Delta\lambda$ ($\varepsilon=10^{-4}$) | max random $\Delta\lambda$ |
|---|---|---|---|---|
| normal $D_8=\operatorname{diag}(1,\dots,8)$ | $\{1,\dots,8\}$ | $5.00$ | $0.0$ | $5.60\times10^{-5}\le\varepsilon$ |
| $2\times2$ shear $B_2=\begin{bmatrix}1&10\\0&1\end{bmatrix}$ | $\{1\}$ | $250.1$ | $3.16\times10^{-2}$ | $2.86\times10^{-2}$ |
| Jordan block $J_8(1)$ | $\{1\}$ | $4.07\times10^{5}$ | $3.16\times10^{-1}$ | $2.86\times10^{-1}$ |

Although all eigenvalues of $B_2$ and $J_8(1)$ lie at $1$, an $\varepsilon=10^{-4}$ perturbation shifts $J_8(1)$'s spectrum by $\varepsilon^{1/8}=0.3162$ (more than $3000\varepsilon$) and $B_2$'s by $\sqrt{10\varepsilon}=3.16\times10^{-2}$ (more than $300\varepsilon$), while normal $D_8$ never exceeds $\varepsilon$. nla-04 connects this directly to non-Hermitian eigenvector conditioning and Bauer–Fike, and nla-05 (§8) uses (12) to bound GMRES on non-normal operators such as the class-L~ Kronecker sums of nla-01, §5.

## 7. Checks

Transcript: `checks/output/nla/03-conditioning.txt`, from

```
julia --project=checks checks/nla/03-conditioning.jl > checks/output/nla/03-conditioning.txt 2>&1
```

Julia 1.13.2, BLAS 4 threads, seed 20261029. Reproduce first:

| claim | check |
|---|---|
| $\kappa_2(H_{10})=1.60\times10^{13}$, $\kappa_2(H_{10}^{*}H_{10})=2.57\times10^{26}$ | §1 |
| shifted-operator $\kappa_2=1+\frac{\Delta\tau}{2}\Delta E$ | §1 table |
| tunable $2\times2$ $\delta=10^{-8}$: QR rel. error $1.06\times10^{-8}$ vs. normal eqs $1.50$ | §7 |
| normal equations Hilbert error $8.02$ with residual $4.2\times10^{-9}$ | §3 |
| refinement stalls at $2.80\times10^{-4}$ with residual $1.4\times10^{-16}$ | §4 |
| SPD $\kappa=10^6$ energy form returns $0.0$ where direct residual is $9.78\times10^{-4}$ | §5 |
| $N=4$ Heisenberg ($\Delta\tau=0.2$) energy form returns $0.0$ at direct residual $1.13\times10^{-9}$ | §8 |
| $J_8(1)$ resolvent norm $4.07\times10^{5}$ at $1+0.2i$, corner shift $3.16\times10^{-1}$ ($\varepsilon=10^{-4}$) | §9 |

## 8. Summary

- Induced norms $\|A\|_2$ and $\|A\|_F$ are unitarily invariant (2); $\kappa=\|A\|\|A^{-1}\|$ amplifies data errors into solution errors, and (5) is sharp.
- A backward-stable solver keeps $\eta\lesssim n\varepsilon_{\mathrm{mach}}$; the forward error is then $\lesssim\kappa\eta$ (8). Algorithm stability and problem conditioning are separate claims and must be reported separately.
- Attainable accuracy is $\kappa\varepsilon_{\mathrm{mach}}$ (9); BigFloat refinement reaches it and stops, so a machine-precision residual is compatible with an $O(10^{-4})$ error.
- Absolute `tol`, relative `rtol`, and squared-weight `cutoff` live on incommensurable scales and must be converted explicitly.
- Computing residuals or variances via the energy difference (10) hits a $\sqrt{\varepsilon_{\mathrm{mach}}}$ amplitude floor (11); always form $b-Ax$ directly before taking norms.
- For non-normal matrices, sensitivity lives in $\Lambda_\varepsilon(A)$ (12) rather than $\sigma(A)$ alone.

Next: [[docs/nla/04-hermitian.md]] (Hermitian eigenproblems, interlacing, and the non-Hermitian contrast), followed by [[docs/nla/05-krylov.md]] (the iterative methods of Track NLA). Back: [[docs/nla/01-qr-householder.md]] and [[docs/nla/02-svd.md]]. Downstream: [[docs/alg/02-dmrg-linsolve.md]] (shifted systems inside sweeps).

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §4.1: `src/linsolve/linsolve.jl:50-66`
