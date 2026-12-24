---
title: "Implicit time stepping, Padé stability, and the safe-shift window"
tags:
  - method/trapezoid
  - method/collocation
  - method/runge-kutta
  - concept/stability-function
  - concept/shift
  - track/case-a
source: "imaginary_time_evo: src/trapezoid.jl, src/heun.jl, src/spectral.jl, docs/trapezoid.md, docs/spectral.md; Hairer & Wanner 1996; Dahlquist 1963; Butcher 1964; Trefethen & Bau Lecture 37"
status: final
sr: passed
sr_basis: "6735e42@docs/A1-time-stepping.md"
series: "TNs supplement"
track: "cases"
id: "case-a-01"
aliases: ["case-a-01"]
requires: ["nla-01", "nla-03", "nla-04", "nla-05", "tn-01", "tn-02", "sym-03", "alg-01", "alg-02", "alg-03"]
---

*Case A, case-a-01 — Operator generators from imaginary-time discretisation. The trapezoid step gives an HPD operator with $[1/1]$ Padé stability; the Gauss–Legendre collocation step gives the $[p/p]$ diagonal Padé family. This chapter derives the Runge–Kutta dictionary, the stiff-mode deficiency law, and the dominance-based safe-shift window; case-a-02 analyses the non-normal stage operator itself.*

# Implicit time stepping, Padé stability, and the safe-shift window

Track NLA established conditioning and attainable accuracy (nla-03), variational projection and its non-Hermitian limits (nla-04), and Krylov approximations to $f(A)b$ (nla-05). Case A applies those tools to the linear systems generated at each step of imaginary-time evolution, $\partial_\tau|\psi\rangle = -(\hat H - s)|\psi\rangle$.

> [!note] Case A interface card (syn-01, §7)
> **Project.** `imaginary_time_evo`: implicit imaginary-time evolution of MPS on logarithmic time grids, for ground states and thermal (METTS) runs.
> **Local-problem classes** (nla-01, §5). L+: trapezoid step with $s$ inside the safe window (§2–§3). L±: the same step once an adaptive shift leaves it (§3). L~: Gauss–Legendre or Radau IIA stage system, an auxiliary-leg Kronecker sum (case-a-02). X: two-site TDVP (case-a-03). E: ground energy for the shift (alg-01).
> **Where truncation enters.** In the trapezoid right-hand side before the solve (§3.1; case-a-02, §4.2), in every sweep retraction (tn-01, §5), in stage endpoint reconstruction after the solve (case-a-02, §4.1, §4.4), and in the TDVP backward step (alg-03, §4).
> **Right-hand sides and initial guesses.** Trapezoid: $|b\rangle=[\hat I-c(\hat H-s)]|\psi\rangle$, an MPO–MPS product compressed before the solve. Stage: $\mathbf e_1\otimes|\psi\rangle$, rank 1 on the auxiliary bond. Initial guesses follow the `:auto` policy of case-a-02, §4.1.
> **Symmetry.** Abelian $U(1)$ $S^z$ with `ITensors` QN blocks (sym-03); a non-Abelian port is specified in the source project's own documents (sym-04 gives the library-agnostic theory).

## 1. What a step has to solve

**Imaginary-time evolution as a sliding low-pass filter and logarithmic panel grids.** On the shifted spectrum $\lambda = E - E_0 \in [0, \Lambda]$ ($\Lambda = E_{\max} - E_0$, $s = E_0$), expanding $|\psi_0\rangle = \sum_n \alpha_n |E_n\rangle$ yields the exact trajectory $|\psi(\tau)\rangle = \alpha_0|E_0\rangle + \sum_{n\ge 1}\alpha_n e^{-\tau\lambda_n}|E_n\rangle$. At elapsed imaginary time $\tau > 0$, the propagator $e^{-\tau\lambda}$ acts as a smooth low-pass spectral filter with instantaneous active bandwidth $\lambda_{\mathrm{act}}(\tau) \sim 1/\tau$: ultraviolet modes ($\lambda \sim \Lambda$) evolve on scales $\delta\tau \sim \Lambda^{-1}$ near $\tau = 0$ and decay below machine precision once $\tau \gg \Lambda^{-1}$, whereas infrared modes govern late-time relaxation. For a $q$-th order one-step integrator on panel $j = [\tau_{j-1}, \tau_j]$ of width $h_j = \tau_j - \tau_{j-1}$, the leading local truncation error on eigenmode $\lambda$ scales as

$$
e_{\mathrm{loc}}(\lambda;\,\tau_{j-1}, h_j) \sim h_j^{q+1}\left|\frac{\mathrm d^{q+1}}{\mathrm d\tau^{q+1}}e^{-\tau\lambda}\right|_{\tau=\tau_{j-1}} = (h_j\lambda)^{q+1} e^{-\tau_{j-1}\lambda},
$$

whose supremum over $\lambda \ge 0$ occurs at $\lambda_* = (q+1)/\tau_{j-1}$ and equals $((q+1)/e)^{q+1}(h_j/\tau_{j-1})^{q+1}$. Equalizing worst-case spectral error across panels therefore requires constant dimensionless ratio $h_j/\tau_{j-1} = \mathrm{const}$ ($h_j \asymp \tau_{j-1}$), anchored only at $\tau_0 = 0$ by an initial ultraviolet panel $[0, \tau_1]$ with $\tau_1 \lesssim O(\Lambda^{-1})$. Partitioning $[\tau_1, \beta]$ into geometric panels $\tau_j = r\,\tau_{j-1}$ ($r > 1$) spans $[0, \beta]$ in only $P = 1 + \lceil\ln(\beta/\tau_1)/\ln r\rceil = O(\log(\Lambda\beta))$ panels, while driving the late-panel spectral stiffness $z_{\max} = h_j\Lambda \asymp \beta\Lambda$ exponentially up to $10^2$–$10^5$.

**Why explicit stepping hits a hard wall.** Every explicit $s$-stage Runge–Kutta method has strictly lower-triangular $A_{\mathrm{RK}}$ ($A_{\mathrm{RK}}^s = 0$), so its scalar stability function $R(z) = 1 - z\,b^{\mathsf T}(I + zA_{\mathrm{RK}})^{-1}\mathbf 1$ is a non-constant polynomial of degree at most $s$—for an order-$s$ explicit method on linear autonomous ODEs, precisely the truncated Taylor polynomial $\sum_{m=0}^s (-z)^m/m!$ of $e^{-z}$, whose omitted $O(z^{s+1})$ remainder is the local truncation error. For instance, the explicit second-order Heun predictor–corrector evaluates $R_{\mathrm{Heun}}(z) = 1 - z + z^2/2$ (matching $e^{-z}$ through $z^2$ with local error $-\frac{1}{6}z^3 + \dots$), which exceeds $1$ for all $z = \Delta\tau(\lambda - s) > 2$. Because every non-constant polynomial diverges as $|R(z)|\to\infty$ when $z\to+\infty$ and $\Delta E = E_{\max} - E_0$ grows linearly with chain length $N$, explicit stepping is restricted to $\Delta\tau \le C_s/\Delta E = O(1/N)$ and blows up as soon as a logarithmic panel exceeds $O(\Lambda^{-1})$. To traverse logarithmic grids across long chains, the source project implements two implicit one-step discretisations over step size $h = \Delta\tau$ (written $\Delta\tau$ in trapezoid code and $h$ in collocation code).

**Trapezoid.** With $c=\Delta\tau/2$ and the shifted Hamiltonian $\hat H-s$,

$$
\underbrace{\bigl[1+c(\hat H-s)\bigr]}_{A_s}\,|\psi'\rangle
=\underbrace{\bigl[1-c(\hat H-s)\bigr]}_{B_s}\,|\psi\rangle ,
\qquad c=\frac{\Delta\tau}{2}.
\tag{1}
$$

Each step solves one Hermitian linear system with operator $A_s$, at classical order $O(\Delta\tau^2)$.

**Gauss–Legendre collocation (the "spectral" step).** To reach order $2p$ on large panels $x\in[-1,1]$, the code approximates the *state* on the panel by a degree-$(p-1)$ Legendre polynomial

$$
q(x)=\sum_{m=1}^{p}c_mP_{m-1}(x),
$$

and defines the integrated degree-$p$ collocation polynomial from the left endpoint,

$$
u(x)=|\psi\rangle-\frac h2(\hat H-s)\int_{-1}^{x}q(y)\,\mathrm dy ,
$$

so $u(-1)=|\psi\rangle$ and $\mathrm du/\mathrm dx = -\frac h2(\hat H-s)q(x)$. Enforcing the ODE $\mathrm du/\mathrm dx=-\frac h2(\hat H-s)u$ at the $p$ Gauss–Legendre nodes $x_i$ therefore imposes $q(x_i)=u(x_i)$. Defining the Vandermonde matrix $V_{im}=P_{m-1}(x_i)$ and integration matrix $S_{im}=\int_{-1}^{x_i}P_{m-1}(y)\,\mathrm dy$ yields $u(x_i)=|\psi\rangle-\frac h2(\hat H-s)\sum_mS_{im}c_m$, and collecting $q(x_i)=u(x_i)$ across all $p$ nodes gives the block linear system

$$
\Bigl[V\otimes 1+\frac h2\,S\otimes(\hat H-s)\Bigr]\,\mathbf c
=\mathbf 1\otimes|\psi\rangle ,
\tag{2}
$$

with $\mathbf c=(c_1,\dots,c_p)$ and $\mathbf 1=(1,\dots,1)^{\mathsf T}$. Because all $p$ Gauss–Legendre nodes lie strictly in the *interior* $(-1, 1)$ ($-1 < x_1 < \dots < x_p < 1$), solving (2) yields interior Legendre state coefficients rather than the right-boundary state $|\psi'\rangle = u(1)$ needed to start the next panel; reconstructing that endpoint via the integral gives $|\psi'\rangle=u(1)=|\psi\rangle-h(\hat H-s)|c_0\rangle$, where $|c_0\rangle$ is the $P_0$ component of $\mathbf c$ (`_coefficient(Ψ, t, 1)`, using $\int_{-1}^{1}P_0=2$), while directly evaluating the state polynomial at $+1$ gives the `:modal` approximation $q(+1) = \sum_{m=1}^p c_m$. Alternative reconstructions (`:hw`, `:modal`) and the stiffly accurate Radau IIA variant that pins $x_p = +1$ are analysed in case-a-02, §4.1.

Although (2) is written in Legendre-coefficient form, it is a classical implicit Runge–Kutta method. Translating it into Runge–Kutta form explains both its $2p$ order and its lack of stiff-mode damping within one framework.

### 1.1 The Gauss–Legendre Runge–Kutta family

An $s$-stage Runge–Kutta method advances $\dot y=f(y)$ over a step $h$ by evaluating $f$ at $s$ intermediate states:

$$
Y_i=y_n+h\sum_{j=1}^{s}a_{ij}f(Y_j)\quad (i=1,\dots,s),
\qquad
y_{n+1}=y_n+h\sum_{i=1}^{s}b_if(Y_i),
\tag{3}
$$

with row sums $\sum_j a_{ij}=\theta_i$ locating stage $i$ at $t_n+\theta_ih$. When $A$ is strictly lower triangular the stages are explicit; otherwise each step solves an $s$-block coupled system. For the linear imaginary-time ODE $f(y)=-(\hat H-s)y$, moving all stage terms to the left-hand side yields $\sum_{j=1}^s (\delta_{ij}\hat I + h a_{ij}(\hat H - s))Y_j = \psi_n$ ($i = 1,\dots,s$). Stacking $Y = (Y_1,\dots,Y_s)^{\mathsf T}$ turns (3) into the Kronecker-product block linear system

$$
\bigl[I+h\,A\otimes(\hat H-s)\bigr]Y=\mathbf 1\otimes\psi_n ,
\qquad
\psi_{n+1}=\psi_n-h\,(b^{\mathsf T}\otimes(\hat H-s))\,Y .
$$

Factoring $V$ out of (2) on the left versus eliminating $V$ on the right (setting $Y=(V\otimes\hat I)\mathbf c$) yields two similar stage matrices: the modal matrix $A_{\mathrm{leg}}=\frac12V^{-1}S$ and the nodal textbook matrix $A=\frac12SV^{-1}$ ($V^{-1}S=V^{-1}(SV^{-1})V$). Both share the exact same eigenvalues and stability function, while case-a-02, §1 shows why their non-normality, conditioning, and truncated-MPS Galerkin behaviour differ sharply.

**Collocation as quadrature.** Choosing a degree-$s$ polynomial $u$ on $[-1,1]$ with $u(-1)=y_n$, enforcing $\mathrm du/\mathrm dx=f(u)$ at $s$ nodes $-1<x_1<\dots<x_s\le1$, and setting $y_{n+1}=u(1)$ determines $(A,b)$ in the Lagrange basis $\ell_j$ of the nodes:

$$
a_{ij}=\int_{-1}^{x_i}\ell_j(y)\,\mathrm dy ,
\qquad
b_j=\int_{-1}^{1}\ell_j(y)\,\mathrm dy .
$$

Equation (2) performs the same integration in the Legendre basis, with $S$ integrating basis functions to the nodes and $V$ mapping Legendre coefficients to nodal values. A collocation method achieves order $d$ iff the quadrature $(b_j, x_j)$ is exact on polynomials of degree $d-1$. With $s$ nodes, $d \le 2s$, attained uniquely at the zeros of $P_s(x)$ on $[-1,1]$ (equivalently $\theta_i=(x_i+1)/2$ on $[0,1]$): the Gauss–Legendre family.

**Classical order and stability barriers.** Two theorems frame the choice of family:

- *Butcher's order barrier (Butcher 1964).* An $s$-stage Runge–Kutta method has order at most $2s$ (at most $s$ if explicit). Because Gauss–Legendre attains $2s$, raising accuracy at fixed $h$ requires adding stages, each expanding the block system (2); this trade-off motivates the source project's default $p=4$.
- *Dahlquist's second barrier (Dahlquist 1963).* No $A$-stable linear multistep method has order above $2$, whereas Gauss–Legendre one-step methods are $A$-stable at every order $2s$. Beyond order $>2$, one-step methods fit MPS workflows because they are self-starting and avoid storing and linearly combining multiple prior MPS states (each compressed sum adding SVD truncation error; tn-01, §5 and alg-02, §5).

**The trade-off with stiff damping.** On an eigenmode with $z=h(\lambda-s)$, a one-step method multiplies the mode by a rational stability function $R(z)$. Among $A$-stable rational approximations ($|R(iy)|\le 1$) with $s$ poles, the order-$2s$ Gauss–Legendre method yields the diagonal Padé approximant $R_{s,s}$, which satisfies $R_{s,s}(\infty)=(-1)^s$: infinitely stiff modes are mapped to $\pm 1$ with unit modulus. Enforcing $L$-stability ($R(\infty)=0$) reduces the maximum order with $s$ stages to $2s-1$, attained by the stiffly accurate Radau IIA family (pinning $x_s = +1$, supported as opt-in `collocation = :radau_iia` in `src/spectral.jl:135-146,181-204` and benchmarked in case-a-02, §4.1 and §4.4). Gauss–Legendre trades $L$-damping for one extra order per stage.

| $s$ | nodes $\theta_i=(x_i+1)/2$ | order | $R_s(\infty)$ |
|----:|---|---:|---:|
| 1 | $1/2$ | 2 | $-1$ |
| 2 | $1/2\mp\sqrt3/6$ | 4 | $+1$ |
| 3 | $1/2,\ 1/2\mp\sqrt{15}/10$ | 6 | $-1$ |
| 4 | $0.0694,\ 0.3300,\ 0.6700,\ 0.9306$ | 8 | $+1$ |

**Legendre-to-Runge–Kutta dictionary.** Because `src/spectral.jl` builds $V$ and $S$ directly in the Legendre basis and uses $\int_{-1}^{1}P_{m-1}=2\delta_{m,1}$, the classical tableau parameters are recovered by

$$
A=\tfrac12\,SV^{-1},\qquad
b^{\mathsf T}=e_1^{\mathsf T}V^{-1},\qquad
\theta_i=\tfrac12(x_i+1),\qquad
Q=SV^{-1}=2A .
\tag{4}
$$

The factor $\tfrac12$ maps the panel $[-1,1]$ to the step interval $[0,1]$ (matching $h/2$ in (2)), and $Q = 2A$ is the nodal stage matrix diagonalised in case-a-02, §2. Both $\sum_j b_j = 1$ and $\sum_j a_{ij} = \theta_i$ hold automatically and are verified in Section 4 (`checks/cases/case-a-implicit-ite/01-time-stepping.jl` §8): the order conditions $B(2s)$, $C(s)$, and $D(s)$ hold for $s=1,\dots,4$ to $2\times10^{-16}$; $\operatorname{eig}(Q)=2\operatorname{eig}(A)$ to $2\times10^{-15}$; and the $s=2$ tableau matches $a_{11}=a_{22}=1/4$, $a_{12}=1/4-\sqrt3/6$, $a_{21}=1/4+\sqrt3/6$, $b=(1/2,1/2)$. At $s=1$ the method reduces to the implicit midpoint rule, which coincides with the trapezoid rule (1) on linear problems. The label "spectral" in the source code refers to order $2s$ growing with $s$, distinguishing it from a Fourier or Chebyshev spatial discretisation.

### 1.2 The stability function, and why no member is L-stable

Applying (3) to the scalar test ODE $\dot\psi=-(\lambda-s)\psi$ with $z=h(\lambda-s)$ gives $(I+zA)Y=\mathbf 1\,\psi_n$ and $\psi'=\psi_n-z\,b^{\mathsf T}Y$, so one step multiplies by

$$
R_s(z)=1-z\,b^{\mathsf T}(I+zA)^{-1}\mathbf 1
=\frac{\det\bigl(I+zA-z\,\mathbf 1b^{\mathsf T}\bigr)}{\det(I+zA)} .
\tag{5}
$$

In the Legendre basis of (2) with endpoint $|\psi'\rangle=|\psi\rangle-z|c_0\rangle$, the same scalar factor evaluates as

$$
R_s(z)=1-z\,e_1^{\mathsf T}\Bigl(V+\frac z2S\Bigr)^{-1}\mathbf 1
=\frac{\det\bigl(V-\frac z2S\bigr)}{\det\bigl(V+\frac z2S\bigr)}
=\frac{P_s(-z)}{P_s(z)},
\tag{6}
$$

where the numerator and denominator are the diagonal Padé polynomials

$$
P_s(z)=\sum_{k=0}^{s}\frac{(2s-k)!\,s!}{(2s)!\,(s-k)!\,k!}\,z^k .
\tag{7}
$$

Because every coefficient of $P_s$ is positive, $P_s(-z)/P_s(z)$ reduces to $(1-z/2)/(1+z/2)$ at $s=1$ (matching the trapezoid factor $g(z)$ in Section 2). Section 4 verifies all three expressions in (6) against (7) to $3\times10^{-16}$ for $s=1,\dots,4$.

Three consequences follow directly from (6) and (7). First, $R_1(z) = (1-z/2)/(1+z/2)$, confirming that the trapezoid and $s=1$ collocation steps coincide. Second, the leading terms of $P_s(-z)$ and $P_s(z)$ give $R_s(\infty) = (-1)^s$, so no member is $L$-stable and odd-$s$ schemes flip the sign of stiff modes. Third, since $c_{s-1}/c_s = s(s+1)$, expanding (6) at large $z$ gives the stiff-mode decay deficit

$$
|R_s(z)|=1-\frac{2s(s+1)}{z}+O(z^{-2}),
\qquad z\to+\infty .
\tag{8}
$$

Stiff-mode stagnation therefore sets in around $z \approx 2s(s+1)$ ($4$, $12$, and $40$ for $s=1,2,4$). At $s=2, z=100$, the measured value $|R_2(100)|=0.8869 = 1 - 0.113$ matches the asymptotic $1 - 0.12$. Increasing $p$ pushes the failure threshold outward quadratically, keeping $p=4$ accurate while $h\Delta E \ll 40$, while leaving the $z \to \infty$ asymptote at unit modulus for every finite $p$.

| $z$ | $R_1(z)$ | $R_2(z)$ | $R_4(z)$ | $\lvert R_4\rvert^{10}$ | exact $e^{-z}$ |
|----:|--------:|--------:|--------:|------------------------:|---------------:|
| 1 | 0.3333 | 0.3684 | 0.3679 | $4.5\times10^{-5}$ | $3.7\times10^{-1}$ |
| 10 | $-0.6667$ | 0.3023 | 0.0220 | $2.7\times10^{-17}$ | $4.5\times10^{-5}$ |
| 100 | $-0.9608$ | 0.8869 | 0.6704 | $1.8\times10^{-2}$ | $3.7\times10^{-44}$ |

![Figure 1](../../figures/stability-functions.png)

*Figure 1. Per-step amplification $|R(z)|$ on the positive real axis. Gauss–Legendre factors follow $e^{-z}$ only up to $z\approx 2s(s+1)$ (Eq. (8)) and then return to modulus one. Radau IIA gives up one order to send stiff modes to zero. Explicit Heun is stable only for $z\le 2$.*

At $z=1$ the errors against $e^{-1}$ drop rapidly with order $2s$ ($3.5\times10^{-2}$, $5.4\times10^{-4}$, and $1.5\times10^{-8}$ for $s=1,2,4$). By $z=10$ the trapezoid step has already flipped sign while $s=4$ damps by $45\times$ per step against an exact damping of $2.2\times 10^4$. By $z=100$ every member sits near unit modulus, and ten $s=4$ steps still retain $1.8\%$ of a mode that should decay to $10^{-44}$.

On the imaginary axis, $|R_s(iy)|=1$ identically for every $s$ and $y$. While unit modulus on $i\mathbb R$ preserves energy in unitary real-time evolution, in imaginary-time relaxation it pairs with $R_s(\infty)=(-1)^s$ to leave high-energy modes undamped; hence $A$-stability alone does not guarantee ground-state convergence.

**Why $|R_s(\infty)|=1$ survives on logarithmic grids in exact arithmetic—and breaks under MPS truncation.** On panel $j$ ($[\tau_{j-1}, \tau_j]$ with $h_j \asymp \tau_{j-1}$), active infrared modes ($\lambda\tau_{j-1} \lesssim 1$) satisfy $z = h_j\lambda \lesssim 1$, where $R_s(z) = e^{-z} + O(z^{2s+1})$ tracks the exact exponential accurately; stiff ultraviolet modes ($\lambda\tau_{j-1} \gg 1$) already experienced $z \lesssim 1$ on *earlier* narrow panels and decayed to $e^{-\lambda\tau_{j-1}} \ll 1$ before panel $j$ began, so multiplying a $10^{-16}$ amplitude by $(-1)^s$ leaves it at $10^{-16}$. This protection relies strictly on exact eigenmode decoupling. Once Tracks TN, Sym, and Alg introduce low-rank MPS SVD truncation (tn-01–tn-02, sym-03, and alg-02), spatial truncation fails to commute with $\hat H_s$ and continuously re-injects $O(\sqrt{\texttt{cutoff}})$ perturbations into stiff ultraviolet sectors—turning $|R_s(\infty)| = 1$ from a harmless exact-arithmetic footnote into a live source of artificial ultraviolet entanglement.

Finally, the denominator of (6) is $\det M(\lambda)$ for the stage block $M(\lambda) = V + \frac{z}{2}S$ of case-a-02, Eq. (2): a near-singular stage block corresponds directly to a pole of $R_s(z)$, linking stage conditioning (case-a-02, §1) to time-stepping accuracy.

## 2. When is the trapezoid operator HPD, and how well conditioned is it?

Specialising (6) to $s=1$ gives the trapezoid amplification factor on an eigenstate with $z=\Delta\tau(\lambda-s)$:

$$
g(z)=\frac{1-z/2}{1+z/2}.
\tag{9}
$$

**HPD threshold.** $A_s$ is the shifted operator of nla-01, Eq. (33) with $c=\Delta\tau/2$, so nla-01, Eq. (35) gives positive definiteness iff

$$
s<E_0+\frac1c=E_0+\frac{2}{\Delta\tau}.
\tag{10}
$$

At $s=E_0+2/\Delta\tau$ the operator becomes singular; above it, $A_s$ is indefinite.

**Stiff-mode accuracy floor and comparison with explicit Heun.** For $z\ge 0$, $|g(z)|\le 1$, so the trapezoid step never amplifies; however, $g(z)\to -1$ as $z\to\infty$ with $|g(z)|\approx 1 - 4/z$. Reading the $R_1(z)$ column of Section 1.2 (plus $z=1000$, where $g(1000)=-0.996$ and $|g|^{10}=0.96$), a mode at $z=100$ retains amplitude $0.961$ per step ($|g|^{10}=0.67$) instead of decaying to $10^{-44}$. Because this $O(1)$ stiff-mode error belongs to the discrete propagator (9) itself, tightening the linear-solver tolerance cannot eliminate systematic error at large $\Delta\tau$.

By contrast, the explicit second-order Heun method evaluates $|\tilde\psi\rangle = [1-\Delta\tau(\hat H-s)]|\psi\rangle$ and $|\psi'\rangle = [1-\Delta\tau(\hat H-s)+\frac12\Delta\tau^2(\hat H-s)^2]|\psi\rangle$ using only MPO–MPS applications and sums, avoiding linear solves. Its stability polynomial $R_{\mathrm{Heun}}(z)=1-z+z^2/2$ satisfies $|R_{\mathrm{Heun}}(z)|\le 1$ on $z\ge 0$ only for $z\le 2$ and grows quadratically above that cutoff ($|R_{\mathrm{Heun}}(50)|=1201$), enforcing $\Delta\tau \le 2/\Delta E = O(1/N)$.

**Conditioning of $A_s$.** For safe shifts, the condition number of (1) is the ratio of extreme eigenvalues,

$$
\kappa_2(A_s)=\frac{1+c(\lambda_{\max}-s)}{1+c(\lambda_{\min}-s)}
\;\xrightarrow{s=E_0}\;
1+\frac{\Delta\tau}{2}\,\Delta E ,
\tag{11}
$$

with $\Delta E=E_{\max}-E_0$. Because $\Delta E$ is extensive for a local Hamiltonian ($\Delta E/N\to\ln 2$ on this Heisenberg chain regardless of whether the system is gapped), $\kappa_2(A_{E_0})\approx 1+0.347\,N\Delta\tau$. nla-03, §1.2 tabulates the exact values for $N=4$–$8$: $\kappa$ grows from $2.18$ to $3.56$ at $\Delta\tau=1$ and from $12.8$ to $26.6$ at $\Delta\tau=10$.

At these condition numbers CG is the natural Krylov solver (nla-05, §4). The source code nevertheless runs unrestarted GMRES (`src/trapezoid.jl:257-269` passes `updater_kwargs=(; krylovdim, maxiter, tol)` without `isposdef = true`) to share one generic wrapper with the non-normal stage solver. At $\kappa\approx 27$ the overhead is a small constant factor; at large $N\Delta\tau$ ($\kappa\sim 350$ for $N=100, \Delta\tau=10$), GMRES pays $O(k^2)$ orthogonalisation per step and can stall when `krylovdim = 10` falls below $O(\sqrt{\kappa})$, whereas CG stays short-recurrence (benchmarked in alg-02, §6.2 and case-a-03, §6).

## 3. Which shifts are safe, and when does the Rayleigh quotient leave the window?

The source project supports updating the shift after each step to the Rayleigh quotient of the current state (`docs/trapezoid.md:384,459`):

$$
s\leftarrow E[\psi]=\frac{\langle\psi|\hat H|\psi\rangle}{\langle\psi|\psi\rangle}.
\tag{12}
$$

Because $|g(z)|$ drops to $0$ at $z=2$ and climbs back towards $1$ for $z>2$, ground-state convergence requires mode dominance rather than non-amplification:

$$
|g(z_{E_0})|\;\ge\;|g(z_\lambda)|\quad\text{for every }\lambda\ne E_0,
\qquad z_\lambda=h(\lambda-s).
$$

Tracing $g(z)$ from (9) across $z>0$ (decreasing from $1$ to $0$ at $z=2$, then rising in magnitude back towards $1$) and $z<0$ (diverging as $z\to -2^+$) separates four shift regimes:

- **$s<E_0$:** Every $z_\lambda > 0$. From (9), $|g(z_{E_0})| \ge |g(z_{\max})|$ holds iff $z_{E_0} z_{\max} \le 4$, i.e. $h^2(E_0-s)(\lambda_{\max}-s) \le 4$. Once this product exceeds $4$, the stiffest modes decay more slowly than the ground state and the trajectory drifts toward the top of the spectrum. Measured at $s=E_0-0.5$ ($N=4, \Delta E=2.366$): at $\Delta\tau=10$ ($z_{E_0}z_{\max}=143.3 > 4$), the ground mode factor $0.4286$ loses to the stiffest mode $0.8695$ by $2.03\times$; at $\Delta\tau=1$ ($z_{E_0}z_{\max}=1.43 < 4$), the same shift still preserves dominance ($0.60$ vs. $0.18$).
- **$s=E_0$:** $z_{E_0}=0$, $g(0)=1$, and every excited mode has $z_\lambda>0$ with $|g(z_\lambda)|<1$. The ground state is preserved at unit norm while all excited components decay, which is why the Heisenberg benchmark evolves with the MPO pre-shifted by $E_0$, equivalent to $s=E_0$.
- **$E_0<s<E_0+2/\Delta\tau$:** $z_{E_0}\in(-2,0)$, so $|g(z_{E_0})|>1$ while no mode reaches the pole at $z=-2$. Dominance holds and $A_s$ remains HPD; step normalisation removes the scalar growth factor $|g(z_{E_0})|$.
- **$s\ge E_0+2/\Delta\tau$:** The pole enters the physical spectrum, so modes in $(s-2/\Delta\tau, s)$ exceed $|g(z_{E_0})|$ and diverge at $z=-2$. Measured at $s=E_0+1, \Delta\tau=10$: a degenerate triplet amplifies by $3.84$ against $1.50$ for the ground state, and $A_s$ is singular at $s=E_0+2/\Delta\tau$.

> [!important] Guaranteed safe-shift window
> Safety holds unconditionally for every spectrum and every step $h=\Delta\tau$ iff
>
> $$
> E_0\;\le\;s\;<\;E_0+\frac{2}{\Delta\tau}.
> \tag{13}
> $$
>
> Inside (13), $A_s$ is HPD by (10), ground-state dominance holds, and no mode meets the pole. Below (13), dominance holds only while $h^2(E_0-s)(\lambda_{\max}-s)\le 4$ and fails silently once that threshold is crossed, with a well-posed linear solve converging into excited states. Above (13), $A_s$ turns indefinite or singular immediately.

**Where the Rayleigh quotient lands.** By the variational principle (nla-04, §2), $E[\psi]\ge E_0$, so update (12) never drops below (13). It exits the top of the window whenever the residual excitation energy satisfies $E[\psi]-E_0\ge 2/\Delta\tau$. Measured on 4- and 6-site chains from a random initial state:

| $N$ | $\Delta\tau$ | $E[\psi]-E_0$ | $2/\Delta\tau$ | inside (13)? | HPD? |
|----:|-------------:|--------------:|---------------:|:------------:|:----:|
| 4 | 1 | 1.657 | 2 | yes | yes |
| 4 | 10 | 1.657 | 0.2 | no | no |
| 6 | 1 | 2.483 | 2 | no | no |
| 6 | 10 | 2.483 | 0.2 | no | no |

Realistic product initial states also approach the upper edge early in evolution: the Néel state has $E=-(N-1)/4$, giving $E-E_0=1.244$ at $N=6$ and $1.625$ at $N=8$. Against a window $2/\Delta\tau=1.250$ at $\Delta\tau=1.6$, $N=6$ sits inside by a $0.5\%$ margin while $N=8$ already breaches (13).

Update (12) is therefore safe once $E[\psi]$ approaches $E_0$ or $\Delta\tau$ is small, and unsafe during early large-step relaxation. Furthermore, crossing (13) leaves no warning in the linear-solver residual: an indefinite operator can be solved to tight `tol` while driving the trajectory away from the ground state. Treating (13) as a hard correctness requirement is therefore necessary because no linear solver can compensate for a discretisation-level shift violation.

### 3.1 Why does an unshifted MPO break the trapezoid right-hand side?

Even when $s = E_0$ sits safely inside (13), supplying $s$ as an external scalar to an unshifted Hamiltonian $\hat H$ forces the trapezoid right-hand side $((1 + c E_0)\hat I - c\hat H)|\psi\rangle$ to subtract two $O(c|E_0|)$ vectors on large chains ($E_0 \propto -L$), which both cancels leading digits and inflates QN `densitymatrix` addition traces as $\operatorname{Tr}(\rho) \approx 1 + 2(c|E_0|)^2$. As derived below, that trace inflation discards a fraction $\sim 2\epsilon_{\mathrm{disc}} E_0^2/\sigma_H^2(\tau)$ of cooling directions per substep, accumulating linearly in step count $n$ and reversing convergence order (`n=16 > n=8 > n=4`). Pre-shifting the Hamiltonian MPO directly by absorbing $-E_0/L$ into each single-site identity term, $\hat H_s = \hat H - \sum_{n=1}^L \frac{E_0}{L}\hat I_n$, leaves the MPO bond dimension $D_H$ unchanged (tn-02, §5) while eliminating $O(c|E_0|)$ bulk cancellation everywhere.

The mechanism is the generic cancellation of compressed MPS sums (sym-03, §5.2, Eq. (4)) applied to the trapezoid right-hand side.

Because opposing link arrows force QN `trapezoid_rhs` onto `+(ψscaled, (-c) * Hψ; alg = "densitymatrix")` (sym-03, §2), `ITensorMPS` builds the bond reduced density matrix as an incoherent sum without cross-term interference (for normalised $|\psi\rangle$, $\|\psi\|_2 = 1$):

$$
\rho_n = \operatorname{Tr}_L(\rho_1) + \operatorname{Tr}_L(\rho_2),
\qquad
\operatorname{Tr}(\rho_n) = \|(1 + cE_0)\psi\|^2 + \|c\hat H\psi\|^2 = 1 + 2cE_0 + 2(cE_0)^2 + c^2\sigma_H^2(\tau) + c^2\bigl(\langle\hat H\rangle^2 - E_0^2\bigr),
\tag{14}
$$
where $\langle\hat H\rangle^2 - E_0^2 = 2E_0(\langle\hat H\rangle - E_0) + (\langle\hat H\rangle - E_0)^2$; this simplifies to $\operatorname{Tr}(\rho_n) \approx 1 + 2(c|E_0|)^2 + c^2\sigma_H^2(\tau)$ in the late-time ($\langle\hat H\rangle \approx E_0$), large-$c|E_0| \gg 1$ regime (the dropped $2cE_0$ term is a $14\%$ correction at $c = 0.125, E_0 = -55.142$).

When evolving an unshifted Hamiltonian $\hat H$ with large extensive ground-state energy $|E_0| \propto L$ and external scalar shift $s = E_0$, the two cancelling $O(c|E_0|)$ summands inflate $\operatorname{Tr}(\rho_n) \approx 2 c^2 E_0^2$ while the true cooling direction $\hat H_s|\psi\rangle$ carries squared weight $c^2\sigma_H^2(\tau)$. Because both scale as $c^2$, the step size $c$ cancels out identically (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §3.2 Trap 5): at discarded-weight threshold $\epsilon_{\mathrm{disc}} = \texttt{cutoff}$, each substep projects out a fraction

$$
\frac{\epsilon_{\mathrm{disc}}\,\operatorname{Tr}(\rho_n)}{c^2\sigma_H^2(\tau)} \;\approx\; \frac{2\,\epsilon_{\mathrm{disc}}\,E_0^2}{\sigma_H^2(\tau)}
\tag{15}
$$

of the cooling signal independent of $c$, accumulating proportionally to the substep count $n$ and producing the counterintuitive `n=16 > n=8 > n=4` error inversion observed on $L = 100$.

Measured on an $N = 12$ QN Heisenberg chain shifted by an extensive offset $-50.0$ ($E_0 = -55.142$, matching an $L \approx 125$ chain) from a smooth late-$\tau$ state ($\sigma_H^2 = 1.721\times 10^{-4}$, giving $2\epsilon_{\mathrm{disc}}E_0^2/\sigma_H^2 = 0.353$ per substep at `cutoff = 1e-8`, `checks/output/sym/03-abelian-block-sparse.txt`, §5):

| substeps $n$ ($\tau_{\mathrm{tot}} = 4.0$) | $c = \Delta\tau/2$ | estimate $1 + 2(c\lvert E_0\rvert)^2$ | unshifted MPO error | distributed shifted MPO error | ratio |
|---:|---:|---:|---:|---:|---:|
| 2 | 1.000 | 6082.3 | `1.058e-2` | `5.679e-4` | **18.6×** |
| 4 | 0.500 | 1521.3 | `9.838e-3` | **`2.166e-4`** | **45.4×** |
| 8 | 0.250 | 381.1 | `9.225e-3` | `2.301e-4` | **40.1×** |
| 16 | 0.125 | 96.0 | `8.483e-3` | `4.898e-4` | **17.3×** |

Cutting $c$ by $8\times$ shrinks the trace estimate $1 + 2(c|E_0|)^2$ by $63\times$ (`6082 -> 96`), yet the unshifted error stalls near $10^{-2}$ (`1.058e-2 -> 8.483e-3`, refusing $O(n^{-2})$ convergence even though this small-$N$ run does not itself invert upward with $n$, while the distributed shifted run beats it by up to $45.4\times$ before finite-cutoff accumulation lifts its $n = 16$ row slightly from `2.166e-4` to `4.898e-4`). Pre-distributing $-E_0/L$ into the MPO removes the trace inflation at zero MPO bond-dimension cost (tn-02 §5). Full $n$-inversion (`n=16 > n=8 > n=4`) appears on hardware-matched $L = 100$ cluster benchmarks (`../imaginary_time_evo/ref/mps_solvers_and_stiffness.md`, §3.2), which also confirm that tightening `add_cutoff` by $\operatorname{Tr}(\rho)$ on an unshifted MPO is insufficient: it still exposes `apply(H, ψ)` dynamic-range noise ($\|H\psi\| \approx 44.13$) inside $|b\rangle$, locking $\chi = 200$ from $\tau = 512$, slowing runtime `2.16×` (`3510.87 s` vs. `1621.71 s`), and degrading error `9×` (`9.38e-4` vs. `1.04e-4`), whereas distributed MPO shifting cuts error `78–79×` at $\tau = 64, 128$ and restores monotonic $O(n^{-2})$ convergence.

## 4. Checks

```
julia --project=checks checks/cases/case-a-implicit-ite/01-time-stepping.jl > checks/output/cases/case-a-implicit-ite/01-time-stepping.txt 2>&1
```

The script rebuilds the Gauss–Legendre rule of `src/spectral.jl:113-204`, tabulates the shift conditions and the stability function, and evaluates the Rayleigh-quotient shift on random states. Section 8 of the script verifies the Runge–Kutta dictionary: the order conditions $B(2s)$, $C(s)$, $D(s)$ for $s=1,\dots,4$, the identity $\operatorname{eig}(Q)=2\operatorname{eig}(A)$, the three forms of (6) against the Padé formula (7), $R_s(\infty)=(-1)^s$, and the table values of Section 1.2. Section 9 verifies the sign in (6) against $g$ of (9), the deficiency law (8), and the dominance ordering of Section 3 (four shifts, ground mode against the largest excited mode). Transcript: `checks/output/cases/case-a-implicit-ite/01-time-stepping.txt`; seed 20261029; Julia 1.13.2.

## 5. Summary

- The "spectral" step is the $s$-stage Gauss–Legendre Runge–Kutta method in Legendre coordinates: $A=\frac12SV^{-1}$, $b^{\mathsf T}=e_1^{\mathsf T}V^{-1}$, $\theta_i=(x_i+1)/2$, and the source's $Q=SV^{-1}$ is $2A$. The code collocates a degree-$(p-1)$ Legendre state polynomial $q(x)$ against the integrated degree-$p$ state polynomial $u(x)$ at the $p$ interior Gauss nodes.
- That family is order-optimal (order $2s$, the Butcher bound) and $A$-stable at every order, in contrast to the explicit second-order Heun method ($R_{\mathrm{Heun}}(z)=1-z+z^2/2$, stable only for $z\le 2$). The Dahlquist bound forbids order $>2$ from an $A$-stable multistep formula; the practical reason for a one-step method here is that it is self-starting and keeps no history of MPS states.
- Its stability function is the diagonal Padé approximant, $R_s(z)=P_s(-z)/P_s(z)$, with $R_s(\infty)=(-1)^s$; no member is $L$-stable, and $|R_s(z)|\approx1-2s(s+1)/z$, so raising $p$ moves the stiff-mode failure out quadratically but does not remove it.
- The trapezoid operator is HPD iff $s<E_0+2/\Delta\tau$; its condition number is $1+\frac{\Delta\tau}{2}\Delta E$, i.e. $O(N\Delta\tau)$.
- The guaranteed-safe window is $E_0\le s<E_0+2/\Delta\tau$, governed by ground-state dominance ($|g(z_{E_0})|\ge|g(z_\lambda)|$) rather than non-amplification. Below the window, dominance holds only while $h^2(E_0-s)(\lambda_{\max}-s)\le 4$ and fails silently beyond it; above it, $A_s$ turns indefinite and then singular. The Rayleigh-quotient shift stays at or above $E_0$ and exits only at the top when $E[\psi]-E_0\ge 2/\Delta\tau$.

The next chapter ([[docs/cases/case-a-implicit-ite/02-stage-systems.md]]) dissects the non-normal stage operator generated by (2), its preconditioning and reconstruction conditioning, and its divergence from the HPD trapezoid operator (synthesised in case-a-03, §1) before Track TN enters MPS/MPO representation.

## Source anchors

Library and source locations cited in the sections above, moved out of the running text:

- §1: `src/heun.jl:1-35, 58-121`
- §1: `src/trapezoid.jl`, `docs/trapezoid.md`
- §1: `src/spectral.jl:113-204`
- §1: `collocation = :radau_iia`, `src/spectral.jl:135-146,181-204`
- §2: `src/heun.jl:1-35, 58-121`
- §3: `scripts/compare_heisenberg.jl`
- §3.1: `abstractmps.jl:1424-1449`

---

**Links:** [[docs/nla/05-krylov.md]] · [[docs/nla/03-conditioning.md]] ·
[[docs/nla/04-hermitian.md]] · [[docs/cases/case-a-implicit-ite/02-stage-systems.md]] · [[docs/tn/01-mps-geometry.md]]
