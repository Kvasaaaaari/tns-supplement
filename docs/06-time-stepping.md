---
title: "Implicit time stepping, Padé stability, and the safe-shift window"
tags:
  - method/trapezoid
  - method/collocation
  - method/runge-kutta
  - concept/stability-function
  - concept/shift
  - review/part-ii
source: "imaginary_time_evo: src/trapezoid.jl, src/heun.jl, src/spectral.jl, docs/trapezoid.md, docs/spectral.md; Hairer & Wanner 1996; Dahlquist 1963; Butcher 1964; Trefethen & Bau Lecture 37"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "II"
chapters: "6"
---

*Part II, Chapter 6 — Operator generators from imaginary-time discretisation. The trapezoid step gives an HPD operator with $[1/1]$ Padé stability; the Gauss–Legendre collocation step gives the $[p/p]$ diagonal Padé family. This chapter derives the Runge–Kutta dictionary, the stiff-mode deficiency law, and the dominance-based safe-shift window; Chapter 7 analyses the non-normal stage operator itself.*

# 6. Implicit time stepping, Padé stability, and the safe-shift window

Part I built the vocabulary: conditioning and attainable accuracy (Chapter 3), the variational principle and its non-Hermitian limits (Chapter 4), and Krylov methods as approximations to $f(A)b$ (Chapter 5). This chapter applies all of it to the two linear systems that the source project solves once per time step.

The second of those systems is written in the source code in a form that does not look like a Runge–Kutta method: it solves for Legendre coefficients of a collocation polynomial. The two views are the same method, and the translation matters, because the classical theory of Runge–Kutta methods explains both properties the source relies on — the order $2p$ and the absence of stiff damping — as properties of one family. Sections 1.1 and 1.2 give that background; the rest of the chapter uses it.

## 1. What a step has to solve

The source project propagates a state $|\psi\rangle$ in imaginary time with $\partial_\tau|\psi\rangle=-(\hat H-s)|\psi\rangle$ for a shift $s$. Two discretisations are implemented. Both advance the state over one step $h=\Delta\tau$; the trapezoid writes the step as $\Delta\tau$ and the collocation step as $h$, and they are the same number.

**Trapezoid (Chapter 6 of the source's own notes).** With $c=\Delta\tau/2$ and the shifted Hamiltonian $\hat H-s$,

$$
\underbrace{\bigl[1+c(\hat H-s)\bigr]}_{A_s}\,|\psi'\rangle
=\underbrace{\bigl[1-c(\hat H-s)\bigr]}_{B_s}\,|\psi\rangle ,
\qquad c=\frac{\Delta\tau}{2}.
\tag{1}
$$

This is one linear system per step with a Hermitian operator $A_s$.

**Gauss–Legendre collocation (the "spectral" step).** The method works on the panel $x\in[-1,1]$ and integrates a polynomial approximation of the *derivative*. Take

$$
q(x)=\sum_{m=1}^{p}c_mP_{m-1}(x),
$$

a polynomial of degree $p-1$ in the Legendre basis, and define the state polynomial by integrating it from the left end,

$$
u(x)=|\psi\rangle-\frac h2(\hat H-s)\int_{-1}^{x}q(y)\,\mathrm dy ,
$$

so that $u$ has degree $p$ and $u(-1)=|\psi\rangle$. Collocation requires the ODE $\mathrm du/\mathrm dx=-\frac h2(\hat H-s)u$ to hold at the $p$ Gauss–Legendre nodes $x_i$, which reads $q(x_i)=-\frac h2(\hat H-s)u(x_i)$; note that $q$ and the state are *different* polynomials, of degree $p-1$ and $p$.

With $V_{im}=P_{m-1}(x_i)$ — the node values of the basis — and $S_{im}=\int_{-1}^{x_i}P_{m-1}(y)\,\mathrm dy$, the value at node $i$ is $u(x_i)=|\psi\rangle-\frac h2(\hat H-s)\sum_mS_{im}c_m$. Writing the collocation condition at every node gives the block system

$$
\Bigl[V\otimes 1+\frac h2\,S\otimes(\hat H-s)\Bigr]\,\mathbf c
=\mathbf 1\otimes|\psi\rangle ,
\tag{2}
$$

with $\mathbf c=(c_1,\dots,c_p)$ and $\mathbf 1=(1,\dots,1)^{\mathsf T}$. The matrices $V$ and $S$ are built in `src/spectral.jl:104-158`, $P_{m-1}$ is the Legendre polynomial of degree $m-1$, and $\mathbf r=\mathbf 1\otimes|\psi\rangle$ is the "stage right-hand side" of the code. This is one *block* system per step, of dimension $p\times$ (bond dimension). The endpoint is the state polynomial at the right end, $|\psi'\rangle=u(1)=|\psi\rangle-h(\hat H-s)|c_0\rangle$, where $|c_0\rangle$ is the $P_0$ component of $\mathbf c$ (the code's `_coefficient(Ψ, t, 1)`, using $\int_{-1}^{1}P_0=2$); the same $c_0$ reappears in the diagonalised reconstruction (18).

Everything in this chapter is about the spectrum of the operator in (1) or (2), because the solvers of Chapter 5 are chosen by the structure of that spectrum. Section 1.1 identifies (2) as one member of a classical family and Section 1.2 works out the object that governs both its accuracy and its stiff-mode behaviour.

### 1.1 The Gauss–Legendre Runge–Kutta family

An $s$-stage Runge–Kutta method advances $\dot y=f(y)$ over a step $h$ by evaluating $f$ at $s$ intermediate states and combining the evaluations:

$$
Y_i=y_n+h\sum_{j=1}^{s}a_{ij}f(Y_j)\quad (i=1,\dots,s),
\qquad
y_{n+1}=y_n+h\sum_{i=1}^{s}b_if(Y_i).
\tag{3}
$$

The $s^2+s$ numbers $(A,b)$ are the method; the row-sum condition $\sum_j a_{ij}=\theta_i$ says that stage $i$ sits at time $t_n+\theta_ih$. If $A$ is strictly lower triangular the stages are explicit; otherwise every step solves an $s\times s$ system, which for a state in a tensor network is an $s\times$ (bond dimension) system — precisely (2).

For the imaginary-time ODE, $f(y)=-(\hat H-s)y$, and (3) is linear:

$$
\bigl[I+h\,A\otimes(\hat H-s)\bigr]Y=\mathbf 1\otimes\psi_n ,
\qquad
\psi_{n+1}=\psi_n-h\,(b^{\mathsf T}\otimes(\hat H-s))\,Y .
$$

So an implicit Runge–Kutta method applied to this problem *is* a block linear system, and the whole apparatus of Chapter 5 applies to $I+hA\otimes(\hat H-s)$ rather than to a scalar multiple of the identity.

Equation (2) is the same system in different clothes. Factoring $V$ out of it leaves $I+\frac h2V^{-1}S\otimes(\hat H-s)$, which is (3) with $A=\frac12V^{-1}S$; the dictionary below instead writes $A=\frac12SV^{-1}$, which is similar to it ($V^{-1}S=V^{-1}(SV^{-1})V$) and therefore has the same spectrum; the stability function is unchanged as well, because it is a ratio of determinants (Section 1.2) and the two forms differ by a similarity. The reason to prefer $SV^{-1}$ is that it is the form in which the textbook tableaux are quoted, so the $s=2$ entries can be compared directly.

**Where the tableau comes from.** Instead of postulating $(A,b)$, choose a polynomial $u$ of degree $s$ on the panel with $u(-1)=y_n$, require $\mathrm du/\mathrm dx=f(u)$ at $s$ nodes $-1<x_1<\dots<x_s\le1$ (panel coordinates throughout this paragraph), and set $y_{n+1}=u(1)$. Expanding $u$ in the Lagrange basis $\ell_j$ of the nodes gives

$$
a_{ij}=\int_{-1}^{x_i}\ell_j(y)\,\mathrm dy ,
\qquad
b_j=\int_{-1}^{1}\ell_j(y)\,\mathrm dy ,
$$

so the tableau is a quadrature rule in disguise: $A$ integrates to each node and $b$ integrates to the end of the panel. This is exactly the construction behind (2): $S$ is the integral of the *Legendre* basis rather than the Lagrange basis, and $V$ converts coefficients to node values.

**The order is a quadrature order.** A collocation method has order $d$ exactly when the underlying quadrature integrates every polynomial of degree $d-1$ exactly. With $s$ nodes, $d$ cannot exceed $2s$, and the bound is attained precisely when the nodes are the zeros of $P_s(x)$ on $[-1,1]$ (equivalently $P_s(2\theta-1)$ in the step coordinate $\theta=(x+1)/2\in[0,1]$) — the Gauss–Legendre choice. Two orders per stage is the most that any $s$-stage method can achieve.

**What the two classical barriers do and do not forbid.** Both results are usually invoked here, and it matters which one bears on this project.

*The order barrier (Butcher 1964).* An $s$-stage Runge–Kutta method has order at most $2s$; if the method is explicit, at most $s$. The Gauss–Legendre family attains $2s$ for every $s$, so at fixed $s$ no choice of nodes or weights can beat the Gauss choice, and the only way to raise the order is to add stages — each of which multiplies the size of (2) by one, which is why the source project's default is $p=4$ and not $p=10$.

*The stability barrier (Dahlquist 1963).* An $A$-stable linear multistep method has order at most $2$, independently of the number of steps. There is no such bound for one-step methods, and the Gauss family is $A$-stable at every order. It is tempting to conclude that this is why the source uses a one-step method, but that would overstate the case: the Hamiltonian is Hermitian, the relevant spectrum is real, and on the negative real axis the low-order backward-difference formulas are stable. The decisive practical reasons are simpler — a one-step method is self-starting, and a multistep method would have to keep several MPS states, each costing a sum and a truncation per step, which is precisely the operation that limits accuracy here (Section 7). What the barrier does forbid is order $>2$ from *any* $A$-stable multistep formula, so the order $2s$ of the Gauss family is not available in that class at all.

**The price: Padé, and no stiff damping.** For a one-step method the step acts on an eigenmode as multiplication by a rational function $R$, $\psi'\mapsto R(z)\psi$ with $z=h(\lambda-s)$; Section 1.2 derives $R$ for this family. An $A$-stable method satisfies $|R(iy)|\le1$ on the imaginary axis, and among $A$-stable rational approximations with $s$ poles the diagonal Padé approximant $R_{s,s}$ is the most accurate. The $s$-stage Gauss method of order $2s$ has exactly that $R$, and diagonal Padé has $R_{s,s}(\infty)=(-1)^s$: the infinitely stiff mode is *not* damped, it is mapped to $\pm1$. If one insists on $R(\infty)=0$ — $L$-stability — the best attainable order with $s$ stages drops to $2s-1$, the Radau IIA family. The source project chose two orders per stage over the damping. Section 1.2 measures what that costs, and the measurement is the reason the accuracy discussion of Section 2 is about the discretisation and not about the linear solve.

| $s$ | nodes $\theta_i=(x_i+1)/2$ | order | $R_s(\infty)$ |
|----:|---|---:|---:|
| 1 | $1/2$ | 2 | $-1$ |
| 2 | $1/2\mp\sqrt3/6$ | 4 | $+1$ |
| 3 | $1/2,\ 1/2\mp\sqrt{15}/10$ | 6 | $-1$ |
| 4 | $0.0694,\ 0.3300,\ 0.6700,\ 0.9306$ | 8 | $+1$ |

**The dictionary.** The source code never forms $(A,b)$; it forms $V$ and $S$ and solves (2). The two descriptions are related by three lines of linear algebra, because the code's basis is the Legendre basis rather than the Lagrange basis. Node values are $V\mathbf c$; integrating to a node is $S$ in the same basis; and the quadrature weights follow from $\int_{-1}^{1}P_{m-1}=2\delta_{m,1}$. Hence

$$
A=\tfrac12\,SV^{-1},\qquad
b^{\mathsf T}=e_1^{\mathsf T}V^{-1},\qquad
\theta_i=\tfrac12(x_i+1),\qquad
Q=SV^{-1}=2A .
\tag{4}
$$

The factor $\tfrac12$ in $A$ is the change of variable from the panel $x\in[-1,1]$ to the step coordinate; the same factor is why (2) carries $h/2$. With these definitions (2) *is* (3) applied to the imaginary-time problem, and $Q$ — the matrix that Section 5 diagonalises — is twice the Runge–Kutta matrix. Thus $b$ as defined here sums to one, $\sum_jb_j=1$, and the row sums of $A$ are $\theta_i$; both are verified in the checks of Section 8.

Three checks confirm the dictionary (Section 8, `checks/06-time-step.jl` §8): the order conditions $B(2s)$, $C(s)$ and $D(s)$ hold for $s=1,\dots,4$ to $2\times10^{-16}$; $\operatorname{eig}(Q)=2\operatorname{eig}(A)$ to $2\times10^{-15}$; and the $s=2$ tableau agrees with the textbook entries $a_{11}=a_{22}=1/4$, $a_{12}=1/4-\sqrt3/6$, $a_{21}=1/4+\sqrt3/6$, $b=(1/2,1/2)$. At $s=1$ the method is the implicit midpoint rule, which for a linear problem is the trapezoid rule (1); that is the sense in which the two discretisations of this chapter meet at the bottom of the family.

The name "spectral" in the source refers to the order growing as $2s$ with the number of stages — exponential convergence of the *order*, not a Fourier or Chebyshev discretisation.

### 1.2 The stability function, and why no member is L-stable

Apply the method to the scalar test problem $\dot\psi=-(\lambda-s)\psi$, and set $z=h(\lambda-s)$. The stages solve $(I+zA)Y=\mathbf 1\,\psi_n$ and the endpoint is $\psi'=\psi_n-z\,b^{\mathsf T}Y$, so the step is multiplication by

$$
R_s(z)=1-z\,b^{\mathsf T}(I+zA)^{-1}\mathbf 1
=\frac{\det\bigl(I+zA-z\,\mathbf 1b^{\mathsf T}\bigr)}{\det(I+zA)} .
\tag{5}
$$

The second form is the determinant lemma and is the classical formula for the stability function of a collocation method. For the imaginary-time problem the sign is the one that makes $R_1$ agree with (9).

**In the source's basis.** Because the code solves (2) and reconstructs the endpoint as $|\psi'\rangle=|\psi\rangle-z|c_0\rangle$, the same function is obtained from the $p\times p$ block of (2) for one eigenmode:

$$
R_s(z)=1-z\,e_1^{\mathsf T}\Bigl(V+\frac z2S\Bigr)^{-1}\mathbf 1
=\frac{\det\bigl(V-\frac z2S\bigr)}{\det\bigl(V+\frac z2S\bigr)}
=\frac{P_s(-z)}{P_s(z)},
\tag{6}
$$

where the last expression is the diagonal Padé approximant with

$$
P_s(z)=\sum_{k=0}^{s}\frac{(2s-k)!\,s!}{(2s)!\,(s-k)!\,k!}\,z^k .
\tag{7}
$$

Every coefficient of $P_s$ is positive, so the signs in (6) are fixed by that fact alone: $P_s(-z)/P_s(z)$ reduces to $(1-z/2)/(1+z/2)$ at $s=1$, which is the trapezoid's $g$ of (9), whereas the reciprocal would be its inverse. The three forms in (6) are the same number: the first is what the code computes when it solves (2) for a single mode, the determinant is its closed evaluation, and the ratio of the polynomials is the Padé statement. Section 8 verifies all three against each other and against (7) to $3\times10^{-16}$ for $s=1,\dots,4$.

Two facts follow immediately from (6) and (7). First, $R_1$ is the trapezoid's $g$ of Section 2, which is why the two discretisations agree at $s=1$. Second, $R_s(\infty)=(-1)^s$, because the leading coefficients of $P_s(-z)$ and $P_s(z)$ differ by exactly that sign. No member of the family is $L$-stable, and the odd members do not even preserve the sign of a very stiff mode.

A third fact says how fast the failure moves with $s$. Since the ratio of the two leading coefficients is $c_{s-1}/c_s=s(s+1)$, expanding (6) at large $z$ gives

$$
|R_s(z)|=1-\frac{2s(s+1)}{z}+O(z^{-2}),
\qquad z\to+\infty .
\tag{8}
$$

The stiff-mode onset therefore sits at $z\approx2s(s+1)$: $4$, $12$ and $40$ for $s=1,2,4$. The measured value at $s=2$, $z=100$, is $|R_2|=0.8869$, i.e. $1-0.113$ against the predicted $1-0.12$. Raising $p$ pushes the failure outward *quadratically in the number of stages*, which is why $p=4$ is enough for moderate $h\Delta E$ and why no finite $p$ removes the failure.

| $z$ | $R_1(z)$ | $R_2(z)$ | $R_4(z)$ | $\lvert R_4\rvert^{10}$ | exact $e^{-z}$ |
|----:|--------:|--------:|--------:|------------------------:|---------------:|
| 1 | 0.3333 | 0.3684 | 0.3679 | $4.5\times10^{-5}$ | $3.7\times10^{-1}$ |
| 10 | $-0.6667$ | 0.3023 | 0.0220 | $2.7\times10^{-17}$ | $4.5\times10^{-5}$ |
| 100 | $-0.9608$ | 0.8869 | 0.6704 | $1.8\times10^{-2}$ | $3.7\times10^{-44}$ |

The reading is the same one Section 2 gives for the trapezoid, but now with the family in view. At $z=1$ the errors against $e^{-1}$ are $3.5\times10^{-2}$ for $s=1$, $5.4\times10^{-4}$ for $s=2$ and $1.5\times10^{-8}$ for $s=4$ — the order $2s$ showing up as the powers $z^3$, $z^5$ and $z^9$. At $z=10$ the trapezoid has already flipped sign while $s=4$ is still damping by a factor $45$ per step — but the exact solution damps by $10^{4}$. At $z=100$ every member is of order one, and ten steps of the $s=4$ method leave $1.8\%$ of a mode that should be annihilated to $10^{-44}$. Raising $s$ moves the failure point out; it does not remove the failure, because $R_s(\infty)$ is a sign and not a zero. That is what $L$-stability would have bought, and Section 1.1 explains what it would have cost.

**The imaginary axis.** For the Gauss family $|R_s(iy)|=1$ exactly, for every $s$ and every $y$: the method is on the boundary of the stability region and dissipates nothing on oscillatory modes. For a real-time wave equation that is the ideal property — the discrete solution neither grows nor decays where the continuous one does neither. For imaginary-time relaxation it is a defect: the modes that *should* die fastest, the high-energy ones, are the ones the method keeps at unit modulus. The same mathematical property is a virtue in one application and a defect in the other, which is why "$A$-stable" alone does not describe whether a method is appropriate for this problem. The protocol that follows from it is Section 3's: what matters is which mode the step leaves largest, and that is a property of the sign of $z$, not of $|R|\le1$.

**Pointers into the rest of the chapter and beyond.** With $s=1$, (6) becomes the function $g$ of (9), and (7) becomes the Padé form of the trapezoid. The denominator of (6) is $\det M(\lambda)$ with $M$ from (15): a stage block that is nearly singular is a propagator close to a pole, which is the quantitative sense in which the conditioning of Chapter 7, §1 and the accuracy of Section 2 are the same question. The coefficient $c_0$ that appears in the reconstruction of Chapter 7, §2 is the $e_1^{\mathsf T}\mathbf c$ of (6), so the reconstruction's amplification is the same object as the Padé denominator.

## 2. The trapezoid operator: Hermitian positive definite, and the shift that keeps it so

For an eigenstate of $\hat H$ with eigenvalue $\lambda$, (1) becomes the scalar recursion $\psi'=g(\Delta\tau(\lambda-s))\,\psi$, where $g$ is the $s=1$ member of (7):

$$
g(z)=\frac{1-z/2}{1+z/2}.
\tag{9}
$$

Two consequences follow immediately.

*The operator is HPD exactly when the shift is low enough.* The eigenvalues of $A_s$ are $1+c(\lambda-s)$; they are all positive iff

$$
s<E_0+\frac1c=E_0+\frac{2}{\Delta\tau}.
\tag{10}
$$

At $s=E_0+2/\Delta\tau$ the operator is singular; above it, indefinite.

*The step is $A$-stable but not $L$-stable.* For $z\ge0$ we have $|g(z)|\le1$: the step cannot amplify. But $g(z)\to-1$ as $z\to\infty$, so the stiffest modes are *not* damped — they alternate sign, and their amplitude approaches one, with $|g(z)|\approx1-4/z$ per step. Measured:

| $z=\Delta\tau(\lambda-s)$ | $g(z)$ | $\|g\|^{10}$ | exact $e^{-z}$ |
|--------------------------:|-------:|-------------:|---------------:|
| 1 | 0.333 | 1.7e-5 | 3.7e-1 |
| 10 | −0.667 | 1.7e-2 | 4.5e-5 |
| 100 | −0.961 | 6.7e-1 | 3.7e-44 |
| 1000 | −0.996 | 9.6e-1 | 0 |

A mode with $z=100$ should be annihilated by a factor $10^{-44}$ in one step and instead survives with amplitude $0.96$ per step. In imaginary time this is not a stability failure (the amplitude never grows), but it is an *accuracy* failure that no amount of linear-solver work can repair: the truncation error of the propagator itself is $O(1)$ for stiff modes. This is the structural reason the source project's systematic error at large $\Delta\tau$ cannot be attributed to the solver. Section 1.2 shows that the same sentence holds for every member of the family, with the onset moving out as $2s(s+1)$.

*Contrast with an explicit second-order step (Heun).* The source project also implements the explicit second-order predictor–corrector **Heun method** (`src/heun.jl:1-35`, `heun_step` at `58-121`), which replaces the unknown endpoint in the trapezoid average with a forward-Euler prediction: $|\tilde\psi\rangle = [1-\Delta\tau(\hat H-s)]|\psi\rangle$, $|\psi'\rangle = [1-\Delta\tau(\hat H-s)+\frac12\Delta\tau^2(\hat H-s)^2]|\psi\rangle$. Heun requires only MPO–MPS applications and compressed MPS sums — no linear solve — so its per-step cost is lower than (1). The price is conditional stability: its stability polynomial $R_{\mathrm{Heun}}(z)=1-z+z^2/2$ satisfies $|R_{\mathrm{Heun}}(z)|\le 1$ on $z\ge 0$ only for $z\le 2$, and explodes quadratically beyond that threshold (at $z=50$, $|R_{\mathrm{Heun}}(50)|=1201$). Since $z_{\max}=\Delta\tau\,\Delta E$ grows extensively with $N$, explicit stepping forces $\Delta\tau\le 2/\Delta E=O(1/N)$ and cannot traverse the large logarithmic steps of the source project; implicit stepping is required precisely to replace that $O(1/N)$ stability wall with unconditional $A$-stability.

There is a second, sharper consequence of the shape of $g$, and it is the subject of Section 3: because $|g|$ falls to zero at $z=2$ and then climbs back towards one, the mode that decays *least* is not always the ground state. Whether the step keeps the right state depends on the ordering of $|g(z_\lambda)|$, not on whether any $|g|$ exceeds one.

The conditioning of (1) is the ratio of extreme eigenvalues,

$$
\kappa_2(A_s)=\frac{1+c(\lambda_{\max}-s)}{1+c(\lambda_{\min}-s)}
\;\xrightarrow{s=E_0}\;
1+\frac{\Delta\tau}{2}\,\Delta E ,
\tag{11}
$$

with $\Delta E=E_{\max}-E_0$. Since $\Delta E$ grows linearly in $N$ for a local Hamiltonian (for this chain $\Delta E/N\to\ln2$ in this normalisation, and the linear growth does not require a gap), $\kappa\approx1+0.347\,N\Delta\tau$ — the number already tabulated in Chapter 3, §1 and repeated here for convenience:

| $N$ | $E_0$ | $\Delta E$ | $\kappa$ at $\Delta\tau=1$ | $\kappa$ at $\Delta\tau=10$ |
|----:|------:|-----------:|---------------------------:|----------------------------:|
| 4 | −1.616 | 2.366 | 2.18 | 12.8 |
| 5 | −1.928 | 2.928 | 2.46 | 15.6 |
| 6 | −2.494 | 3.744 | 2.87 | 19.7 |
| 7 | −2.836 | 4.336 | 3.17 | 22.7 |
| 8 | −3.375 | 5.125 | 3.56 | 26.6 |

These are benign condition numbers, and CG would be the natural solver (Chapter 5, §4). The source project nevertheless uses GMRES for this system (`src/trapezoid.jl:181-200` passes `updater_kwargs=(; krylovdim, maxiter, tol)` with no `isposdef`), because the same generic path serves both operator classes. That is a missed opportunity, not an error: at $\kappa=27$ the difference between CG and GMRES is a constant factor, not an order of magnitude. It becomes more than that at large $N\Delta\tau$, where $\kappa\sim350$ for $N=100$, $\Delta\tau=10$ — still modest.

## 3. The shift: the safe window, and where the Rayleigh quotient leaves it

The source project updates the shift after each step by the Rayleigh quotient of the current state (`docs/trapezoid.md:384,459`):

$$
s\leftarrow E[\psi]=\frac{\langle\psi|\hat H|\psi\rangle}{\langle\psi|\psi\rangle}.
\tag{12}
$$

This is the METTS (minimally entangled typical thermal states) choice, also used as the Anderson shift update. Whether it is safe is a question about which mode the step leaves largest, and that question has a different answer from the question "does the step amplify anything".

**The criterion is dominance, not amplification.** In imaginary time the state must keep its ground-state component and lose the rest, so a step is adequate iff, mode by mode,

$$
|g(z_{E_0})|\;\ge\;|g(z_\lambda)|\quad\text{for every }\lambda\ne E_0,
\qquad z_\lambda=h(\lambda-s).
$$

Amplification — some $|g|>1$ — is neither necessary nor sufficient for this. The shape of $g$ from (9) settles the matter. On $z>0$ it decreases from $g(0)=1$ to $g(2)=0$, then turns negative while $|g|$ climbs back towards one; on $z<0$ it grows without bound as $z\to-2^{+}$ and passes through the pole. Four regimes follow:

- $s<E_0$: every $z>0$. The ground mode sits at the *smallest* $z$, where $|g|$ is close to one only while $h(E_0-s)$ is small; modes that have passed $z=2$ turn back towards $|g|=1$. Once $h(\lambda_{\max}-s)$ exceeds about two, the stiff modes decay less than the ground state and the run drifts towards the top of the spectrum. Measured at $s=E_0-0.5$: at $\Delta\tau=10$ ($h\Delta E\approx23.7$) the ground mode has $0.4286$ against $0.8695$ for the stiffest, a factor $2.03$ the wrong way; at $\Delta\tau=1$ ($h\Delta E\approx2.4$) the same shift still dominates, $0.60$ against $0.18$. The failure is therefore located in $h\Delta E$, not in the sign of $s-E_0$.
- $s=E_0$: $z_{E_0}=0$, $g=1$; every other mode has $z>0$ and $|g|<1$. The ground state is preserved exactly and everything else decays. This is the fixed choice of the source's Heisenberg benchmark (`test/fig/compare_heisenberg.jl:73,91,116`).
- $E_0<s<E_0+2/\Delta\tau$: $z_{E_0}\in(-2,0)$, so $|g(z_{E_0})|>1$ — the ground state is amplified relative to everything else, and no mode has reached the pole. Dominance holds and the operator is HPD; the norm grows by $|g(z_{E_0})|$ per step, which the source's normalisation removes.
- $s\ge E_0+2/\Delta\tau$: the pole is at or above $E_0$, so some physical mode lies in $(s-2/\Delta\tau,\,s)$; its $|g|$ exceeds the ground state's and diverges at the pole. Measured at $s=E_0+1$, $\Delta\tau=10$: a degenerate triplet at $3.84$ against the ground state's $1.50$; at $s=E_0+2/\Delta\tau$ the block is singular.

> [!important] Guaranteed safe-shift window
> The interval in which safety is *guaranteed*, for every spectrum and every $h=\Delta\tau$, is
>
> $$
> E_0\;\le\;s\;<\;E_0+\frac{2}{\Delta\tau}.
> \tag{13}
> $$
>
> Inside (13) all three conditions hold at once: $A_s$ is HPD by (10), ground-state dominance holds by the ordering above, and no mode sits at the pole. Below the window there is no
guarantee — dominance may still hold while $h\Delta E$ is small, as the measurement just quoted shows, and fails silently once it is not, the linear system being well posed and solved perfectly into the wrong state. Above the window the failure is immediate: indefinite, then singular.

**Where the Rayleigh quotient sits.** By the variational principle (Chapter 4, §2), $E[\psi]\ge E_0$ with equality iff $\psi$ is a ground-state vector. So (12) never lands below the window; it can only leave it at the top, and it does so exactly when $E[\psi]-E_0\ge2/\Delta\tau$ — when the state still carries excitation energy comparable to the step. Measured on 4- and 6-site chains with a random state in each (so $E[\psi]$ is that state's Rayleigh quotient, not the ground energy):

| $N$ | $\Delta\tau$ | $E[\psi]-E_0$ | $2/\Delta\tau$ | inside (13)? | HPD? |
|----:|-------------:|--------------:|---------------:|:------------:|:----:|
| 4 | 1 | 1.657 | 2 | yes | yes |
| 4 | 10 | 1.657 | 0.2 | no | no |
| 6 | 1 | 2.483 | 2 | no | no |
| 6 | 10 | 2.483 | 0.2 | no | no |

A random state is the worst case, and a realistic initial state is not much better while the run is far from convergence: the Néel state has $E=\sum_{\text{bonds}}(-1/4)=-(N-1)/4$, so $E-E_0=1.244$ at $N=6$ and $1.625$ at $N=8$, against a window of $2/\Delta\tau=1.25$ at $\Delta\tau=1.6$ — inside by a hair at $N=6$, outside at $N=8$.

So the update (12) is safe exactly in the late stage of a converged run, where $E[\psi]\to E_0$ from above and $\Delta\tau$ is small, and unsafe early, where the state still contains the high-energy components whose decay the step is supposed to produce. The source's benchmark sidesteps the issue by fixing $s=E_0$, the lower endpoint of (13) and the only point at which the ground state is preserved without amplification.

Two practical notes follow. First, the failure is invisible in the residual of the linear solve: an indefinite stage operator can be solved perfectly while the propagator drives the state away from the ground state. Second, the sign of $g$ at large $z$ means an over-large shift does not merely slow the run; it converges to a different state. That is why this review treats the safe-shift condition as a correctness requirement rather than a performance knob, and why (10) and (13) are properties of the discretisation that no solver can repair.

## 4. Checks

```
julia --project=checks checks/06-time-stepping.jl > checks/output/06-time-stepping.txt 2>&1
```

The script rebuilds the Gauss–Legendre rule of `src/spectral.jl:104-158`, tabulates the shift conditions and the stability function, and evaluates the Rayleigh-quotient shift on random states. Section 8 of the script verifies the Runge–Kutta dictionary: the order conditions $B(2s)$, $C(s)$, $D(s)$ for $s=1,\dots,4$, the identity $\operatorname{eig}(Q)=2\operatorname{eig}(A)$, the three forms of (6) against the Padé formula (7), $R_s(\infty)=(-1)^s$, and the table values of Section 1.2. Section 9 verifies the sign in (6) against $g$ of (9), the deficiency law (8), and the dominance ordering of Section 3 (four shifts, ground mode against the largest excited mode). Transcript: `checks/output/06-time-stepping.txt`; seed 20261029; Julia 1.13.2.

## 5. Summary

- The "spectral" step is the $s$-stage Gauss–Legendre Runge–Kutta method in Legendre coordinates: $A=\frac12SV^{-1}$, $b^{\mathsf T}=e_1^{\mathsf T}V^{-1}$, $\theta_i=(x_i+1)/2$, and the source's $Q=SV^{-1}$ is $2A$. The code integrates a degree-$(p-1)$ polynomial for the derivative, so the state polynomial has degree $p$.
- That family is order-optimal (order $2s$, the Butcher bound) and $A$-stable at every order, in contrast to the explicit second-order Heun method ($R_{\mathrm{Heun}}(z)=1-z+z^2/2$, stable only for $z\le 2$). The Dahlquist bound forbids order $>2$ from an $A$-stable multistep formula; the practical reason for a one-step method here is that it is self-starting and keeps no history of MPS states.
- Its stability function is the diagonal Padé approximant, $R_s(z)=P_s(-z)/P_s(z)$, with $R_s(\infty)=(-1)^s$; no member is $L$-stable, and $|R_s(z)|\approx1-2s(s+1)/z$, so raising $p$ moves the stiff-mode failure out quadratically but does not remove it.
- The trapezoid operator is HPD iff $s<E_0+2/\Delta\tau$; its condition number is $1+\frac{\Delta\tau}{2}\Delta E$, i.e. $O(N\Delta\tau)$.
- The guaranteed-safe window is $E_0\le s<E_0+2/\Delta\tau$, and the criterion is dominance, not amplification: the ground mode must be the one that decays least. Below the window nothing is guaranteed — once $h\Delta E\gtrsim2$ the stiff modes decay less than the ground state and the run drifts to the top of the spectrum; above it the operator turns indefinite and then singular. The Rayleigh-quotient shift never lands below the window and leaves it only at the top, when $E[\psi]-E_0\ge2/\Delta\tau$.

The next chapter ([[docs/07-stage-systems.md]]) dissects the non-normal stage operator generated by (2), its preconditioning and reconstruction conditioning, and the two-operator Table 2.4 contract before Part III enters the MPS/MPO representation.

---

**Links:** [[docs/05-krylov.md]] · [[docs/03-conditioning.md]] ·
[[docs/04-hermitian.md]] · [[docs/07-stage-systems.md]] · [[docs/08-mps-geometry.md]]
