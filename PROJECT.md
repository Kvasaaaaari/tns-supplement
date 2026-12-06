# PROJECT.md — Numerical Linear Algebra Review: Linear Solvers in the Imaginary-Time Evolution Stack

> **Role of this file.** This is the operating plan for the review. It states what the review is for, how it is organised, what each chapter must contain, and which source-code claims must be checked. Every writing session starts here and updates the status and current-state blocks.
>
> **Status:** active · **Revision 2:** 2026-10-29 · **Started:** 2026-10-29 · **Source workspace:** `/Users/kvasaari/Documents/code_projects/imaginary_time_evo`
>
> **Companion documents:** [[README.md]] (entry point), [[000_Index_MOC.md]] (map of contents).
>
> **Revision note.** Revision 2 responds to the two archived planning reviews, `Eva1` and `Eva2` (disposition recorded in §12.1). The substantive changes are: the spine is split by *operator class* (Hermitian positive definite trapezoid systems versus non-normal Gauss–Legendre stage systems); Krylov theory is derived once, in Part I, and only reused in Part II; the safe-shift condition, the residual-measurement rule, and the tolerance/cutoff scale mismatch become first-class requirements. The reasons for each accepted, modified, and rejected point are recorded in §12.

---

## 1. Purpose

### 1.1 The question

The source project advances a matrix-product state (MPS) in imaginary time. Each implicit step requires the solution of a linear system

$$
(a_0\hat I+a_1\hat H)|x\rangle=|b\rangle ,
\tag{1}
$$

where $\hat H$ is an MPO, $|b\rangle$ is an MPS, and the matrix in (1) is never formed. The production code delegates the solve to `ITensorMPS.linsolve`, a two-site DMRG-style sweep whose local problems are solved by KrylovKit GMRES and whose local updates are split by an SVD with truncation. The same stack also uses eigensolvers (DMRG through Lanczos), Krylov exponentiation (`applyexp`), and one-site TDVP.

Two facts organise the whole review:

1. **The production path generates two matrices of different character.** The trapezoid step gives a Hermitian positive definite (HPD) operator whose spectrum sits in $[1,1+c\,\Delta E]$; the Gauss–Legendre stage step gives a non-normal operator with complex spectrum, even though $\hat H=\hat H^*$. The numerical guarantees, the applicable Krylov method, and the failure modes differ completely between the two. Part II (Chapters 6–7) makes the distinction and every chapter in Part III inherits it.
2. **Every method in the stack is a Krylov method for a matrix function,** $x_k=V_kf(H_k)V_k^*b$ with $f=1/x$ (GMRES, CG), $f=e^{z}$ (exponentiation, TDVP), or a Ritz extraction (Lanczos, DMRG). Deriving that once, in Chapter 5, removes the three separate derivations of Lanczos that a chapter-by-chapter treatment produces.

The review asks two questions:

1. **What are the numerical-linear-algebra objects and guarantees behind these algorithms?** QR and Householder reflectors, the SVD and its perturbation theory, norms/conditioning/pseudospectra, Hermitian eigenproblems and the Rayleigh–Ritz framework, and Krylov subspaces as a single approximation principle.
2. **How does the actual code realise them, and where can it fail?** Every algorithmic claim in Parts II–III is tied to a code path, a parameter, and a numerical experiment on a small system.

The review is not a summary of the source project. It is a self-contained numerical-linear-algebra text whose running example is the source project's solver stack.

### 1.2 The deliverable

A set of Obsidian notes in this vault, organised into three parts with a strictly forward dependency graph:

- **Part I — Matrix Foundations (Chapters 1–5).** QR and Householder, the SVD and Rényi truncation bounds, norms/conditioning/attainable accuracy/pseudospectra, Hermitian eigenproblems and variational projection, and Krylov subspaces as approximation of $f(A)b$. The goal is a self-contained working vocabulary on fixed $\mathbb C^n$: what a factorization guarantees, what it costs, and what error it makes.
- **Part II — Operator Generators: Time-Stepping & Stage Systems (Chapters 6–7).** Implicit trapezoid and Gauss–Legendre collocation time stepping, Padé stability and safe shifts (Chapter 6), followed by the non-normal stage operator, Legendre mode-basis preconditioning, normal equations, and reconstruction conditioning (Chapter 7).
- **Part III — Tensor-Network Solvers in Production (Chapters 8–12).** MPS/MPO manifold geometry, entanglement scaling, and projected problems (Chapter 8), two-site DMRG `linsolve` (Chapter 9), eigensolvers (Chapter 10), Krylov exponentiation and TDVP (Chapter 11), and synthesis with decision protocols (Chapter 12). The goal is a traceable account of what the code does and why.

Each chapter is a formula-level note with at least one worked matrix example, an algorithm, a cost statement, a stability/error discussion, and a bridge to the source code. The review is finished when every planned chapter exists, the MOC is complete, all links resolve, the `checks/` outputs are current, and the gate conditions in §8 are met.

### 1.3 Non-goals

- Reimplementing the solvers. The review may call the library and may write small dense prototypes for demonstrations, but it does not add a production solver to the source project.
- A full treatment of non-Hermitian eigenvalue algorithms, sparse direct factorization, multigrid, or randomized linear algebra. These appear only where they clarify a choice made in the source project.
- Reproducing the source project's physics results. The review uses small systems to illustrate numerical behaviour: dense checks at $N\le12$, plus a single second tier at $N=16, 20$ in the $S^z=0$ sector with a matrix-free sparse Lanczos reference (Chapter 10; $N=24$ offline/matrix-free only).
- Copying the source project's method notes. Those notes remain the canonical project-specific references; this vault links to them instead of duplicating them.
- Clearing rights. Figures reproduced from Trefethen–Bau are for private notes; if the vault is shared, the figures must be redrawn or permission obtained (§5.3).

---

## 2. The system under review

### 2.1 Implicit trapezoid step

With $\Delta\tau$ the imaginary-time step, $c=\Delta\tau/2$, and a spectral shift $s$ (normally $s=E_0$), the trapezoid rule applied to $\partial_\tau|\psi\rangle=-(\hat H-s\hat I)|\psi\rangle$ gives

$$
\bigl[\hat I+c(\hat H-s\hat I)\bigr]|\psi^k\rangle
=
\bigl[\hat I-c(\hat H-s\hat I)\bigr]|\psi^{k-1}\rangle .
\tag{2}
$$

In the form (1),

$$
A=a_0\hat I+a_1\hat H,\qquad
a_0=1-cs,\qquad a_1=c,
\tag{3}
$$

$$
|b\rangle=(1+cs)|\psi^{k-1}\rangle-c\hat H|\psi^{k-1}\rangle .
\tag{4}
$$

The right-hand side is formed by an MPO–MPS product, a sum with the scaled state, and a truncation. The time-step operator is analysed in Chapter 6 and the MPS solve is the subject of Chapters 8–9.

The step is the $[1/1]$ Padé approximant of $e^{-z}$: with $z=c\lambda_s=c(\lambda-s)$ the amplification factor is

$$
g(z)=\frac{1-z}{1+z},
\qquad
\lambda(A)=1+z .
\tag{5}
$$

$g$ is A-stable ($|g(z)|\le1$ for $\operatorname{Re}z\ge0$) but **not L-stable**: $g(z)\to-1$ as $z\to\infty$. High-energy components are therefore sign-flipped, not damped, and their per-step truncation error accumulates instead of decaying. This is the stability reason to prefer the higher-order stage scheme, and it belongs in Chapter 6 rather than in a footnote.

### 2.2 Shifted spectrum, safe shift, and extensive scaling

For Hermitian $\hat H$ with eigenvalues $\lambda_i$ and $s\le E_0$,

$$
\lambda_i(A)=1+c(\lambda_i-s)\in[1,\,1+c\,\Delta E],
\qquad
\Delta E=\lambda_{\max}-E_0 ,
\tag{6}
$$

so $A$ is Hermitian positive definite and

$$
\kappa_2(A)
=
\frac{1+c(\lambda_{\max}-E_0)}{1+c(\lambda_{\min}-E_0)}
\le 1+c\,\Delta E .
\tag{7}
$$

**The shift does not make the system nonsingular for every $\Delta\tau$; it does so only under a condition.** Two thresholds are different:

$$
A\ \text{is HPD}\iff s<E_0+\frac1c,
\qquad
|g(\lambda)|\le1\ \text{for all}\ \lambda\ge E_0\iff s\le E_0 .
\tag{8}
$$

For $s>E_0$ the ground state is amplified by $\bigl(1+c(s-E_0)\bigr)/\bigl(1-c(s-E_0)\bigr)>1$, and at $c(s-E_0)=1$ the matrix is singular. A Rayleigh quotient is an *upper* bound, $E[\psi]=\langle\psi|\hat H|\psi\rangle\ge E_0$, so the shift update used for the thermal (METTS) protocol,

$$
|\psi\rangle\leftarrow\frac{|\psi\rangle}{\||\psi\rangle\|},
\qquad
s\leftarrow E[\psi]=\frac{\langle\psi|\hat H|\psi\rangle}{\langle\psi|\psi\rangle},
\tag{9}
$$

violates $s\le E_0$ by construction away from convergence. Early in a run, with a high-energy initial state and a large $\Delta\tau$, it can cross $E_0+1/c$ and make the matrix indefinite. Chapter 6 states the condition, the margin, and the diagnostic; the benchmarks that fix $s=E_0$ are the safe case, not the generic one.

**The condition number grows extensively.** For the open antiferromagnetic Heisenberg chain the ferromagnetic state saturates the bond-energy bound, so $\lambda_{\max}=(N-1)/4$ exactly, while $E_0\approx-0.443N$; hence $\Delta E\approx0.693N$ and $\kappa_2(A)=1+c\,\Delta E=O(N\Delta\tau)$. Measured on dense chains (verified in this session):

| $N$ | $E_0$ | $\lambda_{\max}$ | $\Delta E$ | $\Delta E/N$ | $\kappa_2$ at $\Delta\tau=1$ | $\kappa_2$ at $\Delta\tau=10$ |
|---|---|---|---|---|---|---|
| 4 | −1.616025 | 0.750 | 2.366 | 0.592 | 2.183 | 12.83 |
| 6 | −2.493577 | 1.250 | 3.744 | 0.624 | 2.872 | 19.72 |
| 8 | −3.374933 | 1.750 | 5.125 | 0.641 | 3.562 | 26.63 |
| 10 | −4.258035 | 2.250 | 6.508 | 0.651 | 4.254 | 33.54 |
| 12 | −5.142091 | 2.750 | 7.892 | 0.658 | 4.946 | 40.46 |

The $N\le12$ tier therefore explores $\kappa\lesssim5$ at $\Delta\tau=1$. A review that claims anything about preconditioning, restart depth, or the cost of large-$N$ imaginary-time evolution needs the second tier ($N=16,20$, Chapter 10) and the large-$c\Delta E$ regime.

### 2.3 Gauss–Legendre stage system

The spectral step uses $p$-stage Gauss–Legendre collocation on a panel $[a,a+h]$. With stage matrices $V,S\in\mathbb R^{p\times p}$, stage index $t=1,\dots,p$, and the shift $s$,

$$
\left[(V-\tfrac h2 sS)\otimes \hat I+\tfrac h2 S\otimes \hat H\right]\mathbf c
=
\mathbf 1\otimes|\psi_a\rangle ,
\tag{10}
$$

and the endpoint is reconstructed from the first stage coefficient $|c_0\rangle$:

$$
|\psi_b\rangle=|\psi_a\rangle+h s|c_0\rangle-h\hat H|c_0\rangle .
\tag{11}
$$

The stage index is an extra MPS site of dimension $p$ (and in current `src/spectral.jl:465-496`, Eq. (10) is left-preconditioned by $V^{-1}\otimes I$ with $\tilde S=V^{-1}S$ and $e_1\otimes|\psi_a\rangle$, supporting both dense and zero-charge `QN()` stage indices as well as modal endpoint evaluation). The system is a *global* linear system with a star-like coupling: the stage site couples to every physical site through $\hat H$. Chapter 6 treats the collocation Padé propagator; Chapter 7 treats the non-normal stage operator (10) and its preconditioning/reconstruction; Chapter 8 treats the local projected geometry and stage-space entanglement; Chapter 9 treats the DMRG solve itself.

**The operator is non-normal, not merely "larger".** Because $\hat H$ is Hermitian, (10) block-diagonalises in the eigenbasis of $\hat H$ into $p\times p$ blocks

$$
M(\lambda)=V+\tfrac h2(\lambda-s)S ,
\qquad
\sigma\!\left(A_{\mathrm{stage}}\right)=\bigcup_{\lambda\in\sigma(\hat H)}\sigma\!\left(M(\lambda)\right).
\tag{12}
$$

The blocks are real but non-symmetric and non-normal; their eigenvalues are **complex** for every tested order (at $p=2$, $\lambda=0$, $h=5$: the pair $0.79\pm0.14i$; at $p=4$, $\lambda=4$: real parts $-4.02$ to $1.64$ with non-zero imaginary parts). Consequently $A_{\mathrm{stage}}$ is non-normal with an indefinite symmetric part in the unweighted basis, and the HPD theory of §2.2 does not apply. This is the correct reason for the HPD/non-Hermitian split — not the Hermiticity of $\hat H$, and not merely the size of the system.

Two further numbers are needed in Chapter 7 and are already verified:

- $V$ and $S$ are non-normal: $\|VV^{\mathsf T}-V^{\mathsf T}V\|$ grows from $1.33$ ($p=2$) to $8.41$ ($p=8$); $\kappa(V)$ stays modest ($1.73$ to $5.28$) while $\kappa(SV^{-1})$ grows from $4.79$ to $117$ for $p=2,\dots,10$.
- The source note's own table for the decoupled variant (its §4) is reproduced exactly: $\kappa(U)=3.73,\ 45.6,\ 603,\ 8.14\times10^3,\ 1.11\times10^5$ and $\max|U^{-1}\mathbf 1|=2,\ 21.2,\ 249,\ 3.04\times10^3,\ 3.8\times10^4$ for $p=2,4,6,8,10$. The decoupling $Q=SV^{-1}=U\Lambda U^{-1}$ is therefore a conditioning experiment, not a candidate implementation, and the review cites the source note rather than re-deriving its table.

The reconstruction (11) has its own conditioning problem: for stiff modes the two terms nearly cancel, and an error $\delta c_0$ reaches $\psi_b$ amplified by up to $h\Delta E$. The conditioning of the *reconstruction map* (and the `endpoint = :modal` / `:auto` bypass) belongs in Chapter 7, not only the conditioning of the solve.

### 2.4 The two operator classes

| Property | Trapezoid system (3)–(4) | Gauss–Legendre stage system (10) |
|---|---|---|
| Operator | $a_0\hat I+a_1\hat H$, $a_1>0$ | $(V-\tfrac h2sS)\otimes\hat I+\tfrac h2S\otimes\hat H$ (or $V^{-1}$-preconditioned $\tilde S=V^{-1}S$ in `src/spectral.jl:465`) |
| Spectrum | real, in $[1,1+c\Delta E]$ (if $s\le E_0$) | complex; $\bigcup_\lambda\sigma(M(\lambda))$ |
| Definiteness | HPD (iff $s<E_0+1/c$) | indefinite symmetric part in coefficient basis; coercive under $B^{1/2}$ node scaling |
| Normality | normal (Hermitian) | non-normal; $\|VV^{\mathsf T}-V^{\mathsf T}V\|$ large |
| Conditioning | $\kappa\le1+c\Delta E$ | $\kappa$ of the coefficient system; $\kappa(U)$ for the decoupled form |
| Krylov method | CG (MINRES unavailable in KrylovKit 0.10.4) | GMRES only |
| Local solve defaults | `krylovdim=10`, `nsweeps=1`, `gmres_tol=1e-12` (keyword, `src/trapezoid.jl:192-196`) | snapshot `krylovdim=30, nsweeps=10, tol=1e-12`; current `src/spectral.jl:505-513`: `krylovdim=20, nsweeps=4, gmres_tol=1e-12` |
| Variational structure | exact local solves minimise the $A$-norm error | none |

Table 2.4 is the reference for every later chapter. A statement about "the linear solve" that does not say which row it belongs to is a defect.

---

## 3. Structure

| Part | Chapter | File | Question |
|---|---|---|---|
| I | 1. QR and Householder | `docs/01-qr-householder.md` | How does a matrix become an orthonormal basis times a triangular matrix, and how is that computed stably? |
| I | 2. Singular value decomposition | `docs/02-svd.md` | What are the invariant directions and gains, how is a matrix truncated optimally, and what controls its rank? |
| I | 3. Conditioning, stability, and attainable accuracy | `docs/03-conditioning.md` | When is a solve accurate, what do norms and $\varepsilon$-pseudospectra measure, and how small a residual can be measured? |
| I | 4. Hermitian eigenproblems and variational projection | `docs/04-hermitian.md` | What does the variational principle guarantee, and how does an isometric projection preserve $\kappa$? |
| I | 5. Krylov subspaces and $f(A)b$ | `docs/05-krylov.md` | What is the single Krylov approximation principle behind GMRES, CG, Lanczos, and exponential integrators? |
| II | 6. Implicit time stepping, Padé stability, and safe shifts | `docs/06-time-stepping.md` | What discrete propagators do trapezoid and Gauss–Legendre collocation generate, and where is the safe-shift window? |
| II | 7. Non-normal stage systems, preconditioning, and reconstruction | `docs/07-stage-systems.md` | Why is the stage operator non-normal, how do $\tilde S=V^{-1}S$ and `:modal` endpoints control amplification, and why do normal equations and `:schur` fail? |
| III | 8. MPS/MPO geometry: gauge, subspaces, and entanglement | `docs/08-mps-geometry.md` | Why is there no global matrix, how do tangent vs. two-site subspaces and $c=1$/stage entanglement govern cost, and what is the local problem? |
| III | 9. Two-site DMRG `linsolve` | `docs/09-dmrg-linsolve.md` | How do sweeps, local Krylov solves, SVD retraction, and step-truncation coupling behave on both operator classes? |
| III | 10. Eigensolvers | `docs/10-eigensolvers.md` | How do Lanczos and DMRG find ground states, and how do they compare against sparse $S^z=0$ references? |
| III | 11. Krylov exponentiation and TDVP | `docs/11-krylov-exponentiation.md` | How is $e^{-\tau\hat H}|\psi\rangle$ approximated without a matrix, and how do 1-site vs. 2-site TDVP and the reverse step behave? |
| III | 12. Synthesis | `docs/12-synthesis.md` | Which solver should be used when, with what cost model, error budget, convergence protocol, and failure modes? |

### 3.1 Placement decisions

These are decisions, not open questions:

- **Three-part strictly forward DAG (no backward Part I dependencies).** Part I (Chapters 1–5) covers matrix and subspace theory on fixed $\mathbb C^n$: conditioning, norms, and formal $\varepsilon$-pseudospectra move ahead of Hermitian eigenproblems (Chapter 3 before Chapter 4) so Chapter 4 proves isometric $\kappa$-preservation without forward references; Chapter 2 keeps only pure-matrix SVD, Rényi bounds, and mathematical `cutoff` conversion, moving ITensorMPS truncation code audits (`replacebond!`, `trapezoid_rhs`) to Chapter 8. Part I chapters open with matrix theory and place source-stack pointers in an isolated bridge/outlook subsection.
- **The Part II spine splits time-stepping generators from non-normal stage analysis.** Chapter 6 derives both time-stepping discretisations, their Padé stability functions, Heun contrast, and the dominance-based safe-shift window; Chapter 7 analyses the non-normal stage operator (10), Legendre mode-basis preconditioning $\tilde S=V^{-1}S$, stage `GMRES(A)` vs. `GMRES(A^*A)` normal equations, Real Schur vs. coupled vs. Option 2, and `:quadrature` vs. `:modal` endpoint conditioning. Part III (Chapters 8–12) inherits both operator classes from Table 2.4; any numerical claim in Parts II–III that omits its row of Table 2.4 is a defect.
- **Chapter 8 is the shared MPS/MPO geometric hub for Chapters 9–11.** It separates three distinct geometric objects once: (i) the fixed-rank manifold $\mathcal M_\chi$, (ii) the exact 1-site tangent space $T_{|\psi\rangle} \mathcal M_\chi$ (used by 1-site TDVP in Chapter 11), and (iii) the two-site enriched subspace $V_{i,i+1}$ followed by SVD retraction back onto $\mathcal M_\chi$ (used by DMRG `linsolve` in Chapter 9, `dmrg` in Chapter 10, and 2-site TDVP in Chapter 11). Physical $c=1$ entanglement scaling and stage-space $r_{\mathrm{mode}}$ entanglement/QN pruning also live once here.
- **Krylov theory lives in Part I, Chapter 5.** MGS-GMRES backward stability (Paige–Rozložník–Strakoš) and the recursive-vs.-true residual gap live in Chapter 5 alongside GMRES; polynomial-vs.-rational/Padé approximation is framed in one concise subsection (Güttel 2013) while the explicit $[1/1]$ and $[p/p]$ Padé derivations live in Chapter 6. Part III chapters may restate a *specialisation* but never re-derive general Krylov theory.
- **Power/inverse/shift-and-invert iteration lives once in Chapter 4.** Chapter 10 specialises directly from Chapter 4 and Chapter 5 to Lanczos and DMRG.
- **Heun belongs in Chapter 6 as a contrast.** Heun is explicit (`src/heun.jl`) and therefore has no linear solve; its role is to make the reason for implicit stepping visible.
- **Davidson is demoted to a paragraph in Chapter 10.** It has no code anchor in the stack: `ITensorMPS.dmrg` calls `KrylovKit.eigsolve`, which is Lanczos, and neither package contains a Davidson implementation.
- **TDVP is treated as an algorithm plus the library path (Chapter 11).** `ITensorTDVP` lives in a separate environment and pins an older ITensors version; Chapter 11 separates 1-site (QR) from 2-site (SVD) TDVP cleanly, analyses the reverse step, flags the environment split, and does not reconcile versions.
- **The decoupled stage variants are experimental baselines, not production paths (Chapter 7).** Both eigen-diagonalisation ($\kappa(U)\approx e^{1.3p}$) and Real Schur (`solver = :schur`, falsified under compressed MPS due to $O(c\Delta E)$ back-substitution amplification) are analysed in Chapter 7 alongside `:coupled`.

### 3.2 The Krylov spine

Chapter 5 is organised around one object: the Krylov subspace $\mathcal K_k(A,b)=\operatorname{span}\{b,Ab,\dots,A^{k-1}b\}$ and the projected problem $H_k=V_k^*AV_k$. From it:

- **Arnoldi + least squares** gives GMRES, MGS-GMRES backward stability, the residual polynomial, and the minimisation property; this is the local solver of Chapters 8–9.
- **Lanczos** is Arnoldi for Hermitian $A$: the Hessenberg matrix becomes tridiagonal, the recurrence becomes three-term, and the same projection gives CG (HPD) and MINRES (Hermitian indefinite, unavailable in the pinned KrylovKit). This is the trapezoid local solver when enabled (Chapter 9).
- **Ritz extraction** gives eigenvalues from $H_k$; this is Chapter 10.
- **$f(A)b$ via $V_kf(H_k)V_k^*b$** gives exponentiation; this is Chapter 11.
- **Polynomial versus rational/Padé fork**: polynomial Krylov ($p_{k-1}(A)b$) versus Padé/rational approximants ($[1/1]$ trapezoid and $[p/p]$ Gauss collocation in Chapter 6) sets up the trapezoid-versus-stage-versus-`applyexp` comparison in Chapter 12 as a mathematical statement rather than a list of settings.

The cost and memory statements live in Chapter 5 once: $O(k^2n)$ orthogonalisation and $O(kn)$ storage for Arnoldi/GMRES, $O(kn)$ work and $O(n)$ storage for Lanczos/CG, and the restart semantics that make `krylovdim=10, maxiter=1` a ten-step method with no restart.

### 3.3 Outline expansion & Part IV admission gate

Any addition beyond §4 (new topic, split chapter, or a planned **Part IV — Applications to Specific Physical Models**) must pass four gates before prose is written, evaluated via `@k-redteam @p-numerics @p-theory`:

1. **Code-Anchor & Failure-Mode Gate:** ties to a `../imaginary_time_evo/` path, solver parameter, Table 2.4 operator class, or concrete failure mode.
2. **Single-Owner Placement Gate:** Part I (fixed-space foundations), Part II (operator generators), Part III (MPS/MPO solver stack), or Part IV (model stress tests without re-deriving Parts I–III).
3. **Checkability Gate:** names the exact metric, dense/sparse `checks/NN-*.jl` verification, seed, and tolerance.
4. **Part IV Anti-Physics-Drift Rule:** every physical model serves strictly as an adversarial NLA testbed — map model physics explicitly to local dimension $d$, MPO bond dimension $w$ ($O(\chi^3 d w + \chi^2 d^2 w^2)$), bandwidth $\Delta E$, gap $\Delta$ ($\kappa_2 = 1 + \frac{\Delta\tau}{2}\Delta E$), entanglement growth $\chi$, QN vs. dense-only restrictions (`src/spectral.jl`), safe shift $s < E_0 + 1/c$, and reconstruction amplification $h\Delta E$.

---
## 4. Chapter briefs

Each brief is a contract. A chapter may add material, but it must cover the listed items and pass the exit criteria. "Anchor" means a file and line range that must be cited, not merely consulted.

### Part I — Matrix Foundations

#### Chapter 1. QR and Householder

**Question.** Given $A\in\mathbb C^{m\times n}$ with $m\ge n$, how do we produce orthonormal columns $Q$ and upper-triangular $R$ such that $A=QR$; how is that computed with transformations that are unitary in floating point; and what does the factorization preserve?

**Must contain.**

- Full and reduced QR; the column-space nesting $\operatorname{col}(a_1)\subseteq\operatorname{col}(a_1,a_2)\subseteq\cdots$; the identity $\operatorname{col}(q_1,\dots,q_j)=\operatorname{col}(a_1,\dots,a_j)$.
- $R=Q^*A$; uniqueness when $A$ has full rank and $r_{jj}>0$; what changes when the diagonal signs are fixed differently.
- Classical and modified Gram–Schmidt; the projector form $P_j=I_m-Q_{j-1}Q_{j-1}^*$; why classical Gram–Schmidt loses orthogonality. **This is the bridge to Arnoldi**: the same projector recurs in Chapter 5, and MGS is the practical Arnoldi implementation.
- Householder reflectors: $F=I-2vv^*/v^*v$, Hermitian, unitary, $F^2=I$, eigenvalues $\pm1$, $\det F=-1$; the stable sign choice $v=x+\operatorname{sign}(x_1)\|x\|e_1$ and why $\|v\|\ge\|x\|$ avoids cancellation.
- Implicit representation $Q=Q_1Q_2\cdots Q_n$; applying $Q$ and $Q^*$ without forming $Q$.
- Least squares as the geometric content of QR; normal equations as the unstable alternative, with the $\kappa_2(A^*A)=\kappa_2(A)^2$ statement.
- Cost: $2mn^2$ for Gram–Schmidt; $4n^3/3$ for Householder QR; $n^2$ for a triangular solve.
- Backward stability (Trefethen–Bau Theorem 16.1); forward errors in $Q$ and $R$ can be large even when $QR=A+\delta A$ is tiny; the "diabolically correlated" example.

**Worked demonstration.** The $3\times3$ example in `docs/01-qr-householder.md`: $A=[[3,-3,-6],[4,1,2],[0,4,5]]$, explicit $Q$, $R$, verification of $QR=A$, $Q^*Q=I$, $\det Q=1$; then $F_1$, $F_2$, and the residuals.

**Project anchor.** The `factorize`/`orthogonalize!` gauge steps in `ITensorMPS` (`abstractmps.jl:1609-1659`, `matrix_decomposition.jl:572-589,761-877`); the gauge condition as the tensor analogue of orthonormal columns (Chapter 8); Table 2.4 two-operator outlook in §5.

**Exit criteria.** A reader can explain why QR is backward stable without pivoting, why Gram–Schmidt is not a substitute in floating point, and how the projector $P_j$ reappears in Arnoldi.

**SR audit status (`PASSED`, 2026-11-21).** Resolved [[reviews/readiness-audit-SR.md]] §1.1–1.3 and `CR-1.1`–`CR-1.6`/`X-4` (Eqs. (1)–(35)); pointer updated for the 3-Part 12-Chapter structure.

#### Chapter 2. Singular value decomposition

**Question.** What are the invariant directions and gains of a general matrix, how does the SVD give the best low-rank approximation, and what controls optimal rank truncation?

**Must contain.**

- Existence: $A=U\Sigma V^*$; compact and full forms; relation to the four fundamental subspaces; geometric reading (image of the unit ball).
- Rank, range, null space, pseudoinverse $A^+=V\Sigma^+U^*$, minimum-norm least-squares solution (with short orthogonal-decomposition proof).
- **Eckart–Young, stated with its scope**: the truncated SVD is the best rank-$k$ approximation in the spectral and Frobenius norms (proved via Weyl's singular-value inequality), and the error is the tail. State cleanly at the matrix/tensor-train level why Eckart–Young holds for a single matrix or one bond at an orthogonality centre while sequential multi-cut truncation obeys the quasi-optimality bound $\|x-x_{\mathrm{TT}}\|\le\sqrt{N-1}\, \|x-x_{\mathrm{best}}\|$ (Oseledets, TT-SVD), deferring ITensorMPS sweep and `replacebond!`/`trapezoid_rhs` code paths to Chapter 8.
- **Schmidt spectrum, Rényi entropy, and the rank-truncation bound (pure matrix, zero Part III dependency):** define the normalised squared singular-value distribution $p_k=\sigma_k^2$ ($\sum p_k=1$), the von Neumann entropy $S_1=-\sum_k p_k\ln p_k$, and the Rényi entropy $S_\alpha=\frac{1}{1-\alpha}\ln\sum_k p_k^\alpha$ ($0<\alpha<1$). Prove the Verstraete–Cirac (*PRB* 2006) / Schuch–Wolf–Verstraete–Cirac (*PRL* 2008) truncation bound $\ln\chi \le S_\alpha(\rho_A) + \frac{\alpha}{1-\alpha}\ln(1/\epsilon^2)$ ($0<\alpha<1$) for discarded squared weight $\epsilon^2=\sum_{k>\chi}p_k$, and demonstrate why $S_1$ alone ($\alpha\to 1^-$ blowup, heavy algebraic tails) cannot bound the truncated rank $\chi$.
- Perturbation theory: Weyl's bound $|\sigma_i(A+E)-\sigma_i(A)|\le\|E\|_2$; Wedin's bound for subspaces; the degeneracy caveat — near-equal $\sigma_k,\sigma_{k+1}$ make the retained subspace arbitrary, so the truncation error is well defined but the *basis* is not.
- $\kappa_2(A)=\sigma_{\max}/\sigma_{\min}$ (linking forward to Chapter 3).
- **Computation and its failure modes**: Golub–Kahan bidiagonalisation at the level of "what LAPACK does"; the three ITensors algorithms and their fallback chain — `"divide_and_conquer"` (LAPACK `gesdd`, the default, via `~/.julia/packages/ITensors/rRwEF/NDTensors/src/linearalgebra/linearalgebra.jl:91-100`), `"qr_iteration"` (`gesvd`), and `"recursive"` (eigen-decomposition of $A^*A$, which **squares the condition number** and loses half the digits).
- Mathematical `cutoff` semantics (`truncate_spectrum.jl`): `cutoff` is a **relative discarded weight** ($\sum_{i>k}\sigma_i^2/\sum_i\sigma_i^2$), so the state-amplitude error scales as $\sqrt{\texttt{cutoff}}$ (`cutoff=1e-10` $\implies \sim 10^{-5}$ amplitude error).

**Worked demonstration.** $A=[[1,2,3],[2,4,6],[1,1,2]]$ (rank 2): exact $\sigma_1^2=38+\sqrt{1429}$, $\sigma_2^2=38-\sqrt{1429}$, $\sigma_3=0$; $\|A-A_1\|_2=\|A-A_1\|_F=\sigma_2$; $\kappa_2=19.57$ at rank 2. Plus a heavy-tail singular-value example contrasting finite $S_1$ against $S_\alpha$ ($\alpha=1/2$) and the discarded-weight vs. amplitude check.

**Project anchor.** `linearalgebra.jl:91-100`, `truncate_spectrum.jl:29-106`, and `cutoff=1e-10` (with sweep truncation mechanics placed in Chapter 8).

**Exit criteria.** A reader can state Eckart–Young with its hypotheses, explain why sequential truncation is not optimal, derive the $\alpha<1$ Rényi bound (and why $S_1$ fails), and convert a `cutoff` value into an amplitude error.

**SR audit status (`PASSED`, 2026-11-21).** Resolved [[reviews/readiness-audit-SR.md]] §2.1–2.2 and `CR-2.1`–`CR-2.8`/`X-2` (Eqs. (1)–(14)): fixed §5 table escaping, added Weyl-based Frobenius Eckart–Young proof and pre-box §§3/5 proofs, added §8 pure-matrix Schmidt spectrum and Verstraete–Cirac/Schuch $\alpha<1$ Rényi–rank bound with heavy-tail $S_1$ counterexample (`checks/02-svd.jl` §7), and decoupled sweep code audits cleanly to Chapters 8–9.

#### Chapter 3. Conditioning, stability, and attainable accuracy

*(Moved ahead of Hermitian eigenproblems so norms, $\kappa$, and formal $\varepsilon$-pseudospectra $\Lambda_\varepsilon(A)$ are defined before Chapter 4.)*

**Question.** When is a linear solve accurate, when is the problem itself ill-conditioned, how do pseudospectra extend sensitivity to non-normal matrices, and how small a residual can actually be measured?

**Must contain.**

- Vector and induced matrix norms; unitary invariance of the 2-norm and Frobenius norm ($\|UAV\|_2=\|A\|_2$).
- $\kappa(A)=\|A\|\|A^{-1}\|$ (for 2-norm, $\sigma_1/\sigma_n$); perturbation bounds for $\delta b$ and $\delta A$; normwise versus componentwise conditioning.
- Backward error, forward error, backward stability; Trefethen–Bau Theorems 16.1–16.2; separating a stable algorithm ($\eta=O(\varepsilon_{\mathrm{mach}})$) from an ill-conditioned problem ($\kappa\eta$).
- **Attainable accuracy**: the residual a backward-stable solver reaches, $\|r\|\approx\varepsilon\|A\|\|x\|$, and the resulting forward error $\kappa\varepsilon$; BigFloat iterative refinement stopping at $\kappa\varepsilon$.
- **The measurement rule** (§5.5): a residual must be formed directly as $b-Ax$. Computing $\|Ax-b\|^2$ via $\langle x|A^2|x\rangle-2\operatorname{Re}\langle b|Ax\rangle+\|b\|^2$ cancels catastrophically at $\sqrt{\varepsilon}\|b\|$; on a 4-site Heisenberg system at $\Delta\tau=0.2$ the energy form returns **0.0** where the direct residual is $1.37\times10^{-16}$, and still returns 0.0 for a state whose direct residual is $1.07\times10^{-9}$.
- **Tolerance semantics (general principle, single owner):** distinguish absolute residual tolerances (`tol`), relative residual tolerances (`rtol`), and relative discarded-weight cutoffs (`cutoff`), explaining why they live on incommensurable scales (`KrylovKit` `linsolve.jl:50-66` vs. `ITensors` `cutoff`), with production parameter values mapped in Part III.
- **$\varepsilon$-Pseudospectra $\Lambda_\varepsilon(A)$ (formal definition, single owner):** define $\Lambda_\varepsilon(A)=\{z\in\mathbb C:\|(zI-A)^{-1}\|_2 \ge\varepsilon^{-1}\}$ (equivalently spectra of $A+E$ with $\|E\|_2\le \varepsilon$), prove unitary invariance ($\Lambda_\varepsilon$ equals the $\varepsilon$-neighbourhood of $\sigma(A)$ iff $A$ is normal), and exhibit a Jordan/non-normal matrix where $\kappa(A)$ or $\sigma(A)$ severely underestimates sensitivity. *(Note: MGS-GMRES backward stability moves to Chapter 5; stage-system `GMRES(A)` vs. `GMRES(A^*A)` moves to Chapter 7.)*

**Worked demonstration.** (a) A $2\times 2$ tunable-gap matrix comparing exact, QR, and normal-equations forward errors as the gap shrinks; (b) dense Hilbert and Jordan/upper-triangular $\Lambda_\varepsilon(A)$ non-normality measurements; (c) the 4-site Heisenberg energy-form vs. direct-residual cancellation table.

**Project anchor.** `KrylovKit` `linsolve.jl:50-66` (`tol` absolute semantics), `cutoff` vs. `tol` scale distinction, and §5.5 direct-residual invariant.

**Exit criteria.** A reader can separate "the solver lost digits" from "the problem amplifies input error", define $\Lambda_\varepsilon(A)$ and distinguish normal from non-normal sensitivity, convert tolerance semantics cleanly, and explain why an energy-form residual is not a measurement.

**SR audit status (`PASSED`, 2026-11-21).** Repositioned from old Ch. 4 to Ch. 3 (`03-conditioning.md`, Eqs. (1)–(13)): added induced norms and unitary invariance (§1), tunable $2\times 2$ QR-vs.-normal-equations worked example (§1.1), corrected extensive gapless Heisenberg bandwidth derivation, §4.1 general tolerance semantics (`tol`/`rtol`/`cutoff`), $N=4$ Heisenberg residual trap (§5, fixing stale `0.00116` mismatch), and §6.1 formal $\varepsilon$-pseudospectra $\Lambda_\varepsilon(A)$ (`checks/03-conditioning.jl` §§7–9). Offloaded MGS-GMRES stability to Ch. 5 and stage normal equations to Ch. 7; resolved `CR-4.1`–`CR-4.7` and `SR 4.1–4.3` (Part I scope).

#### Chapter 4. Hermitian eigenproblems and variational projection

*(Downstream of Chapter 3, so $\kappa_2(A)$ and $\Lambda_\varepsilon(A)$ are already established.)*

**Question.** What does the variational principle guarantee for a Hermitian operator, and what survives when the problem is projected onto a subspace?

**Must contain.**

- Spectral theorem; real eigenvalues; orthonormal eigenvectors; $A=\sum_i\lambda_i u_iu_i^*$.
- Variational characterisation: $\lambda_{\min}=\min_{\|x\|=1}x^*Ax$, $\lambda_{\max}=\max_{\|x\|=1}x^*Ax$; Courant–Fischer min–max; Weyl monotonicity.
- **General $k$-dimensional Rayleigh–Ritz subspace interlacing**: for any subspace $\mathcal V$ with orthonormal basis $V\in\mathbb C^{n\times k}$ ($V^*V=I_k$), the Ritz values $\theta_1\le\dots\le\theta_k$ of $V^*AV$ satisfy $\lambda_i\le\theta_i\le\lambda_{i+n-k}$ (proved via Courant–Fischer; Cauchy single-row deletion is the $k=n-1$ special case).
- **Isometric conditioning preservation**: prove for HPD $A$ and isometric $V^*V=I_k$ that $\kappa_2(V^*AV)=\theta_k/\theta_1\le\lambda_n/\lambda_1 =\kappa_2(A)$, and contrast with non-isometric bases ($V^*V\ne I_k$), which yield a generalised pencil $(V^*AV,V^*V)$ whose condition number can exceed $\kappa_2(A)$ arbitrarily (the matrix foundation of Chapter 8).
- **Galerkin versus Petrov–Galerkin and Céa's lemma**: short derivation before the callout box showing $\|x-x_{\mathcal V}\|_A\le\|x-v\|_A$ for HPD $A$; Ritz residual bounds (quadratic accuracy of the Rayleigh quotient vs. first-order accuracy of Ritz vectors).
- **Power iteration, inverse iteration, and shift-and-invert (single owner):** gap-ratio convergence $|\lambda_2/\lambda_1|^k$, Rayleigh-quotient acceleration, and spectral transformation $(A-sI)^{-1}$ around a target $s$ (pure dense matrix examples; connecting conceptually to $s=E_0$ in Part II).
- Degeneracies, symmetry sectors, and what a degeneracy destroys (individual eigenvectors vs. invariant subspace projectors).
- One section on the non-Hermitian contrast: Schur form $A=QTQ^*$, Jordan eigenvector conditioning $\kappa(x)=1/|y^*x|$, Bauer–Fike, Ritz values outside the spectrum, and connection to Chapter 3's $\Lambda_\varepsilon(A)$.

**Worked demonstration.** (a) $A=[[2,1,0],[1,2,0],[0,0,1]]$ (degenerate pair $\lambda=1$): Ritz behaviour and perturbation splitting; (b) a $6\times 6$ or dense $N=4$ tridiagonal/Heisenberg test matrix (treated purely as a dense Hermitian matrix, zero MPS/Krylov forward dependency) verifying $k$-dim interlacing, $\kappa_2(V^*AV)\le\kappa_2(A)$ vs. non-isometric inflation, and shift-and-invert convergence; (c) $2\times 2$ Jordan/non-normal Ritz outlier contrast.

**Project anchor.** Dense mathematical basis behind `ITensorMPS.dmrg` / `KrylovKit.eigsolve` and isometric local projections (Chapter 8); Table 2.4 Hermitian vs. non-normal contrast.

**Exit criteria.** A reader can prove general $k$-dimensional Rayleigh–Ritz interlacing, derive why $\kappa_2(V^*AV)\le\kappa_2(A)$ requires $V^*V=I_k$, explain power/shift-and-invert convergence, and say what a degeneracy destroys.

**SR audit status (`PASSED`, 2026-11-21).** Repositioned from old Ch. 3 to Ch. 4 (`04-hermitian.md`, Eqs. (1)–(19)): preserved Cauchy interlacing Eq. (6) and added general $k$-dimensional Rayleigh–Ritz interlacing (Eq. (7)), isometric $\kappa$-preservation vs. non-isometric pencil inflation (Eq. (8)), pre-box Ritz/Céa derivations, §5.1 power/inverse/shift-and-invert iteration (Eq. (15)), and self-contained dense $N=4$ Heisenberg checks (`checks/04-hermitian.jl` §5). Resolved `CR-3.1`–`CR-3.8`/`X-2` symbol collisions and `SR 3.1–3.2`.

#### Chapter 5. Krylov subspaces and $f(A)b$

**Question.** What is the single approximation principle behind GMRES, CG, Lanczos, and Krylov exponentiation, and what does each specialisation guarantee?

**Must contain.**

- $\mathcal K_k(A,b)=\operatorname{span}\{b,Ab,\dots,A^{k-1}b\}$; polynomial representation; cost of a matvec.
- **Arnoldi**: Chapter 1's orthogonal projector $P_{j+1}=I_m-Q_jQ_j^*$ applied to $Aq_j$; $AV_k=V_{k+1}\bar H_k$ (`Algorithm 5.1`, MGS with reorthogonalisation); loss of orthogonality.
- **GMRES (`Algorithm 5.2`) and MGS-GMRES backward stability (single owner):** $x_k=V_ky_k$ via unitary invariance $\|b-AV_ky\|_2=\|\beta e_1-\bar H_k y\|_2$; explicit GMRES residual polynomial $r_k=p_k(A)r_0$, $\deg p_k\le k$, $p_k(0)=1$; restart semantics (`krylovdim`, `maxiter`), clarifying that exact-arithmetic restarted GMRES is *monotone non-increasing* (stagnation, not growth) whereas floating-point rounding causes **recursive vs. true residual drift** and **Paige–Rozložník–Strakoš (2006) MGS-GMRES backward stability** governs when GMRES converges stably despite orthogonality loss.
- **Non-normal convergence bounds**: formal field-of-values $W(A)$ bound (Eisenstat–Elman–Schultz) and $\varepsilon$-pseudospectral contour bound using Chapter 3's $\Lambda_\varepsilon(A)$, contrasted with normal minimax polynomial bounds.
- **Lanczos**: explicit three-term recurrence $\beta_j v_{j+1}=Av_j-\alpha_j v_j-\beta_{j-1}v_{j-1}$ and tridiagonal $T_k$; Ritz values and the Gauss–Christoffel quadrature interpretation.
- **CG (`Algorithm 5.3`) and MINRES**: CG as Lanczos + Galerkin for HPD $A$ with $\sqrt{\kappa}$ $A$-norm bound; MINRES as Lanczos + least squares for Hermitian indefinite $A$. **State the library dispatch accurately:** KrylovKit 0.10.4 has no MINRES (`linsolve.jl:141-144`) and selects CG only when `ishermitian=true, isposdef=true`; distinguish cleanly between (a) the HPD trapezoid local problem (Chapter 9, where CG *does* apply if flagged, though ITensorMPS leaves defaults at GMRES), (b) the Hermitian *indefinite* regime when a dynamic shift crosses $E_0+1/c$ (where MINRES would be needed), and (c) the non-normal stage system (Chapter 7, where GMRES is mandatory).
- **$f(A)b$ and polynomial vs. rational/Padé fork**: $V_kf(H_k)V_k^*b$ via Gauss–Christoffel quadrature; one concise subsection contrasting polynomial Krylov ($p_{k-1}(A)b$) against rational/Padé approximation ($r_p(A)b$, Güttel 2013; Hochbruck–Lubich 2010) to avoid $O(\sqrt{\Delta E})$ stiff-spectrum polynomial barriers, handing explicit $[1/1]$ and $[p/p]$ Padé derivations to Chapter 6.
- Cost and memory summary: $O(k^2n)$ / $O(kn)$ for Arnoldi/GMRES vs. $O(kn)$ / $O(n)$ for Lanczos/CG.

**Worked demonstration.** Hand-checkable $3\times 3$ non-normal matrix and its symmetrisation (explicit Arnoldi $H_k$, GMRES residual polynomials, Lanczos $T_k$, CG vs. GMRES), field-of-values/non-normal stagnation contrast, and a two-level $e^{-z}$ Krylov quadrature check.

**Project anchor.** `~/.julia/packages/KrylovKit/bEE7W/src/linsolve/gmres.jl`, `linsolve/linsolve.jl:118-152`, `eigsolve/lanczos.jl`, `matrixfun/exponentiate.jl`; `ref/custom_linsolver.md`.

**Exit criteria.** A reader can derive the Arnoldi relation from Chapter 1's $P_j$, write the Lanczos three-term recurrence and GMRES residual polynomial, explain MGS-GMRES backward stability vs. recursive residual drift, assign each row of Table 2.4 to CG/MINRES/GMRES accurately, and diagnose a stalled solve from `krylovdim`, `maxiter`, and true vs. recursive residual.

**SR audit status (`PASSED`, 2026-11-21).** Revised (`05-krylov.md`, Eqs. (1)–(12), Algorithms 5.1–5.3): resolved `SR 5.1–5.3` and `CR-5.1`–`CR-5.6` — fixed §6 Table 2.4 three-regime dispatch, removed `"chapter briefs"` leak and $H_k$/$A_{\mathrm{loc}}$ conflation, added Ch. 1 projector-to-Arnoldi bridge, Lanczos three-term recurrence (Eq. (2)), GMRES residual polynomial optimality (Eq. (5)), Gauss–Christoffel quadrature (Eq. (8)), §3.1 polynomial-vs.-rational fork, §5.1 Paige–Rozložník–Strakoš MGS-GMRES backward stability, §8 $W(A)$ & $\Lambda_\varepsilon(A)$ non-normal bounds (Eqs. (11)–(12)), and worked $3\times 3$/quadrature/PRS checks (`checks/05-krylov.jl` §§7–9).

---

### Part II — Operator Generators: Time-Stepping & Stage Systems

#### Chapter 6. Implicit time stepping, Padé stability, and the safe-shift window

**Question.** What discrete propagators do the implicit trapezoid and Gauss–Legendre collocation steps generate, how do they contrast with explicit stepping, and what shift window preserves ground-state dominance?

**Must contain.**

- The trapezoid rule (Eq. (2), Eqs. (3)–(5)): $A$-stability ($|g(z)|\le 1$), absence of $L$-stability ($g(z)\to -1$), and stiff-mode sign flip; explicit second-order **Heun contrast** (`src/heun.jl:1-35,58-121`, $R_{\mathrm{Heun}}(z)=1-z+z^2/2$, conditional stability $z\le 2$, $|R_{\mathrm{Heun}}(50)|=1201$, forcing $\Delta\tau\le 2/\Delta E=O(1/N)$).
- **Extensive bandwidth & trapezoid conditioning (single owner):** prove $\lambda_{\max}=(N-1)/4$ and extensive $\Delta E\propto N$ (without claiming a spectral gap) with the full $N=4\dots 12$ Heisenberg table and $\kappa_2(A_s)=1+c\,\Delta E=O(N\Delta\tau)$.
- **Gauss–Legendre Runge–Kutta dictionary**: collocation polynomial (degree-$p$ state $u$, degree-$(p-1)$ derivative $q$), Gauss–Legendre nodes (zeros of $P_s(x)$ on $[-1,1]$), $A=\frac12 SV^{-1}$, $b^{\mathsf T}= e_1^{\mathsf T}V^{-1}$, $Q=2A$, Butcher $2s$ order barrier, and Dahlquist multistep barrier.
- **Diagonal Padé stability function**: three equivalent forms of $R_s(z)= P_s(-z)/P_s(z)$, $R_s(\infty)=(-1)^s$, and stiff-mode deficiency law $|R_s(z)|\approx 1-2s(s+1)/z$.
- **Dominance-based safe-shift window**: $E_0\le s < E_0+2/\Delta\tau$ (above it: indefinite then singular; below it: fails silently once $h\Delta E\gtrsim 2$); Rayleigh-quotient METTS update $s=E[\psi]\ge E_0$ (leaving the window only at the top), with the Néel-state caveat and diagnostic margin $1-c(s-E_0)$.

**Worked demonstration.** Two-level Hamiltonian comparing trapezoid, Heun, and $p=2$ stage amplification over $c\lambda\in[0,50]$; Butcher order conditions $B(2s),C(s),D(s)$ and Padé verification for $s=1\dots 4$; four-shift dominance test and METTS random-state table.

**Project anchor.** `src/trapezoid.jl`, `src/heun.jl:1-121`, `src/spectral.jl:100-164`, `docs/trapezoid.md` (§6), `test/fig/compare_heisenberg.jl`.

**Exit criteria.** A reader can derive the trapezoid and collocation equations, relate $(V,S)$ to the Runge–Kutta tableau and $[p/p]$ Padé rational function, contrast explicit Heun stability limits, and derive the guaranteed safe-shift dominance window.

**SR audit status (`PASSED`, 2026-11-21).** Split cleanly from old Ch. 6 §1–§3; carries `checks/06-time-stepping.jl` and `checks/output/06-time-stepping.txt`. Note: §2 should absorb the $N=4\dots 12$ extensive $\Delta E$ rows (already present for $N=4\dots 8$; add $N=10,12$ or cross-check when polishing).

#### Chapter 7. Non-normal stage systems, preconditioning, and reconstruction conditioning

**Question.** Why is the Gauss–Legendre stage operator non-normal, how do mode-basis preconditioning and normal equations behave, and why can endpoint reconstruction amplify errors even when the linear solve converges?

**Must contain.**

- **Stage Kronecker structure & spectral blocks**: $K=V\otimes I+\frac h2 S \otimes(\hat H-s)$ and $M(\lambda)=V+\frac h2(\lambda-s)S$; non-normality of $V,S$; complex spectrum straddling 0 at every tested $p$; indefiniteness in the coefficient basis vs. diagonal quadrature-weight $B^{1/2}$ similarity $\operatorname{Sym}\hat K=I+\frac h2\hat c\hat c^{\mathsf T}\otimes(\hat H-s)$ and why the unweighted truncation metric prevents adopting $\hat K$ for free.
- **Legendre mode-basis preconditioning (`S_leg = V \ S`)**: compare the initial unpreconditioned $(V,S)$ formulation (Eq. (10)) with current `src/spectral.jl:61-68,150-164,465-545`, which left-multiplies by $V^{-1}\otimes I$ so both ket and bra stage indices sit in the modal Legendre basis and $\mathbf 1\to e_1$. Explain why this preserves diagonal-dominance structure under `(Stage, Site 1)` truncation and enables late-time rank-1 collapse.
- **Stage normal equations vs. Galerkin GMRES (retargeted from old Ch. 4, single owner):** solve the dense non-normal stage operator $K$ (and $V^{-1}K$) by **GMRES($A$)** versus **GMRES($A^*A$)**, demonstrating $\kappa_2(A^*A)=\kappa_2(A)^2$, spectral collapse vs. pseudospectral amplification, and why forming normal equations fails here.
- **Coupled vs. decoupled architectures (Option 2 & Real Schur)**:
  - *Option 2 (Eigen-diagonalisation $\tilde Q=V^{-1}S=U\Lambda U^{-1}$):* exponential eigenvector growth $\kappa_2(U)\approx e^{1.3p}$ ($45.6$ at $p=4$, $603$ at $p=6$, $8.14\times 10^3$ at $p=8$, $1.11\times 10^5$ at $p=10$), complex arithmetic, and $\max|U^{-1}\mathbf 1|$ amplification.
  - *Real Schur (`solver = :schur`, $\tilde S=ZTZ^{\mathsf T}$, `src/spectral.jl:566-626`):* orthogonal basis ($\kappa_2(Z)=1$) avoids $\kappa(U)$, yet back-substituting upper-triangular couplings requires explicit `apply(H, y_k)` and injects $O(c\Delta E)$ truncation-cancellation noise (`docs/benchmarks_paper_L100.md` §2.4: `err = 6.80e-2` at $\tau=1$).
  - *Coupled (`solver = :coupled`):* keeps all $\hat H_s$ couplings implicit inside the operator inverse.
- **Reconstruction conditioning & `:quadrature` vs. `:modal` endpoints**:
  - `:quadrature` (`_quadrature_endpoint`, Eq. (11)): achieves full order $2p$ on un-truncated panels, but multiplies any error $|\delta c_0\rangle$ by up to $h\Delta E$, requiring $\delta < \sqrt{\texttt{cutoff}}/(h\Delta E)$.
  - `:modal` (`_modal_endpoint`, `src/spectral.jl:303-318`) and `:auto` (`_use_modal_endpoint`, `368-376`): sums $|\psi_b\rangle=\sum_{\mu=0}^{p-1}
    |c_\mu\rangle$ directly without applying $\hat H$ ($O(1)$ error transfer,
    trading classical order $2p\to p-1$ and gaining $L$-damping), plus stiffness-guarded initial guesses (`_resolve_init_mode`: `:auto`, `:rhs`, `:damped`, `344-360`).
- **Pre-solve vs. post-solve truncation boundary & Table 2.4 defaults**: `trapezoid_rhs` (`src/trapezoid.jl:54-144`) vs. `spectral_step` (`src/spectral.jl:455-637`), documenting both the snapshot settings (`nsweeps=10, krylovdim=30`) and current defaults (`nsweeps=4, krylovdim=20, gmres_tol=1e-12`).

**Worked demonstration.** Dense $N=4$ stage operator: (a) `GMRES(A)` vs. `GMRES(A^*A)` residual and iteration histories; (b) $(V,S)$ vs. $\tilde S= V^{-1}S$ conditioning and $B^{1/2}$ coercivity; (c) Option 2 $\kappa(U)$ and Real Schur $Z,T$ check; (d) `:quadrature` vs. `:modal` endpoint amplification under injected perturbation $\delta c_0$.

**Project anchor.** `src/spectral.jl:61-86,150-164,303-376,455-637`, `src/trapezoid.jl:54-251`, `docs/spectral.md`, `docs/benchmarks_paper_L100.md`.

**Exit criteria.** A reader can explain why the stage operator admits only GMRES (and why normal equations fail), compare $(V,S)$, $\tilde S=V^{-1}S$, Option 2, and Real Schur, and state when `:quadrature` vs. `:modal` reconstruction dominates the error.

**SR audit status (`PASSED`, 2026-11-21).** Expanded cleanly (`07-stage-systems.md`, Eqs. (1)–(10)) with dedicated script `checks/07-stage-systems.jl` and transcript `checks/output/07-stage-systems.txt`: covers non-normality, $B^{1/2}$ coercivity (Eq. 3), Legendre mode-basis preconditioning $\tilde S=V^{-1}S$ (Eq. 4), Option 2 $\kappa_2(U)$ blowup and Real Schur `:schur` RHS cancellation falsification (Eq. 7), stage `GMRES(K_leg)` vs. `GMRES(KᵀK)` normal equations (Eq. 8; closes SR 4.3), `:quadrature` vs. `:modal` endpoint amplification and `:auto`/`init_guess` policies (Eqs. 9–10), and pre-/post-solve truncation boundaries with snapshot vs. current defaults.

---

### Part III — Tensor-Network Solvers in Production

#### Chapter 8. MPS/MPO geometry: gauge, subspaces, and entanglement

*(Shared geometric hub for Chapters 9–11; absorbs sweep truncation code audits from old Ch. 2 & Ch. 6 plus physical/stage entanglement scaling.)*

**Question.** Why is there no global matrix, how do MPS gauge, manifold subspaces, and entanglement scaling govern the local problem, and where does SVD truncation enter?

**Must contain.**

- **MPS/MPO representation & gauge**: left/right isometries, orthogonality centre (`ITensorMPS.orthogonalize!`, `abstractmps.jl:1609-1659`; `ITensors.factorize`, `matrix_decomposition.jl:572-589,761-877`), and gauge diagnostics $\|L^*L-I\|$, $\|R^*R-I\|$.
- **Strict separation of three geometric spaces (Holtz–Rohwedder–Schneider 2013; Haegeman et al. 2016):**
  1. The **fixed-rank manifold** $\mathcal M_\chi$;
  2. The **exact 1-site tangent space** $T_{|\psi\rangle}\mathcal M_\chi$ (projected by $\hat P_T = \sum_{i=1}^N P_i^{(1)} - \sum_{i=1}^{N-1} P_i^{(0)}$, driving 1-site ALS and 1-site TDVP in Chapter 11);
  3. The **two-site enriched subspace** $V_{i,i+1}=\operatorname{range} (P_{i,i+1}^{(2)})$ (dimension $\chi_{i-1}d^2\chi_{i+1} > \dim T_{|\psi\rangle}\mathcal M_\chi$), followed by truncated SVD **retraction** back to $\mathcal M_\chi$ (driving `linsolve` in Chapter 9, `dmrg` in Chapter 10, and 2-site TDVP in Chapter 11).
- **Correct projected local problem (`ProjMPO` / `ProjMPS`)**: derive $A_{\mathrm{loc}}\theta_{\mathrm{new}} = b_{\mathrm{loc}}$ with $A_{\mathrm{loc}}=P^*\hat A P$ and $b_{\mathrm{loc}}=P^*|b\rangle$ (fixing the old Eq. (6) error), write the explicit left/right environment tensor contractions $(L, W_i, W_{i+1}, R)$, verify isometric $\kappa_2(A_{\mathrm{loc}}) \le \kappa_2(A)$ vs. non-isometric pencil $(P^*\hat A P, P^*P)$ gauge inflation, state the two-site environment update cost $O(\chi^3 d w + \chi^2 d^2 w^2)$, and document stale-cache bugs.
- **Sweep truncation mechanics (`Algorithm 8.1`)**: `replacebond!` (`sweep_update.jl:330-390`), `trapezoid_rhs` pre-solve truncation (`src/trapezoid.jl:54-144`) vs. `spectral_step` post-solve endpoint truncation, and why sequential sweep truncation obeys Oseledets' $\sqrt{N-1}$ quasi-optimality rather than single-bond Eckart–Young.
- **Physical entanglement evolution $S_{\mathrm{phys}}(\tau)$ (single owner — replaces all false "gapped chain" claims):**
  - *Three ITE regimes from Néel ($\chi=1$):* (i) quasi-local singlet dressing ($\tau\lesssim 1$); (ii) critical $c=1$ $SU(2)_1$ Luttinger-liquid growth (Calabrese–Cardy 2004/2009, OBC $S_1(\tau)\sim\frac{c}{6}\ln\min(v\tau,L)$ with spinon velocity $v=\pi J/2$ vs. PBC $\frac{c}{3}\ln$, explicitly auditing that **$L\to\infty$ and $\tau\to\infty$ do not commute**, and connecting $\chi$ to Chapter 2's $\alpha<1$ Rényi bound); (iii) transient superposition overshoot and ground-state relaxation ($\chi_{\mathrm{gs}} \sim \mathrm{poly}(N)$).
- **Extended stage-space entanglement & symmetry pruning:**
  - Coupled $(L+1)$-site state $|\Psi\rangle=\sum_{\mu=0}^{p-1}|\mu\rangle \otimes|c_\mu\rangle$: stage-mixing rank $\chi_{\mathrm{stage}}(\tau)\le r_{\mathrm{mode}}(\tau)\chi_{\mathrm{state}}(\tau)$, entropy overhead $\Delta S_{\mathrm{stage}}\le\ln r_{\mathrm{mode}}$, and full per-panel time complexity $O\bigl(N_{\mathrm{sw}} m_K (D_H+1)(r_{\mathrm{mode}}\chi_{\mathrm{state}})^3 (p^2 d^2+(L-1)d^4)\bigr)$.
  - Star-like coupling of the stage site, `(Stage, Site 1)` $c_0$ cutoff misalignment, why Legendre mode preconditioning ($\tilde S=V^{-1}S$) enables late-time $r_{\mathrm{mode}}\to 1$ collapse, and **zero-charge $U(1)$ symmetry pruning** (`t = Index([QN() => p], "Stage")`, `src/spectral.jl:199-205,545`) excluding $S^z_{\mathrm{tot}}\ne 0$ roundoff singular-value tails.
- Named out of scope: 3S/subspace expansion and global MPS preconditioning.

**Worked demonstration.** (a) 4-site dense local matrix check: interlacing, $\kappa(A_{\mathrm{loc}})\le\kappa(A)$, and $85\times$ gauge-breaking pencil inflation; (b) $N=4\dots 20$ Heisenberg entanglement verification: $S_1(N)$ vs. $\frac{1}{6}\ln N$, $S_{1/2}(N)$ Rényi tail control, and dense vs. zero-charge `QN()` stage bond-dimension pruning at $N=8, \text{cutoff}=0$.

**Project anchor.** `ITensorMPS/Ebt09/src/solvers/reducedlinearproblem.jl`, `sweep_update.jl:61-175,330-390`, `ITensors/rRwEF/src/mps/projmpo.jl`, `src/spectral.jl:182-262,545`, `src/trapezoid.jl:54-144`.

**Exit criteria.** A reader can distinguish $\mathcal M_\chi$, $T_{|\psi\rangle}\mathcal M_\chi$, and $V_{i,i+1}$ + SVD retraction, write the correct local problem and environment contraction cost, explain why the gapless $c=1$ chain has polynomial $\chi$ growth, and derive the $r_{\mathrm{mode}}^3$ stage-space cost inflation and `QN()` pruning mechanism.

**SR audit status (`PASSED`, 2026-11-26, renumbered from Ch. 7).** Rewritten cleanly (`08-mps-geometry.md`, Eqs. (1)–(12)) with expanded `checks/08-mps-geometry.jl` and transcript `checks/output/08-mps-geometry.txt`: separates $\mathcal M_{\boldsymbol\chi}$, $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$, and $V_{i,i+1}$ + SVD retraction, derives $A_{\mathrm{loc}}\theta_{\mathrm{new}}=b_{\mathrm{loc}}$ with $(L,W,R)$ contractions and $O(\chi^3 d^2 w + \chi^2 d^3 w^2)$ / $O(\chi^3 d w + \chi^2 d^2 w^2)$ costs, measures gauge isometry ($\sim 10^{-15}$) and $85.3\times$ raw-pencil inflation, documents stage star topology + $c_0$ cutoff misalignment + `QN()` pruning (`32 -> 28`) + $r_{\mathrm{mode}}\to 1$ collapse, and establishes $c=1$ Calabrese–Cardy $S_1(N)$ and Néel ITE entanglement scaling ($N=4\dots 20$). See [[reviews/readiness-audit-SR.md]] §7.1–7.2.

#### Chapter 9. Two-site DMRG `linsolve`

**Question.** How do sweeps, local Krylov solves, and SVD retraction combine into a global linear solver, and how do step-truncation coupling and operator class govern accuracy and failure modes?

**Must contain.**

- `ITensorMPS.linsolve` → `ReducedLinearProblem` + `alternating_update` (`alternating_update.jl:23-44`) + `region_update!(Val{2})` (`sweep_update.jl:330-390`) + `replacebond!`.
- `linsolve_updater` (`linsolve.jl:3-13`): **`info.converged` is never inspected**, causing silent non-convergence when `maxiter` is exhausted; restart semantics (`krylovdim`, `maxiter`, `tol`).
- **Variational statement, stated accurately by operator class:** for HPD trapezoid $A$ with exact local solves, isometric bases, and no truncation, each step minimises $\|e\|_A$ over $V_{i,i+1}$; truncation (SVD retraction), inexact solves, and restarts break global monotonicity. For the non-normal stage system (Table 2.4 row 2), local solves are Petrov–Galerkin GMRES with no global variational functional.
- Direct global residual $\|b-\hat Ax\|_2$ (§5.5) vs. `maxtruncerr` vs. local GMRES residual; **CG vs. GMRES experiment** on the HPD trapezoid path (`ishermitian=true, isposdef=true`).
- Precision hierarchy: $(\texttt{gmres\_tol},\texttt{cutoff})$ map and $\texttt{gmres\_tol}\sim\kappa\sqrt{\texttt{cutoff}}$ balance; a priori Krylov bond-dimension bound $\chi_x\lesssim w^k\chi_b$ vs. `maxdim=200`.
- **Step-truncation coupling & artificial UV entanglement feedback (both operator classes):**
  - Demonstrate on small-$N$ ($N=4,6$) stage sweeps (distinguishing local solve error from $h\Delta E$ endpoint amplification) how unguarded `apply(H, ψ)` initial guesses and `:quadrature` endpoints inject artificial UV entanglement that saturates `maxdim` under non-$L$-stable propagators ($R_p(\infty)=(-1)^p$), and how `:auto`/`:damped` init + `:modal` endpoints + `:coupled` vs. `:schur` (`src/spectral.jl:303-637`) control it. Cite source-project $L=100$ cluster trajectories (`docs/benchmarks_paper_L100.md`) explicitly as external reference data.

**Worked demonstration.** (a) 6-site Heisenberg trapezoid ($\Delta\tau=0.1,1.0$): sweep residual history, `krylovdim=2` silent non-convergence with direct $\|b-\hat Ax\|_2$ and `maxtruncerr`, HPD CG vs. GMRES comparison, and $(\texttt{gmres\_tol},\texttt{cutoff})$ map; (b) 4-site / 6-site stage MPS sweep comparing `:euler` vs. `:auto`, `:quadrature` vs. `:modal`, and `:coupled` vs. `:schur` against dense reference.

**Project anchor.** `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/linsolve.jl`, `reducedlinearproblem.jl`, `alternating_update.jl`, `sweep_update.jl:61-175,330-390`; `src/trapezoid.jl:150-251`; `src/spectral.jl:303-637`; `ref/custom_linsolver.md`; `docs/benchmarks_paper_L100.md`.

**Exit criteria.** A reader can trace a two-site `linsolve` sweep, diagnose silent `krylovdim=2` stagnation, compare CG vs. GMRES on HPD trapezoid, and separate intrinsic multi-mode stage rank from feedback-driven artificial UV entanglement on the stage path.

**SR audit status (`PASSED`, 2026-11-26, renumbered from Ch. 8).** Rewritten cleanly (`09-dmrg-linsolve.md`, Eqs. (1)–(5)) with expanded `checks/09-dmrg-linsolve.jl` and transcript `checks/output/09-dmrg-linsolve.txt`: preserves the §5 $(\texttt{tol},\texttt{cutoff})$ map while adding $\texttt{gmres\_tol}\sim\kappa_2\sqrt{\texttt{cutoff}}$ and finite-$N=12$ Schmidt decay, documents `reducedlinearproblem.jl` and `ref/custom_linsolver.md`, measures silent `krylovdim=1,2,10` non-convergence (`info.converged == 0`) with direct $\|b-\hat Ax\|_2/\|b\|_2$ and `maxtruncerr`, benchmarks HPD `CG{Float64}` vs. GMRES (5%–15% fewer matvecs, 4 vectors), and tests $N=4,6$ stage MPS sweeps (`:euler` vs. `:auto`, `:quadrature` vs. `:modal`, `:coupled` vs. `:schur`). See [[reviews/readiness-audit-SR.md]] §8.1–8.2.

#### Chapter 10. Eigensolvers

**Question.** How do Lanczos and DMRG find ground states, and what does the stack actually run?

**Must contain.**

- Specialisation of Chapter 4 (shift-and-invert / gap ratios) and Chapter 5 (Lanczos three-term recurrence and Kaniel–Paige bound) to ground-state extraction.
- **DMRG as alternating Rayleigh–Ritz** on the two-site subspace $V_{i,i+1}$ (Chapter 8): correct stationarity condition $\langle (\hat H-E\hat I)\psi\,|\,P_i\,\delta\theta\rangle = 0$ (fixing old Eq. (1)), why 3 Lanczos vectors (`eigsolve_krylovdim=3`, `maxiter=1`, `eigsolve_tol=1e-14`, `dmrg.jl:166-172`) suffice per local update, and why `eigsolve_tol` is a local absolute tolerance rather than global accuracy.
- Variance diagnostic $\sigma_H^2=\langle\hat H^2\rangle-\langle\hat H\rangle^2$ (and its $\sqrt{\varepsilon}$ floor) vs. direct residual $\|\hat H|\psi\rangle-E|\psi\rangle\|_2$.
- **Davidson, one paragraph**: why absent (`ITensorMPS.dmrg` delegates to `KrylovKit.eigsolve`).
- Symmetry sectors (QN conservation) and second tier ($N=16, 20$ in the $S^z=0$ sector, $\dim\le 1.85\times 10^5$, matrix-free or sparse $S^z=0$ Lanczos exact reference, energy errors, gap, and $\kappa_2=1+c\Delta E$; noting that $N=24$ ($\dim=2.7\times 10^6$) is offline/matrix-free only to keep `checks/` fast and bounded in RSS). Link to Chapter 8's $c=1$ logarithmic entanglement scaling rather than calling the chain "gapped".

**Worked demonstration.** 4-site and 8–12-site dense vs. DMRG checks; variance floor measurement; $N=16, 20$ $S^z=0$ sparse Lanczos reference table.

**Project anchor.** `~/.julia/packages/ITensorMPS/Ebt09/src/dmrg.jl:160-255`, `~/.julia/packages/KrylovKit/bEE7W/src/eigsolve/lanczos.jl`, `test/fig/compare_exact.jl`.

**Exit criteria.** A reader can explain why Lanczos converges to extreme eigenvalues, what local `eigsolve` keywords do inside DMRG, why Davidson is absent, and verify large-$N$ DMRG errors against an $S^z=0$ Lanczos reference.

**SR audit status (`PASSED`, 2026-11-26, renumbered from Ch. 9).** Rewritten cleanly (`10-eigensolvers.md`, Eqs. (1)–(6)) with expanded `checks/10-eigensolvers.jl` and transcript `checks/output/10-eigensolvers.txt`: fixes Eq. (1) stationarity $\langle(\hat H-E\hat I)\psi|P_i\delta\theta\rangle=0$, renames gap ratio $\kappa\to\gamma$, pairs $\sigma_H^2$ with direct residual $\|\hat H\psi-E\psi\|_2$ (`0.00` vs. `3.21e-11` at $N=8, \chi=64$), keeps Davidson one paragraph, resolves gapless/gapped contradiction via Ch. 8 §6, and completes the $N=16, 20$ $S^z=0$ matrix-free Lanczos reference table ($|E_{\mathrm{DMRG}}-E_{\mathrm{ref}}|\le 3.20\times 10^{-11}$, gap, $\Delta E$, $\kappa_2$). See [[reviews/readiness-audit-SR.md]] §9.1–9.2.

#### Chapter 11. Krylov exponentiation and TDVP

**Question.** How is $e^{-\tau\hat H}|\psi\rangle$ approximated when $\hat H$ is an MPO and the state is an MPS, how do 1-site and 2-site TDVP differ, and what does the backward step do in imaginary time?

**Must contain.**

- Hermitian Lanczos exponentiation ($V_k e^{-\tau T_k}V_k^*b$, Gauss-quadrature error bound from Chapter 5) and `ITensorMPS.applyexp` (`maxiter=30`, `tol=1e-12`, **`normcutoff=1e-7`** explained as the Lanczos invariant-subspace norm-breakdown threshold, `ApplyExpInfo` warning).
- **Clean separation of 1-site vs. 2-site TDVP (building on Chapter 8's geometric split):**
  - *1-site TDVP (`nsite=1`):* tangent-space projector $\hat P_T$ onto fixed $\mathcal M_\chi$, **QR** factorisations (fixed $\chi$, zero SVD truncation), and **0-site backward bond evolution** $e^{+\Delta\tau H_{\mathrm{eff}}^{(0)}}$.
  - *2-site TDVP (`nsite=2`):* two-site subspace $V_{i,i+1}$, **truncated SVD** retraction (adaptive $\chi$), and **1-site backward site evolution** $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}$.
- **Reverse step in imaginary time (`reverse_step=true`, `sweep_update.jl:263-330`)**: `time_step = -time_step = +\Delta\tau` undoes the double-counting of overlapping bond updates (explaining why disabling it integrates $N\Delta\tau$ and diverges as $e^{+(N-1)\Delta\tau|E_0|}$) while **exponentially amplifying high-energy forward SVD truncation errors** if truncation occurs.
- Relation to Chapter 6's implicit rational Padé step (polynomial Krylov vs. rational step) and the `ITensorTDVP` environment/version split.

**Worked demonstration.** Two-level Hamiltonian exact `exp` vs. Lanczos $k=2,3$ and `applyexp`; 4/6-site chain comparing 1-site vs. 2-site TDVP against dense `exp(-τH)`, with and without `reverse_step`, and demonstrating truncation amplification under `cutoff`.

**Project anchor.** `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/applyexp.jl`, `solvers/tdvp.jl:55-100`, `solvers/sweep_update.jl:263-330`, `~/.julia/packages/KrylovKit/bEE7W/src/matrixfun/exponentiate.jl`, `test/fig/compare_tdvp.jl`.

**Exit criteria.** A reader can explain Hermitian Lanczos exponential bounds, distinguish 1-site (QR) from 2-site (SVD) TDVP cleanly, explain both the over-integration divergence without `reverse_step` and the truncation-error amplification of $e^{+\Delta\tau H_{\mathrm{eff}}}$, and interpret `normcutoff`.

**SR audit status (`PASSED`, 2026-11-26, renumbered from Ch. 10).** Rewritten cleanly (`11-krylov-exponentiation.md`, Eqs. (1)–(7), Algorithm 11.1) with expanded `checks/11-tdvp.jl` and transcript `checks/output/11-tdvp.txt`: adds Hochbruck–Lubich bound (Eq. 3) plus two-level and $N=4$ checks, cleanly separates 1-site QR (`nsite=1`, 0-site backward) from 2-site SVD (`nsite=2`, 1-site backward), preserves the §3 reverse-step table while deriving both over-integration ($e^{+(N-1)\Delta\tau|E_0|}$) and forward-truncation amplification ($\|e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}\delta\psi_{\mathrm{trunc}}\|_2 \le e^{+\Delta\tau\lambda_{\max}}\|\delta\psi_{\mathrm{trunc}}\|_2$), documents `applyexp` `normcutoff=1e-7`, and benchmarks 1-site vs. 2-site TDVP under `cutoff`. See [[reviews/readiness-audit-SR.md]] §10.1–10.2.

#### Chapter 12. Synthesis

**Question.** Which solver should be used when, with what cost model, error budget, convergence protocol, and failure-mode diagnosis?

**Must contain.**

- **Three-path decision table keyed to Table 2.4**: trapezoid (`[1/1]` Padé, HPD), Gauss–Legendre stage (`[p/p]` Padé, non-normal), and TDVP/Krylov exponentiation — Krylov solver, tolerance semantics, truncation entry point, and shift/stability rules.
- **Explicit cost models**: dense flops ($O(N^3)$); MPS two-site sweeps $O\bigl(N_{\mathrm{sw}} N_{\mathrm{bond}} m_K (D_H+1) (r_{\mathrm{mode}} \chi_{\mathrm{state}})^3\bigr)$ (inheriting Chapter 8); and Krylov exponentiation/TDVP matvec counts.
- **Complete error-budget model** (comparing $\Delta\tau=0.1$ and $1.0$): time-discretisation / stiff-mode $R_s(z)$ error, pre-solve RHS truncation vs. post-solve endpoint $h\Delta E$ amplification, local Krylov tolerance, sweep termination, and SVD bond truncation ($\sqrt{\texttt{cutoff}}$).
- **Failure-mode matrix** (symptom → diagnostic → cause → fix): silent local non-convergence, unsafe shift $s\ge E_0+1/c$, `cutoff`/`gmres_tol` mismatch, stale projection cache, gauge drift, stage star-topology $c_0$ misalignment, stiff artificial UV entanglement lockup, GMRES restart stagnation, and TDVP reverse-step amplification.
- **Three-pillar convergence & falsification protocol**: certify runs via (i) unsaturated bond headroom ($\chi_{\mathrm{stage}}<\texttt{maxdim}$), (ii) truncation-floor tightening (`cutoff` $10^{-10}\to 10^{-14}$), and (iii) energy variance $\sigma_H^2$ alongside direct global residuals and local GMRES residuals — never $\Delta E$ alone.
- Evidence-anchored recommendations tied directly to Chapters 6–11 experiments.

**Worked demonstration.** Unified 6-site Heisenberg benchmark through all three paths (trapezoid `[1/1]`, stage `[p/p]`, and TDVP) at $\Delta\tau=0.1$ and $1.0$, reporting state error, energy error, direct residual, matvecs, and wall time in `checks/12-synthesis.jl`.

**Project anchor.** All Part II–III chapters and `checks/` outputs; `docs/benchmarks_paper_L100.md`.

**Exit criteria.** A reader can choose a solver path from the Table 2.4 decision table, justify it with quantitative cost and error-budget formulas, apply the three-pillar convergence protocol, and diagnose any failure mode.

**SR audit status (`PASSED`, 2026-11-26, renumbered from Ch. 11).** Expanded cleanly (`12-synthesis.md`, Eqs. (1)–(4)) with new `checks/12-synthesis.jl` and transcript `checks/output/12-synthesis.txt`: adds the Table 2.4 three-path decision table, 10-row failure-mode matrix, $\Delta\tau=0.1$ vs. $1.0$ complete error budget, explicit cost models (inheriting Ch. 8 Eq. (11)), unified 6-site Heisenberg three-path benchmark, three-pillar convergence verification protocol, and evidence-anchored conditional recommendations. See [[reviews/readiness-audit-SR.md]] §11.1–11.2.

---

## 5. Editorial contract

### 5.1 Formula first

Every chapter opens with the object and the equation, not with code. A derivation must show the step that is easy to get wrong: the sign in the Householder reflector, the conjugation in $R=Q^*A$, the transpose versus conjugate transpose in the SVD, the shift in the trapezoid system, the projection in the local problem, the sign of the backward TDVP step. Key results are boxed in a `> [!important]` callout, with the derivation immediately before the box. Display equations are numbered with `\tag{n}` and referenced as "Eq. (n)" within the chapter.

Dimensions are part of the formula. Write $A\in\mathbb C^{m\times n}$, $Q\in\mathbb C^{m\times n}$, $R\in\mathbb C^{n\times n}$, and state the shape of every intermediate object. A formula that is only dimensionally consistent after a silent reshape is not finished.

**Length is a consequence, not a target.** No chapter, section or paragraph carries a line or word budget. What is enforceable is continuity: every symbol defined before it is used, every step that a reader could not reconstruct written out, no repetition of material another chapter owns. A chapter that grows because a step needed spelling out is correct; one that grows because it restates Chapter 4 is not.

### 5.2 One worked matrix example per chapter

Each chapter must contain at least one example with explicit numbers that a reader can check by hand or with a short script. The example should expose the mechanism, not just confirm the theorem:

- QR/Householder (Ch. 1): the $3\times3$ example with exact rational entries.
- SVD (Ch. 2): a rank-deficient matrix, a truncated approximation, heavy-tail $S_1$ vs. $S_\alpha$ Rényi bound, and the weight-versus-amplitude conversion.
- Conditioning (Ch. 3): a $2\times2$ tunable gap, Hilbert / Jordan $\Lambda_\varepsilon(A)$, and the 4-site energy-form residual cancellation.
- Hermitian (Ch. 4): a matrix with a known spectrum and a degeneracy, $k$-dim interlacing and isometric $\kappa$-preservation on a dense $N=4$ matrix, and shift-and-invert convergence.
- Krylov (Ch. 5): a non-normal $3\times3$ with GMRES residual polynomials, its symmetrisation for Lanczos/CG, and a two-level $e^{-z}$ quadrature check.
- Time stepping (Ch. 6): a two-level Hamiltonian comparing trapezoid, Heun, and $p=2$ stage amplification over $c\lambda\in[0,50]$, plus four-shift dominance.
- Stage systems (Ch. 7): dense $N=4$ `GMRES(A)` vs. `GMRES(A^*A)`, $(V,S)$ vs. $\tilde S=V^{-1}S$ and $B^{1/2}$ coercivity, Real Schur $Z,T$, and `:quadrature` vs. `:modal` endpoint amplification.
- MPS geometry (Ch. 8): a 4-site local problem written as a dense matrix with interlacing/$\kappa$ and gauge-breaking pencil inflation, plus $N=4\dots 20$ entanglement scaling and `QN()` stage pruning.
- DMRG `linsolve` (Ch. 9): a 6-site chain with direct residual history, `krylovdim=2` silent non-convergence, HPD CG vs. GMRES, and $N=4,6$ stage MPS sweeps comparing `:euler` vs. `:auto` and `:quadrature` vs. `:modal`.
- Eigensolvers (Ch. 10): dense versus DMRG on 4–12 sites, variance floor, plus the $N=16, 20$ $S^z=0$ sparse Lanczos reference tier.
- Exponentiation (Ch. 11): a two-level system, and a 4/6-site chain comparing 1-site vs. 2-site TDVP with and without `reverse_step`.
- Synthesis (Ch. 12): unified 6-site Heisenberg three-path benchmark (trapezoid, stage, and TDVP) at $\Delta\tau=0.1$ and $1.0$.

Numerical results must state the arithmetic (exact rational, double precision, or MPS truncation) and the tolerance. A result that depends on a random initial guess must be reproducible with a seed, and the seed must be in the `checks/` script, not only in the prose.

### 5.3 Figures

Figures from Trefethen–Bau may be copied when the book's figure is the clearest statement of the geometry. Store them in `docs/figures/`, give the file a descriptive name, and caption them with the source ("Reproduced from Trefethen–Bau, Fig. 10.1"). Do not crop out axis labels. Prefer a redrawn vector figure when the book's labels must change or when the figure shows a numerical experiment.

**Rights.** The reproductions are for private study. If this vault is shared, the Trefethen–Bau figures must be replaced by redrawn versions or permission must be obtained; the notes must not be published with the scans. Record this in the `README.md` when it matters.

Every figure must be referenced in the prose and must earn its place: a figure that only repeats an equation is removed.

### 5.4 Claims and citations

- Book results: cite the lecture and equation number (e.g. "Trefethen–Bau, Lecture 10, Eq. (10.5)").
- Standard references: Golub–Van Loan for algorithms, LAPACK for implementations, Higham for backward error, Saad and Liesen–Strakoš for Krylov.
- Package claims: cite the file and line range in the installed package, with the version. Example: `ITensorMPS 0.4.2, src/solvers/linsolve.jl:1-13`.
- Source-project claims: cite the file and line range in `/Users/kvasaari/Documents/code_projects/imaginary_time_evo`.
- Do not write "the code is backward stable" without the theorem's hypotheses and the norm. Do not write "GMRES converges" without the norm, the space, and whether the bound is for normal or non-normal operators.

### 5.5 Measurement rules

These rules exist because the source stack invites three specific mistakes.

1. **Form residuals directly.** Compute $b-Ax$ (with the MPO, or the dense matrix in prototypes) and take the norm. Do **not** evaluate $\langle x|A^2|x\rangle-2\operatorname{Re}\langle b|Ax\rangle+\|b\|^2$: the subtraction cancels at $\sqrt{\varepsilon}\|b\|$, and the expression returns zero for states whose true residual is $10^{-9}$ (verified on a 4-site chain; see Chapter 3). The same rule governs the energy variance $\langle H^2\rangle-\langle H\rangle^2$ in Chapter 10.
2. **State the tolerance semantics every time.** KrylovKit's `tol` is an absolute residual; `cutoff` is a relative discarded weight; `eigsolve_tol` is a local absolute tolerance inside a sweep. A sentence that compares two of these numbers without converting them is a defect.
3. **Report the reported and the recomputed quantity separately.** The recursively updated GMRES residual and the true residual $b-Ax_k$ can differ by orders of magnitude; so can `maxtruncerr` and the norm of the state error. Both numbers go in the text when the claim depends on the difference.

### 5.6 Numerical checks and `checks/`

Each chapter with a numerical claim ends with a "Checks" block: a short script name and the output it produced. The scripts live in `checks/` **inside the vault**, with `checks/Project.toml` and `checks/Manifest.toml` pinning the environment used (the source project's, by path or by the same versions), and each script writes its output to `checks/output/NN-slug.txt`. A check that cannot be rerun from the vault is not a check.

- Dense checks use $N\le12$; MPS checks use small bond dimensions and a known dense reference; the second tier ($N=16,20$, Chapter 10) uses the sparse $S^z=0$ sector.
- Record Julia and package versions in `checks/README.md` once, not in every chapter.
- Gate IV requires the `checks/output/` files to be current with the chapter text; the diff is part of the final read.

### 5.7 Voice

Direct, technical, and concrete. Define a symbol at first use. Prefer "the residual is $10^{-12}$" to "the solver performs well". When two algorithms share a name ("DMRG" for the eigensolver and for the linear solver), say which one is meant. Keep the source project's physics in the background: the review is about the numerical linear algebra, not about the phase diagram. State the operator class (Table 2.4) at the start of every numerical claim.

---

## 6. Obsidian and repository conventions

### 6.1 Frontmatter

Every note starts with:

```yaml
---
title: "..."
tags:
  - numerical-linear-algebra
  - review/part-i   # or review/part-ii, review/part-iii
source: "..."
status: draft       # planned | draft | review | final
sr: pending         # pending | needs-rewrite | needs-expansion | light-polish | passed
series: "Numerical linear algebra review"
part: "I"           # or "II", "III"
chapters: "3"       # the chapter number(s) in this note
---
```

`status` and `sr` are the **Single Source of Truth** in each chapter's YAML frontmatter. Running `python3 checks/check_links.py --sync` propagates both fields automatically into `000_Index_MOC.md` and `README.md`. A note may be `draft` while the project is active. The seed note is `chapters: "1"` after this revision.

### 6.2 Files and links

- Chapter files: `docs/NN-slug.md`, two-digit number, lowercase slug, in the order of the §3 table.
- Internal links: vault-relative wikilinks, e.g. `[[docs/02-svd.md]]` or `[[PROJECT.md]]`. The archived planning reviews `Eva1` and `Eva2` are summarised in `reviews/archive/CHANGELOG.md`.
- External links to the source project: relative Markdown links, e.g. `[docs/trapezoid.md](../../imaginary_time_evo/docs/trapezoid.md)`. Do not create wikilinks to files outside this vault; they will not resolve.
- Figures: `docs/figures/descriptive-name.png`, embedded with a relative path `![caption](figures/descriptive-name.png)`.
- Checks: `checks/NN-slug.jl` and `checks/output/NN-slug.txt`, with the number of the chapter they support.
- One canonical note per topic. If a topic is already covered in the source project's `docs/`, link to it instead of copying it.
- Every note must be reachable from `000_Index_MOC.md` and from at least one neighbouring chapter.

### 6.3 The MOC

`000_Index_MOC.md` is the hub. Chapter status columns in `000_Index_MOC.md` and `README.md` are generated exclusively from each chapter's YAML frontmatter via `python3 checks/check_links.py --sync --ca` (see `AGENTS.md`). When adding a new chapter, register its row in §2–§4 of `000_Index_MOC.md`, add reciprocal neighbour links, and run `--sync`.

### 6.4 Equation numbering and naming

Equation tags are local to a chapter and restart at (1). When referring to a result from another chapter, cite the chapter and the tag ("Chapter 4, Eq. (12)"). The plan's own equations are numbered (1)–(12) and are cited by number throughout this file. Name the important objects once and keep the name: "the shifted system", "the local problem", "the projected right-hand side", "the stage block".

---

## 7. Source-project map

| Source path | What it shows | Chapter |
|---|---|---|
| `src/trapezoid.jl:1-40` | Module overview; the four-step trapezoid algorithm; the reference to Zima et al. | 6 |
| `src/trapezoid.jl:54-144` | `trapezoid_rhs` / `_trapezoid_rhs_with_norm`: MPO–MPS apply, sum, truncation; QN fallback | 6, 7, 8 |
| `src/trapezoid.jl:150-251` | `trapezoid_step`: coefficients, `init_guess` (`:auto`/`:state`/`:rhs`), `linsolve` call, defaults, post-processing | 6, 7, 9 |
| `src/heun.jl:1-121` | Explicit second-order Heun stepper; $R_{\mathrm{Heun}}(z)=1-z+z^2/2$ stability limit | 6 |
| `src/spectral.jl:1-86` | Stage formulation; $(V,S)$ and $V^{-1}$-preconditioned `S_leg`; zero-charge `QN()` support | 6, 7, 8 |
| `src/spectral.jl:100-164` | `gauss_legendre(p)` & `spectral_rule(p)`: Golub–Welsch nodes, $V$, $S$, and `S_leg = V \ S` | 6, 7 |
| `src/spectral.jl:182-262` | `combined_mpo`: Kronecker-sum stage MPO with zero-charge `QN()` identity channels | 7, 8 |
| `src/spectral.jl:303-376` | `_modal_endpoint`, `_resolve_init_mode` (`:auto`/`:rhs`/`:damped`), `_use_modal_endpoint` | 7, 9 |
| `src/spectral.jl:406-445` | `_solve_stage_system`: `gmres_tol`, `tol_sweep1`, optional `nsweeps_1site` polish | 7, 9 |
| `src/spectral.jl:455-637` | `spectral_step`: `solver=:coupled` vs. `:schur`, `endpoint=:quadrature`/`:modal`/`:auto`, zero-charge `QN()` stage index (`545`) | 7, 8, 9 |
| `docs/trapezoid.md` | Project-specific derivation of (2)–(4); solver settings; §6 shift update (9) | 6, 7, 9 |
| `docs/spectral.md` | Stage matrices, $\tilde S=V^{-1}S$, Option 2 vs. `:schur` vs. `:modal` endpoints | 6, 7, 8, 9 |
| `docs/benchmarks_paper_L100.md` | $L=100$ cluster benchmarks (`:auto` init, `:modal` endpoint, `:schur` falsification) | 7, 8, 9, 12 |
| `ref/custom_linsolver.md` | Handwritten two-site DMRG solver; local operator, GMRES, SVD split | 5, 9 |
| `ref/custom_linsolver.jl` | Reference implementation of the sweep | 9 |
| `ref/custom_linsolver.md` (§11) | Equivalence of the handwritten and delegated solvers | 9 |
| `test/mps_bench/trapezoid_heisenberg.jl` | Trapezoid benchmark; exact comparison | 9, 12 |
| `test/fig/compare_heisenberg.jl` | Trapezoid versus spectral; fixed `shift = E0` | 6, 12 |
| `test/fig/compare_exact.jl` | KrylovKit `exponentiate`/`eigsolve` against dense | 10, 11 |
| `test/fig/compare_tdvp.jl` | TDVP versus exact | 11 |
| `Manifest.toml` | Pinned versions: ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4 | all |

Package source paths (read-only references):

- `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/linsolve.jl` (updater, docstring, coefficient form)
- `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/reducedlinearproblem.jl`
- `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/alternating_update.jl`
- `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/sweep_update.jl` (both `region_update!` methods)
- `~/.julia/packages/ITensorMPS/Ebt09/src/dmrg.jl` (the exported eigensolver)
- `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/applyexp.jl`
- `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/tdvp.jl`
- `~/.julia/packages/ITensorMPS/Ebt09/src/abstractmps.jl:1609-1659` (`orthogonalize!`)
- `~/.julia/packages/KrylovKit/bEE7W/src/linsolve/linsolve.jl` (dispatch and tolerance semantics)
- `~/.julia/packages/KrylovKit/bEE7W/src/linsolve/gmres.jl`
- `~/.julia/packages/KrylovKit/bEE7W/src/eigsolve/lanczos.jl`
- `~/.julia/packages/KrylovKit/bEE7W/src/matrixfun/exponentiate.jl`
- `~/.julia/packages/ITensors/rRwEF/src/tensor_operations/matrix_decomposition.jl:572-589,761-877` (`factorize`, `factorize_qr`)
- `~/.julia/packages/ITensors/rRwEF/NDTensors/src/linearalgebra/linearalgebra.jl` (SVD algorithm fallback)
- `~/.julia/packages/ITensors/rRwEF/NDTensors/src/lib/RankFactorization/src/truncate_spectrum.jl` (the `cutoff` semantics)

The package hash directories (`Ebt09`, `bEE7W`, `rRwEF`) are version-specific. If the manifest is updated, re-resolve these paths and update the citations.

### 7.1 Defaults at a glance

Every number the chapters quote comes from this table, with its file and line. When a default changes, the table and the affected chapters change together.

| Parameter | Value | Where | Semantics |
|---|---|---|---|
| `cutoff` | `1e-10` | `src/trapezoid.jl:191`, `src/spectral.jl:504` | relative discarded weight; amplitude $\sim10^{-5}$ |
| `maxdim` | `200` | `src/trapezoid.jl:190`, `src/spectral.jl:503` | bond-dimension cap |
| `nsweeps` | `1` (trapezoid), `4` (spectral; snapshot was `10`) | `src/trapezoid.jl:192`, `src/spectral.jl:505` | max alternating sweeps |
| `krylovdim` | `10` (trapezoid), `20` (spectral; snapshot was `30`) | `src/trapezoid.jl:193`, `src/spectral.jl:507` | local Arnoldi dimension |
| `gmres_maxiter` | `1` | `src/trapezoid.jl:194`, `src/spectral.jl:508` | restarts for GMRES; multiplier on `krylovdim` for CG |
| `gmres_tol` | `1e-12` | `src/trapezoid.jl:195`, `src/spectral.jl:509` | absolute residual, local (snapshot stage `tol` was hard-coded at `:340`) |
| `init_guess` | `:auto` | `src/trapezoid.jl:198`, `src/spectral.jl:511` | stiffness-guarded initial guess (`:euler`/`:rhs`/`:damped`) |
| `endpoint` / `solver` | `:quadrature` (`:modal`/`:auto`), `:coupled` (`:schur`) | `src/spectral.jl:512-513` | stage endpoint reconstruction and linear-solver mode |
| `shift` | `0.0` | both | spectral shift $s$ |
| `normalize_state` | `false` | both | METTS normalisation (9) |
| `applyexp` | `maxiter=30`, `tol=1e-12`, `normcutoff=1e-7` | `solvers/applyexp.jl:33-43` | Lanczos exponential |
| `dmrg` eigensolver | `eigsolve_tol=1e-14`, `krylovdim=3`, `maxiter=1`, `:SR`, `ishermitian=true` | ITensorMPS `dmrg.jl:166-172` | local Rayleigh–Ritz |
| `tdvp` | `updater_backend="exponentiate"`, `reverse_step=true` | `solvers/tdvp.jl:72-95` | projector splitting |
| KrylovKit `linsolve` default | `max(atol, rtol*‖b‖)`, `rtol=atol` from `KrylovDefaults` | KrylovKit `linsolve.jl:50-66` | overridden whenever `tol` is passed |
| SVD algorithm | `divide_and_conquer`, fallback `qr_iteration`, then `recursive` | `linearalgebra.jl:91-100` | `recursive` squares $\kappa$ |

---

## 8. Verified source-stack baseline

Workflow, role routing, and revision gates live in `AGENTS.md`; canonical chapter statuses (`status` and `sr`) live in `docs/NN-*.md` YAML frontmatter and sync into `000_Index_MOC.md` and `README.md` via `python3 checks/check_links.py --sync --ca`.

**Verified source-stack facts** (reproduce via `checks/` when quoted):

- The trapezoid matrix is HPD with $\kappa_2=1+c\,\Delta E$ exactly; $\Delta E/N=0.59$–$0.66$ for $N=4$–$12$, with $\lambda_{\max}=(N-1)/4$ exact (Chapters 3 and 6).
- Safe shift: HPD iff $s<E_0+1/c$; $|g|\le1$ iff $s\le E_0$; the Rayleigh-quotient update is $\ge E_0$ by construction, so the second condition always fails under METTS (Chapter 6).
- The stage blocks $M(\lambda)$ have complex eigenvalues for all tested $p$; $V,S$ are non-normal; $\kappa(SV^{-1})$ and $\max|U^{-1}\mathbf 1|$ reproduce the source's table; the symmetrised stage system is indefinite in the coefficient basis and coercive under $B^{1/2}$ node scaling (Chapter 7).
- The energy-form residual returns exactly 0.0 where the direct residual is $1.37\times10^{-16}$ and still 0.0 at a direct residual of $1.07\times10^{-9}$ (Chapter 3, §5).
- `info.converged` from the local `linsolve` is never inspected; KrylovKit 0.10.4 has no MINRES and selects CG only with `isposdef=true` (Chapters 5 and 9).
- Current `src/spectral.jl:455-637` applies $V^{-1}$ preconditioning (`S_leg = V \ S`), supports zero-charge `QN()` stage indices, and adds `:auto` init and `:modal` endpoint options; `docs/benchmarks_paper_L100.md` falsified `:schur` under compressed MPS due to $O(c\Delta E)$ back-substitution amplification (Chapters 7–9).
- The library's one-site TDVP backward step uses `time_step = -time_step`, which is growth in imaginary time; disabling `reverse_step` diverges exponentially (Chapter 11).

---

## 10. Decisions

1. **Chapter numbering and three-part architecture.** Twelve chapters across three parts (Part I: Matrix Foundations 1–5, swapping Conditioning ahead of Hermitian eigenproblems; Part II: Operator Generators 6–7, splitting time-stepping Padé/safe-shift theory from non-normal stage systems; Part III: Tensor-Network Solvers 8–12, centred on the Chapter 8 MPS/MPO geometry hub). Future physical-model stress tests enter as Part IV (§3.3).
2. **Operator-class spine.** Table 2.4 governs every numerical claim. A claim that does not name its row is a defect.
3. **SVD depth.** Golub–Kahan at the level of "what LAPACK does"; the perturbation section, Eckart–Young scope, and pure-matrix $\alpha<1$ Rényi rank-truncation bound are mandatory (Chapter 2); ITensorMPS sweep code audits live in Chapter 8.
4. **Eigen non-Hermitian depth.** One section in Chapter 4 (Schur/Jordan/ Bauer–Fike connecting to Chapter 3's $\Lambda_\varepsilon(A)$), plus the stage-block analysis in Chapter 7. No non-Hermitian solver chapter.
5. **Davidson.** One paragraph in Chapter 10, no section, because there is no code anchor.
6. **Gauss–Legendre placement & snapshot reconciliation.** Discrete Padé and safe-shift theory live in Chapter 6; the non-normal stage operator, both the unpreconditioned $(V,S)$ formulation (with snapshot defaults) and current `src/spectral.jl`'s $\tilde S=V^{-1}S$ mode-basis preconditioning, Option 2, Real Schur, and `:modal` endpoints live in Chapter 7.
7. **Heun.** Contrast inside Chapter 6 (`src/heun.jl`); no standalone chapter.
8. **TDVP version split.** Treat the algorithm and the library path in Chapter 11 (separating 1-site QR vs. 2-site SVD TDVP cleanly); flag `ITensorTDVP` and the ITensors 0.6.23 pin; no version reconciliation.
9. **Code execution and reproducibility.** Use the source project's Julia 1.13.2 environment; add no dependencies to the source project. Vault-side checks live in `checks/` with their own `Project.toml`/`Manifest.toml` and captured `output/`. External $L=100$ cluster benchmarks from `docs/benchmarks_paper_L100.md` are cited explicitly as external source data alongside small-$N$ vault checks.
10. **Second tier.** Default `checks/10-eigensolvers.jl` regression runs $N=16, 20$ in the $S^z=0$ sector ($\dim\le 1.85\times 10^5$, bounded RSS and runtime); $N=24$ ($\dim=2.7\times 10^6$) is restricted to offline or pure matrix-free bit-op checks so default `checks/` stays fast.
11. **Recommendations are conditional.** "Enable CG on the HPD path" and stage-solver adjustments are recommendations only if the Chapter 9 experiments support them; otherwise they are reported as open.
12. **Figure rights.** Private use now; redraw or obtain permission before any sharing (see §5.3).

---

## 11. References

- L. N. Trefethen and D. Bau III, *Numerical Linear Algebra*, SIAM, 1997. Lectures 6–11, 16–19.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002.
- Y. Saad, *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM, 2003.
- J. Liesen and Z. Strakoš, *Krylov Subspace Methods: Principles and Analysis*, Oxford University Press, 2013.
- C. C. Paige, M. Rozložník, and Z. Strakoš, "Modified Gram–Schmidt (MGS), least squares, and backward stability of MGS-GMRES", *SIAM J. Matrix Anal. Appl.* 28 (2006) 1–15.
- V. Simoncini and D. B. Szyld, "Recent computational developments in Krylov subspace methods for linear systems", *Numer. Linear Algebra Appl.* 14 (2007) 1–59.
- S. Güttel, "Rational Krylov approximation of matrix functions: Numerical methods and optimal pole selection", *GAMM-Mitt.* 36 (2013) 8–31.
- M. Hochbruck and C. Lubich, "Exponential integrators", *Acta Numerica* 19 (2010) 209–286.
- G. Dahlquist, "A special stability problem for linear multistep methods", *BIT* 3 (1963) 27–43.
- J. C. Butcher, "Implicit Runge–Kutta processes", *Math. Comp.* 18 (1964) 50–64.
- E. Hairer and G. Wanner, *Solving Ordinary Differential Equations II: Stiff and Differential-Algebraic Problems*, 2nd ed., Springer, 1996.
- F. Verstraete and J. I. Cirac, "Matrix product states represent ground states faithfully", *Phys. Rev. B* 73 (2006) 094423.
- N. Schuch, M. M. Wolf, F. Verstraete, and J. I. Cirac, "Entropy scaling and simulability by matrix product states", *Phys. Rev. Lett.* 100 (2008) 030504.
- M. B. Hastings, "An area law for one-dimensional quantum systems", *J. Stat. Mech.* (2007) P08024.
- P. Calabrese and J. Cardy, "Entanglement entropy and quantum field theory", *J. Stat. Mech.* (2004) P06002; "Entanglement entropy and conformal field theory", *J. Phys. A* 42 (2009) 504005.
- M. Holtz, T. Rohwedder, and R. Schneider, "The alternating linear scheme for tensor structured optimization", *Numer. Math.* 125 (2013) 257–297.
- I. V. Oseledets, "Tensor-train decomposition", *SIAM J. Sci. Comput.* 33 (2011) 2295–2317; I. V. Oseledets and S. V. Dolgov, "A new approach to the tensor-train decomposition", *SIAM J. Sci. Comput.* 34 (2012) A3017–A3041.
- U. Schollwöck, "The density-matrix renormalization group in the age of matrix product states", *Ann. Phys.* 326 (2011) 96–192.
- J. Haegeman, C. Lubich, I. Oseledets, B. Vandereycken, and F. Verstraete, "Unifying time evolution and optimization with matrix product states", *Phys. Rev. B* 94 (2016) 165116.
- C. Hubig, I. P. McCulloch, and U. Schollwöck, "Generic construction of efficient matrix product operators", *Phys. Rev. B* 95 (2017) 035129.
- J. P. Zima, E. M. Stoudenmire, S. R. White, O. Parcollet, and J. Kaye, "Fast Tensor Network Imaginary Time Evolution by Implicit Stepping on Logarithmic Grids", arXiv:2606.02930.
- ITensorMPS documentation and source, version 0.4.2.
- KrylovKit documentation and source, version 0.10.4.
- LAPACK `geqrf`, `ormqr`, `gesvd`, `gesdd`, `syevr`; the reference implementations behind the textbook algorithms.

---

## 12. Change log & review archive

See [[reviews/archive/CHANGELOG.md]] for the full chronological changelog and historical disposition of `Eva1` / `Eva2`.

---

*End of plan.*
