# 000_Index_MOC — Numerical Linear Algebra Review

> **Scope.** This vault is a standalone review of the numerical linear algebra behind tensor-network sweep algorithms, in two layers: a project-agnostic **core** (Chapters 1–13, four parts) and **case modules** (Chapters A1–A3 for Case A, the implicit imaginary-time evolution stack in [`imaginary_time_evo`](../imaginary_time_evo/README.md)). Case chapters cite the core; the core does not cite cases. It also contains [[README.md]], executable checks/tests in `checks/`, the restructure plan [[reviews/restructure-plan.md]], and historical records in `reviews/archive/`.
>
> **Restructure in progress.** Steps 1–2 are complete: core Chapters 1–11 are written against the local-problem classes of Chapter 1, §5 and no longer cite Case A. Chapters 12 (non-Abelian symmetry) and 13 (generic synthesis) are drafts; the Chapter 12 check script is pending a Julia run. The former Telum appendices were returned to the source project (its `ref/telum_symmetry_comparison.md`, `docs/telum_migration.md`, and `ref/opsum_mpo_design.md` already contain their content).
>
> **Status.** Canonical chapter state (`status` and `sr`) lives in each `docs/NN-*.md` / `docs/Xn-*.md` YAML frontmatter and is synced automatically into the tables below via `python3 checks/check_links.py --sync --ca`.

## 1. Start here

- [[README.md]] — the short entry point and the current contents table.

**Core**

- [[docs/01-qr-householder.md]] — Chapter 1: QR, Gram–Schmidt, projector $P_j$, Householder reflectors, backward stability, least squares vs. normal equations, and the five local-problem classes (E, L+, L±, L~, X) that organise the review.
- [[docs/02-svd.md]] — Chapter 2: singular values, Eckart–Young and its scope, perturbation bounds, dense multiplet slicing, `ITensors.factorize` dispatch, Rényi vs. von Neumann truncation bounds, and `cutoff` weight-to-amplitude conversion.
- [[docs/03-conditioning.md]] — Chapter 3: induced norms, $\kappa$, backward vs. forward error, attainable accuracy, the energy-form residual floor, tolerance semantics, and $\varepsilon$-pseudospectra.
- [[docs/04-hermitian.md]] — Chapter 4: spectral theorem, Courant–Fischer, subspace interlacing, isometric $\kappa_2(V^*AV)\le\kappa_2(A)$, Rayleigh–Ritz, Céa, power/shift-and-invert iteration, and the non-Hermitian contrast.
- [[docs/05-krylov.md]] — Chapter 5: Arnoldi, MGS-GMRES backward stability (and MGS reorthogonalisation), Lanczos three-term recurrence, CG/MINRES, non-normal bounds, and $f(A)b$.
- [[docs/06-mps-geometry.md]] — Chapter 6: MPS/MPO geometry hub separating $\mathcal{M}_\chi$, 1-site tangent space $T_{|\psi\rangle}\mathcal{M}_\chi$, and two-site enriched subspaces $V_{i,i+1}$, dual-environment recursions, auxiliary-leg Kronecker-sum MPOs, and $c=1$ entanglement scaling.
- [[docs/07-mpo-compression.md]] — Chapter 7: MPO construction via bipartite-cut SVD (`svdMPO` / `qn_svdMPO`), scale-hierarchy dropping, extensive Jordan-block operator Schmidt scaling, Hubig/Parker balanced truncation, and exact minimal bond dimensions.
- [[docs/08-abelian-symmetry.md]] — Chapter 8: Abelian QN data model, directional flux conservation, arrow-guarded contractions and overlap environments, block-sparse SVD and multiplet protection, trivial-charge auxiliary indices, cancellation in compressed MPS sums, and multithreading / `removeqns` pitfalls.
- [[docs/09-eigensolvers.md]] — Chapter 9: DMRG as alternating Rayleigh–Ritz, 3-vector local Lanczos, variance floor vs. direct residual, and the $S^z=0$ sparse Lanczos reference tier ($N=16, 20$).
- [[docs/10-dmrg-linsolve.md]] — Chapter 10: two-site DMRG `linsolve` for classes L+, L± and L~, silent-failure points of the call chain, `krylovdim`/`nsweeps` sizing theory, CG vs. GMRES on class L+, `krylovdim=2` silent stalls, and hybrid 2-site/1-site polishing.
- [[docs/11-krylov-exponentiation.md]] — Chapter 11: Krylov exponentials, `applyexp` / `normcutoff`, separated 1-site (QR) vs. 2-site (SVD) TDVP, reverse-step amplification, and tangent-space splitting stiffness.
- [[docs/12-nonabelian-symmetry.md]] — Chapter 12 (draft): Schur and Wigner–Eckart reduced blocks, the $d_q$-weighted metric and the non-Hermitian local operator in stored coordinates, multiplet truncation, non-Abelian MPO channels, environments, and what changes in eig/linsolve/TDVP.
- [[docs/13-synthesis.md]] — Chapter 13 (draft): five principles, class-to-solver table, tolerance order, error-budget template, eleven silent failure modes, certification, and the case-module interface card.

**Case A — implicit imaginary-time evolution**

- [[docs/A1-time-stepping.md]] — Chapter A1: sliding low-pass filter, logarithmic panel grids, explicit RK wall, trapezoid $[1/1]$ and Gauss–Legendre $[p/p]$ Padé, and the dominance-based safe-shift window.
- [[docs/A2-stage-systems.md]] — Chapter A2: non-normal stage systems, exact tridiagonal $\tilde S=V^{-1}S$, $W$-metric vs. Euclidean coercivity, stage normal equations, Real Schur vs. Multi-MPS block sweeps vs. coupled solves, and `:quadrature` / `:hw` / `:modal` / Radau IIA endpoints, packing the stages into one MPS, stage-sweep sizing, and endpoint behaviour under `maxdim` saturation.
- [[docs/A3-synthesis.md]] — Chapter A3: three-path solver-selection decision table, fourteen-mode failure matrix, corrected cost models, five-part error budget, convergence protocol, the unified 6-site benchmark, production call-site settings, and the white-box reference solver.

**Reading paths.** Core: Part I → Part II → Part III → Part IV, in chapter order. Case A: [[docs/A1-time-stepping.md]] → [[docs/A2-stage-systems.md]] → [[docs/A3-synthesis.md]], pulling in core chapters as they are cited.

## 2. Part I — Matrix foundations

The goal of Part I is a self-contained working vocabulary on fixed finite-dimensional spaces $\mathbb C^n$: what each factorization or projection guarantees, what it costs, and what error it makes, arranged as a strictly forward dependency chain.

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 1. QR and Householder | [[docs/01-qr-householder.md]] | final | How does a matrix become an orthonormal basis times a triangular matrix, and how is that computed stably? |
| 2. Singular value decomposition | [[docs/02-svd.md]] | final | What are the invariant directions and gains, how is a matrix truncated optimally, why does multiplet slicing amplify roundoff, and how does `factorize` dispatch? |
| 3. Conditioning, stability, and attainable accuracy | [[docs/03-conditioning.md]] | final | When is a solve accurate, what do norms and $\varepsilon$-pseudospectra measure, and how small a residual can be measured? |
| 4. Hermitian eigenproblems and variational projection | [[docs/04-hermitian.md]] | final | What does the variational principle guarantee, and when does an isometric projection preserve $\kappa$? |
| 5. Krylov subspaces and $f(A)b$ | [[docs/05-krylov.md]] | final | What is the one Krylov approximation principle behind GMRES, CG, Lanczos, and exponential integrators? |

## 3. Part II — Tensor-network structure

Part II builds the representation-level foundations: canonical geometry and entanglement (Chapter 6), symbolic-to-low-rank MPO compilation (Chapter 7), and Abelian block-sparse symmetry algebra (Chapter 8).

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 6. MPS/MPO geometry: gauge, subspaces, and entanglement | [[docs/06-mps-geometry.md]] | final | How do gauge, 1-site tangent vs. 2-site enriched subspaces, contractions, auxiliary legs, and $c=1$ entanglement govern cost and rank? |
| 7. MPO construction as low-rank operator compression | [[docs/07-mpo-compression.md]] | final | How do `svdMPO` and `qn_svdMPO` compress Hamiltonians via bipartite SVD, where do scale traps and Jordan blocks enter, and what are exact minimal ranks? |
| 8. Abelian symmetry protection and block-sparse linear algebra | [[docs/08-abelian-symmetry.md]] | final | How do QN flux conservation, arrow algebra, block-sparse SVD, cancellation in `densitymatrix` sums, and QN threading govern correctness and performance? |

## 4. Part III — Sweep solvers

Part III runs the three sweep solvers in increasing generality: the variational eigensolver (Chapter 9), the sweep linear solver (Chapter 10), and Krylov exponentiation with TDVP (Chapter 11). Chapter 12 (planned) lifts the stack to non-Abelian symmetry.

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 9. Eigensolvers | [[docs/09-eigensolvers.md]] | final | How do Lanczos and DMRG find ground states, and how do they compare against sparse $S^z=0$ references? |
| 10. Two-site DMRG `linsolve` | [[docs/10-dmrg-linsolve.md]] | final | How do sweeps, `krylovdim`/`nsweeps` sizing, local CG vs. GMRES, and hybrid 1-site polishing behave on each linear-system class? |
| 11. Krylov exponentiation and TDVP | [[docs/11-krylov-exponentiation.md]] | final | How do `applyexp`, 1-site (QR) vs. 2-site (SVD) TDVP, reverse-step amplification, and tangent-splitting stiffness work without forming a global matrix? |
| 12. Non-Abelian symmetry: lifting the sweep stack | [[docs/12-nonabelian-symmetry.md]] | pending SR | What changes in storage, metric, truncation, MPO construction, environments, and eig/linsolve/TDVP when Abelian QN blocks become Wigner–Eckart reduced tensors? |

## 5. Part IV — Synthesis

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 13. Synthesis: local-problem classes, tolerances, and failure modes | [[docs/13-synthesis.md]] | pending SR | Which solver fits which local-problem class, with what tolerance hierarchy, error-budget template, and generic failure modes? |

## 6. Case A — Implicit imaginary-time evolution (`imaginary_time_evo`)

Case A applies the core to the implicit imaginary-time steppers of the source project: the trapezoid and Gauss–Legendre step operators (Chapters A1–A2) and the three-path synthesis of the production stack (Chapter A3).

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| A1. Implicit time stepping, Padé stability, and safe shifts | [[docs/A1-time-stepping.md]] | final | Why do logarithmic grids force implicit stepping, how do Padé propagators contrast with explicit RK, and where is the safe-shift window? |
| A2. Non-normal stage systems, preconditioning, and reconstruction | [[docs/A2-stage-systems.md]] | final | Why is $\tilde S=V^{-1}S$ tridiagonal yet Euclidean-indefinite, why do normal equations/`:schur`/Multi-MPS block sweeps fail, and how do `:hw`, `:modal`, and Radau IIA decouple amplification from $L$-damping? |
| A3. Synthesis | [[docs/A3-synthesis.md]] | final | Which solver should be used when, with what cost model, five-part error budget, convergence protocol, and fourteen-mode failure diagnosis? |

The Krylov workflows are written out in Chapter 5 (`Algorithm 5.1`–`5.3`); the shared sweep skeleton begins in Chapter 6 (`Algorithm 6.1`), TDVP in Chapter 11 (`Algorithm 11.1`), and Chapter A3 orders the error budget across all stages.

## 7. Case A source-project anchors

These are the canonical Case A notes and code paths the review cites. The review links to them; it does not duplicate them.

| Source | What it provides | Chapters |
|---|---|---|
| [docs/algorithm_overview.md](../imaginary_time_evo/docs/algorithm_overview.md) | Concise end-to-end design progression overview | all |
| [ref/algorithm_tutorial.md](../imaginary_time_evo/ref/algorithm_tutorial.md) | Top-down pedagogical bottleneck tutorial (companion narrative) | 6, 10, A1, A2, A3 |
| [ref/mps_solvers_and_stiffness.md](../imaginary_time_evo/ref/mps_solvers_and_stiffness.md) | Parameter sizing (`nsweeps`, `krylovdim`), Multi-MPS decoupling, five stiffness traps, $\chi$ dynamics | 6, 8, 10, 11, A2, A3 |
| [ref/custom_linsolver.md](../imaginary_time_evo/ref/custom_linsolver.md) | Handwritten two-site DMRG-GMRES solver, QN overlap arrows, multiplet slicing, delegation equivalence | 2, 5, 8, 10 |
| [ref/itensor_symmetry.md](../imaginary_time_evo/ref/itensor_symmetry.md) | Source-verified `ITensors.jl`/`ITensorMPS.jl` QN protection, `factorize`, threading anti-scaling, `removeqns` | 2, 8 |
| [ref/telum_symmetry_comparison.md](../imaginary_time_evo/ref/telum_symmetry_comparison.md) | Line-by-line `Telum.jl 0.2.0` (`1e3109c`) vs. `ITensors.jl` symmetry internals and 16-dimension matrix | A3 |
| [ref/opsum_mpo_design.md](../imaginary_time_evo/ref/opsum_mpo_design.md) | `svdMPO`/`qn_svdMPO` walkthrough, non-Abelian obstructions, Tier A/B/C MPO feasibility | 7, A3 |
| [docs/trapezoid.md](../imaginary_time_evo/docs/trapezoid.md) | Trapezoid derivation, shifted system, solver settings, §6 shift update, benchmarks | 10, A1, A2, A3 |
| [docs/spectral.md](../imaginary_time_evo/docs/spectral.md) | Gauss–Legendre & Radau IIA stage matrices, $\tilde S=V^{-1}S$, `:hw` / `:modal` / `:schur` variants | 6, 10, A1, A2 |
| [docs/benchmarks_paper_L100.md](../imaginary_time_evo/docs/benchmarks_paper_L100.md) | $L=100$ cluster benchmarks (`:auto` init, `:hw_auto`, `:modal`, Radau IIA, TDVP/Heun) | 6, 8, 10, 11, A2, A3 |
| [docs/telum_migration.md](../imaginary_time_evo/docs/telum_migration.md) | Non-Abelian `Telum.jl` API capability matrix, `TLArray` symmetry rules, porting spec | A3 |
| [src/trapezoid.jl](../imaginary_time_evo/src/trapezoid.jl) | Production trapezoid step, RHS truncation, `init_guess`, and `linsolve` call | 6, 8, 10, A1, A2 |
| [src/heun.jl](../imaginary_time_evo/src/heun.jl) | Explicit second-order Heun stepper used as conditional-stability contrast | A1 |
| [src/spectral.jl](../imaginary_time_evo/src/spectral.jl) | Production Gauss–Legendre stage solve (`_modal_endpoint`, `:schur`, QN stage index) | 6, 7, 8, 10, A1, A2 |
| [AGENTS.md](../imaginary_time_evo/AGENTS.md) | Library-first rule and project conventions | all |

## 8. Governance & archive

| Note | What it is | How to use it |
|---|---|---|
| [[AGENTS.md]] | Project instructions and verification gate | Loaded automatically at session start |
| [[reviews/archive/CHANGELOG.md]] | Full chronological change log and historical disposition of `Eva1` / `Eva2` | Reference archive |
| [[reviews/archive/Cold_Read_Audit.md]] | Archived independent cold read of 2026-11-02 | Archived record; do not edit |

## 9. Maintenance & open research questions

- **Status updates & CI:** edit YAML `status` / `sr` in `docs/NN-*.md` and `docs/Xn-*.md` (Single Source of Truth) and run `bash checks/run_ci.sh` plus `python3 checks/check_links.py --sync --ca`.
- **Open numerical questions:** Chapter A3 records open research questions (no a posteriori estimator, preconditioning in MPS space, the cutoff/amplitude convention, and non-Abelian crossover benchmarks).
