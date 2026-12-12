# 000_Index_MOC — Numerical Linear Algebra Review

> **Scope.** This vault is a standalone numerical-linear-algebra review of the linear solvers, symmetry layers, and MPO builders used in [`imaginary_time_evo`](../imaginary_time_evo/README.md). It contains this MOC, [[README.md]], fourteen verified chapter notes across four parts, two source-verified non-Abelian architecture appendices, executable checks/tests in `checks/`, and historical records in `reviews/archive/`.
>
> **Status.** Canonical chapter state (`status` and `sr`) lives in each `docs/NN-*.md` YAML frontmatter and is synced automatically into the tables below via `python3 checks/check_links.py --sync --ca`.

## 1. Start here

- [[README.md]] — the short entry point and the current contents table.
- [[docs/01-qr-householder.md]] — Chapter 1: QR, Gram–Schmidt, projector $P_j$, Householder reflectors, backward stability, and least squares vs. normal equations.
- [[docs/02-svd.md]] — Chapter 2: singular values, Eckart–Young and its scope, perturbation bounds, dense multiplet slicing, `ITensors.factorize` dispatch, Rényi vs. von Neumann truncation bounds, and `cutoff` weight-to-amplitude conversion.
- [[docs/03-conditioning.md]] — Chapter 3: induced norms, $\kappa$, backward vs. forward error, attainable accuracy, the energy-form residual floor, tolerance semantics, and $\varepsilon$-pseudospectra.
- [[docs/04-hermitian.md]] — Chapter 4: spectral theorem, Courant–Fischer, subspace interlacing, isometric $\kappa_2(V^*AV)\le\kappa_2(A)$, Rayleigh–Ritz, Céa, power/shift-and-invert iteration, and the non-Hermitian contrast.
- [[docs/05-krylov.md]] — Chapter 5: Arnoldi, MGS-GMRES backward stability (and MGS reorthogonalisation), Lanczos three-term recurrence, CG/MINRES, non-normal bounds, and $f(A)b$.
- [[docs/06-time-stepping.md]] — Chapter 6: sliding low-pass filter, logarithmic panel grids, explicit RK wall, trapezoid $[1/1]$ and Gauss–Legendre $[p/p]$ Padé, and the dominance-based safe-shift window.
- [[docs/07-stage-systems.md]] — Chapter 7: non-normal stage systems, exact tridiagonal $\tilde S=V^{-1}S$, $W$-metric vs. Euclidean coercivity, stage normal equations, Real Schur vs. Multi-MPS block sweeps vs. coupled solves, and `:quadrature` / `:hw` / `:modal` / Radau IIA endpoints.
- [[docs/08-mps-geometry.md]] — Chapter 8: MPS/MPO geometry hub separating $\mathcal{M}_\chi$, 1-site tangent space $T_{|\psi\rangle}\mathcal{M}_\chi$, and two-site enriched subspaces $V_{i,i+1}$, dual-environment recursions, block Stage-MPO channels, and physical $c=1$ entanglement scaling.
- [[docs/09-abelian-symmetry.md]] — Chapter 9: Abelian QN data model, directional flux conservation, arrow-guarded contractions and overlap environments, block-sparse SVD and multiplet protection, zero-charge `QN()` Stage-MPO, $c^2$-cancellation trace inflation, and multithreading / `removeqns` pitfalls.
- [[docs/10-mpo-compression.md]] — Chapter 10: MPO construction via bipartite-cut SVD (`svdMPO` / `qn_svdMPO`), scale-hierarchy dropping, extensive Jordan-block operator Schmidt scaling, Hubig/Parker balanced truncation, and exact minimal bond dimensions.
- [[docs/11-dmrg-linsolve.md]] — Chapter 11: two-site DMRG `linsolve`, white-box reference equivalence, `krylovdim`/`nsweeps` sizing theory, HPD CG vs. GMRES, `krylovdim=2` silent stalls, `:hw` / Radau IIA endpoints, hybrid 2-site/1-site polishing, and step-truncation coupling.
- [[docs/12-eigensolvers.md]] — Chapter 12: DMRG as alternating Rayleigh–Ritz, 3-vector local Lanczos, variance floor vs. direct residual, and the $S^z=0$ sparse Lanczos reference tier ($N=16, 20$).
- [[docs/13-krylov-exponentiation.md]] — Chapter 13: Krylov exponentials, `applyexp` / `normcutoff`, separated 1-site (QR) vs. 2-site (SVD) TDVP, reverse-step amplification, and tangent-space splitting stiffness.
- [[docs/14-synthesis.md]] — Chapter 14: three-path solver-selection decision table, fourteen-mode failure matrix, corrected cost models, five-part error budget, convergence protocol, and the unified 6-site benchmark.
- [[docs/appendix-a-telum-symmetry.md]] — Appendix A (Source-Verified Audit & Design Specification): non-Abelian $SU(2)$ Wigner–Eckart compression, `Telum.jl` `TLArray`/`TLIndex`/CGTSVD internals, 16-dimension ITensors comparison, and `VectorInterface` porting rules.
- [[docs/appendix-b-nonabelian-mpo.md]] — Appendix B (Feasibility Specification): four non-Abelian obstructions to `qn_svdMPO`, Tier A site-heterogeneous `oplus` factory, Tier B scalar-SVD `PairOpSum`, and Tier C $k$-body infeasibility boundary.

**Problem-first reading path (bottleneck chain):** readers looking for physical motivation before Part I's matrix theory can follow [[docs/06-time-stepping.md]] (low-pass filter & log grids) → [[docs/07-stage-systems.md]] (tridiagonal $\tilde S$, decoupling, & endpoints) → [[docs/08-mps-geometry.md]] (Stage-MPO & dual environments) → [[docs/09-abelian-symmetry.md]] (QN block-sparsity & `densitymatrix` $c^2$-cancellation) → [[docs/10-mpo-compression.md]] (bipartite-SVD MPO compression) → [[docs/11-dmrg-linsolve.md]] (local sweeps, sizing, & polishing) → [[docs/14-synthesis.md]] (decision & cost models) → [[docs/appendix-a-telum-symmetry.md]] & [[docs/appendix-b-nonabelian-mpo.md]] ($SU(2)$ outlook), consulting Part I (Chapters 1–5) as theorems are invoked.

## 2. Part I — Matrix Foundations

The goal of Part I is a self-contained working vocabulary on fixed finite-dimensional spaces $\mathbb C^n$: what each factorization or projection guarantees, what it costs, and what error it makes, arranged as a strictly forward dependency chain.

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 1. QR and Householder | [[docs/01-qr-householder.md]] | final | How does a matrix become an orthonormal basis times a triangular matrix, and how is that computed stably? |
| 2. Singular value decomposition | [[docs/02-svd.md]] | final | What are the invariant directions and gains, how is a matrix truncated optimally, why does multiplet slicing amplify roundoff, and how does `factorize` dispatch? |
| 3. Conditioning, stability, and attainable accuracy | [[docs/03-conditioning.md]] | final | When is a solve accurate, what do norms and $\varepsilon$-pseudospectra measure, and how small a residual can be measured? |
| 4. Hermitian eigenproblems and variational projection | [[docs/04-hermitian.md]] | final | What does the variational principle guarantee, and when does an isometric projection preserve $\kappa$? |
| 5. Krylov subspaces and $f(A)b$ | [[docs/05-krylov.md]] | final | What is the one Krylov approximation principle behind GMRES, CG, Lanczos, and exponential integrators? |

## 3. Part II — Operator Generators: Time-Stepping & Stage Systems

Part II analyses the representation-independent linear operators generated by imaginary-time discretisation and establishes the two-operator-class spine (synthesised in [[docs/14-synthesis.md]]).

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 6. Implicit time stepping, Padé stability, and safe shifts | [[docs/06-time-stepping.md]] | final | Why do logarithmic grids force implicit stepping, how do Padé propagators contrast with explicit RK, and where is the safe-shift window? |
| 7. Non-normal stage systems, preconditioning, and reconstruction | [[docs/07-stage-systems.md]] | final | Why is $\tilde S=V^{-1}S$ tridiagonal yet Euclidean-indefinite, why do normal equations/`:schur`/Multi-MPS block sweeps fail, and how do `:hw`, `:modal`, and Radau IIA decouple amplification from $L$-damping? |

## 4. Part III — Tensor-Network Structure: Geometry, Symmetry, and Operator Compression

Part III builds the representation-level tensor-network foundations—canonical geometry and entanglement (Chapter 8), Abelian block-sparse symmetry algebra (Chapter 9), and symbolic-to-low-rank MPO compilation (Chapter 10)—before Part IV enters production solvers.

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 8. MPS/MPO geometry: gauge, subspaces, and entanglement | [[docs/08-mps-geometry.md]] | final | How do gauge, 1-site tangent vs. 2-site enriched subspaces, contractions, and $c=1$ / stage entanglement govern cost and rank? |
| 9. Abelian symmetry protection and block-sparse linear algebra | [[docs/09-abelian-symmetry.md]] | final | How do QN flux conservation, arrow algebra, block-sparse SVD, `densitymatrix` $c^2$-cancellation, and QN threading govern correctness and performance? |
| 10. MPO construction as low-rank operator compression | [[docs/10-mpo-compression.md]] | final | How do `svdMPO` and `qn_svdMPO` compress Hamiltonians via bipartite SVD, where do scale traps and Jordan blocks enter, and what are exact minimal ranks? |

## 5. Part IV — Tensor-Network Solvers in Production & Synthesis

Part IV traces all three production solver branches (Chapters 11–13) into the unified synthesis and fourteen-mode failure matrix (Chapter 14), followed by the quarantined non-Abelian `Telum.jl` appendices. Every numerical claim names its operator class.

| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 11. Two-site DMRG `linsolve` | [[docs/11-dmrg-linsolve.md]] | final | How do sweeps, white-box internals, `krylovdim`/`nsweeps` sizing, local CG vs. GMRES, and hybrid 1-site polishing behave on both operator classes? |
| 12. Eigensolvers | [[docs/12-eigensolvers.md]] | final | How do Lanczos and DMRG find ground states, and how do they compare against sparse $S^z=0$ references? |
| 13. Krylov exponentiation and TDVP | [[docs/13-krylov-exponentiation.md]] | final | How do `applyexp`, 1-site (QR) vs. 2-site (SVD) TDVP, reverse-step amplification, and tangent-splitting stiffness work without forming a global matrix? |
| 14. Synthesis | [[docs/14-synthesis.md]] | final | Which solver should be used when, with what cost model, five-part error budget, convergence protocol, and fourteen-mode failure diagnosis? |
| Appendix A: Non-Abelian $SU(2)$ / `Telum.jl` | [[docs/appendix-a-telum-symmetry.md]] | design spec | How does `Telum.jl`'s Wigner–Eckart SoA `TLArray` / `TLIndex` / CGTSVD architecture compare to `ITensors.jl` and support porting (unbenchmarked outlook)? |
| Appendix B: Non-Abelian MPO & `OpSum` | [[docs/appendix-b-nonabelian-mpo.md]] | design spec | Why does Abelian `qn_svdMPO` fail under $SU(2)/SU(N)$, and how do Tier A `oplus` factories and Tier B `PairOpSum` avoid 6j/9j recoupling? |

The Krylov workflows are written out in Chapter 5 (`Algorithm 5.1`–`5.3`); the shared sweep skeleton begins in Chapter 8 (`Algorithm 8.1`), TDVP in Chapter 13 (`Algorithm 13.1`), and Chapter 14 orders the error budget across all stages.

## 6. Source-project anchors

These are the canonical project-specific notes and code paths the review cites. The review links to them; it does not duplicate them.

| Source | What it provides | Chapters |
|---|---|---|
| [docs/algorithm_overview.md](../imaginary_time_evo/docs/algorithm_overview.md) | Concise end-to-end design progression overview | all |
| [ref/algorithm_tutorial.md](../imaginary_time_evo/ref/algorithm_tutorial.md) | Top-down pedagogical bottleneck tutorial (companion narrative) | 6, 7, 8, 11, Appendix A |
| [ref/mps_solvers_and_stiffness.md](../imaginary_time_evo/ref/mps_solvers_and_stiffness.md) | Parameter sizing (`nsweeps`, `krylovdim`), Multi-MPS decoupling, five stiffness traps, $\chi$ dynamics | 7, 8, 9, 11, 13, 14 |
| [ref/custom_linsolver.md](../imaginary_time_evo/ref/custom_linsolver.md) | Handwritten two-site DMRG-GMRES solver, QN overlap arrows, multiplet slicing, delegation equivalence | 2, 5, 9, 11 |
| [ref/itensor_symmetry.md](../imaginary_time_evo/ref/itensor_symmetry.md) | Source-verified `ITensors.jl`/`ITensorMPS.jl` QN protection, `factorize`, threading anti-scaling, `removeqns` | 2, 9 |
| [ref/telum_symmetry_comparison.md](../imaginary_time_evo/ref/telum_symmetry_comparison.md) | Line-by-line `Telum.jl 0.2.0` (`1e3109c`) vs. `ITensors.jl` symmetry internals and 16-dimension matrix | Appendix A |
| [ref/opsum_mpo_design.md](../imaginary_time_evo/ref/opsum_mpo_design.md) | `svdMPO`/`qn_svdMPO` walkthrough, non-Abelian obstructions, Tier A/B/C MPO feasibility | 10, Appendix B |
| [docs/trapezoid.md](../imaginary_time_evo/docs/trapezoid.md) | Trapezoid derivation, shifted system, solver settings, §6 shift update, benchmarks | 6, 7, 11, 14 |
| [docs/spectral.md](../imaginary_time_evo/docs/spectral.md) | Gauss–Legendre & Radau IIA stage matrices, $\tilde S=V^{-1}S$, `:hw` / `:modal` / `:schur` variants | 6, 7, 8, 11 |
| [docs/benchmarks_paper_L100.md](../imaginary_time_evo/docs/benchmarks_paper_L100.md) | $L=100$ cluster benchmarks (`:auto` init, `:hw_auto`, `:modal`, Radau IIA, TDVP/Heun) | 7, 8, 9, 11, 13, 14 |
| [docs/telum_migration.md](../imaginary_time_evo/docs/telum_migration.md) | Non-Abelian `Telum.jl` API capability matrix, `TLArray` symmetry rules, porting spec | Appendix A, Appendix B |
| [src/trapezoid.jl](../imaginary_time_evo/src/trapezoid.jl) | Production trapezoid step, RHS truncation, `init_guess`, and `linsolve` call | 6, 7, 8, 9, 11 |
| [src/heun.jl](../imaginary_time_evo/src/heun.jl) | Explicit second-order Heun stepper used as conditional-stability contrast | 6 |
| [src/spectral.jl](../imaginary_time_evo/src/spectral.jl) | Production Gauss–Legendre stage solve (`_modal_endpoint`, `:schur`, QN stage index) | 6, 7, 8, 9, 10, 11 |
| [AGENTS.md](../imaginary_time_evo/AGENTS.md) | Library-first rule and project conventions | all |

## 7. Governance & archive

| Note | What it is | How to use it |
|---|---|---|
| [[AGENTS.md]] | Project instructions and verification gate | Loaded automatically at session start |
| [[reviews/archive/CHANGELOG.md]] | Full chronological change log and historical disposition of `Eva1` / `Eva2` | Reference archive |
| [[reviews/archive/Cold_Read_Audit.md]] | Archived independent cold read of 2026-11-02 | Archived record; do not edit |

## 8. Maintenance & open research questions

- **Status updates & CI:** edit YAML `status` / `sr` in `docs/NN-*.md` (Single Source of Truth) and run `bash checks/run_ci.sh` plus `python3 checks/check_links.py --sync --ca`.
- **Open numerical questions:** Chapter 14 records open research questions (no a posteriori estimator, preconditioning in MPS space, the cutoff/amplitude convention, and non-Abelian `Telum.jl` crossover benchmarks).
