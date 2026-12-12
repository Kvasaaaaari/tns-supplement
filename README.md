# Numerical Linear Algebra Review

A standalone Obsidian review of the linear-solver, symmetry, and MPO-compression stack used in [`imaginary_time_evo`](../imaginary_time_evo/README.md): implicit trapezoid stepping, Gauss–Legendre collocation, Abelian block-sparse tensor algebra, bipartite-SVD MPO compilation, MPS/MPO projected problems, Krylov/GMRES, two-site DMRG `linsolve`, eigensolvers, and Krylov exponentiation.

The review starts from the numerical-linear-algebra foundations (QR, Householder reflectors, SVD and its perturbation theory, Hermitian eigenproblems and projection, conditioning, Krylov subspaces), analyses the representation-independent time-stepping operators, builds the tensor-network structural foundations (geometry, Abelian QN symmetry, and MPO low-rank compression), and then follows one concrete system through the production solver stack. The aim is not a catalogue of algorithms — each workflow is written down once, where it is first needed — but a traceable account of what each solver guarantees, what it costs, and where it can fail.

The organising distinction of the review is that the source stack generates two linear systems of different character: a Hermitian positive definite trapezoid system and a non-normal Gauss–Legendre stage system. The solver guarantees, the applicable Krylov method, and the failure modes differ between them; see [Chapter 14](docs/14-synthesis.md) for the consolidated comparison table.

## Start here

- **[000_Index_MOC.md](000_Index_MOC.md)** — the map of contents, dual-track reading paths, and note index.
- **[AGENTS.md](AGENTS.md)** — concise project instructions and verification gate.
- `Eva1`, `Eva2` (archived; disposition recorded in [CHANGELOG.md](reviews/archive/CHANGELOG.md#disposition-of-the-review-points-eva1--eva2)) — planning reviews.

### Reading paths

- **Bottom-up NLA reference path (default order):** Chapters 1–5 (matrix and Krylov foundations) → Chapters 6–7 (operator classes) → Chapters 8–10 (MPS/MPO geometry, Abelian QN symmetry, MPO compression) → Chapters 11–14 (production solvers & synthesis) → [Appendix A: $SU(2)$ / `Telum.jl`](docs/appendix-a-telum-symmetry.md) & [Appendix B: Non-Abelian MPO / `OpSum`](docs/appendix-b-nonabelian-mpo.md).
- **Top-down problem-driven path (bottleneck chain):** Start at [Chapter 6, §1](docs/06-time-stepping.md#1-what-a-step-has-to-solve) (sliding low-pass filter, logarithmic panels, explicit RK wall) → [Chapter 7](docs/07-stage-systems.md) (tridiagonal $\tilde S$, decoupling, `:hw` / `:modal` / Radau IIA) → [Chapter 8](docs/08-mps-geometry.md) (Stage-MPO block channels, dual environments, $c=1$ entanglement) → [Chapter 9](docs/09-abelian-symmetry.md) (QN protection, $c^2$-cancellation trace inflation) → [Chapter 10](docs/10-mpo-compression.md) (`svdMPO` / `qn_svdMPO` compression) → [Chapter 11](docs/11-dmrg-linsolve.md) (local sweeps, parameter sizing, & 1-site polish) → [Chapter 14](docs/14-synthesis.md) (three-path decision & cost models) → [Appendix A](docs/appendix-a-telum-symmetry.md) & [Appendix B](docs/appendix-b-nonabelian-mpo.md), pulling back to Chapters 1–5 as theorems are needed. (For a compact problem-first walkthrough, see [`../imaginary_time_evo/ref/algorithm_tutorial.md`](../imaginary_time_evo/ref/algorithm_tutorial.md).)

## Current contents

| Note | What it covers | Status |
|---|---|---|
| [docs/01-qr-householder.md](docs/01-qr-householder.md) | QR, Gram–Schmidt, projector $P_j$, Householder reflectors, backward stability, least squares (Chapter 1) | final |
| [docs/02-svd.md](docs/02-svd.md) | SVD, Eckart–Young, perturbation bounds, multiplet slicing, `factorize` dispatch, Rényi bounds, `cutoff` conversion (Chapter 2) | final |
| [docs/03-conditioning.md](docs/03-conditioning.md) | Norms, condition numbers, backward/forward error, attainable accuracy, pseudospectra (Chapter 3) | final |
| [docs/04-hermitian.md](docs/04-hermitian.md) | Spectral theorem, Courant–Fischer, subspace interlacing, isometric $\kappa$, Rayleigh–Ritz, power/shift-and-invert (Chapter 4) | final |
| [docs/05-krylov.md](docs/05-krylov.md) | Arnoldi, MGS-GMRES stability & reorthogonalisation, Lanczos, CG/MINRES, $f(A)b$ (Chapter 5) | final |
| [docs/06-time-stepping.md](docs/06-time-stepping.md) | Sliding low-pass filter, log-grid panels, explicit RK wall, `[1/1]` & `[p/p]` Padé stability, safe-shift window (Chapter 6) | final |
| [docs/07-stage-systems.md](docs/07-stage-systems.md) | Non-normal stage operator, tridiagonal $\tilde S$, $W$-metric vs. Euclidean coercivity, `:schur` / Multi-MPS sweeps, `:hw` / `:modal` / Radau IIA (Chapter 7) | final |
| [docs/08-mps-geometry.md](docs/08-mps-geometry.md) | MPS/MPO geometry hub, dual-environment recursions, block Stage-MPO channels, $c=1$ entanglement (Chapter 8) | final |
| [docs/09-abelian-symmetry.md](docs/09-abelian-symmetry.md) | Abelian QN flux conservation, arrow algebra, block-sparse SVD, zero-charge Stage-MPO, $c^2$-cancellation trace inflation, threading & `removeqns` pitfalls (Chapter 9) | final |
| [docs/10-mpo-compression.md](docs/10-mpo-compression.md) | Bipartite-cut `svdMPO` / `qn_svdMPO`, scale-hierarchy trap, extensive Jordan-block scaling, Hubig/Parker balanced truncation, minimal ranks (Chapter 10) | final |
| [docs/11-dmrg-linsolve.md](docs/11-dmrg-linsolve.md) | Two-site sweeps, white-box equivalence, `krylovdim`/`nsweeps` sizing, local CG vs. GMRES, `:hw`/`Radau IIA` endpoints, hybrid 1-site polish (Chapter 11) | final |
| [docs/12-eigensolvers.md](docs/12-eigensolvers.md) | Lanczos, DMRG eigensolver, $S^z=0$ sparse reference tier, Davidson contrasted (Chapter 12) | final |
| [docs/13-krylov-exponentiation.md](docs/13-krylov-exponentiation.md) | `applyexp`, Lanczos exponentiation, 1-site vs. 2-site TDVP, reverse-step amplification & tangent-splitting stiffness (Chapter 13) | final |
| [docs/14-synthesis.md](docs/14-synthesis.md) | Three-path decision table, fourteen-mode failure matrix, corrected cost models, five-part error budget, convergence protocol (Chapter 14) | final |
| [docs/appendix-a-telum-symmetry.md](docs/appendix-a-telum-symmetry.md) | Non-Abelian $SU(2)$ Wigner–Eckart compression, `Telum.jl` vs. `ITensors.jl` 16-dimension audit & porting architecture (Appendix A, unbenchmarked outlook) | design spec |
| [docs/appendix-b-nonabelian-mpo.md](docs/appendix-b-nonabelian-mpo.md) | Non-Abelian MPO obstructions & three-tier `OpSum` porting assessment (`build_mpo` / `PairOpSum` / $k$-body boundary) (Appendix B, unbenchmarked outlook) | design spec |

## Source project

The code under review is at [`/Users/kvasaari/Documents/code_projects/imaginary_time_evo`](../imaginary_time_evo). The review links to its method notes and source files rather than duplicating them:

- [docs/algorithm_overview.md](../imaginary_time_evo/docs/algorithm_overview.md) — concise design progression overview.
- [ref/algorithm_tutorial.md](../imaginary_time_evo/ref/algorithm_tutorial.md) — top-down pedagogical bottleneck tutorial.
- [ref/mps_solvers_and_stiffness.md](../imaginary_time_evo/ref/mps_solvers_and_stiffness.md) — parameter sizing, Multi-MPS decoupling, five stiffness traps, and $\chi$ dynamics.
- [ref/custom_linsolver.md](../imaginary_time_evo/ref/custom_linsolver.md) — handwritten two-site DMRG solver and formula-level equivalence with `ITensorMPS.linsolve`.
- [ref/itensor_symmetry.md](../imaginary_time_evo/ref/itensor_symmetry.md) — source-verified Abelian symmetry protection in `ITensors.jl` / `ITensorMPS.jl`.
- [ref/telum_symmetry_comparison.md](../imaginary_time_evo/ref/telum_symmetry_comparison.md) — line-by-line `Telum.jl` vs. `ITensors.jl` symmetry internals comparison.
- [ref/opsum_mpo_design.md](../imaginary_time_evo/ref/opsum_mpo_design.md) — `svdMPO` / `qn_svdMPO` walkthrough and non-Abelian MPO porting feasibility.
- [docs/trapezoid.md](../imaginary_time_evo/docs/trapezoid.md) — trapezoid derivation and solver settings.
- [docs/spectral.md](../imaginary_time_evo/docs/spectral.md) — Gauss–Legendre / Radau IIA stage formulation and `:hw` / `:modal` ablations.
- [docs/telum_migration.md](../imaginary_time_evo/docs/telum_migration.md) — planned non-Abelian `Telum.jl` migration specification.

Pinned versions: ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, Julia 1.13.2.

## Conventions & Verification

Automated vault lints, typed measurement helpers, and tests live in `checks/` (`bash checks/run_ci.sh`). Textbook and paper citations live directly in each chapter.
