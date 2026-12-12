# Numerical Linear Algebra Review

A standalone Obsidian review of the numerical linear algebra behind tensor-network sweep algorithms: orthogonal factorizations, SVD truncation, conditioning, Hermitian projection, Krylov methods, MPS/MPO geometry, MPO compression, Abelian block-sparse symmetry, and the sweep eigensolver, linear solver, and exponential/TDVP.

The review has two layers. The **core** (Chapters 1–13) is project-agnostic and is organised by generic local-problem classes: Hermitian eigenproblems, HPD and indefinite shifted systems, auxiliary-leg Kronecker-sum systems, and matrix exponentials. **Case modules** apply the core to one client project each; Case A (Chapters A1–A3) is the implicit imaginary-time evolution stack in [`imaginary_time_evo`](../imaginary_time_evo/README.md). Case chapters cite the core; the core does not cite cases. The aim is not a catalogue of algorithms but a traceable account of what each solver guarantees, what it costs, and where it can fail.

A restructure into this layout is in progress; see [reviews/restructure-plan.md](reviews/restructure-plan.md). Steps 1–2 are complete (core Chapters 1–11 no longer cite Case A); Chapters 12–13 are drafts.

## Start here

- **[000_Index_MOC.md](000_Index_MOC.md)** — the map of contents, reading paths, and note index.
- **[AGENTS.md](AGENTS.md)** — concise project instructions and verification gate.
- `Eva1`, `Eva2` (archived; disposition recorded in [CHANGELOG.md](reviews/archive/CHANGELOG.md#disposition-of-the-review-points-eva1--eva2)) — planning reviews.

### Reading paths

- **Core:** Part I (Chapters 1–5, matrix foundations) → Part II (Chapters 6–8, tensor-network structure) → Part III (Chapters 9–12, sweep solvers and non-Abelian symmetry) → Part IV (Chapter 13, synthesis).
- **Case A:** [Chapter A1](docs/A1-time-stepping.md) (implicit stepping and the safe shift) → [Chapter A2](docs/A2-stage-systems.md) (stage systems and endpoints) → [Chapter A3](docs/A3-synthesis.md) (three-path synthesis), pulling in core chapters as they are cited. (For a compact problem-first walkthrough, see [`../imaginary_time_evo/ref/algorithm_tutorial.md`](../imaginary_time_evo/ref/algorithm_tutorial.md).)

## Current contents

| Note | What it covers | Status |
|---|---|---|
| [docs/01-qr-householder.md](docs/01-qr-householder.md) | QR, Gram–Schmidt, projector $P_j$, Householder reflectors, backward stability, least squares, local-problem classes (Chapter 1) | final |
| [docs/02-svd.md](docs/02-svd.md) | SVD, Eckart–Young, perturbation bounds, multiplet slicing, `factorize` dispatch, Rényi bounds, `cutoff` conversion (Chapter 2) | final |
| [docs/03-conditioning.md](docs/03-conditioning.md) | Norms, condition numbers, backward/forward error, attainable accuracy, pseudospectra (Chapter 3) | final |
| [docs/04-hermitian.md](docs/04-hermitian.md) | Spectral theorem, Courant–Fischer, subspace interlacing, isometric $\kappa$, Rayleigh–Ritz, power/shift-and-invert (Chapter 4) | final |
| [docs/05-krylov.md](docs/05-krylov.md) | Arnoldi, MGS-GMRES stability & reorthogonalisation, Lanczos, CG/MINRES, $f(A)b$ (Chapter 5) | final |
| [docs/06-mps-geometry.md](docs/06-mps-geometry.md) | MPS/MPO geometry hub, dual-environment recursions, auxiliary-leg Kronecker-sum MPOs, $c=1$ entanglement (Chapter 6) | final |
| [docs/07-mpo-compression.md](docs/07-mpo-compression.md) | Bipartite-cut `svdMPO` / `qn_svdMPO`, scale-hierarchy trap, extensive Jordan-block scaling, Hubig/Parker balanced truncation, minimal ranks (Chapter 7) | final |
| [docs/08-abelian-symmetry.md](docs/08-abelian-symmetry.md) | Abelian QN flux conservation, arrow algebra, block-sparse SVD, trivial-charge auxiliary indices, MPS-sum cancellation, threading & `removeqns` pitfalls (Chapter 8) | final |
| [docs/09-eigensolvers.md](docs/09-eigensolvers.md) | Lanczos, DMRG eigensolver, $S^z=0$ sparse reference tier, Davidson contrasted (Chapter 9) | final |
| [docs/10-dmrg-linsolve.md](docs/10-dmrg-linsolve.md) | Two-site sweeps by class, `krylovdim`/`nsweeps` sizing, local CG vs. GMRES, hybrid 1-site polish (Chapter 10) | final |
| [docs/11-krylov-exponentiation.md](docs/11-krylov-exponentiation.md) | `applyexp`, Lanczos exponentiation, 1-site vs. 2-site TDVP, reverse-step amplification & tangent-splitting stiffness (Chapter 11) | final |
| [docs/12-nonabelian-symmetry.md](docs/12-nonabelian-symmetry.md) | Wigner–Eckart reduced blocks, weighted metric, multiplet truncation, non-Abelian MPOs, lifting eig/linsolve/TDVP (Chapter 12) | pending SR |
| [docs/13-synthesis.md](docs/13-synthesis.md) | Principles, class-to-solver table, tolerance order, error budget, silent failures, case-module interface (Chapter 13) | pending SR |
| [docs/A1-time-stepping.md](docs/A1-time-stepping.md) | Sliding low-pass filter, log-grid panels, explicit RK wall, `[1/1]` & `[p/p]` Padé stability, safe-shift window (Chapter A1) | final |
| [docs/A2-stage-systems.md](docs/A2-stage-systems.md) | Non-normal stage operator, tridiagonal $\tilde S$, $W$-metric vs. Euclidean coercivity, `:schur` / Multi-MPS sweeps, `:hw` / `:modal` / Radau IIA (Chapter A2) | final |
| [docs/A3-synthesis.md](docs/A3-synthesis.md) | Three-path decision table, fourteen-mode failure matrix, corrected cost models, five-part error budget, convergence protocol (Chapter A3) | final |

## Case A source project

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
