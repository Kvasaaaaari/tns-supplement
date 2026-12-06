# Numerical Linear Algebra Review

A standalone Obsidian review of the linear-solver stack used in [`imaginary_time_evo`](../imaginary_time_evo/README.md): implicit trapezoid stepping, Gauss–Legendre collocation, MPS/MPO projected problems, Krylov/GMRES, two-site DMRG `linsolve`, eigensolvers, and Krylov exponentiation.

The review starts from the numerical-linear-algebra foundations (QR, Householder reflectors, SVD and its perturbation theory, Hermitian eigenproblems and projection, conditioning, Krylov subspaces) and then follows one concrete system through the source project's solver stack. The aim is not a catalogue of algorithms — each workflow is written down once, where it is first needed — but a traceable account of what each solver guarantees, what it costs, and where it can fail.

The organising distinction of the review is that the source stack generates two linear systems of different character: a Hermitian positive definite trapezoid system and a non-normal Gauss–Legendre stage system. The solver guarantees, the applicable Krylov method, and the failure modes differ between them; Table 2.4 of [PROJECT.md](PROJECT.md) is the reference.

## Start here

- **[PROJECT.md](PROJECT.md)** — specification: purpose, Table 2.4, chapter briefs, editorial contract, source map, and defaults.
- **[AGENTS.md](AGENTS.md)** — project runtime instructions, measurement traps, revision workflow, and verification gate.
- **[000_Index_MOC.md](000_Index_MOC.md)** — the map of contents and note index.
- `Eva1`, `Eva2` (archived; disposition recorded in [CHANGELOG.md](reviews/archive/CHANGELOG.md#disposition-of-the-review-points-eva1--eva2)) — planning reviews.

## Current contents

| Note | What it covers | Status |
|---|---|---|
| [docs/01-qr-householder.md](docs/01-qr-householder.md) | QR, Gram–Schmidt, projector $P_j$, Householder reflectors, backward stability, least squares (Chapter 1) | final |
| [docs/02-svd.md](docs/02-svd.md) | SVD, Eckart–Young and its scope, perturbation bounds, Rényi truncation bounds, `cutoff` conversion (Chapter 2) | final |
| [docs/03-conditioning.md](docs/03-conditioning.md) | Norms, condition numbers, backward/forward error, attainable accuracy, pseudospectra (Chapter 3) | final |
| [docs/04-hermitian.md](docs/04-hermitian.md) | Spectral theorem, Courant–Fischer, subspace interlacing, isometric $\kappa$, Rayleigh–Ritz, power/shift-and-invert (Chapter 4) | final |
| [docs/05-krylov.md](docs/05-krylov.md) | Arnoldi, MGS-GMRES stability, Lanczos, CG/MINRES, $f(A)b$ — with listings for Arnoldi, GMRES and CG (Chapter 5) | final |
| [docs/06-time-stepping.md](docs/06-time-stepping.md) | Implicit trapezoid $[1/1]$ and Gauss–Legendre $[p/p]$ Padé stability, Heun contrast, safe-shift window (Chapter 6) | final |
| [docs/07-stage-systems.md](docs/07-stage-systems.md) | Non-normal stage operator, $\tilde S=V^{-1}S$ preconditioning, stage normal equations, Schur vs. coupled, `:modal` endpoint (Chapter 7) | final |
| [docs/08-mps-geometry.md](docs/08-mps-geometry.md) | MPS/MPO geometry hub, $\mathcal{M}_\chi$ vs. tangent vs. 2-site subspaces, $c=1$ and stage entanglement scaling, QN pruning (Chapter 8) | final |
| [docs/09-dmrg-linsolve.md](docs/09-dmrg-linsolve.md) | Two-site sweeps, local CG vs. GMRES, SVD retraction, step-truncation coupling on both classes (Chapter 9) | final |
| [docs/10-eigensolvers.md](docs/10-eigensolvers.md) | Lanczos, DMRG eigensolver, $S^z=0$ sparse reference tier, Davidson contrasted (Chapter 10) | final |
| [docs/11-krylov-exponentiation.md](docs/11-krylov-exponentiation.md) | `applyexp`, Lanczos exponentiation, 1-site vs. 2-site TDVP, reverse-step amplification (Chapter 11) | final |
| [docs/12-synthesis.md](docs/12-synthesis.md) | Three-path decision table, cost models, error budgets, convergence protocol, failure-mode matrix (Chapter 12) | final |

## Source project

The code under review is at [`/Users/kvasaari/Documents/code_projects/imaginary_time_evo`](../imaginary_time_evo). The review links to its method notes and source files rather than duplicating them:

- [docs/trapezoid.md](../imaginary_time_evo/docs/trapezoid.md) — trapezoid derivation and solver settings.
- [docs/spectral.md](../imaginary_time_evo/docs/spectral.md) — Gauss–Legendre stage formulation.
- [ref/custom_linsolver.md](../imaginary_time_evo/ref/custom_linsolver.md) — handwritten two-site DMRG solver.
- [ref/custom_linsolver.md §11](../imaginary_time_evo/ref/custom_linsolver.md#11-delegation-history-and-formula-level-comparison) — equivalence with `ITensorMPS.linsolve`.

Pinned versions: ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, Julia 1.13.2.

## Conventions & References

Runtime rules, measurement traps, and verification commands live in [AGENTS.md](AGENTS.md). Textbook and paper references (Trefethen–Bau, Golub–Van Loan, Higham, Saad, Liesen–Strakoš, Schollwöck, Oseledets, Haegeman et al.) and the full editorial contract live in [PROJECT.md](PROJECT.md) (§5, §11).
