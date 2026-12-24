# TNs Supplement

A standalone Obsidian supplement on the numerical linear algebra behind tensor-network sweep algorithms: orthogonal factorizations, SVD truncation, conditioning, Hermitian projection, Krylov methods, MPS/MPO geometry, MPO compression, Abelian and non-Abelian symmetry algebra, and the sweep eigensolver, linear solver, and exponential/TDVP.

The vault is organised into six **namespaced tracks** across two layers (`checks/vault-config.json`). Five **core** tracks (`nla`, `sym`, `tn`, `alg`, `synthesis`) are project-agnostic and organised around generic local-problem classes (E, L+, L±, L~, X). **Case modules** under `docs/cases/` apply the core to one client project each; Case A (`case-a-01`–`case-a-03`) covers the implicit imaginary-time evolution stack in [`imaginary_time_evo`](../imaginary_time_evo/README.md). Case docs cite the core; the core does not cite cases.

See [reviews/restructure-plan.md](reviews/restructure-plan.md) and [reviews/gate-log.md](reviews/gate-log.md) for the restructure architecture, Gate 1 sign-off, and Gate 2 SR pass (2026-12-24).

## Start here

- **[000_Index_MOC.md](000_Index_MOC.md)** — the map of contents, reading paths, and track tables.
- **[AGENTS.md](AGENTS.md)** — concise project instructions and verification gate.
- `Eva1`, `Eva2` (archived; disposition recorded in [CHANGELOG.md](reviews/archive/CHANGELOG.md#disposition-of-the-review-points-eva1--eva2)) — planning reviews.

### Reading paths

- **Core:** Track NLA (`nla-01`–`nla-05`) → Track TN (`tn-01`–`tn-02`) and Track Sym (`sym-01`–`sym-04`) → Track Alg (`alg-01`–`alg-03`) → Track Synthesis (`syn-01`), following the YAML `requires` DAG.
- **Case A:** [`case-a-01`](docs/cases/case-a-implicit-ite/01-time-stepping.md) (implicit stepping and the safe shift) → [`case-a-02`](docs/cases/case-a-implicit-ite/02-stage-systems.md) (stage systems and endpoints) → [`case-a-03`](docs/cases/case-a-implicit-ite/03-synthesis.md) (three-path synthesis), pulling in core notes as cited. (For a compact problem-first walkthrough, see [`../imaginary_time_evo/ref/algorithm_tutorial.md`](../imaginary_time_evo/ref/algorithm_tutorial.md).)

## Current contents

<!-- BEGIN:GENERATED_TRACK_TABLES -->

### Track NLA — Matrix foundations

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `nla-01` | [docs/nla/01-qr-householder.md](docs/nla/01-qr-householder.md) | final | — | QR factorization and Householder reflectors |
| `nla-02` | [docs/nla/02-svd.md](docs/nla/02-svd.md) | final | nla-01 | Singular value decomposition, truncation, and perturbation |
| `nla-03` | [docs/nla/03-conditioning.md](docs/nla/03-conditioning.md) | final | nla-01, nla-02 | Conditioning, backward error, pseudospectra, and attainable accuracy |
| `nla-04` | [docs/nla/04-hermitian.md](docs/nla/04-hermitian.md) | final | nla-02, nla-03 | Hermitian eigenproblems, variational principles, and Galerkin projection |
| `nla-05` | [docs/nla/05-krylov.md](docs/nla/05-krylov.md) | final | nla-01, nla-03, nla-04 | Krylov subspaces and the f(A)b principle |

### Track Sym — Symmetry & representation theory

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `sym-01` | [docs/sym/01-lie-algebras-and-irreps.md](docs/sym/01-lie-algebras-and-irreps.md) | draft | nla-04 | Lie algebras and finite-dimensional irreducible representations |
| `sym-02` | [docs/sym/02-cg-and-recoupling.md](docs/sym/02-cg-and-recoupling.md) | draft | sym-01, nla-02, nla-04 | Clebsch–Gordan isomorphisms, recoupling, and the reduced metric |
| `sym-03` | [docs/sym/03-abelian-block-sparse.md](docs/sym/03-abelian-block-sparse.md) | final | nla-02, nla-04, tn-01, tn-02 | Abelian symmetry protection and block-sparse tensor linear algebra |
| `sym-04` | [docs/sym/04-nonabelian-sweep-stack.md](docs/sym/04-nonabelian-sweep-stack.md) | draft | nla-02, nla-04, sym-02, sym-03, tn-01, tn-02, alg-01, alg-02, alg-03 | Non-Abelian symmetry: lifting the sweep stack |

### Track TN — Tensor-network structure

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `tn-01` | [docs/tn/01-mps-geometry.md](docs/tn/01-mps-geometry.md) | final | nla-01, nla-02, nla-04, nla-05 | MPS/MPO geometry: gauge, subspaces, and entanglement |
| `tn-02` | [docs/tn/02-mpo-compression.md](docs/tn/02-mpo-compression.md) | final | nla-02, tn-01 | MPO construction as low-rank operator compression |

### Track Alg — Sweep solvers

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `alg-01` | [docs/alg/01-dmrg-eigensolvers.md](docs/alg/01-dmrg-eigensolvers.md) | final | nla-03, nla-04, nla-05, tn-01 | Eigensolvers in the stack: DMRG as alternating Rayleigh–Ritz |
| `alg-02` | [docs/alg/02-dmrg-linsolve.md](docs/alg/02-dmrg-linsolve.md) | final | nla-03, nla-05, tn-01, tn-02, sym-03, alg-01 | The two-site DMRG linear solver: sweeps, local GMRES, truncation |
| `alg-03` | [docs/alg/03-krylov-tdvp.md](docs/alg/03-krylov-tdvp.md) | final | nla-05, tn-01, alg-01 | Krylov exponentiation and TDVP: the exponential as the primitive |

### Track Synthesis — Error budgets & failure modes

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `syn-01` | [docs/synthesis/01-error-budgets-and-failures.md](docs/synthesis/01-error-budgets-and-failures.md) | draft | nla-01, nla-02, nla-03, nla-04, nla-05, tn-01, tn-02, sym-01, sym-02, sym-03, sym-04, alg-01, alg-02, alg-03 | Synthesis: local-problem classes, tolerances, and failure modes |

### Case A — Implicit imaginary-time evolution (`imaginary_time_evo`)

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `case-a-01` | [docs/cases/case-a-implicit-ite/01-time-stepping.md](docs/cases/case-a-implicit-ite/01-time-stepping.md) | final | nla-01, nla-03, nla-04, nla-05, tn-01, tn-02, sym-03, alg-01, alg-02, alg-03 | Implicit time stepping, Padé stability, and the safe-shift window |
| `case-a-02` | [docs/cases/case-a-implicit-ite/02-stage-systems.md](docs/cases/case-a-implicit-ite/02-stage-systems.md) | final | nla-03, nla-04, nla-05, tn-01, sym-03, alg-02, case-a-01 | Non-normal stage systems, preconditioning, and reconstruction conditioning |
| `case-a-03` | [docs/cases/case-a-implicit-ite/03-synthesis.md](docs/cases/case-a-implicit-ite/03-synthesis.md) | final | nla-01, nla-02, nla-03, nla-04, nla-05, tn-01, tn-02, sym-03, alg-01, alg-02, alg-03, case-a-01, case-a-02 | Synthesis: solver selection, cost models, error budget, and verification |

<!-- END:GENERATED_TRACK_TABLES -->

## Case A source project

The Case A code under review is at [`/Users/kvasaari/Documents/code_projects/imaginary_time_evo`](../imaginary_time_evo). Case A docs link to its method notes and source files rather than duplicating them:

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

## Formal study notes

- **[notes/atg/00-index.md](notes/atg/00-index.md)** — ATG reading notes (`01`–`08`, archived `plan-order3-probes.md`, and 6 standalone Python/Julia verification scripts under `notes/atg/scripts/`), kept outside the CI-tracked `docs/` tracks. Covers the foundational core (preprints 01–03 and 14) of Arithmetic Tensor Geometry through a tensor-network and asymptotic-spectrum lens, with an explicit epistemic-boundary warning.

## Conventions & Verification

Automated vault lints, typed measurement helpers, and tests live in `checks/` (`bash checks/run_ci.sh`). Textbook and paper citations live directly in each note.
