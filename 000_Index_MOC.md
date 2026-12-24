# 000_Index_MOC — TNs Supplement

> **Scope.** This vault is a standalone supplement on the numerical linear algebra behind tensor-network sweep algorithms, organised into six **namespaced tracks** across two layers defined in `checks/vault-config.json`: five project-agnostic **core** tracks (`nla`, `sym`, `tn`, `alg`, `synthesis`) and **case modules** (`cases/case-a-implicit-ite` for Case A, the implicit imaginary-time evolution stack in [`imaginary_time_evo`](../imaginary_time_evo/README.md)). Case docs cite the core; the core does not cite cases. This file and [[README.md]] belong to the **index layer** (explicitly exempt from Invariant 3), while `reviews/` holds the restructure plan [[reviews/restructure-plan.md]], [[reviews/gate-log.md]], and historical records in `reviews/archive/`.
>
> **Restructure status.** Phase 1 workspace migration and Phase 2 drafting/verification are complete: all 18 notes (`nla-01..05`, `sym-01..04`, `tn-01..02`, `alg-01..03`, `syn-01`, `case-a-01..03`) and 16 executable Julia check scripts are in place with captured transcripts. Gate 2 SR passed on 2026-12-24 (see [[reviews/gate-log.md]]): `sym-01`, `sym-02`, `sym-04`, and `syn-01` carry `sr: passed` and remain `status: draft` solely until Phase 2C empties `mixed_script_allowlist` and flips them to `final`.
>
> **Status.** Canonical doc state (`status`, `sr`, `requires`, `id`, `track`) lives in each `docs/<dir>/NN-*.md` YAML frontmatter. Track tables between the markers below are regenerated via `python3 checks/check_links.py --sync --ca` and drift-checked in CI via `--check`.

## 1. Reading paths

- **Start here:** [[README.md]] — concise entry point and current contents tables.
- **Core tracks:** follow the `requires` DAG across **Track NLA** (`nla-01` → `nla-05`) → **Track TN** (`tn-01` → `tn-02`) and **Track Sym** (`sym-01` → `sym-02` → `sym-03` → `sym-04`) → **Track Alg** (`alg-01` → `alg-03`) → **Track Synthesis** (`syn-01`).
- **Case A:** [[docs/cases/case-a-implicit-ite/01-time-stepping.md]] (`case-a-01`) → [[docs/cases/case-a-implicit-ite/02-stage-systems.md]] (`case-a-02`) → [[docs/cases/case-a-implicit-ite/03-synthesis.md]] (`case-a-03`), pulling in core notes as cited.
- **Key algorithms:** Krylov workflows live in `nla-05` (`Algorithm nla-05.1`–`nla-05.3`); Householder QR in `nla-01` (`Algorithm nla-01.1`); sequential MPS truncation in `nla-02` (`Algorithm nla-02.1`); the shared two-site sweep skeleton in `tn-01` (`Algorithm tn-01.1`); TDVP in `alg-03` (`Algorithm alg-03.1`); and `case-a-03` orders the error budget across all Case A stages.

## 2. Track tables (generated from YAML)

<!-- BEGIN:GENERATED_TRACK_TABLES -->

### Track NLA — Matrix foundations

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `nla-01` | [[docs/nla/01-qr-householder.md]] | final | — | QR factorization and Householder reflectors |
| `nla-02` | [[docs/nla/02-svd.md]] | final | nla-01 | Singular value decomposition, truncation, and perturbation |
| `nla-03` | [[docs/nla/03-conditioning.md]] | final | nla-01, nla-02 | Conditioning, backward error, pseudospectra, and attainable accuracy |
| `nla-04` | [[docs/nla/04-hermitian.md]] | final | nla-02, nla-03 | Hermitian eigenproblems, variational principles, and Galerkin projection |
| `nla-05` | [[docs/nla/05-krylov.md]] | final | nla-01, nla-03, nla-04 | Krylov subspaces and the f(A)b principle |

### Track Sym — Symmetry & representation theory

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `sym-01` | [[docs/sym/01-lie-algebras-and-irreps.md]] | draft | nla-04 | Lie algebras and finite-dimensional irreducible representations |
| `sym-02` | [[docs/sym/02-cg-and-recoupling.md]] | draft | sym-01, nla-02, nla-04 | Clebsch–Gordan isomorphisms, recoupling, and the reduced metric |
| `sym-03` | [[docs/sym/03-abelian-block-sparse.md]] | final | nla-02, nla-04, tn-01, tn-02 | Abelian symmetry protection and block-sparse tensor linear algebra |
| `sym-04` | [[docs/sym/04-nonabelian-sweep-stack.md]] | draft | nla-02, nla-04, sym-02, sym-03, tn-01, tn-02, alg-01, alg-02, alg-03 | Non-Abelian symmetry: lifting the sweep stack |

### Track TN — Tensor-network structure

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `tn-01` | [[docs/tn/01-mps-geometry.md]] | final | nla-01, nla-02, nla-04, nla-05 | MPS/MPO geometry: gauge, subspaces, and entanglement |
| `tn-02` | [[docs/tn/02-mpo-compression.md]] | final | nla-02, tn-01 | MPO construction as low-rank operator compression |

### Track Alg — Sweep solvers

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `alg-01` | [[docs/alg/01-dmrg-eigensolvers.md]] | final | nla-03, nla-04, nla-05, tn-01 | Eigensolvers in the stack: DMRG as alternating Rayleigh–Ritz |
| `alg-02` | [[docs/alg/02-dmrg-linsolve.md]] | final | nla-03, nla-05, tn-01, tn-02, sym-03, alg-01 | The two-site DMRG linear solver: sweeps, local GMRES, truncation |
| `alg-03` | [[docs/alg/03-krylov-tdvp.md]] | final | nla-05, tn-01, alg-01 | Krylov exponentiation and TDVP: the exponential as the primitive |

### Track Synthesis — Error budgets & failure modes

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `syn-01` | [[docs/synthesis/01-error-budgets-and-failures.md]] | draft | nla-01, nla-02, nla-03, nla-04, nla-05, tn-01, tn-02, sym-01, sym-02, sym-03, sym-04, alg-01, alg-02, alg-03 | Synthesis: local-problem classes, tolerances, and failure modes |

### Case A — Implicit imaginary-time evolution (`imaginary_time_evo`)

| ID | Note | Status | Requires | Title |
|---|---|---|---|---|
| `case-a-01` | [[docs/cases/case-a-implicit-ite/01-time-stepping.md]] | final | nla-01, nla-03, nla-04, nla-05, tn-01, tn-02, sym-03, alg-01, alg-02, alg-03 | Implicit time stepping, Padé stability, and the safe-shift window |
| `case-a-02` | [[docs/cases/case-a-implicit-ite/02-stage-systems.md]] | final | nla-03, nla-04, nla-05, tn-01, sym-03, alg-02, case-a-01 | Non-normal stage systems, preconditioning, and reconstruction conditioning |
| `case-a-03` | [[docs/cases/case-a-implicit-ite/03-synthesis.md]] | final | nla-01, nla-02, nla-03, nla-04, nla-05, tn-01, tn-02, sym-03, alg-01, alg-02, alg-03, case-a-01, case-a-02 | Synthesis: solver selection, cost models, error budget, and verification |

<!-- END:GENERATED_TRACK_TABLES -->

## 3. Case A source-project anchors

These are the canonical Case A notes and code paths cited by Case A docs. The review links to them; it does not duplicate them.

| Source | What it provides | Docs |
|---|---|---|
| [docs/algorithm_overview.md](../imaginary_time_evo/docs/algorithm_overview.md) | Concise end-to-end design progression overview | all |
| [ref/algorithm_tutorial.md](../imaginary_time_evo/ref/algorithm_tutorial.md) | Top-down pedagogical bottleneck tutorial (companion narrative) | `tn-01`, `alg-02`, `case-a-01`–`case-a-03` |
| [ref/mps_solvers_and_stiffness.md](../imaginary_time_evo/ref/mps_solvers_and_stiffness.md) | Parameter sizing (`nsweeps`, `krylovdim`), Multi-MPS decoupling, five stiffness traps, $\chi$ dynamics | `tn-01`, `sym-03`, `alg-02`, `alg-03`, `case-a-02`, `case-a-03` |
| [ref/custom_linsolver.md](../imaginary_time_evo/ref/custom_linsolver.md) | Handwritten two-site DMRG-GMRES solver, QN overlap arrows, multiplet slicing, delegation equivalence | `nla-02`, `nla-05`, `sym-03`, `alg-02` |
| [ref/itensor_symmetry.md](../imaginary_time_evo/ref/itensor_symmetry.md) | Source-verified `ITensors.jl`/`ITensorMPS.jl` QN protection, `factorize`, threading anti-scaling, `removeqns` | `nla-02`, `sym-03` |
| [ref/telum_symmetry_comparison.md](../imaginary_time_evo/ref/telum_symmetry_comparison.md) | Line-by-line `Telum.jl 0.2.0` (`1e3109c`) vs. `ITensors.jl` symmetry internals and 16-dimension matrix | `case-a-03` |
| [ref/opsum_mpo_design.md](../imaginary_time_evo/ref/opsum_mpo_design.md) | `svdMPO`/`qn_svdMPO` walkthrough, non-Abelian obstructions, Tier A/B/C MPO feasibility | `tn-02`, `case-a-03` |
| [docs/trapezoid.md](../imaginary_time_evo/docs/trapezoid.md) | Trapezoid derivation, shifted system, solver settings, §6 shift update, benchmarks | `alg-02`, `case-a-01`–`case-a-03` |
| [docs/spectral.md](../imaginary_time_evo/docs/spectral.md) | Gauss–Legendre & Radau IIA stage matrices, $\tilde S=V^{-1}S$, `:hw` / `:modal` / `:schur` variants | `tn-01`, `alg-02`, `case-a-01`, `case-a-02` |
| [docs/benchmarks_paper_L100.md](../imaginary_time_evo/docs/benchmarks_paper_L100.md) | $L=100$ cluster benchmarks (`:auto` init, `:hw_auto`, `:modal`, Radau IIA, TDVP/Heun) | `tn-01`, `sym-03`, `alg-02`, `alg-03`, `case-a-02`, `case-a-03` |
| [docs/telum_migration.md](../imaginary_time_evo/docs/telum_migration.md) | Non-Abelian `Telum.jl` API capability matrix, `TLArray` symmetry rules, porting spec | `case-a-03` |
| [src/trapezoid.jl](../imaginary_time_evo/src/trapezoid.jl) | Production trapezoid step, RHS truncation, `init_guess`, and `linsolve` call | `tn-01`, `sym-03`, `alg-02`, `case-a-01`, `case-a-02` |
| [src/heun.jl](../imaginary_time_evo/src/heun.jl) | Explicit second-order Heun stepper used as conditional-stability contrast | `case-a-01` |
| [src/spectral.jl](../imaginary_time_evo/src/spectral.jl) | Production Gauss–Legendre stage solve (`_modal_endpoint`, `:schur`, QN stage index) | `tn-01`, `tn-02`, `sym-03`, `alg-02`, `case-a-01`, `case-a-02` |
| [AGENTS.md](../imaginary_time_evo/AGENTS.md) | Library-first rule and project conventions | all |

## 4. Formal study notes (`notes/`)

Formal/theoretical study hubs kept outside the CI-tracked numerical-algorithm `docs/` tracks (not part of the six namespaced tracks or the `requires` DAG, though still checked for link/table hygiene):

| Hub | Scope | Contents |
|---|---|---|
| [[notes/atg/00-index.md]] | Arithmetic Tensor Geometry (ATG) preprints 01–03 & 14 through a TN/complexity lens | Notes `01`–`08` (Strassen–CVZ–Euclidean pricing, dual-error bounds, two-site Rényi–Smith duality, order-3 counterexamples, hyperdeterminant sandwich, finite-$n$ Schur–Weyl convergence, 2D cluster-state bounds, physics/TN worked examples), archived `plan-order3-probes.md`, and 6 standalone stdlib scripts under `notes/atg/scripts/`. Carries an explicit epistemic-boundary notice distinguishing proved results from unreviewed preprint claims. |

## 5. Governance & archive

| Note | What it is | How to use it |
|---|---|---|
| [[AGENTS.md]] | Project instructions and verification gate | Loaded automatically at session start |
| [[reviews/restructure-plan.md]] | Historical restructure plan | Planning reference |
| [[reviews/gate-log.md]] | Gate sign-off and delta review log | Governance log |
| [[reviews/archive/CHANGELOG.md]] | Full chronological change log and historical disposition of `Eva1` / `Eva2` | Reference archive |
| [[reviews/archive/Cold_Read_Audit.md]] | Archived independent cold read of 2026-11-02 | Archived record; do not edit |

## 6. Maintenance & open research questions

- **Status updates & CI:** edit YAML `status` / `sr` / `requires` in `docs/<dir>/NN-*.md` (Single Source of Truth), run `python3 checks/check_links.py --sync --ca`, and verify with `bash checks/run_ci.sh`.
- **Open numerical questions:** `case-a-03` records open research questions (no a posteriori estimator, preconditioning in MPS space, the cutoff/amplitude convention, and non-Abelian crossover benchmarks).
