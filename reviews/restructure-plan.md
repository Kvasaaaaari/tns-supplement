# Restructure plan: project-agnostic core + pluggable case modules

Status: approved 2026-12-12. Work on branch `restructure/core-cases`.

## 0. Progress log

| Commit | Content |
|---|---|
| 4316d5b | Snapshot of the pre-restructure working tree |
| 95aef93 | Step 1: whole-chapter split into core + Case A; lint supports `Xn-` chapters |
| 6101ab8 | Telum appendices returned (ITE docs already contain them); stale ITE anchors fixed |
| 47fcfa4 | Step 2a: ITE sections moved (Ch. 6 §5.1 -> A2 §1.2; Ch. 8 §5.1–5.2 -> A2 §1.2, A1 §3.1; Ch. 10 §4.1, §8, §9 -> A2 §4.3, §4.4, A3 §8.1) |
| a7a4d31 | Step 2b part 1: Ch. 2, 7, 8, 9 free of ITE anchors |
| 050f959 | Step 2b part 2: Ch. 1 §5 introduces the local-problem classes; Ch. 1, 3, 4, 5, 6, 10, 11 free of Case A; Ch. 10 §2.1 -> A3 §8.2 |
| e6cc612 | Step 5 (brought forward): lint rule 10 enforces core/case layering by filename prefix (no `layer:` frontmatter needed) |
| 69a901d | Step 3: Ch. 12 and Ch. 13 drafted (`status: draft`, `sr: pending`); Case A interface card at the top of A1; `checks/pending/12-nonabelian-symmetry.jl` awaiting a Julia run |
| 96b1fee | Step 4a: "Where this chapter sits" callouts on Ch. 6–11 and A3 (A1 carries the interface card) |
| f371856 | Step 4b: section headings in Ch. 6–11 and A1–A3 rewritten as questions; numbering unchanged |
| f992ad9 | Step 4c: mid-sentence bold thinned; anchor-only parentheticals moved to a chapter-end "Source anchors" list |
| b802089 | Step 4d: A1 §2 specialises Ch. 1 Eq. (35) and cites the Ch. 3 §1.2 conditioning table instead of repeating both |
| 915b0dc | Step 4e: `checks/figures.py` renders three figures (Ch. 6 §3 local problem, Ch. 12 §3 Rayleigh range, A1 §1.2 stability functions) |
| d4ac945 | Step 4f: predict-then-read callouts in Ch. 2 §5.1, Ch. 3 §5, Ch. 9 §4, Ch. 10 §6.1, Ch. 12 §3 |

Steps 1–4 are complete; Ch. 12–13 remain `draft`. Open items: (a) run and promote the Ch. 12 check script, then review Ch. 12–13 for `final`; (b) Julia verification of the renamed scripts (requested from Antigravity, thread t-708c1c4e).

Deferred until a Julia run is available: split `checks/` scripts along the new chapter boundaries (`06-mps-geometry.jl` §5, `08-abelian-symmetry.jl` §4–5, `10-dmrg-linsolve.jl` §8–9 measure Case A material). Prose already cites those transcripts by file and section.

## 1. Revised structural audit (summary)

Scope of this audit: logic flow, part balance, and how well the text teaches. Numerical results are taken as verified. QMC/NQS connections are deferred until that work actually starts.

New requirement: the tensor-network half (old Parts III–IV and appendices) must be readable without the source project `imaginary_time_evo` (ITE), so that other projects can later attach to the same core.

Findings that drive the plan:

1. **Root cause of coupling.** Old Chapters 6–7 (ITE step operators) sit before the tensor-network chapters, so every later chapter inherits the ITE operators as its running example. They are an application, not a foundation.
2. **Coupling density** (counts of ITE-specific tokens): old Ch. 8 = 68, Ch. 9 = 24, Ch. 10 = 6, Ch. 11 = 99, Ch. 12 = 3, Ch. 13 = 8, Ch. 14 = 123, appendices = 20. The Julia checks never import ITE code; only `check_links.py` validates `../imaginary_time_evo/` anchors.
3. **Spine.** "HPD trapezoid vs. non-normal stage system" is an ITE instance. The generic spine is *local-problem class x metric*: the operator's natural inner product versus the Euclidean metric used by SVD truncation and Krylov. Old Ch. 7 already shows the stage system is coercive in the B^{1/2}-weighted metric.
4. **Order of sweep solvers.** Eigensolver (variational Rayleigh–Ritz) should precede linsolve (variational only for HPD), then exponentials: eig -> linsolve -> exp.
5. **Synthesis.** Old Ch. 14 mixes a generic synthesis with the ITE three-path comparison; split them.
6. **Appendices A/B** are the ITE Telum porting specification. Move them back to the ITE repository. Replace them with a library-agnostic core chapter on non-Abelian symmetry.
7. **Writing (unchanged from the first audit).** Prose density from inline `file.jl:lines` anchors; bold inflation (old Ch. 9, App. A); no figures after Ch. 2; noun-list headings from Part II on; repeated derivations (HPD threshold x4, c^2 trap x4); missing "Where this chapter sits" callouts in Ch. 6, 8–14; no active-reading prompts tied to `checks/`; two suspicious pointers (old Ch. 5 §6 "Chapters 6 & 9"; old Ch. 14 §8 "Ch. 8 §5.1" for trace inflation).

## 2. Target structure

### Core (project-agnostic)

| Part | Ch. | Title | Source |
|---|---|---|---|
| I Matrix foundations | 1 | QR and Householder | old 1 |
| | 2 | SVD, truncation, perturbation | old 2 |
| | 3 | Conditioning and attainable accuracy | old 3 |
| | 4 | Hermitian eigenproblems and projection | old 4 |
| | 5 | Krylov subspaces and f(A)b | old 5 |
| II Tensor-network structure | 6 | MPS/MPO geometry | old 8 (minus §5, §5.1) |
| | 7 | MPO construction as low-rank compression | old 10 (+ generic auxiliary-leg Kronecker-sum MPO, identity-channel shift) |
| | 8 | Abelian symmetry and block-sparse algebra | old 9 (minus §5.1–5.2 ITE instance; + generic MPS-sum cancellation lesson) |
| III Sweep solvers | 9 | DMRG eigensolver | old 12 (expanded) |
| | 10 | Sweep linsolve | old 11 (generic parts) |
| | 11 | Krylov exponential and TDVP | old 13 (minus §6 Pade comparison) |
| | 12 | Non-Abelian symmetry: lifting the sweep stack | new |
| IV Synthesis | 13 | Generic synthesis | new |

### Case A: implicit imaginary-time evolution (ITE)

| Ch. | Title | Source |
|---|---|---|
| A1 | Implicit time stepping and the safe-shift window | old 6 |
| A2 | Stage systems, endpoint reconstruction, stage-MPO topology | old 7 + old 8 §5.1 + old 11 §4.1, §8 |
| A3 | ITE synthesis: three paths, production pitfalls, recommendations | old 14 + old 13 §6 + old 8 §5 + old 9 §5.1–5.2 |

Returned to the ITE repository: old Appendix A (Telum symmetry audit and porting spec) and old Appendix B (non-Abelian OpSum porting tiers). A diff showed `ref/telum_symmetry_comparison.md`, `docs/telum_migration.md` and `ref/opsum_mpo_design.md` already contain their content; the appendix's multiplet compression ratio (2.5–4, 15–60x) is one the ITE docs deliberately removed as unmeasured, so Ch. 12 must not quote it without a measurement.

### Generic local-problem classes used by the core

| Class | Form | Krylov method | ITE instance |
|---|---|---|---|
| E | Hermitian eigenproblem | Lanczos | ground energy for the shift |
| L+ | HPD shifted system (aI + bH)x = y | CG | trapezoid inside the safe window |
| L+- | Hermitian indefinite shifted system | MINRES (absent in KrylovKit; GMRES fallback) | trapezoid outside the window |
| L~ | Auxiliary-leg Kronecker sum K = A (x) I + B (x) H, small dense A, B | GMRES | Gauss–Legendre stage system, A = V, B = (h/2) S |
| X | exp(-tau H) b | Lanczos exponential | TDVP |

## 3. Decoupling rules

- Decouple from the **project**, not from **mathematics**: the core may use any mathematical object (Gauss–Legendre (V, S), Heisenberg chain, cancellation patterns). Forbidden in core: project code paths, project defaults, project parameter recommendations, project benchmarks (e.g. L = 100 cluster runs).
- One-way references: case -> core by chapter/equation number; core -> case forbidden. The MOC carries the reverse "used by" index.
- Layer is read from the filename prefix (`NN-` core, `Xn-` case). Lint rule 10 rejects case pointers and case source tokens (`CASE_SOURCE_TOKENS`, one blacklist per case) in core files.
- Layout is flat with a letter prefix (`docs/A1-*.md`, `checks/A1-*.jl`) instead of subdirectories: keeps `include(joinpath(@__DIR__, "common.jl"))`, `--project=checks`, and wikilink resolution unchanged. A future client project becomes Case B (`B1-*`).
- Each case module opens with an interface card: which local-problem classes it uses, where truncation enters, the rank structure of right-hand sides.

## 4. Core Chapter 12 outline: non-Abelian symmetry

Placed after the sweep solvers so that every section can lift an already-built layer.

1. Schur's lemma and Wigner–Eckart: commutant = direct sum of R_q (x) I_{d_q}; fusion trees for multi-leg tensors; Abelian flux conservation as the d_q = 1 case. chi_U1 = sum d_q m_q -> chi_SU2 = sum m_q.
2. Metric: physical inner product sum_c d_c tr(S_c^* T_c) versus sqrt(d_c)-absorbed storage; wrong metric = non-isometric basis with G = diag(d_c) (Ch. 4 Eq. (8)).
3. Factorization and truncation: per-channel QR/SVD; exact d_c-fold degeneracy removes multiplet slicing (Ch. 2 §5.1) by construction; discarded weight sum d_c sigma^2; `maxdim` in multiplets vs states; `cutoff` as amplitude ratio vs weight.
4. MPO construction: irreducible tensor operators; Heisenberg D = 5 -> 3; tiers A/B/C (two-body without recoupling vs k-body coupling-tree ambiguity, 6j/9j); auxiliary leg in the trivial irrep.
5. Gauge and environments: blockwise QR canonical form; MPO bonds carry irreps -> 6j recoupling in environments; full cost at fixed inner Krylov steps N_K plus recoupling overhead; crossover chi must be measured.
6. Sweep solvers: H_eff mixes intermediate channels via 6j coefficients and is Hermitian only in the d_c-weighted metric; consequences for Lanczos (eig), CG/tol semantics (linsolve, L+), GMRES (L~), Lanczos exponential (X). Target sector set by boundary irreps. 1-site methods cannot add bond irrep sectors (singlet-dimer start locks j in {0, 1/2}); 2-site or subspace expansion first.
7. Verification: admissible initial states (Neel is not a total-spin eigenstate; singlet-dimer is); compare only gauge-invariant quantities against an Abelian oracle (SU(2) Schmidt spectrum expanded by d_c equals the U(1) spectrum); direct residuals in the physical metric.
8. Library convention checklist: normalization, cutoff semantics, maxdim unit, inner product seen by the Krylov interface, fermion parity, dual/arrow handling.

Checks: dense `LinearAlgebra` only (Casimir block structure and d_c degeneracy; non-Hermiticity of H_eff in unweighted reduced coordinates vs weighted; greedy multiplet-truncation counterexample at a fixed state budget; 1-site sector locking). An external non-Abelian library is an optional cross-check, not part of the required CI environment.

## 5. Steps (CI green after each)

| Step | Content | Re-run Julia? |
|---|---|---|
| 0 | Branch; snapshot the pre-restructure working tree | no |
| 1 | Whole-chapter moves only: rename docs/checks/outputs, rewrite Chapter/Ch./Algorithm/wikilink/Part pointers; extend lint for A-prefixed case chapters; park appendices in `exports/ite/` | no |
| 2 | Section-level moves and core de-ITE-ification (generic classes as running examples, remove project anchors, relabel numbers) | mostly no; possibly one generic L~ measurement |
| 3 | Write core Ch. 12 (non-Abelian) and Ch. 13 (generic synthesis); A3 absorbs old Ch. 14 | new dense checks for Ch. 12 |
| 4 | Writing pass: figures, callouts, question headings, dedupe, anchors to chapter-end boxes, predict-then-run prompts | no |
| 5 | Layer lint (`layer:` frontmatter, core blacklist) | CI only |

Step 1 mapping (whole chapters): old 6 -> A1, old 7 -> A2, old 8 -> 6, old 9 -> 8, old 10 -> 7, old 11 -> 10, old 12 -> 9, old 13 -> 11, old 14 -> A3.
