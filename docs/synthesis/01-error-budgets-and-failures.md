---
title: "Synthesis: local-problem classes, tolerances, and failure modes"
tags:
  - numerical-linear-algebra
  - concept/error-budget
  - concept/convergence-diagnostics
  - track/syn
source: "Core tracks (nla, tn, sym, alg) of this supplement"
status: draft
sr: passed
sr_basis: "6735e42@docs/13-synthesis.md"
series: "TNs supplement"
track: "synthesis"
id: "syn-01"
aliases: ["syn-01"]
requires: ["nla-01", "nla-02", "nla-03", "nla-04", "nla-05", "tn-01", "tn-02", "sym-01", "sym-02", "sym-03", "sym-04", "alg-01", "alg-02", "alg-03"]
---

*Track Synthesis, syn-01 — What the core tracks add up to. nla-01–nla-05, tn-01–tn-02, sym-01–sym-04, and alg-01–alg-03 analysed one layer at a time; this chapter collects the decisions a user of a tensor-network sweep actually makes: which solver for which local problem, how to order the tolerances, how to write an error budget, which failures are silent, and how to certify a run. It closes with the generic interface card that any client project fills in to attach a case module to the core.*

> [!note] Where this chapter sits
> Every statement here points back to the core note where it is derived and measured. Nothing is new; the value is in the ordering. Application-specific syntheses (step operators, endpoint choices, production settings, and project benchmarks) belong to the case modules.

# Synthesis: local-problem classes, tolerances, and failure modes

## 1. Five principles

1. **The local-problem class decides the method, not the application.** Hermitian eigenproblems, HPD and indefinite shifted systems, non-normal Kronecker sums, and exponentials (nla-01, §5) carry different guarantees, and a sweep inherits exactly the guarantees of its local class.
2. **Every guarantee lives in a metric.** Variational bounds, interlacing, CG, and Lanczos hold in the inner product in which the operator is Hermitian. A non-isometric gauge (nla-04, §3; tn-01, §4), a weighted coercivity metric (nla-01, §5), or non-Abelian reduced blocks (sym-02, §5; sym-04, §2–§3) all break them in stored coordinates while leaving the spectrum intact.
3. **Truncation sets the floor—on both states and operators.** SVD truncation enters at amplitude $\sqrt{\texttt{cutoff}}$, accumulates across bonds (nla-02, §4; tn-01, §5), and caps accuracy regardless of inner Krylov tolerances (alg-02, §5). Symbolic-to-MPO compilation is likewise a bipartite-cut SVD whose own scale-hierarchy and Jordan-block traps can corrupt the operator before a single sweep runs (tn-02, §3–§4).
4. **Measure residuals directly.** Expanded quadratic forms and variances lose half the digits (nla-03, §5; alg-01, §4); only $\|b-Ax\|$ or $\|Hx-Ex\|$ formed as a vector in the physical metric certifies a solve.
5. **Libraries fail silently at their interfaces.** Absolute tolerances, discarded convergence flags, stale caches, unstated `maxdim` units, and generic-array fallbacks (nla-05, §7; alg-02, §2; tn-01, §7; sym-04, §4, §8) produce wrong answers without warnings.

## 2. Which solver for which local problem?

| class | local problem | admissible Krylov method | guarantee | where |
|---|---|---|---|---|
| E | $H\theta=E\theta$ | Lanczos (`ishermitian = true`) | Rayleigh–Ritz bound, interlacing in canonical gauge | nla-04, §2–§4; alg-01 |
| L+ | $(a_0I+a_1H)x=b$, HPD | CG (`ishermitian = true, isposdef = true`); GMRES works but costs more | energy-norm minimisation per bond | nla-05, §4; alg-02, §3, §6.2 |
| L± | same, indefinite | MINRES in theory; GMRES in `KrylovKit` | none variational; CG breaks down | nla-05, §6 |
| L~ | $(A\otimes I+B\otimes H)x=b$, non-normal | GMRES; budget grows with $\kappa_2(X)$ and the field of values | Petrov–Galerkin only; no monotonicity | nla-05, §8; alg-02, §6.3 |
| X | $e^{-\tau H}b$ | Lanczos exponential | Hochbruck–Lubich bound; splitting error | nla-05, §3; alg-03 |

The shifted family moves from L+ to L± as soon as the shift crosses $E_0+1/c$ (nla-01, Eq. (35)). The linear solver does not detect the change, so the shift must be guarded by the caller.

## 3. In which order do the tolerances bind?

| knob | meaning | binding when |
|---|---|---|
| `maxdim` | hard rank cap per bond (declare unit: states $\chi_{U(1)}$ vs. multiplets $\chi_{SU(2)}$, sym-04, §4) | the bond profile reaches it |
| `cutoff` | relative discarded squared weight (weighted by $d_q$ in non-Abelian blocks, sym-04, Eq. (9)); amplitude $\sqrt{\texttt{cutoff}}$ | `maxdim` leaves headroom |
| sweep count | outer alternating convergence and bond-rank expansion | $x_0$ is contaminated or under-expanded so bonds are still growing (even far from an eigenstate, 1 sweep can suffice once $x_0$ already carries the bond profile; alg-02, §4) |
| local Krylov `tol` | absolute local residual | `tol` exceeds $\lVert b\rVert_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$, or `krylovdim` is too small to reach it (alg-02, §5–§6) |

Safe inner tolerances scale as $\texttt{tol}_{\mathrm{abs}} \lesssim \|b\|_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$ (alg-02, Eq. (4)): looser settings—including the truncation residual floor $\|b\|_2\kappa_2\sqrt{\texttt{cutoff}}$—allow solver error up to $\|\hat A^{-1}\|_2\texttt{tol}_{\mathrm{abs}}$ to exceed truncation error, whereas tightening far below (4) adds matvecs without accuracy. `cutoff` and `tol` live on different scales and must never be compared without conversion (nla-03, §4.1).

## 4. An error-budget template

For one solve of any class, the global error decomposes into terms that do not simply add (tn-01, Eq. (9); alg-02, §4–§6):

$$
\varepsilon_{\mathrm{solve}}\;\lesssim\;
\underbrace{\varepsilon_{\mathrm{model}}}_{\text{discretisation or splitting}}
+\underbrace{\varepsilon_{\mathrm{rhs}}}_{\text{truncation of }b}
+\underbrace{\alpha\,\sqrt{N-1}\sqrt{\texttt{cutoff}}}_{\text{sweep truncation}}
+\underbrace{\varepsilon_{\mathrm{sweep}}(\texttt{nsweeps},x_0)}_{\text{outer lag}}
+\underbrace{\varepsilon_{\mathrm{loc}}(\texttt{tol},\texttt{krylovdim})}_{\text{inner Krylov}} .
\tag{1}
$$

The amplification factor $\alpha$ is where coupling enters: it is $1$ for a plain retraction, but any post-processing that applies an operator to a truncated state multiplies the truncation error by that operator's norm, and a backward exponential multiplies it by $e^{+\Delta\tau\lambda_{\max}}$ (alg-03, §4). A case module fills in each term for its own pipeline; the core supplies the measurement of each term in isolation.

## 5. Which failures are silent?

| # | symptom | diagnostic | root cause | where |
|---|---|---|---|---|
| 1 | wrong state, no warning | log `info.converged` per bond | sweep drivers discard local convergence flags | alg-02, §2, §6.1; alg-03, §1 |
| 2 | matvecs without accuracy gain | sweep `tol` against `cutoff` | inner tolerance below the truncation floor | alg-02, §5 |
| 3 | converged local solves, stalled global error | rebuild environments | stale projection caches | tn-01, §7 |
| 4 | inflated local condition number | measure $\lVert L^*L-I\rVert$, $\lVert RR^*-I\rVert$ | non-isometric gauge | tn-01, §2, §4 |
| 5 | GMRES plateau at small `krylovdim` | per-cycle residuals | non-normal L~ operator | nla-05, §8; alg-02, §6.3 |
| 6 | variance prints zero | direct residual | cancellation at $\sqrt{\varepsilon_{\mathrm{mach}}}$ | nla-03, §5; alg-01, §4 |
| 7 | $O(\sqrt{\texttt{cutoff}})$ jump at unchanged energy | tighten `cutoff` or use symmetry blocks | slicing inside a degenerate multiplet | nla-02, §5.1; sym-03, §3 |
| 8 | truncated sum loses a large fraction | compare $\lVert\psi_1\rVert^2+\lVert\psi_2\rVert^2$ with $\lVert\psi_1+\psi_2\rVert^2$ | incoherent density-matrix sum under relative cutoff | sym-03, §5.2 |
| 9 | block-sparse run slower with threads | inspect per-sector block sizes and time sequential vs. threaded directly | task-scheduling overhead on fragmented small blocks (sector sizes in core; no core timing) | sym-03, §5.3 |
| 10 | energy below or above the true ground state, or CG divergence, with non-Abelian blocks | inner product used by the Krylov code | Euclidean product on weighted reduced blocks | sym-04, §2–§3, §8 |
| 11 | shifted solve converges to the wrong state | shift against $E_0+1/c$ | class changed from L+ to L± | nla-01, Eq. (35) |
| 12 | small physical couplings dropped or MPO rank explodes with $L$ | check MPO bond singular values and operator error | intra-sector scale-hierarchy dropping or unrescaled Jordan-block SVD in `svdMPO` | tn-02, §3–§4 |
| 13 | 1-site sweep locks into a wrong symmetry sector or misses bond growth | compare against 2-site sweep or subspace expansion | 1-site updates stay on fixed-sector $\mathcal M_{\boldsymbol\chi}$ without new blocks | alg-02, §8; sym-04, §6 |

## 6. How is a run certified?

Energy convergence alone certifies nothing. Four checks together give practical certification (noting that a small eigenpair residual certifies *an* eigenpair, not automatically the global ground state or target symmetry sector):

1. **Headroom.** Peak bond dimensions stay strictly below `maxdim` (checked in the library's declared unit, states or multiplets); otherwise the truncation floor is set by the cap and every other knob is irrelevant (alg-02, §5; sym-04, §4).
2. **Floor tightening.** Re-run a representative solve at a tighter `cutoff`. If the error moves, truncation dominates; if only the residual moves, another term of (1) dominates.
3. **Direct residuals, flags, and measured costs.** Record local convergence flags and direct residuals in the physical metric (nla-03, §5; sym-04, §7), not variances or recursive estimates. Treat wall-clock crossover claims—whether for block-sparse threading on fragmented sectors (sym-03, §5.3) or non-Abelian recoupling (sym-04, §5)—strictly as direct measurements at fixed inner Krylov budget (core transcripts record sector sizes and algebraic counts only, with no wall-clock timings), never as extrapolations from full-rank dimension counts.
4. **Sector and restart verification (for eigenproblems and 1-site runs).** Confirm conserved-sector quantum numbers (or spin expectation values) and check stability against an independent random restart or 2-site / subspace-expansion step to rule out local excited-state or 1-site sector locking (alg-01, §2; sym-04, §6).

## 7. How does a client project attach a case module?

A case module applies the core to one client project. It opens with an interface card answering four questions so that every later statement traces back to a core note:

| question | why the core needs it |
|---|---|
| Which local-problem classes occur, and where can a problem change class? | selects §2 and the failure rows of §5 |
| Where does truncation enter: in MPO compilation, in the right-hand side, inside the sweep, or after the solve? | fills the terms of (1), checks tn-02 traps, and fixes $\alpha$ |
| What is the rank structure of right-hand sides and initial guesses? | decides sweep counts, 1-site locking risk (sym-04, §6), and initial-guess contamination (alg-02, §4) |
| Which symmetry is conserved, and in which library convention? | decides sym-03 or sym-04, §8 (normalisation, inner product, `maxdim` unit) |

Case notes cite the core one way by ID and equation; core notes never cite a case module. The application's own synthesis (its step operators, recommended settings, and benchmarks) lives inside its case module.

## 8. Checks

This chapter introduces no new measurements; every entry cites the core note whose `checks/` transcript supports it.

## 9. Summary

- The local-problem class (E, L+, L±, L~, X) selects the solver and its guarantees; the shifted family changes class at $s=E_0+1/c$.
- Guarantees hold in a metric; gauge, weighted coercivity, and non-Abelian blocks break them in stored coordinates.
- `maxdim`, then `cutoff`, then sweep count, then local `tol` bind in that order; safe inner tolerances follow $\|b\|_2\sqrt{\texttt{cutoff}}/(\kappa_2\gamma_{\mathrm{end}})$ (alg-02, Eq. (4)), not the residual floor $\kappa_2\sqrt{\texttt{cutoff}}$, and MPO compilation (tn-02) has its own SVD scale traps.
- The error budget (1) has a coupling factor $\alpha$ wherever an operator is applied to a truncated state.
- Thirteen silent failure modes have direct diagnostics; certification needs headroom, floor tightening, direct residuals in the physical metric, sector/restart verification against locking, and measured (never extrapolated) wall-clock crossovers.
- Client projects attach through the four-question interface card and cite the core one way.

---

**Links:** [[docs/nla/01-qr-householder.md]] · [[docs/nla/03-conditioning.md]] · [[docs/nla/05-krylov.md]] · [[docs/tn/01-mps-geometry.md]] · [[docs/tn/02-mpo-compression.md]] · [[docs/sym/01-lie-algebras-and-irreps.md]] · [[docs/sym/02-cg-and-recoupling.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/sym/04-nonabelian-sweep-stack.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/alg/03-krylov-tdvp.md]]
