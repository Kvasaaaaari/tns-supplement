---
title: "Synthesis: local-problem classes, tolerances, and failure modes"
tags:
  - numerical-linear-algebra
  - concept/error-budget
  - concept/convergence-diagnostics
  - review/part-iv
source: "Chapters 1–12 of this review"
status: draft
sr: pending
series: "Numerical linear algebra review"
part: "IV"
chapters: "13"
---

*Part IV, Chapter 13 — What the core chapters add up to. Chapters 1–12 analysed one layer at a time; this chapter collects the decisions a user of a tensor-network sweep actually makes: which solver for which local problem, how to order the tolerances, how to write an error budget, which failures are silent, and how to certify a run. It closes with the interface a client project fills in to attach a case module to the core.*

> [!note] Where this chapter sits
> Every statement here points back to the chapter where it is derived and measured. Nothing is new; the value is in the ordering. Application-specific syntheses (step operators, endpoint choices, production settings) belong to the case modules.

# 13. Synthesis: local-problem classes, tolerances, and failure modes

## 1. Five principles

1. **The local-problem class decides the method, not the application.** Hermitian eigenproblems, HPD and indefinite shifted systems, non-normal Kronecker sums, and exponentials (Chapter 1, §5) carry different guarantees, and a sweep inherits exactly the guarantees of its local class.
2. **Every guarantee lives in a metric.** Variational bounds, interlacing, CG, and Lanczos hold in the inner product in which the operator is Hermitian. A non-isometric gauge (Chapter 4, §3; Chapter 6, §4), a weighted coercivity metric (Chapter 1, §5), or non-Abelian reduced blocks (Chapter 12, §2–§3) all break them in the stored coordinates while leaving the spectrum intact.
3. **Truncation sets the floor.** SVD truncation enters at amplitude $\sqrt{\texttt{cutoff}}$, accumulates across bonds (Chapter 2, §4; Chapter 6, §5), and caps accuracy regardless of inner Krylov tolerances (Chapter 10, §5).
4. **Measure residuals directly.** Expanded quadratic forms and variances lose half the digits (Chapter 3, §5; Chapter 9, §4); only $\|b-Ax\|$ or $\|Hx-Ex\|$ formed as a vector certifies a solve.
5. **Libraries fail silently at their interfaces.** Absolute tolerances, discarded convergence flags, stale caches, and generic-array fallbacks (Chapter 5, §7; Chapter 10, §2; Chapter 6, §7; Chapter 12, §8) produce wrong answers without warnings.

## 2. Which solver for which local problem?

| class | local problem | admissible Krylov method | guarantee | where |
|---|---|---|---|---|
| E | $H\theta=E\theta$ | Lanczos (`ishermitian = true`) | Rayleigh–Ritz bound, interlacing in canonical gauge | Chapter 4, §2–§4; Chapter 9 |
| L+ | $(a_0I+a_1H)x=b$, HPD | CG (`ishermitian = true, isposdef = true`); GMRES works but costs more | energy-norm minimisation per bond | Chapter 5, §4; Chapter 10, §3, §6.2 |
| L± | same, indefinite | MINRES in theory; GMRES in `KrylovKit` | none variational; CG breaks down | Chapter 5, §6 |
| L~ | $(A\otimes I+B\otimes H)x=b$, non-normal | GMRES; budget grows with $\kappa_2(X)$ and the field of values | Petrov–Galerkin only; no monotonicity | Chapter 5, §8; Chapter 10, §6.3 |
| X | $e^{-\tau H}b$ | Lanczos exponential | Hochbruck–Lubich bound; splitting error | Chapter 5, §3; Chapter 11 |

The shifted family moves from L+ to L± as soon as the shift crosses $E_0+1/c$ (Chapter 1, Eq. (35)). The linear solver does not detect the change, so the shift must be guarded by the caller.

## 3. In which order do the tolerances bind?

| knob | meaning | binding when |
|---|---|---|
| `maxdim` | hard rank cap per bond | the bond profile reaches it |
| `cutoff` | relative discarded squared weight; amplitude $\sqrt{\texttt{cutoff}}$ | `maxdim` leaves headroom |
| local Krylov `tol` | absolute local residual | only if `krylovdim` is too small to reach it |
| sweep count | outer alternating convergence | the initial guess is contaminated or bonds are still growing |

Inner tolerances should be calibrated to the truncation floor, roughly $\kappa_2\sqrt{\texttt{cutoff}}$, rather than to machine precision: below it they add matvecs without accuracy (Chapter 10, §5). `cutoff` and `tol` live on different scales and must never be compared without conversion (Chapter 3, §4.1).

## 4. An error-budget template

For one solve of any class, the global error decomposes into terms that do not simply add (Chapter 6, Eq. (9); Chapter 10, §4–§6):

$$
\varepsilon_{\mathrm{solve}}\;\lesssim\;
\underbrace{\varepsilon_{\mathrm{model}}}_{\text{discretisation or splitting}}
+\underbrace{\varepsilon_{\mathrm{rhs}}}_{\text{truncation of }b}
+\underbrace{\alpha\,\sqrt{N-1}\sqrt{\texttt{cutoff}}}_{\text{sweep truncation}}
+\underbrace{\varepsilon_{\mathrm{sweep}}(\texttt{nsweeps},x_0)}_{\text{outer lag}}
+\underbrace{\varepsilon_{\mathrm{loc}}(\texttt{tol},\texttt{krylovdim})}_{\text{inner Krylov}} .
\tag{1}
$$

The amplification factor $\alpha$ is where coupling enters: it is $1$ for a plain retraction, but any post-processing that applies an operator to a truncated state multiplies the truncation error by that operator's norm, and a backward exponential multiplies it by $e^{+\Delta\tau\lambda_{\max}}$ (Chapter 11, §4). A case module fills in each term for its own pipeline; the core supplies the measurement of each term in isolation.

## 5. Which failures are silent?

| # | symptom | diagnostic | root cause | where |
|---|---|---|---|---|
| 1 | wrong state, no warning | log `info.converged` per bond | sweep drivers discard local convergence flags | Chapter 10, §2, §6.1; Chapter 11, §1 |
| 2 | matvecs without accuracy gain | sweep `tol` against `cutoff` | inner tolerance below the truncation floor | Chapter 10, §5 |
| 3 | converged local solves, stalled global error | rebuild environments | stale projection caches | Chapter 6, §7 |
| 4 | inflated local condition number | measure $\|L^*L-I\|$, $\|RR^*-I\|$ | non-isometric gauge | Chapter 6, §2, §4 |
| 5 | GMRES plateau at small `krylovdim` | per-cycle residuals | non-normal L~ operator | Chapter 5, §8; Chapter 10, §6.3 |
| 6 | variance prints zero | direct residual | cancellation at $\sqrt{\varepsilon_{\mathrm{mach}}}$ | Chapter 3, §5; Chapter 9, §4 |
| 7 | $O(\sqrt{\texttt{cutoff}})$ jump at unchanged energy | tighten `cutoff` or use symmetry blocks | slicing inside a degenerate multiplet | Chapter 2, §5.1; Chapter 8, §3 |
| 8 | truncated sum loses a large fraction | compare $\|\psi_1\|^2+\|\psi_2\|^2$ with $\|\psi_1+\psi_2\|^2$ | incoherent density-matrix sum under relative cutoff | Chapter 8, §5.2 |
| 9 | block-sparse run slower with threads | block sizes per sector | task overhead on small blocks | Chapter 8, §5.3 |
| 10 | energy below the true ground state, or CG divergence, with non-Abelian blocks | inner product used by the Krylov code | Euclidean product on weighted reduced blocks | Chapter 12, §2–§3, §8 |
| 11 | shifted solve converges to the wrong state | shift against $E_0+1/c$ | class changed from L+ to L± | Chapter 1, Eq. (35) |

## 6. How is a run certified?

Energy convergence alone certifies nothing. Three checks together do:

1. **Headroom.** Peak bond dimensions stay strictly below `maxdim`; otherwise the truncation floor is set by the cap and every other knob is irrelevant (Chapter 10, §5).
2. **Floor tightening.** Re-run a representative solve at a tighter `cutoff`. If the error moves, truncation dominates; if only the residual moves, another term of (1) dominates.
3. **Direct residuals and flags.** Record local convergence flags and direct residuals in the physical metric (Chapter 3, §5; Chapter 12, §7), not variances or recursive estimates.

## 7. How does a client project attach a case module?

A case module applies the core to one project. It opens with an **interface card** that answers four questions, so that every later statement can be traced to a core chapter:

| question | why the core needs it |
|---|---|
| Which local-problem classes occur, and where can a problem change class? | selects §2 and the failure rows of §5 |
| Where does truncation enter: in the right-hand side, inside the sweep, after the solve? | fills the terms of (1) and fixes $\alpha$ |
| What is the rank structure of right-hand sides and initial guesses? | decides sweep counts and initial-guess contamination (Chapter 10, §4) |
| Which symmetry is conserved, and in which library convention? | decides Chapter 8 or Chapter 12, §8 |

Case chapters cite the core by chapter and equation; the core never cites a case. The application's own synthesis (its step operators, recommended settings, and benchmarks) lives in the case module.

## 8. Checks

This chapter introduces no new measurements; every entry cites the chapter whose `checks/` transcript supports it.

## 9. Summary

- The local-problem class (E, L+, L±, L~, X) selects the solver and its guarantees; the shifted family changes class at $s=E_0+1/c$.
- Guarantees hold in a metric; gauge, weighted coercivity, and non-Abelian blocks break them in stored coordinates.
- `maxdim`, then `cutoff`, then sweep count, then local `tol` bind in that order; inner tolerances belong near $\kappa_2\sqrt{\texttt{cutoff}}$.
- The error budget (1) has a coupling factor $\alpha$ wherever an operator is applied to a truncated state.
- Eleven silent failure modes have direct diagnostics; certification needs headroom, floor tightening, and direct residuals.
- Client projects attach through an interface card and cite the core one way.

---

**Links:** [[docs/01-qr-householder.md]] · [[docs/03-conditioning.md]] · [[docs/05-krylov.md]] · [[docs/06-mps-geometry.md]] · [[docs/08-abelian-symmetry.md]] · [[docs/10-dmrg-linsolve.md]] · [[docs/11-krylov-exponentiation.md]] · [[docs/12-nonabelian-symmetry.md]]
