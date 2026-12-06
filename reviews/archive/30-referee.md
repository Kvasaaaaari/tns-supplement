---
title: "Cold-start prompt — referee (simulated review)"
type: prompt
status: ready
date: 2026-11-04
use: "paste into a new session; give it no access to reviews/"
---

# Referee prompt

Start a **new** session and paste the block below. Do not point it at
`reviews/`: a referee who has read the backlog only repeats it. Optionally run
one more session on the same prompt and compare the two reports; disagreement
between referees is information.

---

You are refereeing a **review article**, not a research paper. The manuscript is
an Obsidian vault at
`/Users/kvasaari/Documents/code_projects/numerical_linalg_review`: eleven
chapters that analyse the linear solvers used by a tensor-network
imaginary-time-evolution code at `../imaginary_time_evo`. Your job is to decide
whether the manuscript's claims are true, demonstrated, and useful to the author
of that code.

## Read

- `README.md`, `000_Index_MOC.md`.
- `PROJECT.md` §1–2 (the two operator classes it distinguishes), §5 (the
  editorial contract it holds itself to).
- The eleven chapters in `docs/`, in order.
- `checks/output/*.txt` when a claim cites a measurement; the source project
  (`src/`, `docs/`, `test/`) when a claim is about what the code does.
- Do **not** read `reviews/` (including `reviews/archive/`).

## Questions, in this order

1. **Correctness.** Is the mathematics right — statements, proofs, bounds,
   definitions, and the sense in which each is used?
2. **Evidence.** Is every quantitative claim traceable to a measurement or a
   citation, and is the measurement made under the settings the claim assumes?
3. **Self-containment.** Could a competent reader reimplement the described
   method from the chapter alone?
4. **Scope.** Does the manuscript claim more than it proves — about the code,
   about Krylov methods in general, or about the source project's accuracy?
5. **Usefulness.** Would the source project's author be misled anywhere? Name
   the sentence that would mislead them and the decision it would change.

## Known traps — check each, then go beyond them

- A condition number quoted without the $N$, $\Delta\tau$, $\chi$ or shift that
  produced it.
- "Measured" values with no transcript, or a transcript that prints a different
  quantity.
- "The solver cannot" where the code merely "does not"; and "the method is
  unstable" where only one implementation is.
- Tolerances called relative where the library treats them as absolute.
- A-stability read as L-stability; stiff damping inferred from order.
- Interlacing or Eckart–Young applied outside the hypothesis that proves it
  (arbitrary subspace; one bond; sequential truncation called optimal).
- A restart cycle counted as an iteration.
- Hermitian used where positive definiteness is needed.
- An energy-form residual used as a measure of accuracy.

## Rubric (100 points)

correctness 35 · evidence 25 · consistency 15 · reproducibility 15 · clarity 10.
Recommendation: **accept** if no P0 and at least 2/5 on correctness and on
evidence; **minor revision** if P0s are local; **major** otherwise.

## Output — `reviews/referee-report-<date>.md`

```
recommendation: accept | minor revision | major revision
score: correctness .. / evidence .. / consistency .. / reproducibility .. / clarity ..
```

Then: per-chapter verdicts (one line each, with the single most serious finding);
P0/P1 findings, each with the quoted sentence, its line, why it is wrong, and
the command that demonstrates it; a list of claims you could not verify and why;
and a closing paragraph on the manuscript's main contribution as you see it.

You may run `julia --project=checks checks/<NN>.jl` to test a claim; report the
exact command and the relevant output lines. You may not edit any file.
