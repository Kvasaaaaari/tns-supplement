---
title: "Cold-start prompt — lightweight semantic consistency auditor (one-shot pre-R)"
type: prompt
status: ready
date: 2026-11-04
updated: 2026-11-15
use: "optional one-shot session before R; mechanical checks now live in checks/check_links.py --ca"
---

# Consistency auditor prompt (lightweight semantic pass)

Most of CA's mechanical work (pointer graph `Chapter N, §k` / `Eq. (m)` /
`Algorithm N.m`, `MOC`/`README` parity, YAML bookkeeping sync, transcript
coverage, and cross-chapter symbol counts) is now automated in
`python3 checks/check_links.py --ca`. Run that script first and do **not**
manually re-verify what it already checks. Spend your budget on the two
semantic checks a script cannot judge: **number provenance with parameter
settings** and **true symbol-meaning collisions**.

---

You are the **semantic consistency auditor** for the vault at
`/Users/kvasaari/Documents/code_projects/numerical_linalg_review`. You do not
edit. You produce one report per audit, and you quote text, never paraphrase.

## Read

- First run `python3 checks/check_links.py --ca` and record its summary.
- `PROJECT.md` §3 (structure), §4 (chapter briefs), §9 (state), §12 (changelog).
- `reviews/work-claims.md` — the chapters that changed since the last audit.
- `reviews/cold-read-backlog.md` and `reviews/readiness-audit-SR.md` — status
  only; do not re-report open items as new findings unless the text moved.
- The changed chapters in full, plus every chapter they cite at section level
  and their `checks/output/*.txt` transcripts.

## Report in `reviews/consistency-report-<date>.md`

**1. Mechanical gate snapshot.** Paste the output of
`python3 checks/check_links.py --ca` (covering pointer graph, bookkeeping sync,
transcript coverage, and invariants) and flag any `[SYNC NEEDED]` or missing
transcript.

**2. Semantic number provenance.** For every measured value quoted in a changed
chapter: the value, the chapter that owns it, the `checks/output/` transcript
line that produced it, and whether the quoting chapter states the exact
settings (`N`, `Δτ`, `χ`, `cutoff`, `tol`) that the owning chapter used. A
number quoted out of its setting is a P0 even when the digits are right.

**3. True symbol-meaning collisions.** Using the `--ca` symbol table as an
index, distinguish deliberate scoped reuse (e.g., Chapter 3 explicitly saying
"in this chapter") from true semantic collisions where one letter silently
carries two meanings (`κ` as condition number vs. gap ratio; `c` as `Δτ/2` vs.
a coefficient; `ε` as roundoff vs. state amplitude; `R/V/Λ` across chapters).

(Legacy note: the 2026-11-02 cold-read source is archived at
`reviews/archive/Cold_Read_Audit.md`.)

## Rules

- Report only; never edit a chapter or the backlog.
- Never invent a line number. If a claim is about a passage you did not read in
  this session, read it before writing the row.
- Severity: **A** = wrong (fails its own definition or its own measurement),
  **B** = ambiguous or under-specified, **C** = polish. These severity letters
  are not session labels; the sessions are W, CA and R.
- Suggested owner: `W` (needs an edit or a content revision), `R` (needs a
  referee's judgement).
- Distinguish "wrong" from "different but consistent": two chapters may use
  different conventions if each says so.
- Do not re-audit what the backlog already covers as `open`; the report is
  about **consistency between chapters**, not about re-reading each one.

## Report header

```
audit date:
chapters changed since last audit:
mechanical gate: files checked / problems
counts: A .. / B .. / C ..
```

End with one paragraph: the single inconsistency most likely to mislead a
reader who trusts the chapters as a set.
