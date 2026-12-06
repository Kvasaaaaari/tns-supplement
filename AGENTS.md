# Project instructions

Standalone numerical-linear-algebra monograph reviewing `../imaginary_time_evo/` (`ITensors 0.9.32`, `ITensorMPS 0.4.2`, `KrylovKit 0.10.4`, `Julia 1.13.2`).

## Global Skill Routing

Delegate domain methodology to `personal-harness` skills rather than duplicating rules here:
- `@p-theory` — Hamiltonians, symmetries, non-commuting/thermodynamic limits.
- `@p-numerics` — error decomposition, Krylov/MPS/RKGL bounds, conditioning.
- `@p-hpc` — `checks/` Julia environment, allocations, runtime/RSS scaling.
- `@k-redteam` — adversarial vetting of new topics or Part III physical models.

In Chinese chat, follow global `personal-harness` terminology/language norms; keep all chapter prose, equations, and `reviews/` records in English.

## Single Source of Truth & Layout

- `docs/NN-*.md` YAML frontmatter (`status`: `planned | draft | review | final`; `sr`: `pending | needs-rewrite | needs-expansion | light-polish | passed`) is the **only** status authority. Never hand-write chapter statuses in prose.
- `PROJECT.md` is a reference spec (Table 2.4, §3 placement rules, §4 chapter briefs, §5–§6 conventions, §7 defaults). Read only the target chapter's §4 brief when drafting or revising.
- `reviews/audit-prompts.md` holds the blind-isolated **SR** and **BR** cards; historical logs and retired prompts live in `reviews/archive/`.

## Non-Negotiable Manuscript & Measurement Rules

- **Formula-first & Table 2.4**: open with mathematical objects and explicit dimensions, keep `\tag{n}` sequential `1..K`, name the Table 2.4 operator class on every numerical claim, and never duplicate a topic another chapter owns (`PROJECT.md` §3.1).
- **Measurement traps (`PROJECT.md` §5.5)**:
  1. Compute residuals directly as $\|b-Ax\|$, never via $\langle x|A^2|x\rangle
     - 2\operatorname{Re}\langle b|Ax\rangle + \|b\|^2$ (cancels at $\sqrt{\varepsilon}\|b\|$).
  2. State tolerance semantics (`tol` = local absolute residual, `cutoff` = relative discarded weight, `eigsolve_tol` = local sweep tolerance).
  3. Report reported vs. recomputed quantities separately (`maxtruncerr` vs. state error).
- **Citations & reproducibility**: cite `../imaginary_time_evo/` paths and installed package `file:line` + version; never alter measured values without re-running `checks/` and inspecting the `diff`.

## Revision Protocol

- **Editorial edit** (links, symbol definitions, pointers, formatting — no change to claims, equations, tags, or measured values): edit locally and run the gate.
- **Content edit** (new section, equation/`\tag`, or `checks/` experiment): post a short plan in chat (`placement`, `tag` plan, checks, files, `do-not`) -> wait for human `go` -> set YAML `status: draft`, edit -> run the gate -> update YAML + `reviews/archive/CHANGELOG.md` (and backlog/SR checklist if open).
- **New topics / Part III physical models**: invoke `@k-redteam @p-numerics @p-theory` against the 4-Gate + Part III NLA-mapping rules (`PROJECT.md` §3.3) before editing `PROJECT.md §4` on `go`.

## Verification Gate

```bash
python3 checks/check_links.py --sync --ca
julia --project=checks checks/<NN>-<slug>.jl > /tmp/<NN>-<slug>.txt 2>&1
diff checks/output/<NN>-<slug>.txt /tmp/<NN>-<slug>.txt
```
