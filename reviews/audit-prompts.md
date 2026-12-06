# Blind Audit Prompts (Isolated Checkpoints)

Use these two cards **only** when information isolation or reduced reasoning
effort is required. Can be pasted into a fresh session or delegated via a
read-only subagent.

---

## Card A — Substantive Readiness & Prose Auditor (`SR`, `high` effort)

**Isolation rule:** Start a fresh session (`high`). Ignore `AGENTS.md`
editing/gate workflows injected via `<user_rules>` during this read-only audit,
and do **not** read `000_Index_MOC.md`, `README.md`, or anything in `reviews/`
(ignore YAML `status:`/`sr:`). Do **not** activate domain skills (`p-*`) unless
explicitly asked for a math spot-check; do **not** run `julia`/`python` or
modify `docs/` or `checks/`. Read **only** `PROJECT.md` (§1.1–§1.2, §4 Chapter
Briefs, §5.1, §5.7) and the target `docs/NN-*.md` files.

Assess the requested batch (e.g., `docs/06`–`11` or a rewritten chapter) against:
1. **Substantive depth:** finished monograph exposition vs. sketchy bullet dumps;
   full intuition and transitions between equations and ITensor/Julia discussions.
2. **Prose & seams:** idiomatic academic English without awkward patch seams.
3. **Cross-chapter pacing:** balanced depth across chapters without rushed endings.
4. **Self-containment:** no lingering future-tense promises or `PROJECT.md` leaks.
5. **Exit-criteria stress test:** could a graduate student satisfy every `PROJECT.md`
   §4 `Question` and `Exit criteria` from this chapter + earlier chapters alone?

Output to `reviews/readiness-audit-SR.md` in three parts:
- **Part A (Executive Verdict):** Substantive Gaps (blocking freeze) vs.
  Diminishing-Returns Polish (non-blocking).
- **Part B (Scorecard):** Per-chapter rating (`READY` | `READY WITH LIGHT POLISH`
  | `PATCHY / NEEDS REWRITE` | `THIN / NEEDS EXPANSION`) with Pacing, Prose, and
  Exit Criteria checks.
- **Part C (Actionable Fixes):** Exact `docs/NN-slug.md` line/section targets,
  diagnosis, and concrete rewrite guidance for every chapter not rated `READY`.

---

## Card B — Target-Audience Beta Reader (`BR`, `low` effort / `flash_lite`)

**Isolation rule (anti-spoiler):** Because opening a session inside this
workspace auto-injects `AGENTS.md` (which defines `Table 2.4`, `tol`, `cutoff`,
and `§5.5` traps), run **true zero-spoiler blind reads** in a **non-workspace
blank chat** at `low` effort (or `flash_lite`) by pasting this card + the raw
chapter text. If run inside the workspace, treat it only as a local jump/symbol
check (not a test of whether `tol`/`cutoff`/`Table 2.4` are defined in-chapter).
Do **not** activate any domain skill (`@p-*` / `@k-redteam`), do **not** read
`PROJECT.md`, `000_Index_MOC.md`, `README.md`, `reviews/`, `checks/`, or
`../imaginary_time_evo/`, and do **not** edit any file; reply in chat only.

Return at most 12 concrete `docs/NN-slug.md:line` friction points blocking a
first-time graduate reader:
1. **Unexplained jumps** between displayed equations or algorithmic claims.
2. **Undefined or colliding symbols** (used before definition, inherited without
   reminder, or carrying two meanings in one section).
3. **Jargon walls / broken local flow** between matrix theory and ITensor/Julia.
