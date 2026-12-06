---
name: nla-write
description: >-
  Single-chapter drafting and revision role for numerical_linalg_review. Use
  when writing or revising one docs/NN-*.md chapter and its checks/ experiment
  while avoiding full-spec reads and multi-day cold starts.
---

# NLA Single-Chapter Writing Role

Project-local drafting workflow for `numerical_linalg_review`. Stack with global `@p-numerics`, `@p-theory`, or `@p-hpc` as routed in `AGENTS.md`.

## 1. Thread Scope & Minimal Boot Read Set
- **1 chapter = 1 fresh thread** (target < 120k context; compact while warm or open a new thread before starting another chapter).
- `PROJECT.md` is ~90 KB — **never** blind-read it in full. Locate the target chapter brief via `grep -n "^##" PROJECT.md` / `grep -n "Chapter <NN>" PROJECT.md`, then read only that §4 brief (≤ 150 lines).
- Boot read set: target §4 brief + target `docs/NN-*.md` + `checks/output/<NN>-*.txt` (if modifying measured results). Do not scan unrelated chapters.

## 2. Revision Protocol & Invariants
- Follow `AGENTS.md`: English prose/equations; formula-first with explicit dimensions; sequential `\tag{n}`; name Table 2.4 operator classes; direct residual $\|b - Ax\|$ (never expanded quadratic form); explicit tolerance semantics.
- For **content edits**, post a concise plan (`placement`, `tag` plan, checks, files, `do-not`) and wait for human `go` before editing.
- Never edit `AGENTS.md` or `.agents/skills/` inside an active writing thread.

## 3. Mandatory Exit Gate
Before closing the chapter task, run and verify:
```bash
python3 checks/check_links.py --sync --ca
julia --project=checks checks/<NN>-<slug>.jl > /tmp/<NN>-<slug>.txt 2>&1
diff checks/output/<NN>-<slug>.txt /tmp/<NN>-<slug>.txt
```
Update `docs/NN-*.md` YAML frontmatter (`status`, `sr`) and `reviews/archive/CHANGELOG.md` as required, then end the thread.
