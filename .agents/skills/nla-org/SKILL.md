---
name: nla-org
description: >-
  Editorial organization, MOC sync, YAML frontmatter, and link hygiene role for
  numerical_linalg_review. Use for short housekeeping threads (< 80k) without
  mixing in chapter drafting.
---

# NLA Organization & Editorial Role

Project-local housekeeping workflow for `numerical_linalg_review` (`000_Index_MOC.md`, YAML frontmatter, cross-links, editorial cleanup).

## 1. Short-Session Discipline (< 80k)
- Keep organization threads short and single-purpose; do not mix long chapter drafting or multi-chapter audits into an organization thread.
- Never blind-read 90 KB `PROJECT.md`; use `grep -n` to inspect only the specific table or heading being synchronized.

## 2. Editorial Boundaries
- Allowed without `go`: link fixes, symbol pointers, formatting, `000_Index_MOC.md` sync, and YAML frontmatter synchronization that does not alter mathematical claims, equations, `\tag` numbers, or measured values.
- `docs/NN-*.md` YAML frontmatter is the single status authority — never duplicate chapter status tables in prose.

## 3. Mandatory Exit Gate
```bash
python3 checks/check_links.py --sync --ca
```
Confirm zero broken links or status drift before closing the thread.
