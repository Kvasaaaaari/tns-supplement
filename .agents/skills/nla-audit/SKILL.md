---
name: nla-audit
description: >-
  Blind-isolated SR/BR chapter audit role for numerical_linalg_review. Use for
  running one self-review or blind-review card from reviews/audit-prompts.md
  against a target chapter in a clean thread.
---

# NLA Blind-Isolated Audit Role

Project-local audit workflow for `numerical_linalg_review` (SR / BR cards). Stack with global `@k-redteam` for adversarial mathematical/numerical verification.

## 1. True Blind Isolation (1 Audit = 1 Fresh Thread)
- Always run each chapter SR/BR audit in a **fresh conversation** (never reuse a > 100k audit thread across days or chapters).
- Lock a single `(model, effort)` for the entire audit thread — do not switch models mid-audit.

## 2. Minimal Boot Read Set
- Locate the requested card in `reviews/audit-prompts.md` via `grep -n "^##"` and read only that card.
- Read only the target `docs/NN-*.md` (and `checks/output/<NN>-*.txt` or cited `../imaginary_time_evo/` line ranges when verifying specific numbers/claims).
- Do **not** read `PROJECT.md` in full or prior unrelated chapters unless checking a cross-chapter duplication boundary.

## 3. Output & Handoff
- Write the English review record directly to `reviews/` per `reviews/audit-prompts.md` conventions.
- Summarize pass/fail verdict and concrete action items concisely, update YAML `sr:` only when authorized, and close the thread so the writer picks up in a separate `nla-write` thread.
