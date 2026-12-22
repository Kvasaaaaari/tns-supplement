# Gate log: TNs Supplement restructure

## 2026-12-20 Gate 1 (migration plan v2.1): PASS

Reviewer: Claude Desktop, at the user's request. Plan: agent-bridge thread t-53a79f83, msgs 64-70. Verified read-only at c18f6bc: the working tree differed only at docs/06-mps-geometry.md:85 (Obsidian width `|982`, kept in Commit 0a); the anchored case-source token scan over docs/[01]*.md had exactly one hit, docs/08-abelian-symmetry.md:53. Phase 1 released under the conditions of msg 70, notes 1-6.

## 2026-12-20 Commit 0b delta review: docs/08-abelian-symmetry.md:53 (sym-03)

Reviewer: Claude Desktop (not the implementer). Delta: removed ` (`ref/custom_linsolver.md`, §5.1)` from item 1, "Overlap-environment arrows"; nothing else changed. Item 1 stands on core evidence: checks/08-abelian-symmetry.jl §2 (lines 104-129 at c18f6bc) builds the `dag(prime(b[j], "Link"))` environment with an outer `dag(...)`, and checks/output/08-abelian-symmetry.txt §2 lines 28-30 record `conj(b[1])` rejected, `Θ - b_eff_qn` accepted, and overlap parity 0.000000e+00. Verdict: sym-03 keeps status final and sr passed; not added to Gate 2.


## 2026-12-22 Rename delta review: 45a45d4 (nla-01 to nla-05, case-a-02)

Reviewer: Claude Desktop (not the implementer). Delta: one subtitle line per doc, "numerical-linear-algebra review" -> "TNs supplement". No prose, number, equation or check changed. Verdict: all six docs keep status final and sr passed. `--verify-d2` against 6735e42 reports this line as an unlisted hunk; that is expected.
