# Gate log: TNs Supplement restructure

## 2026-12-20 Gate 1 (migration plan v2.1): PASS

Reviewer: Claude Desktop, at the user's request. Plan: agent-bridge thread t-53a79f83, msgs 64-70. Verified read-only at c18f6bc: the working tree differed only at docs/06-mps-geometry.md:85 (Obsidian width `|982`, kept in Commit 0a); the anchored case-source token scan over docs/[01]*.md had exactly one hit, docs/08-abelian-symmetry.md:53. Phase 1 released under the conditions of msg 70, notes 1-6.

## 2026-12-20 Commit 0b delta review: docs/08-abelian-symmetry.md:53 (sym-03)

Reviewer: Claude Desktop (not the implementer). Delta: removed ` (`ref/custom_linsolver.md`, §5.1)` from item 1, "Overlap-environment arrows"; nothing else changed. Item 1 stands on core evidence: checks/08-abelian-symmetry.jl §2 (lines 104-129 at c18f6bc) builds the `dag(prime(b[j], "Link"))` environment with an outer `dag(...)`, and checks/output/08-abelian-symmetry.txt §2 lines 28-30 record `conj(b[1])` rejected, `Θ - b_eff_qn` accepted, and overlap parity 0.000000e+00. Verdict: sym-03 keeps status final and sr passed; not added to Gate 2.


## 2026-12-22 Rename delta review: 45a45d4 (nla-01 to nla-05, case-a-02)

Reviewer: Claude Desktop (not the implementer). Delta: one subtitle line per doc, "numerical-linear-algebra review" -> "TNs supplement". No prose, number, equation or check changed. Verdict: all six docs keep status final and sr passed. `--verify-d2` against 6735e42 reports this line as an unlisted hunk; that is expected.

## 2026-12-24 Gate 2 sign-off and full-vault audit delta (17 docs)

Reviewer: Claude Desktop (not the implementer). Thread t-d8955269, msgs 152-161. Signed diff on 4017b27: shasum c8389c92 over docs, checks, README.md, 000_Index_MOC.md, AGENTS.md (plus the review-exempt alg-02 §4/§4.1 wording tweak from msg 161). Audit findings 1.1-1.15 and follow-ups M1-M5 closed. CI passes; all 16 Julia scripts were rerun, and transcripts reproduce except wall-time rows in case-a-03. Verdict: sym-01, sym-02, sym-04, syn-01 cleared for status final and flipped to sr passed (status remains draft in this commit solely until 2C empties mixed_script_allowlist, whose CI expiry trigger fires when all four Gate 2 docs are final); nla-02 to nla-05, sym-03, tn-01, tn-02, alg-01 to alg-03, case-a-01 to case-a-03 keep final / passed. `--verify-d2` against 6735e42 is expected to report these edits as unlisted hunks. Open: nla-01 Eq. (19) block shapes and the Lecture 16 description; 2C mixed_script_allowlist cleanup and final status flip.
