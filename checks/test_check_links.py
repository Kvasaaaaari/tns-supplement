#!/usr/bin/env python3
"""Unit tests for mechanical invariants enforced by checks/check_links.py and checks/migrate_vault.py.

Run: python3 -m unittest discover -s checks -p 'test_*.py' -v
"""

import json
from pathlib import Path
import tempfile
import unittest

import check_links
import migrate_vault


VALID_NLA01 = """---
title: "Alpha Foundations"
tags:
  - numerical-linear-algebra
  - track/nla
source: "Test source"
status: final
sr: passed
series: "TNs supplement"
track: "nla"
id: "nla-01"
aliases: ["nla-01"]
requires: []
---

# Alpha Foundations

See [[docs/nla/02-beta.md]] and nla-02, §1, Eq. (1).

![Figure 1|621](../figures/fig1.png)

## 1. Setup

> **Algorithm nla-01.1 (Test algo).**

$$
a = b
\\tag{1}
$$

By Eq. (1), the system holds.
"""

VALID_NLA02 = """---
title: "Beta Methods"
tags:
  - numerical-linear-algebra
  - track/nla
source: "Test source"
status: final
sr: passed
series: "TNs supplement"
track: "nla"
id: "nla-02"
aliases: ["nla-02"]
requires: ["nla-01"]
---

# Beta Methods

See [[docs/nla/01-alpha.md]] and Algorithm nla-01.1.

## 1. Main

$$
x = y
\\tag{1}
$$

## Checks

Measured residual $1.23\\times 10^{-4}$ from `checks/nla/02-beta.jl`.
"""

VALID_MOC = """# MOC

Index links to external repo are exempt from Invariant 3: [notes](../imaginary_time_evo/README.md).

<!-- BEGIN:GENERATED_TRACK_TABLES -->
<!-- END:GENERATED_TRACK_TABLES -->

Hand-written footer preserved.
"""

VALID_README = """# README

<!-- BEGIN:GENERATED_TRACK_TABLES -->
<!-- END:GENERATED_TRACK_TABLES -->

Footer text.
"""

VALID_JL = """include(joinpath(dirname(Base.active_project()), "common.jl"))
banner("nla/02-beta")
x = randn(4)
println("res 1.230000e-04")
"""

VALID_OUT = """# nla/02-beta
res 1.230000e-04
"""


def make_fixture(tmp_str, cfg_override=None):
    base = Path(tmp_str)
    (base / "imaginary_time_evo").mkdir(parents=True, exist_ok=True)
    (base / "imaginary_time_evo" / "README.md").write_text("# Sibling Case A\n", encoding="utf-8")
    root = base / "vault"
    (root / "docs" / "figures").mkdir(parents=True, exist_ok=True)
    (root / "docs" / "nla").mkdir(parents=True, exist_ok=True)
    (root / "checks" / "nla").mkdir(parents=True, exist_ok=True)
    (root / "checks" / "output" / "nla").mkdir(parents=True, exist_ok=True)
    (root / "reviews").mkdir(parents=True, exist_ok=True)

    cfg = json.loads(json.dumps(check_links.DEFAULT_CONFIG))
    if cfg_override:
        cfg.update(cfg_override)
    (root / "checks" / "vault-config.json").write_text(json.dumps(cfg, indent=2), encoding="utf-8")

    (root / "docs" / "figures" / "fig1.png").write_bytes(b"png")
    (root / "docs" / "nla" / "01-alpha.md").write_text(VALID_NLA01, encoding="utf-8")
    (root / "docs" / "nla" / "02-beta.md").write_text(VALID_NLA02, encoding="utf-8")
    (root / "000_Index_MOC.md").write_text(VALID_MOC, encoding="utf-8")
    (root / "README.md").write_text(VALID_README, encoding="utf-8")
    (root / "checks" / "nla" / "02-beta.jl").write_text(VALID_JL, encoding="utf-8")
    (root / "checks" / "output" / "nla" / "02-beta.txt").write_text(VALID_OUT, encoding="utf-8")

    # Sync MOC and README so baseline fixture starts clean
    check_links.run_all_checks(str(root), sync_mode=True)
    return root


class CheckLinksTests(unittest.TestCase):
    def test_valid_vault_passes_and_supports_append_only_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            # Append-only gap: sym-03 without sym-01/sym-02 must pass!
            (root / "docs" / "sym").mkdir(parents=True, exist_ok=True)
            sym03 = (
                VALID_NLA02.replace("Beta Methods", "Abelian Symmetry")
                .replace("track/nla", "track/sym")
                .replace('track: "nla"', 'track: "sym"')
                .replace('id: "nla-02"', 'id: "sym-03"')
                .replace('aliases: ["nla-02"]', 'aliases: ["sym-03"]')
                .replace("checks/nla/02-beta.jl", "sym-03")
            )
            (root / "docs" / "sym" / "03-abelian.md").write_text(sym03, encoding="utf-8")
            p1 = root / "docs" / "nla" / "01-alpha.md"
            p1.write_text(p1.read_text(encoding="utf-8") + "\nSee [[docs/sym/03-abelian.md]].\n", encoding="utf-8")
            check_links.run_all_checks(str(root), sync_mode=True)
            _, docs, problems, warnings, _ = check_links.run_all_checks(str(root), check_mode=True)
            self.assertEqual(problems, [])
            self.assertEqual(warnings, [])
            self.assertIn("sym-03", docs)

    def test_parse_frontmatter_inline_and_block_lists(self):
        txt = """---
title: "Demo"
tags:
  - track/nla
  - method/qr
aliases: ["nla-01"]
requires: ["nla-02", "nla-03"]
---
Body
"""
        meta, lists = check_links.parse_frontmatter(txt)
        self.assertEqual(meta["title"], "Demo")
        self.assertEqual(lists["tags"], ["track/nla", "method/qr"])
        self.assertEqual(lists["aliases"], ["nla-01"])
        self.assertEqual(lists["requires"], ["nla-02", "nla-03"])

    def test_catches_basename_collision_and_tightened_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            # Duplicate case-insensitive basename across tracks
            (root / "docs" / "tn").mkdir(parents=True, exist_ok=True)
            dup = (
                VALID_NLA02.replace("track/nla", "track/tn")
                .replace('track: "nla"', 'track: "tn"')
                .replace('id: "nla-02"', 'id: "tn-01"')
                .replace('aliases: ["nla-02"]', 'aliases: ["tn-01"]')
            )
            (root / "docs" / "tn" / "01-Alpha.md").write_text(dup, encoding="utf-8")
            # Wrong slash-path wikilink must NOT fall back to basename walk
            p = root / "docs" / "nla" / "01-alpha.md"
            p.write_text(
                p.read_text(encoding="utf-8")
                + "\nBad wiki [[docs/wrong/02-beta.md]] and bad img ![x](figures/fig1.png).\n",
                encoding="utf-8",
            )
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("duplicate case-insensitive basename" in x for x in problems), problems)
            self.assertTrue(any("broken wikilink [[docs/wrong/02-beta.md]]" in x for x in problems), problems)
            self.assertTrue(any("broken image figures/fig1.png" in x for x in problems), problems)

    def test_catches_broken_local_and_cross_pointers_and_legacy_refs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            p = root / "docs" / "nla" / "01-alpha.md"
            p.write_text(
                p.read_text(encoding="utf-8")
                + "\nRef Eq. (99), nla-02, §9, Algorithm nla-01.9, Chapter 2, Algorithm 1.1.\n",
                encoding="utf-8",
            )
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("broken local pointer 'Eq. (99)'" in x for x in problems), problems)
            self.assertTrue(any("broken pointer 'nla-02, §9'" in x for x in problems), problems)
            self.assertTrue(any("broken pointer 'Algorithm nla-01.9'" in x for x in problems), problems)
            self.assertTrue(any("legacy chapter pointer 'Chapter 2'" in x for x in problems), problems)
            self.assertTrue(any("legacy algorithm pointer 'Algorithm 1.1'" in x for x in problems), problems)

    def test_dag_cycle_body_support_and_status_monotonicity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            # 1. Cycle: nla-01 requires nla-02 (nla-02 already requires nla-01)
            p1 = root / "docs" / "nla" / "01-alpha.md"
            p1.write_text(p1.read_text(encoding="utf-8").replace("requires: []", 'requires: ["nla-02"]'), encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("requires DAG cycle detected" in x for x in problems), problems)

        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            # 2. Missing body support for requires edge
            (root / "docs" / "tn").mkdir(parents=True, exist_ok=True)
            tn01 = (
                VALID_NLA01.replace("Alpha Foundations", "TN Geom")
                .replace("track/nla", "track/tn")
                .replace('track: "nla"', 'track: "tn"')
                .replace('id: "nla-01"', 'id: "tn-01"')
                .replace('aliases: ["nla-01"]', 'aliases: ["tn-01"]')
                .replace("Algorithm nla-01.1", "Algorithm tn-01.1")
                .replace("requires: []", 'requires: ["nla-01"]')
            )
            (root / "docs" / "tn" / "01-geom.md").write_text(tn01, encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("has no supporting wikilink or ID pointer" in x for x in problems), problems)

        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            # 3. Draft doc: final -> draft link is WARNING (not error); final -> draft requires is ERROR
            (root / "docs" / "sym").mkdir(parents=True, exist_ok=True)
            sym04 = (
                VALID_NLA02.replace("Beta Methods", "Non-Abelian")
                .replace("track/nla", "track/sym")
                .replace('track: "nla"', 'track: "sym"')
                .replace('id: "nla-02"', 'id: "sym-04"')
                .replace('aliases: ["nla-02"]', 'aliases: ["sym-04"]')
                .replace("status: final", "status: draft")
                .replace("sr: passed", "sr: pending")
            )
            (root / "docs" / "sym" / "04-nonab.md").write_text(sym04, encoding="utf-8")
            p1 = root / "docs" / "nla" / "01-alpha.md"
            p1.write_text(p1.read_text(encoding="utf-8") + "\nForward note: sym-04 and [[docs/sym/04-nonab.md]].\n", encoding="utf-8")
            check_links.run_all_checks(str(root), sync_mode=True)
            _, _, problems, warnings, _ = check_links.run_all_checks(str(root), check_mode=True)
            self.assertEqual(problems, [])
            self.assertEqual(warnings, [("nla-01", "sym-04", 2)])

            # Now make nla-01 require draft sym-04 -> must ERROR
            p1.write_text(p1.read_text(encoding="utf-8").replace("requires: []", 'requires: ["sym-04"]'), encoding="utf-8")
            _, _, problems2, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("status monotonicity error" in x for x in problems2), problems2)

    def test_sync_and_check_marker_bounded_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            moc = root / "000_Index_MOC.md"
            orig = moc.read_text(encoding="utf-8")
            # Tamper inside markers -> --check fails with diff
            moc.write_text(orig.replace("Alpha Foundations", "Stale Title"), encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root), check_mode=True)
            self.assertTrue(any("generated track tables out of sync" in x for x in problems), problems)

            # --sync repairs inside markers while preserving hand-written footer outside markers
            _, _, problems2, _, _ = check_links.run_all_checks(str(root), sync_mode=True, check_mode=True)
            self.assertEqual(problems2, [])
            self.assertIn("Hand-written footer preserved.", moc.read_text(encoding="utf-8"))

    def test_catches_cjk_in_nested_docs_and_reviews(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "reviews" / "note.md").write_text("# Review\n中文泄漏\n", encoding="utf-8")
            p = root / "docs" / "nla" / "01-alpha.md"
            p.write_text(p.read_text(encoding="utf-8") + "\n正文中文\n", encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("reviews/note.md" in x and "CJK" in x for x in problems), problems)
            self.assertTrue(any("docs/nla/01-alpha.md" in x and "CJK" in x for x in problems), problems)

    def test_catches_numeric_drift_and_warning_spam(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            p = root / "docs" / "nla" / "02-beta.md"
            p.write_text(p.read_text(encoding="utf-8").replace("1.23\\times 10^{-4}", "9.99\\times 10^{-2}"), encoding="utf-8")
            out = root / "checks" / "output" / "nla" / "02-beta.txt"
            out.write_text("┌ Warning: GMRES stopped\n" + out.read_text(encoding="utf-8"), encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("Checks numeric drift" in x for x in problems), problems)
            self.assertTrue(any("contains '┌ Warning:' stderr spam" in x for x in problems), problems)

    def test_julia_static_checks_active_project_seed_quad_and_stage(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            jl = root / "checks" / "nla" / "02-beta.jl"
            # Using @__DIR__ in subdir script must fail
            jl.write_text('include(joinpath(@__DIR__, "common.jl"))\nbanner("nla/02-beta")\n', encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("dirname(Base.active_project())" in x for x in problems), problems)

            # RNG before banner and quadratic residual without trap-demo
            jl.write_text(
                'include(joinpath(dirname(Base.active_project()), "common.jl"))\n'
                'x = randn(4)\nbanner("nla/02-beta")\n'
                'r = dot(x, A\' * (A * x)) - 2 * dot(A * x, b) + dot(b, b)\n',
                encoding="utf-8",
            )
            _, _, problems2, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("RNG call before banner" in x for x in problems2), problems2)
            self.assertTrue(any("expanded quadratic-form residual" in x for x in problems2), problems2)

            # Stage isposdef=true check
            (root / "checks" / "cases" / "case-a-implicit-ite").mkdir(parents=True, exist_ok=True)
            (root / "checks" / "output" / "cases" / "case-a-implicit-ite").mkdir(parents=True, exist_ok=True)
            (root / "checks" / "cases" / "case-a-implicit-ite" / "02-stage.jl").write_text(
                'include(joinpath(dirname(Base.active_project()), "common.jl"))\n'
                'banner("cases/case-a-implicit-ite/02-stage")\n'
                'linsolve(A, b; isposdef = true)\n',
                encoding="utf-8",
            )
            (root / "checks" / "output" / "cases" / "case-a-implicit-ite" / "02-stage.txt").write_text("ok\n", encoding="utf-8")
            _, _, problems3, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("isposdef=true invalid" in x for x in problems3), problems3)

    def test_catches_external_wikilink_orphan_figure_and_draft_marker(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "docs" / "figures" / "unused.png").write_bytes(b"png")
            p = root / "docs" / "nla" / "01-alpha.md"
            p.write_text(
                p.read_text(encoding="utf-8").replace('track: "nla"', 'track: "alg"')
                + "\n[[../outside/file.md]]\nTODO fix\n",
                encoding="utf-8",
            )
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("external wikilink" in x for x in problems), problems)
            self.assertTrue(any("orphan figure" in x for x in problems), problems)
            self.assertTrue(any("YAML track=" in x for x in problems), problems)
            self.assertTrue(any("draft marker 'TODO'" in x for x in problems), problems)

    def test_manifest_version_and_prose_leaks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "checks" / "Manifest.toml").write_text(
                '[[deps.KrylovKit]]\nversion = "0.10.4"\n', encoding="utf-8"
            )
            p = root / "docs" / "nla" / "01-alpha.md"
            p.write_text(
                p.read_text(encoding="utf-8")
                + "\nUsing KrylovKit 0.9.0 and AbsResidualTol per PROJECT.md and AGENTS.md.\n",
                encoding="utf-8",
            )
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("cited KrylovKit 0.9.0 != Manifest.toml 0.10.4" in x for x in problems), problems)
            self.assertTrue(any("internal checks/common.jl helper 'AbsResidualTol'" in x for x in problems), problems)
            self.assertTrue(any("retired spec meta-leak 'PROJECT.md'" in x for x in problems), problems)
            self.assertTrue(any("local AGENTS.md meta-leak" in x for x in problems), problems)

    def test_core_case_isolation_docs_and_anchored_tokens(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            p = root / "docs" / "nla" / "01-alpha.md"
            base = p.read_text(encoding="utf-8")
            # Benign prose mentioning 'ref/' without anchored .md/.jl must not false-positive
            p.write_text(base + "\nA generic ref/label token without extension is fine.\n", encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertEqual(problems, [])

            for tok in (
                "`ref/custom_linsolver.md`",
                "`docs/trapezoid.md`",
                "`scripts/compare_heisenberg.jl`",
                "Telum",
                "TLArray",
                "`../imaginary_time_evo/src/spectral.jl`",
            ):
                p.write_text(base + f"\nLeak: {tok}.\n", encoding="utf-8")
                _, _, problems, _, _ = check_links.run_all_checks(str(root))
                self.assertTrue(
                    any("core doc cites case A source" in x for x in problems),
                    f"expected case-source leak for {tok}, got {problems}",
                )

            p.write_text(base + "\nSee case-a-01.\n", encoding="utf-8")
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("core doc points to case id 'case-a-01'" in x for x in problems), problems)

    def test_core_script_allowlist_and_expiry_triggers(self):
        with tempfile.TemporaryDirectory() as tmp:
            # 1. Core script touching Stage-MPO outside allowlist fails; inside allowlisted sec() passes
            root = make_fixture(tmp)
            jl = root / "checks" / "nla" / "02-beta.jl"
            jl.write_text(
                'include(joinpath(dirname(Base.active_project()), "common.jl"))\n'
                'banner("nla/02-beta")\n'
                'sec("1. Pure core")\n'
                'println("res 1.230000e-04")\n'
                'sec("2. Legacy stage check")\n'
                '# Stage-MPO probe\n',
                encoding="utf-8",
            )
            _, _, problems, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("outside mixed_script_allowlist" in x for x in problems), problems)

            # Add heading to allowlist -> passes while no expiry trigger holds
            cfg_path = root / "checks" / "vault-config.json"
            cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
            cfg["mixed_script_allowlist"]["entries"] = [
                {
                    "script": "checks/nla/02-beta.jl",
                    "section_headings": ["2. Legacy stage check"],
                    "base_sha_line_ranges": ["5-6"],
                    "cited_by_cases": ["case-a-02"],
                }
            ]
            cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
            _, _, problems_ok, _, _ = check_links.run_all_checks(str(root))
            self.assertEqual(problems_ok, [])

            # Expiry trigger (ii): adding a second case directory under docs/cases/ fails CI!
            (root / "docs" / "cases" / "case-b-demo").mkdir(parents=True, exist_ok=True)
            _, _, problems_exp2, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("mixed_script_allowlist expired: additional case directory" in x for x in problems_exp2), problems_exp2)

            # Remove case-b-demo; test expiry trigger (i): all present gate2_ids status: final!
            (root / "docs" / "cases" / "case-b-demo").rmdir()
            (root / "docs" / "sym").mkdir(parents=True, exist_ok=True)
            (root / "docs" / "synthesis").mkdir(parents=True, exist_ok=True)
            sym04 = (
                VALID_NLA02.replace("track/nla", "track/sym")
                .replace('track: "nla"', 'track: "sym"')
                .replace('id: "nla-02"', 'id: "sym-04"')
                .replace('aliases: ["nla-02"]', 'aliases: ["sym-04"]')
            )
            syn01 = (
                VALID_NLA02.replace("track/nla", "track/syn")
                .replace('track: "nla"', 'track: "synthesis"')
                .replace('id: "nla-02"', 'id: "syn-01"')
                .replace('aliases: ["nla-02"]', 'aliases: ["syn-01"]')
            )
            (root / "docs" / "sym" / "04-nonab.md").write_text(sym04, encoding="utf-8")
            (root / "docs" / "synthesis" / "01-syn.md").write_text(syn01, encoding="utf-8")
            _, _, problems_exp1, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("mixed_script_allowlist expired: all Gate 2 docs" in x for x in problems_exp1), problems_exp1)

    def test_nondeterministic_mask_validation_and_bounds(self):
        specs = [
            {
                "heading": "## 3. Warmed-up wall times (non-deterministic across runs)",
                "line_regex": r"^Δτ=\d+(?:\.\d+)?\s+.+:\s+\d+(?:\.\d+)?(?:[eE][+-]?\d+)?\s+ms$",
                "min_lines": 1,
            }
        ]
        good = (
            "# cases/case-a-implicit-ite/03-synthesis\n"
            "## 1. Benchmark\nval = 1.0\n\n"
            "## 3. Warmed-up wall times (non-deterministic across runs)\n\n"
            "Δτ=0.1 Trapezoid [1/1] GMRES: 8.30 ms\n"
            "Δτ=1 Trapezoid [1/1] CG:    2 ms\n"
            "Δτ=1.0 2-site TDVP:           1.25e+02 ms\n"
        )
        masked, errs = check_links.apply_nondeterministic_masks(good, specs, "test")
        self.assertEqual(errs, [])
        self.assertEqual(masked.count("<MASKED_NONDETERMINISTIC_LINE>"), 3)

        # Msg 70 note 2: non-timing line injected inside §3 MUST fail
        bad = good + "WARNING: solver did not converge\n"
        _, errs_bad = check_links.apply_nondeterministic_masks(bad, specs, "test")
        self.assertTrue(any("non-matching line inside masked section" in e for e in errs_bad), errs_bad)

        # C3 boundedness: a subsequent ## 4 section MUST NOT be masked
        bounded = good + "\n## 4. Extra check\ndeterministic_val = 42\n"
        masked_b, errs_b = check_links.apply_nondeterministic_masks(bounded, specs, "test")
        self.assertEqual(errs_b, [])
        self.assertIn("deterministic_val = 42", masked_b)

        # Missing heading or empty section MUST fail
        empty_sec = "## 3. Warmed-up wall times (non-deterministic across runs)\n\n"
        _, errs_empty = check_links.apply_nondeterministic_masks(empty_sec, specs, "test")
        self.assertTrue(any("has 0 non-blank lines" in e for e in errs_empty), errs_empty)

    def test_independent_d2_verifier_rejects_unlisted_edits(self):
        pairs = [("Chapter 2", "nla-02", "T4_ch1")]
        ok, matched, err = migrate_vault.verify_changed_line_against_pairs(
            "See Chapter 2 for SVD.", "See nla-02 for SVD.", pairs
        )
        self.assertTrue(ok, err)
        self.assertEqual(len(matched), 1)

        # Stray 1-char prose edit alongside valid token rewrite must fail
        ok2, _, err2 = migrate_vault.verify_changed_line_against_pairs(
            "See Chapter 2 for SVD.", "See nla-02 for SVDs.", pairs
        )
        self.assertFalse(ok2)
        self.assertIn("unlisted hunk", err2)

    def test_catches_markdown_table_pipe_and_column_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            doc = root / "docs" / "nla" / "02-beta.md"
            base = doc.read_text(encoding="utf-8")

            # Clean table using \lvert/\rvert and \lVert/\rVert must pass
            good_table = (
                "\n| expr | norm | ket |\n"
                "|---|---|---|\n"
                "| $\\lvert x \\rvert$ | $\\lVert v \\rVert_2$ | $\\lvert\\psi\\rangle$ |\n"
            )
            doc.write_text(base + good_table, encoding="utf-8")
            _, _, problems_ok, _, _ = check_links.run_all_checks(str(root))
            self.assertEqual(problems_ok, [])

            # Bare `|` inside inline math in a table cell must fail (column split + bare pipe + odd $)
            bad_bare = (
                "\n| expr | note |\n"
                "|---|---|\n"
                "| $\\tau = 4|\\operatorname{Det}|$ | splits row |\n"
            )
            doc.write_text(base + bad_bare, encoding="utf-8")
            _, _, problems_bare, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("Markdown table row has" in x for x in problems_bare), problems_bare)
            self.assertTrue(any("unescaped '|' inside table inline math" in x for x in problems_bare), problems_bare)
            self.assertTrue(any("odd unescaped '$' count" in x for x in problems_bare), problems_bare)

            # Escaped `\|` inside inline math in a table cell must also fail (GFM strips backslash)
            bad_norm = (
                "\n| expr | note |\n"
                "|---|---|\n"
                "| $\\|v\\|_2$ | degraded norm |\n"
            )
            doc.write_text(base + bad_norm, encoding="utf-8")
            _, _, problems_norm, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("escaped '\\|' inside table inline math" in x for x in problems_norm), problems_norm)

            # Unescaped `|` inside inline code inside a table must fail
            bad_code = (
                "\n| cmd | note |\n"
                "|---|---|\n"
                "| `ls | grep x` | broken code pipe |\n"
            )
            doc.write_text(base + bad_code, encoding="utf-8")
            _, _, problems_code, _, _ = check_links.run_all_checks(str(root))
            self.assertTrue(any("unescaped '|' inside inline code in table cell" in x for x in problems_code), problems_code)


if __name__ == "__main__":
    unittest.main()
