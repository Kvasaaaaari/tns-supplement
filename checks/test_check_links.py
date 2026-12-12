#!/usr/bin/env python3
"""Unit tests for mechanical invariants enforced by checks/check_links.py.

Run: python3 -m unittest checks/test_check_links.py
"""

from pathlib import Path
import tempfile
import unittest

import check_links


VALID_CH1 = """---
title: "Chapter One"
tags:
  - numerical-linear-algebra
  - review/part-i
source: "Test source"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "I"
chapters: "1"
---

# Chapter One

See [[docs/02-beta.md]] and Chapter 2, §1, Eq. (1).

## 1. Setup

$$
a = b
\\tag{1}
$$

By Eq. (1), the system holds.
"""

VALID_CH2 = """---
title: "Chapter Two"
tags:
  - numerical-linear-algebra
  - review/part-i
source: "Test source"
status: final
sr: passed
series: "Numerical linear algebra review"
part: "I"
chapters: "2"
---

# Chapter Two

See [[docs/01-alpha.md]].

## 1. Main

$$
x = y
\\tag{1}
$$

## Checks

Measured residual $1.23\\times 10^{-4}$ from `checks/02-beta.jl`.
"""

VALID_MOC = """# MOC
| Chapter | Note | Status | What it answers |
|---|---|---|---|
| 1. One | [[docs/01-alpha.md]] | final | q1 |
| 2. Two | [[docs/02-beta.md]] | final | q2 |
"""

VALID_README = """# README
| Note | What it covers | Status |
|---|---|---|
| [docs/01-alpha.md](docs/01-alpha.md) | c1 | final |
| [docs/02-beta.md](docs/02-beta.md) | c2 | final |
"""

VALID_JL = """include(joinpath(@__DIR__, "common.jl"))
banner("02-beta")
x = randn(4)
println("res 1.230000e-04")
"""

VALID_OUT = """# 02-beta
res 1.230000e-04
"""


def make_fixture(root_str):
    root = Path(root_str)
    (root / "docs" / "figures").mkdir(parents=True, exist_ok=True)
    (root / "checks" / "output").mkdir(parents=True, exist_ok=True)
    (root / "reviews").mkdir(parents=True, exist_ok=True)
    (root / "docs" / "01-alpha.md").write_text(VALID_CH1, encoding="utf-8")
    (root / "docs" / "02-beta.md").write_text(VALID_CH2, encoding="utf-8")
    (root / "000_Index_MOC.md").write_text(VALID_MOC, encoding="utf-8")
    (root / "README.md").write_text(VALID_README, encoding="utf-8")
    (root / "checks" / "02-beta.jl").write_text(VALID_JL, encoding="utf-8")
    (root / "checks" / "output" / "02-beta.txt").write_text(VALID_OUT, encoding="utf-8")
    return root


class CheckLinksTests(unittest.TestCase):
    def test_valid_vault_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_fixture(tmp)
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertEqual(problems, [])

    def test_catches_broken_local_equation_ref(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            p = root / "docs" / "01-alpha.md"
            p.write_text(p.read_text(encoding="utf-8") + "\nReferring to Eq. (99).\n", encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("broken local pointer 'Eq. (99)'" in x for x in problems), problems)

    def test_catches_cjk_in_docs_and_reviews(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "reviews" / "note.md").write_text("# Review\n中文泄漏\n", encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("non-English CJK" in x for x in problems), problems)

    def test_catches_numeric_drift_in_checks_section(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            p = root / "docs" / "02-beta.md"
            txt = p.read_text(encoding="utf-8").replace("1.23\\times 10^{-4}", "9.99\\times 10^{-2}")
            p.write_text(txt, encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("Checks numeric drift" in x for x in problems), problems)

    def test_catches_quadratic_residual_unless_trap_demo(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            jl = root / "checks" / "02-beta.jl"
            base = jl.read_text(encoding="utf-8")
            jl.write_text(base + "r = dot(x, A' * (A * x)) - 2 * dot(A * x, b) + dot(b, b)\n", encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("expanded quadratic-form residual" in x for x in problems), problems)

            jl.write_text(
                base + "r = dot(x, A' * (A * x)) - 2 * dot(A * x, b) + dot(b, b)  # trap-demo: cancellation\n",
                encoding="utf-8",
            )
            _, _, problems2 = check_links.run_all_checks(tmp)
            self.assertEqual(problems2, [])

    def test_catches_unseeded_rng_before_banner(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "checks" / "02-beta.jl").write_text(
                'include(joinpath(@__DIR__, "common.jl"))\nx = randn(4)\nbanner("02-beta")\n',
                encoding="utf-8",
            )
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("RNG call before banner" in x for x in problems), problems)

    def test_catches_stage_isposdef_true(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "checks" / "07-stage.jl").write_text(
                'include(joinpath(@__DIR__, "common.jl"))\nbanner("07")\nlinsolve(A, b; isposdef = true)\n',
                encoding="utf-8",
            )
            (root / "checks" / "output" / "07-stage.txt").write_text("ok\n", encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("isposdef=true invalid" in x for x in problems), problems)

    def test_catches_external_wikilink_and_orphan_figure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "docs" / "figures" / "unused.png").write_bytes(b"png")
            p = root / "docs" / "01-alpha.md"
            p.write_text(p.read_text(encoding="utf-8") + "\n[[../outside/file.md]]\n", encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("external wikilink" in x for x in problems), problems)
            self.assertTrue(any("orphan figure" in x for x in problems), problems)

    def test_catches_yaml_part_mismatch_and_draft_marker_in_final(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            p = root / "docs" / "01-alpha.md"
            txt = p.read_text(encoding="utf-8").replace('part: "I"', 'part: "III"') + "\nTODO fix\n"
            p.write_text(txt, encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("YAML part=" in x for x in problems), problems)
            self.assertTrue(any("draft marker 'TODO'" in x for x in problems), problems)

    def test_catches_manifest_version_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            (root / "checks" / "Manifest.toml").write_text(
                '[[deps.KrylovKit]]\nversion = "0.10.4"\n',
                encoding="utf-8",
            )
            p = root / "docs" / "01-alpha.md"
            p.write_text(p.read_text(encoding="utf-8") + "\nUsing KrylovKit 0.9.0.\n", encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("cited KrylovKit 0.9.0 != Manifest.toml 0.10.4" in x for x in problems), problems)

    def test_catches_common_jl_helper_leak_and_meta_leak_in_prose(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            p = root / "docs" / "01-alpha.md"
            p.write_text(
                p.read_text(encoding="utf-8")
                + "\nUsing AbsResidualTol per PROJECT.md §2.4 and AGENTS.md.\n",
                encoding="utf-8",
            )
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("internal checks/common.jl helper 'AbsResidualTol'" in x for x in problems), problems)
            self.assertTrue(any("retired spec meta-leak 'PROJECT.md'" in x for x in problems), problems)
            self.assertTrue(any("local AGENTS.md meta-leak" in x for x in problems), problems)

    def test_catches_warning_spam_in_captured_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = make_fixture(tmp)
            out = root / "checks" / "output" / "02-beta.txt"
            out.write_text("┌ Warning: GMRES stopped\n" + out.read_text(encoding="utf-8"), encoding="utf-8")
            _, _, problems = check_links.run_all_checks(tmp)
            self.assertTrue(any("contains '┌ Warning:' stderr spam" in x for x in problems), problems)

    def test_four_part_chapter_mapping(self):
        self.assertEqual(check_links.PART_FOR_CHAPTER[8], ("III", "review/part-iii"))
        self.assertEqual(check_links.PART_FOR_CHAPTER[9], ("III", "review/part-iii"))
        self.assertEqual(check_links.PART_FOR_CHAPTER[10], ("III", "review/part-iii"))
        self.assertEqual(check_links.PART_FOR_CHAPTER[11], ("IV", "review/part-iv"))
        self.assertEqual(check_links.PART_FOR_CHAPTER[14], ("IV", "review/part-iv"))


if __name__ == "__main__":
    unittest.main()
