#!/usr/bin/env python3
"""Vault invariants, single-source status sync, and mechanical lint gate.

Run from the vault root:

    python3 checks/check_links.py                 # full lint gate
    python3 checks/check_links.py --sync          # sync 000_Index_MOC.md and README.md from chapter YAML
    python3 checks/check_links.py --ca            # include deterministic CA summary report
    python3 checks/check_links.py --run-julia 03  # run checks/03-*.jl and diff checks/output/03-*.txt
    python3 checks/check_links.py --root <dir>    # lint an alternate vault root
    python3 checks/check_links.py --verbose       # per-file tag/block counts

Enforced invariants:
1. Wikilinks `[[target]]` resolve inside the vault and never point outside (`../`).
2. Relative Markdown links and image embeds resolve on disk; no orphan figures in `docs/figures/`.
3. `$$` display-math delimiters come in pairs and fenced code blocks are closed.
4. `\\tag{n}` numbers in `docs/*.md` (and `PROJECT.md` if present) appear in order 1..K.
5. Cross-chapter (`Chapter N, §k`, `Chapter N, Eq. (m)`, `Ch. N Eq. (m)`, `Algorithm N.m`)
   and intra-chapter (`Eq. (m)`) pointers in `docs/*.md` resolve.
6. YAML frontmatter schema on core `docs/NN-*.md` and case `docs/Xn-*.md` chapters (`title`,
   `tags`, `source`, `status`, `sr`, `series`, `part`, `chapters`, part/tag alignment,
   sequential numbering per layer: core 1..N, each case letter X1..Xm),
   MOC/README status parity, and chapter reachability (MOC, README, neighbor chapter).
7. Language & cleanliness: no CJK characters in `docs/*.md` or non-archive `reviews/*.md`;
   no draft placeholders (`TODO`/`TBD`/`FIXME`) in `status: final` chapters.
8. Checks & numeric parity: every `checks/NN-*.jl` / `checks/Xn-*.jl` has a matching output, and every
   number in a chapter's `## Checks` section matches `checks/output/NN-*.txt` within 5%.
9. Source-project anchors & Manifest pins: cited `../imaginary_time_evo/<path>` (:line-range)
   paths resolve when the sibling repo is present; cited package versions match `checks/Manifest.toml`.
10. Layering: core chapters (`NN-*.md`) must not cite case chapters (`Chapter Xn`, `[[docs/Xn-...]]`)
    or case source projects (`CASE_SOURCE_TOKENS`); case chapters may cite the core.
11. Static Julia checks (`checks/NN-*.jl`): must include `common.jl` and call `banner(...)`
    before RNG calls; forbids expanded quadratic-form residuals unless `# trap-demo:`;
    forbids `isposdef = true` in non-normal stage scripts unless `# trap-demo:`.
"""

import argparse
import difflib
import glob
import os
import re
import subprocess
import sys
import tempfile

DEFAULT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FENCE = re.compile(r"^\s*(```|~~~)")
WIKI = re.compile(r"\[\[([^\]|#]+)(?:#[^\]|]*)?(?:\|[^\]]*)?\]\]")
MDLINK = re.compile(r"(?<!!)\[[^\]]*\]\(([^)\s]+)")
IMAGE = re.compile(r"!\[[^\]]*\]\(([^)\s]+)")
TAG = re.compile(r"\\tag\{([0-9]+)\}")
CHAPTER_ID = r"(?:[A-Z]\d+|\d+)"
CH_REF = re.compile(
    r"(?:Chapter|Ch\.)\s+(" + CHAPTER_ID + r")(?:,?\s*§(\d+(?:\.\d+)?))?(?:,?\s*Eqs?\.\s*\((\d+)\))?"
)
ALGO_REF = re.compile(r"Algorithm\s+(" + CHAPTER_ID + r")\.(\d+)")
CJK_RE = re.compile(r"[\u4e00-\u9fff]")
DRAFT_MARKER_RE = re.compile(r"\b(TODO|TBD|FIXME|XXX)\b")
CHAPTER_FILE_RE = re.compile(r"^(\d{2}|[A-Z]\d)-[a-z0-9]+(?:-[a-z0-9]+)*\.md$")
CHAPTER_GLOBS = ("[0-9][0-9]-*", "[A-Z][0-9]-*")

REQUIRED_YAML_KEYS = {
    "title",
    "tags",
    "source",
    "status",
    "sr",
    "series",
    "part",
    "chapters",
}
VALID_YAML_STATUSES = {"planned", "draft", "review", "final"}
VALID_SR_STATUSES = {
    "needs-rewrite",
    "needs-expansion",
    "light-polish",
    "pending",
    "passed",
}
SR_DISPLAY = {
    "needs-rewrite": "needs rewrite (SR)",
    "needs-expansion": "needs expansion (SR)",
    "light-polish": "ready (light polish)",
    "pending": "pending SR",
}
PART_FOR_CHAPTER = {
    **{str(i): ("I", "review/part-i") for i in range(1, 6)},
    **{str(i): ("II", "review/part-ii") for i in range(6, 9)},
    **{str(i): ("III", "review/part-iii") for i in range(9, 13)},
    **{str(i): ("IV", "review/part-iv") for i in range(13, 14)},
}


def chapter_id_from_file(fname):
    """'06-mps-geometry.md' -> '6'; 'A1-time-stepping.md' -> 'A1'."""
    head = fname.split("-", 1)[0]
    return head if head[:1].isalpha() else str(int(head))


def chapter_sort_key(cid):
    """Core chapters first (numeric), then case chapters by letter and number."""
    if cid[:1].isalpha():
        return (1, cid[0], int(cid[1:]))
    return (0, "", int(cid))


def chapter_prefix(cid):
    """File prefix shared by docs/, checks/ and checks/output/: '6' -> '06', 'A1' -> 'A1'."""
    return cid if cid[:1].isalpha() else f"{int(cid):02d}"


def expected_part(cid):
    """(YAML part, required tag) for a chapter id, or None if unmapped."""
    if cid[:1].isalpha():
        return (cid[0], f"review/case-{cid[0].lower()}")
    return PART_FOR_CHAPTER.get(cid)


def check_scripts(root):
    out = []
    for pat in CHAPTER_GLOBS:
        out.extend(glob.glob(os.path.join(root, "checks", pat + ".jl")))
    return sorted(out, key=lambda p: chapter_sort_key(chapter_id_from_file(os.path.basename(p))))
WATCHED_PACKAGES = ("ITensors", "ITensorMPS", "KrylovKit")
INTERNAL_HELPER_RE = re.compile(
    r"\b(TrapezoidHPD|StageNonNormal|AbsResidualTol|RelResidualTol|"
    r"RelDiscardedWeightCutoff|DualQuantity|check_converged!|"
    r"assert_solver_compatible|balanced_stage_tol)\b"
)
META_LEAK_RE = re.compile(r"\b(PROJECT\.md)\b")
CASE_SOURCE_TOKENS = {
    "A": re.compile(
        r"imaginary_time_evo|"
        r"\bsrc/(?:trapezoid|spectral|heun)\.jl\b|"
        r"\bref/[\w.-]+\.(?:md|jl)\b|"
        r"\bdocs/(?:algorithm_overview|trapezoid|spectral|benchmarks_paper_L100|telum_migration)\.md\b|"
        r"\bscripts/compare_heisenberg\.jl\b|"
        r"\bTelum\b|\bTLArray\b"
    ),
}
CASE_POINTER_RE = re.compile(r"(?:Chapters?|Ch\.)\s+(?:[^.;|\n]{0,25}?\b)?[A-Z]\d+\b|\[\[docs/[A-Z]\d-")


def check_layering(chapters):
    """Core chapters must not depend on case modules (pointers or source-project anchors)."""
    problems = []
    for cid, info in chapters.items():
        if cid[:1].isalpha():
            continue
        for line_no, line in enumerate(info["text"].split("\n"), 1):
            m = CASE_POINTER_RE.search(line)
            if m:
                problems.append(f"{info['rel']}:{line_no}: core chapter points to a case chapter ('{m.group(0)}')")
            for case, rx in CASE_SOURCE_TOKENS.items():
                t = rx.search(line)
                if t:
                    problems.append(
                        f"{info['rel']}:{line_no}: core chapter cites case {case} source '{t.group(0)}'"
                    )
    return problems


def md_files(root):
    out = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in (".obsidian", ".git"))
        for name in sorted(filenames):
            if name.endswith(".md"):
                out.append(os.path.join(dirpath, name))
    return out


def strip_code(text):
    """Remove fenced blocks and inline spans, keeping line count."""
    lines = text.split("\n")
    kept, inside = [], False
    for line in lines:
        if FENCE.match(line):
            inside = not inside
            kept.append("")
            continue
        kept.append("" if inside else re.sub(r"`[^`]*`", "", line))
    return "\n".join(kept)


def resolve_wiki(root, target):
    target = target.strip()
    if target.startswith(".."):
        return False
    for cand in (target, target + ".md"):
        if os.path.isfile(os.path.join(root, cand)):
            return True
    base = os.path.basename(target) + ("" if target.endswith(".md") else ".md")
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in (".obsidian", ".git")]
        if base in filenames:
            return True
    return False


def resolve_path(root, path, here):
    if path.startswith(("http://", "https://", "mailto:", "#")):
        return True
    path = path.split("#", 1)[0]
    if not path:
        return True
    for cand in (os.path.join(here, path), os.path.join(root, path)):
        if os.path.exists(cand):
            return True
    return False


def parse_frontmatter(text):
    m = re.match(r"^---\n(.*?)\n---", text, re.S)
    if not m:
        return {}, []
    meta = {}
    tags = []
    in_tags = False
    for line in m.group(1).splitlines():
        if in_tags:
            item = re.match(r"^\s*-\s+(.+?)\s*$", line)
            if item:
                tags.append(item.group(1).strip('"\''))
                continue
            in_tags = False
        kv = re.match(r"^([A-Za-z0-9_-]+):\s*(.*?)\s*$", line)
        if kv:
            k, v = kv.group(1), kv.group(2).strip('"\'')
            meta[k] = v
            if k == "tags" and not v:
                in_tags = True
    return meta, tags


def derive_display_status(meta):
    sr = meta.get("sr", "")
    if sr in SR_DISPLAY:
        return SR_DISPLAY[sr]
    return meta.get("status", "draft")


def build_chapter_index(root):
    chapters = {}
    paths = []
    for pat in CHAPTER_GLOBS:
        paths.extend(glob.glob(os.path.join(root, "docs", pat + ".md")))
    paths.sort(key=lambda p: chapter_sort_key(chapter_id_from_file(os.path.basename(p))))
    for path in paths:
        rel = os.path.relpath(path, root)
        fname = os.path.basename(path)
        ch_num = chapter_id_from_file(fname)
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        secs = set(re.findall(r"^#{2,3}\s+(\d+(?:\.\d+)?)\b", text, re.M))
        tags = set(TAG.findall(text))
        algos = set(re.findall(r"^>?\s*\*\*(Algorithm\s+\d+\.\d+)\b", text, re.M))
        meta, ytags = parse_frontmatter(text)
        chapters[ch_num] = {
            "rel": rel,
            "file": fname,
            "secs": secs,
            "tags": tags,
            "algos": algos,
            "meta": meta,
            "ytags": ytags,
            "display_status": derive_display_status(meta),
            "text": text,
        }
    return chapters


def check_pointer_graph(chapters):
    problems = []
    for ch_num, info in chapters.items():
        rel = info["rel"]
        body = strip_code(info["text"])
        for line_no, line in enumerate(body.split("\n"), 1):
            for m in CH_REF.finditer(line):
                tch = m.group(1) if m.group(1)[:1].isalpha() else str(int(m.group(1)))
                sec, eq = m.group(2), m.group(3)
                if tch not in chapters:
                    continue
                target = chapters[tch]
                if sec and sec not in target["secs"]:
                    problems.append(
                        f"{rel}:{line_no}: broken pointer '{m.group(0)}' "
                        f"(§{sec} not in {target['rel']})"
                    )
                if eq and eq not in target["tags"]:
                    problems.append(
                        f"{rel}:{line_no}: broken pointer '{m.group(0)}' "
                        f"(Eq. ({eq}) not in {target['rel']})"
                    )
            for m in ALGO_REF.finditer(line):
                tch = m.group(1) if m.group(1)[:1].isalpha() else str(int(m.group(1)))
                if tch in chapters and m.group(0) not in chapters[tch]["algos"]:
                    problems.append(
                        f"{rel}:{line_no}: broken pointer '{m.group(0)}' "
                        f"(not defined in {chapters[tch]['rel']})"
                    )
            # Intra-chapter Eq. (m) check (exclude cross-chapter and textbook X.Y refs)
            scrub = re.sub(
                r"(?:Chapter|Ch\.)\s+" + CHAPTER_ID + r"[^.;\n]*?Eqs?\.\s*\(\d+\)(?:\s*[–-]\s*\(\d+\))?",
                "",
                line,
            )
            scrub = re.sub(r"Lecture\s+\d+[^.;\n]*?Eqs?\.\s*\([^)]+\)", "", scrub)
            scrub = re.sub(r"Eqs?\.\s*\(\d+\.\d+\)", "", scrub)
            for eq_m in re.finditer(r"(?<![A-Za-z])Eq\.\s*\((\d+)\)", scrub):
                eq_id = eq_m.group(1)
                if eq_id not in info["tags"]:
                    problems.append(
                        f"{rel}:{line_no}: broken local pointer 'Eq. ({eq_id})' "
                        f"(no \\tag{{{eq_id}}} in {rel})"
                    )
    return problems


def parse_index_statuses(root):
    moc_path = os.path.join(root, "000_Index_MOC.md")
    rd_path = os.path.join(root, "README.md")
    moc_map, rd_map = {}, {}
    if os.path.isfile(moc_path):
        with open(moc_path, encoding="utf-8") as fh:
            for _, fname, status in re.findall(
                r"^\|\s*([A-Z]?\d+)\.\s+[^|]+\|\s*\[\[docs/([^\]]+)\]\]\s*\|\s*([^|]+?)\s*\|",
                fh.read(),
                re.M,
            ):
                moc_map[fname] = status.strip()
    if os.path.isfile(rd_path):
        with open(rd_path, encoding="utf-8") as fh:
            for fname, status in re.findall(
                r"^\|\s*\[?`?docs/((?:\d+|[A-Z]\d+)-[^\]`]+)`?\]?\([^)]+\)\s*\|\s*[^|]+\|\s*([^|]+?)\s*\|",
                fh.read(),
                re.M,
            ):
                rd_map[fname] = status.strip()
    return moc_map, rd_map


def sync_index_statuses(root, chapters):
    """Update status cells in 000_Index_MOC.md and README.md from chapter YAML."""
    status_by_file = {info["file"]: info["display_status"] for info in chapters.values()}

    moc_path = os.path.join(root, "000_Index_MOC.md")
    if os.path.isfile(moc_path):
        with open(moc_path, encoding="utf-8") as fh:
            moc_text = fh.read()
        moc_new = re.sub(
            r"^(\|\s*[A-Z]?\d+\.\s+[^|]+\|\s*\[\[docs/([^\]]+)\]\]\s*\|\s*)([^|]+?)(\s*\|.*)$",
            lambda m: (
                f"{m.group(1)}{status_by_file.get(m.group(2), m.group(3).strip())}{m.group(4)}"
            ),
            moc_text,
            flags=re.M,
        )
        if moc_new != moc_text:
            with open(moc_path, "w", encoding="utf-8") as fh:
                fh.write(moc_new)
            print("synced 000_Index_MOC.md from chapter YAML")

    rd_path = os.path.join(root, "README.md")
    if os.path.isfile(rd_path):
        with open(rd_path, encoding="utf-8") as fh:
            rd_text = fh.read()
        rd_new = re.sub(
            r"^(\|\s*\[?`?docs/((?:\d+|[A-Z]\d+)-[^\]`]+)`?\]?\([^)]+\)\s*\|\s*[^|]+\|\s*)([^|]+?)(\s*\|)$",
            lambda m: (
                f"{m.group(1)}{status_by_file.get(m.group(2), m.group(3).strip())}{m.group(4)}"
            ),
            rd_text,
            flags=re.M,
        )
        if rd_new != rd_text:
            with open(rd_path, "w", encoding="utf-8") as fh:
                fh.write(rd_new)
            print("synced README.md from chapter YAML")


def check_bookkeeping_invariants(root, chapters):
    problems = []
    moc_map, rd_map = parse_index_statuses(root)

    # Sequential chapter numbering: core 1..N, and 1..M within each case letter
    layers = {}
    for cid in chapters:
        key = cid[0] if cid[:1].isalpha() else ""
        layers.setdefault(key, []).append(int(cid[1:]) if key else int(cid))
    for key, nums in sorted(layers.items()):
        nums = sorted(nums)
        if nums != list(range(1, len(nums) + 1)):
            label = f"case {key}" if key else "core"
            problems.append(f"docs/: {label} chapter numbers not sequential 1..{len(nums)}: {nums}")

    # Track incoming links from other chapters for reachability
    chapter_links = {info["file"]: set() for info in chapters.values()}
    for _, info in chapters.items():
        for target in WIKI.findall(strip_code(info["text"])):
            base = os.path.basename(target.strip())
            if not base.endswith(".md"):
                base += ".md"
            if base in chapter_links and base != info["file"]:
                chapter_links[base].add(info["file"])

    for ch_num, info in chapters.items():
        fname = info["file"]
        meta = info["meta"]
        ytags = info["ytags"]

        if not CHAPTER_FILE_RE.match(fname):
            problems.append(f"{info['rel']}: filename does not match NN-/Xn-lowercase-slug.md")

        missing_keys = sorted(REQUIRED_YAML_KEYS - set(meta.keys()))
        if missing_keys:
            problems.append(f"{info['rel']}: missing YAML keys {missing_keys}")

        if meta.get("chapters") != str(ch_num):
            problems.append(
                f"{info['rel']}: YAML chapters='{meta.get('chapters')}' != '{ch_num}'"
            )
        ystatus = meta.get("status")
        if ystatus not in VALID_YAML_STATUSES:
            problems.append(
                f"{info['rel']}: invalid YAML status='{ystatus}' "
                f"(expected one of {sorted(VALID_YAML_STATUSES)})"
            )
        ysr = meta.get("sr")
        if ysr is not None and ysr not in VALID_SR_STATUSES:
            problems.append(
                f"{info['rel']}: invalid YAML sr='{ysr}' "
                f"(expected one of {sorted(VALID_SR_STATUSES)})"
            )

        if expected_part(ch_num):
            exp_part, exp_tag = expected_part(ch_num)
            if meta.get("part") != exp_part:
                problems.append(
                    f"{info['rel']}: YAML part='{meta.get('part')}' != expected '{exp_part}'"
                )
            if ytags and exp_tag not in ytags:
                problems.append(
                    f"{info['rel']}: YAML tags missing expected '{exp_tag}'"
                )

        if ystatus == "final":
            body = strip_code(info["text"])
            for line_no, line in enumerate(body.split("\n"), 1):
                dm = DRAFT_MARKER_RE.search(line)
                if dm:
                    problems.append(
                        f"{info['rel']}:{line_no}: draft marker '{dm.group(1)}' in status: final chapter"
                    )

        expected = info["display_status"]
        m_status = moc_map.get(fname)
        r_status = rd_map.get(fname)
        if os.path.isfile(os.path.join(root, "000_Index_MOC.md")) and m_status != expected:
            problems.append(
                f"status drift for {fname}: YAML='{expected}' vs "
                f"000_Index_MOC.md='{m_status}' (run --sync)"
            )
        if os.path.isfile(os.path.join(root, "README.md")) and r_status != expected:
            problems.append(
                f"status drift for {fname}: YAML='{expected}' vs "
                f"README.md='{r_status}' (run --sync)"
            )
        if len(chapters) > 1 and not chapter_links[fname]:
            problems.append(f"{info['rel']}: not linked from any other chapter")

    return problems


def check_orphan_figures(root, chapters):
    problems = []
    fig_dir = os.path.join(root, "docs", "figures")
    if not os.path.isdir(fig_dir):
        return problems
    all_docs_text = "\n".join(info["text"] for info in chapters.values())
    for name in sorted(os.listdir(fig_dir)):
        if name.startswith("."):
            continue
        if name not in all_docs_text:
            problems.append(f"docs/figures/{name}: orphan figure (not referenced in docs/*.md)")
    return problems


def check_language_purity(root):
    """Enforce English-only prose in docs/*.md and non-archive reviews/*.md."""
    problems = []
    targets = sorted(glob.glob(os.path.join(root, "docs", "*.md"))) + sorted(
        glob.glob(os.path.join(root, "reviews", "*.md"))
    )
    for path in targets:
        rel = os.path.relpath(path, root)
        with open(path, encoding="utf-8") as fh:
            for line_no, line in enumerate(fh, 1):
                if CJK_RE.search(line):
                    problems.append(
                        f"{rel}:{line_no}: non-English CJK text in English-only document"
                    )
    return problems


def check_transcript_numbers(root, ch_num, info):
    """Compare numbers inside `## Checks` against `checks/output/NN-*.txt`."""
    m = re.search(
        r"^##\s+(?:\d+\.\s+)?Checks\b(.*?)(?=^##\s|\Z)",
        info["text"],
        re.M | re.S,
    )
    out_files = sorted(
        glob.glob(os.path.join(root, "checks", "output", f"{chapter_prefix(ch_num)}-*.txt"))
    )
    if not m or not out_files:
        return None
    sec = strip_code(m.group(1))
    sec = re.sub(r"\b\d+\.\d+\.\d+\b", "", sec)
    with open(out_files[0], encoding="utf-8") as fh:
        out_txt = fh.read()
    out_floats = [
        float(x)
        for x in re.findall(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", out_txt)
    ]
    sci = re.findall(r"(-?\d+\.\d+)\\times\s*10\^\{(-?\d+)\}", sec)
    sec_no_sci = re.sub(r"-?\d+\.\d+\\times\s*10\^\{-?\d+\}", "", sec)
    plain = re.findall(r"(?<![A-Za-z0-9_.])(-?\d+\.\d+)", sec_no_sci)
    vals = [float(f"{a}e{b}") for a, b in sci] + [float(x) for x in plain]
    unmatched = [
        v
        for v in vals
        if not any(abs(v - ov) <= 0.05 * max(abs(v), 1e-30) for ov in out_floats)
    ]
    return len(vals), unmatched


def check_checks_parity(root, chapters):
    """Enforce that every checks/NN-*.jl has output, no warning spam, and ## Checks numbers match."""
    problems = []
    for jl_path in check_scripts(root):
        base = os.path.basename(jl_path)
        stem = base[:-3]
        out_path = os.path.join(root, "checks", "output", stem + ".txt")
        if not os.path.isfile(out_path):
            problems.append(
                f"checks/{base}: missing captured output checks/output/{stem}.txt"
            )
        else:
            with open(out_path, encoding="utf-8", errors="ignore") as ofh:
                if "┌ Warning:" in ofh.read():
                    problems.append(
                        f"checks/output/{stem}.txt: contains '┌ Warning:' stderr spam "
                        f"(pass verbosity = 0 to KrylovKit calls)"
                    )
    for ch_num, info in chapters.items():
        res = check_transcript_numbers(root, ch_num, info)
        if res is not None:
            total, unmatched = res
            if unmatched:
                problems.append(
                    f"{info['rel']}: ## Checks numeric drift — {len(unmatched)}/{total} "
                    f"value(s) unmatched in checks/output/{chapter_prefix(ch_num)}-*.txt: {unmatched[:5]}"
                )
    return problems


def check_prose_leaks(chapters):
    """Forbid internal test-harness helper names and retired spec meta-leaks in docs/*.md."""
    problems = []
    for _, info in chapters.items():
        rel = info["rel"]
        for line_no, line in enumerate(info["text"].split("\n"), 1):
            hm = INTERNAL_HELPER_RE.search(line)
            if hm:
                problems.append(
                    f"{rel}:{line_no}: internal checks/common.jl helper '{hm.group(1)}' leaked into monograph prose"
                )
            mm = META_LEAK_RE.search(line)
            if mm:
                problems.append(
                    f"{rel}:{line_no}: retired spec meta-leak '{mm.group(1)}' in monograph prose"
                )
            if "AGENTS.md" in line and "imaginary_time_evo/AGENTS.md" not in line:
                problems.append(
                    f"{rel}:{line_no}: local AGENTS.md meta-leak in monograph prose"
                )
    return problems


def parse_manifest_versions(root):
    manifest = os.path.join(root, "checks", "Manifest.toml")
    if not os.path.isfile(manifest):
        return {}
    versions = {}
    cur = None
    with open(manifest, encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"^\[\[deps\.([A-Za-z0-9_]+)\]\]", line)
            if m:
                cur = m.group(1)
                continue
            if cur in WATCHED_PACKAGES:
                vm = re.match(r'^version\s*=\s*"([^"]+)"', line)
                if vm:
                    versions[cur] = vm.group(1)
                    cur = None
    return versions


def check_manifest_and_source_anchors(root, chapters):
    problems = []
    versions = parse_manifest_versions(root)
    sibling = os.path.normpath(os.path.join(root, "..", "imaginary_time_evo"))
    has_sibling = os.path.isdir(sibling)

    src_cite_re = re.compile(
        r"`\.\./imaginary_time_evo/([A-Za-z0-9_./-]+\.[A-Za-z0-9]+)(?::(\d+)(?:-(\d+))?)?`"
    )

    for _, info in chapters.items():
        rel = info["rel"]
        for line_no, line in enumerate(info["text"].split("\n"), 1):
            for pkg, pinned in versions.items():
                for m in re.finditer(rf"\b{pkg}\s+(\d+\.\d+\.\d+)\b", line):
                    cited = m.group(1)
                    if cited != pinned:
                        # Allow documented legacy ITensorTDVP version-split reference
                        if pkg == "ITensors" and cited == "0.6.23" and "ITensorTDVP" in line:
                            continue
                        problems.append(
                            f"{rel}:{line_no}: cited {pkg} {cited} != Manifest.toml {pinned}"
                        )
            if has_sibling:
                for m in src_cite_re.finditer(line):
                    subpath, s_line, e_line = m.group(1), m.group(2), m.group(3)
                    full = os.path.join(sibling, subpath)
                    if not os.path.isfile(full):
                        problems.append(
                            f"{rel}:{line_no}: missing source-project anchor '../imaginary_time_evo/{subpath}'"
                        )
                    elif s_line:
                        with open(full, encoding="utf-8", errors="ignore") as sfh:
                            nlines = sum(1 for _ in sfh)
                        lo = int(s_line)
                        hi = int(e_line) if e_line else lo
                        if lo < 1 or hi < lo or hi > nlines:
                            problems.append(
                                f"{rel}:{line_no}: out-of-range source citation "
                                f"'../imaginary_time_evo/{subpath}:{s_line}' (file has {nlines} lines)"
                            )
    return problems


def check_julia_scripts(root):
    """Static lint of checks/NN-*.jl scripts for seeding and measurement traps."""
    problems = []
    quad_res_re = re.compile(
        r"(?:dot\([^,\n]+,\s*[^)\n]*'\s*\*\s*\([^)\n]+\)\)\s*-\s*2\s*\*|"
        r"inner\([^,\n]+,\s*[^,\n]+,\s*[^,\n]+,\s*[^)\n]+\)\s*-\s*2\s*\*)"
    )
    rng_re = re.compile(r"\b(?:rand|randn|random_mps|randomMPS)\s*\(")

    for path in check_scripts(root):
        rel = os.path.relpath(path, root)
        fname = os.path.basename(path)
        with open(path, encoding="utf-8") as fh:
            lines = fh.readlines()
        full = "".join(lines)

        if 'common.jl"' not in full and "common.jl'" not in full:
            problems.append(f"{rel}: must include common.jl for reproducible banner/seed")

        banner_line = None
        for idx, line in enumerate(lines, 1):
            stripped = line.split("#", 1)[0]
            if banner_line is None and re.search(r"\bbanner\s*\(", stripped):
                banner_line = idx
            if rng_re.search(stripped) and banner_line is None:
                if "MersenneTwister" not in stripped and "Random.seed!" not in full[: sum(len(x) for x in lines[:idx])]:
                    problems.append(
                        f"{rel}:{idx}: RNG call before banner() / explicit seed"
                    )
            if quad_res_re.search(stripped) and "# trap-demo:" not in line:
                problems.append(
                    f"{rel}:{idx}: expanded quadratic-form residual forbidden "
                    f"(use direct norm(b - A*x) or mark '# trap-demo:')"
                )
            if "stage" in fname and re.search(r"\bisposdef\s*=\s*true\b", stripped):
                if "# trap-demo:" not in line:
                    problems.append(
                        f"{rel}:{idx}: isposdef=true invalid on non-normal stage operator"
                    )
        if banner_line is None:
            problems.append(f"{rel}: missing banner(...) call (sets CHECK_SEED)")
    return problems


def run_julia_checks(root, selector):
    """Run one or all checks/NN-*.jl scripts and diff against checks/output/."""
    if selector == "all":
        scripts = check_scripts(root)
    else:
        scripts = sorted(glob.glob(os.path.join(root, "checks", f"{selector}-*.jl")))
    if not scripts:
        return [f"--run-julia: no script matching '{selector}' in checks/"]
    problems = []
    for script in scripts:
        stem = os.path.basename(script)[:-3]
        expected_path = os.path.join(root, "checks", "output", stem + ".txt")
        with tempfile.TemporaryFile(mode="w+", encoding="utf-8") as tf:
            proc = subprocess.run(
                ["julia", f"--project={os.path.join(root, 'checks')}", script],
                stdout=tf,
                stderr=subprocess.STDOUT,
                text=True,
            )
            tf.seek(0)
            captured = tf.read()
        if proc.returncode != 0:
            problems.append(f"checks/{stem}.jl: exited with code {proc.returncode}")
            continue
        if not os.path.isfile(expected_path):
            problems.append(f"checks/{stem}.jl: missing checks/output/{stem}.txt")
            continue
        with open(expected_path, encoding="utf-8") as fh:
            expected = fh.read()
        if captured != expected:
            diff_lines = list(
                difflib.unified_diff(
                    expected.splitlines(),
                    captured.splitlines(),
                    fromfile=f"checks/output/{stem}.txt",
                    tofile=f"live:{stem}.jl",
                    lineterm="",
                )
            )[:20]
            problems.append(
                f"checks/{stem}.jl: output drift vs checks/output/{stem}.txt:\n    "
                + "\n    ".join(diff_lines)
            )
    return problems


def print_ca_report(root, chapters):
    print("\n--- CA deterministic report ---")
    print("Single-source status (from chapter YAML) & Checks/transcript coverage:")
    for ch_num, info in chapters.items():
        jl = sorted(glob.glob(os.path.join(root, "checks", f"{chapter_prefix(ch_num)}-*.jl")))
        txt = sorted(
            glob.glob(os.path.join(root, "checks", "output", f"{chapter_prefix(ch_num)}-*.txt"))
        )
        jl_str = os.path.basename(jl[0]) if jl else "(none)"
        txt_str = os.path.basename(txt[0]) if txt else "(none)"
        num_res = check_transcript_numbers(root, ch_num, info)
        if num_res is None:
            num_str = "n/a"
        else:
            total, unmatched = num_res
            num_str = (
                f"{total} matched"
                if not unmatched
                else f"{total - len(unmatched)}/{total} matched, unmatched={unmatched}"
            )
        print(
            f"  Ch {chapter_prefix(ch_num):>3}: YAML={info['meta'].get('status')}/{info['meta'].get('sr', '-')}"
            f" -> '{info['display_status']}' | script={jl_str} | output={txt_str} | nums={num_str}"
        )

    watched_symbols = {
        r"\kappa": r"\\kappa",
        r"\varepsilon/\epsilon": r"\\var?epsilon",
        "c (math)": r"(?<![A-Za-z\\])c(?![A-Za-z])",
        "s (math)": r"(?<![A-Za-z\\])s(?![A-Za-z])",
        "p (math)": r"(?<![A-Za-z\\])p(?![A-Za-z])",
        r"\Lambda": r"\\Lambda",
    }
    print("\nOverloaded symbol presence across chapters (occurrence counts):")
    for label, pat in watched_symbols.items():
        rx = re.compile(pat)
        counts = []
        for ch_num, info in chapters.items():
            n = len(rx.findall(strip_code(info["text"])))
            if n:
                counts.append(f"Ch{chapter_prefix(ch_num)}:{n}")
        print(f"  {label:20s} -> {', '.join(counts)}")


def run_all_checks(root, sync_mode=False, verbose=False, ca_mode=False, run_julia=None):
    chapters = build_chapter_index(root)
    if sync_mode:
        sync_index_statuses(root, chapters)

    problems = []
    files = md_files(root)
    for path in files:
        rel = os.path.relpath(path, root)
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        here = os.path.dirname(path)

        fences = sum(1 for line in text.split("\n") if FENCE.match(line))
        if fences % 2:
            problems.append(f"{rel}: unclosed code fence")

        body = strip_code(text)
        if body.count("$$") % 2:
            problems.append(f"{rel}: odd number of $$ delimiters")

        tags = [int(m) for m in TAG.findall(text)]
        if rel == "PROJECT.md" or rel.startswith("docs" + os.sep):
            if tags != list(range(1, len(tags) + 1)):
                problems.append(
                    f"{rel}: equation tags not 1..{len(tags)} in order: {tags[:12]}"
                )

        for line_no, line in enumerate(body.split("\n"), 1):
            for target in WIKI.findall(line):
                if target.strip().startswith(".."):
                    problems.append(
                        f"{rel}:{line_no}: external wikilink [[{target}]] forbidden (use relative Markdown link)"
                    )
                elif not resolve_wiki(root, target):
                    problems.append(f"{rel}:{line_no}: broken wikilink [[{target}]]")
            for target in MDLINK.findall(line):
                if not resolve_path(root, target, here):
                    problems.append(f"{rel}:{line_no}: broken link {target}")
            for target in IMAGE.findall(line):
                if not resolve_path(root, target, here):
                    problems.append(f"{rel}:{line_no}: broken image {target}")

        if verbose:
            print(f"  {rel}: {len(tags)} tags, {fences // 2} code blocks")

    problems.extend(check_pointer_graph(chapters))
    problems.extend(check_bookkeeping_invariants(root, chapters))
    problems.extend(check_orphan_figures(root, chapters))
    problems.extend(check_language_purity(root))
    problems.extend(check_checks_parity(root, chapters))
    problems.extend(check_prose_leaks(chapters))
    problems.extend(check_layering(chapters))
    problems.extend(check_manifest_and_source_anchors(root, chapters))
    problems.extend(check_julia_scripts(root))
    if run_julia:
        problems.extend(run_julia_checks(root, run_julia))

    return files, chapters, problems


def main(argv=None):
    parser = argparse.ArgumentParser(description="Vault invariants and lint gate.")
    parser.add_argument("--root", default=DEFAULT_ROOT, help="Vault root directory")
    parser.add_argument("--sync", action="store_true", help="Sync MOC/README status tables")
    parser.add_argument("--ca", action="store_true", help="Print CA deterministic report")
    parser.add_argument("--verbose", action="store_true", help="Per-file counts")
    parser.add_argument("--run-julia", metavar="NN|Xn|all", help="Run Julia check(s) and diff output")
    args = parser.parse_args(argv)

    files, chapters, problems = run_all_checks(
        args.root,
        sync_mode=args.sync,
        verbose=args.verbose,
        ca_mode=args.ca,
        run_julia=args.run_julia,
    )

    print(f"files checked: {len(files)}")
    if problems:
        print(f"problems: {len(problems)}")
        for problem in problems:
            print("  " + problem)
    else:
        print("problems: 0")

    if args.ca:
        print_ca_report(args.root, chapters)

    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
