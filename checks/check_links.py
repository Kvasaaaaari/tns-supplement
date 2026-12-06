#!/usr/bin/env python3
"""Vault invariants, single-source status sync, and consistency gate.

Run from the vault root:

    python3 checks/check_links.py            # links, math, fences, tags, pointers, YAML/MOC/README parity
    python3 checks/check_links.py --sync     # sync 000_Index_MOC.md and README.md status tables from chapter YAML
    python3 checks/check_links.py --ca       # also check Checks-section numbers vs outputs, transcripts & symbols
    python3 checks/check_links.py --verbose  # per-file tag/block counts

Checks, for every Markdown file outside `.obsidian/`:

1. Wikilinks `[[target]]`, `[[target|label]]`, `[[target#heading]]` resolve to a
   file in the vault (`target` may omit the `.md` suffix).
2. Relative Markdown links and image embeds resolve on disk (http(s), mailto
   and pure `#anchor` targets are skipped).
3. `$$` display-math delimiters come in pairs.
4. Fenced code blocks are closed.
5. `\\tag{n}` numbers appear in order 1..K (K = number of tags in the file).
6. Cross-chapter pointers (`Chapter N, §k`, `Chapter N, Eq. (m)`, `Algorithm N.m`)
   in `docs/*.md` resolve to existing sections, equations, or algorithm listings.
7. Single Source of Truth: each `docs/NN-*.md` frontmatter (`status:` and `sr:`)
   determines the canonical status in `000_Index_MOC.md` and `README.md`.

Inline code spans and fenced blocks are stripped before link checking, so a
link inside a code sample is not reported.
"""

import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FENCE = re.compile(r"^\s*(```|~~~)")
WIKI = re.compile(r"\[\[([^\]|#]+)(?:#[^\]|]*)?(?:\|[^\]]*)?\]\]")
MDLINK = re.compile(r"(?<!!)\[[^\]]*\]\(([^)\s]+)")
IMAGE = re.compile(r"!\[[^\]]*\]\(([^)\s]+)")
TAG = re.compile(r"\\tag\{([0-9]+)\}")
CH_REF = re.compile(
    r"Chapter\s+(\d+)(?:,\s*§(\d+(?:\.\d+)?))?(?:,?\s*Eqs?\.\s*\((\d+)\))?"
)
ALGO_REF = re.compile(r"Algorithm\s+(\d+)\.(\d+)")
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


def md_files():
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in (".obsidian", ".git")]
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


def resolve_wiki(target):
    target = target.strip()
    for cand in (target, target + ".md"):
        if os.path.isfile(os.path.join(ROOT, cand)):
            return True
    base = os.path.basename(target) + ("" if target.endswith(".md") else ".md")
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in (".obsidian", ".git")]
        if base in filenames:
            return True
    return False


def resolve_path(path, here):
    if path.startswith(("http://", "https://", "mailto:", "#")):
        return True
    path = path.split("#", 1)[0]
    if not path:
        return True
    for cand in (os.path.join(here, path), os.path.join(ROOT, path)):
        if os.path.exists(cand):
            return True
    return False


def parse_frontmatter(text):
    m = re.match(r"^---\n(.*?)\n---", text, re.S)
    if not m:
        return {}
    meta = {}
    for line in m.group(1).splitlines():
        kv = re.match(r"^([A-Za-z0-9_-]+):\s*(.+?)\s*$", line)
        if kv:
            meta[kv.group(1)] = kv.group(2).strip('"\'')
    return meta


def derive_display_status(meta):
    sr = meta.get("sr", "")
    if sr in SR_DISPLAY:
        return SR_DISPLAY[sr]
    return meta.get("status", "draft")


def build_chapter_index():
    chapters = {}
    for path in sorted(glob.glob(os.path.join(ROOT, "docs", "[0-9][0-9]-*.md"))):
        rel = os.path.relpath(path, ROOT)
        ch_num = int(os.path.basename(path)[:2])
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        secs = set(re.findall(r"^#{2,3}\s+(\d+(?:\.\d+)?)\b", text, re.M))
        tags = set(TAG.findall(text))
        algos = set(re.findall(r"^>?\s*\*\*(Algorithm\s+\d+\.\d+)\b", text, re.M))
        meta = parse_frontmatter(text)
        chapters[ch_num] = {
            "rel": rel,
            "file": os.path.basename(path),
            "secs": secs,
            "tags": tags,
            "algos": algos,
            "meta": meta,
            "display_status": derive_display_status(meta),
            "text": text,
        }
    return chapters


def check_pointer_graph(chapters):
    problems = []
    for _, info in sorted(chapters.items()):
        rel = info["rel"]
        body = strip_code(info["text"])
        for line_no, line in enumerate(body.split("\n"), 1):
            for m in CH_REF.finditer(line):
                tch = int(m.group(1))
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
                tch = int(m.group(1))
                if tch in chapters and m.group(0) not in chapters[tch]["algos"]:
                    problems.append(
                        f"{rel}:{line_no}: broken pointer '{m.group(0)}' "
                        f"(not defined in {chapters[tch]['rel']})"
                    )
    return problems


def parse_index_statuses():
    moc_path = os.path.join(ROOT, "000_Index_MOC.md")
    rd_path = os.path.join(ROOT, "README.md")
    moc_map, rd_map = {}, {}
    if os.path.isfile(moc_path):
        with open(moc_path, encoding="utf-8") as fh:
            for _, fname, status in re.findall(
                r"^\|\s*(\d+)\.\s+[^|]+\|\s*\[\[docs/([^\]]+)\]\]\s*\|\s*([^|]+?)\s*\|",
                fh.read(),
                re.M,
            ):
                moc_map[fname] = status.strip()
    if os.path.isfile(rd_path):
        with open(rd_path, encoding="utf-8") as fh:
            for fname, status in re.findall(
                r"^\|\s*\[?`?docs/(\d+-[^\]`]+)`?\]?\([^)]+\)\s*\|\s*[^|]+\|\s*([^|]+?)\s*\|",
                fh.read(),
                re.M,
            ):
                rd_map[fname] = status.strip()
    return moc_map, rd_map


def sync_index_statuses(chapters):
    """Update status cells in 000_Index_MOC.md and README.md from chapter YAML."""
    status_by_file = {info["file"]: info["display_status"] for info in chapters.values()}

    moc_path = os.path.join(ROOT, "000_Index_MOC.md")
    if os.path.isfile(moc_path):
        with open(moc_path, encoding="utf-8") as fh:
            moc_text = fh.read()
        moc_new = re.sub(
            r"^(\|\s*\d+\.\s+[^|]+\|\s*\[\[docs/([^\]]+)\]\]\s*\|\s*)([^|]+?)(\s*\|.*)$",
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

    rd_path = os.path.join(ROOT, "README.md")
    if os.path.isfile(rd_path):
        with open(rd_path, encoding="utf-8") as fh:
            rd_text = fh.read()
        rd_new = re.sub(
            r"^(\|\s*\[?`?docs/(\d+-[^\]`]+)`?\]?\([^)]+\)\s*\|\s*[^|]+\|\s*)([^|]+?)(\s*\|)$",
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


def check_bookkeeping_invariants(chapters):
    problems = []
    moc_map, rd_map = parse_index_statuses()
    for ch_num, info in sorted(chapters.items()):
        fname = info["file"]
        meta = info["meta"]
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
        expected = info["display_status"]
        m_status = moc_map.get(fname)
        r_status = rd_map.get(fname)
        if m_status != expected:
            problems.append(
                f"status drift for {fname}: YAML='{expected}' vs "
                f"000_Index_MOC.md='{m_status}' (run --sync)"
            )
        if r_status != expected:
            problems.append(
                f"status drift for {fname}: YAML='{expected}' vs "
                f"README.md='{r_status}' (run --sync)"
            )
    return problems


def check_transcript_numbers(ch_num, info):
    """Compare numbers inside `## Checks` against `checks/output/NN-*.txt`."""
    m = re.search(
        r"^##\s+(?:\d+\.\s+)?Checks\b(.*?)(?=^##\s|\Z)",
        info["text"],
        re.M | re.S,
    )
    out_files = sorted(
        glob.glob(os.path.join(ROOT, "checks", "output", f"{ch_num:02d}-*.txt"))
    )
    if not m or not out_files:
        return None
    sec = strip_code(m.group(1))
    # Strip software version tuples like "1.13.2", "0.9.32", "0.10.4"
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


def print_ca_report(chapters):
    print("\n--- CA deterministic report ---")
    print("Single-source status (from chapter YAML) & Checks/transcript coverage:")
    for ch_num, info in sorted(chapters.items()):
        jl = sorted(glob.glob(os.path.join(ROOT, "checks", f"{ch_num:02d}-*.jl")))
        txt = sorted(
            glob.glob(os.path.join(ROOT, "checks", "output", f"{ch_num:02d}-*.txt"))
        )
        jl_str = os.path.basename(jl[0]) if jl else "(none)"
        txt_str = os.path.basename(txt[0]) if txt else "(none)"
        num_res = check_transcript_numbers(ch_num, info)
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
            f"  Ch {ch_num:02d}: YAML={info['meta'].get('status')}/{info['meta'].get('sr', '-')}"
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
        for ch_num, info in sorted(chapters.items()):
            n = len(rx.findall(strip_code(info["text"])))
            if n:
                counts.append(f"Ch{ch_num:02d}:{n}")
        print(f"  {label:20s} -> {', '.join(counts)}")


def main():
    verbose = "--verbose" in sys.argv
    ca_mode = "--ca" in sys.argv
    sync_mode = "--sync" in sys.argv
    chapters = build_chapter_index()

    if sync_mode:
        sync_index_statuses(chapters)

    problems = []
    files = md_files()
    for path in files:
        rel = os.path.relpath(path, ROOT)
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
                if not resolve_wiki(target):
                    problems.append(f"{rel}:{line_no}: broken wikilink [[{target}]]")
            for target in MDLINK.findall(line):
                if not resolve_path(target, here):
                    problems.append(f"{rel}:{line_no}: broken link {target}")
            for target in IMAGE.findall(line):
                if not resolve_path(target, here):
                    problems.append(f"{rel}:{line_no}: broken image {target}")

        if verbose:
            print(f"  {rel}: {len(tags)} tags, {fences // 2} code blocks")

    problems.extend(check_pointer_graph(chapters))
    problems.extend(check_bookkeeping_invariants(chapters))

    print(f"files checked: {len(files)}")
    if problems:
        print(f"problems: {len(problems)}")
        for problem in problems:
            print("  " + problem)
    else:
        print("problems: 0")

    if ca_mode:
        print_ca_report(chapters)

    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
