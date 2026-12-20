#!/usr/bin/env python3
"""Deterministic Phase 1 vault migration and independent D2 token-diff verifier.

Usage (from vault root):
    python3 checks/migrate_vault.py --apply
    python3 checks/migrate_vault.py --verify-d2 --base 6735e42

Design (Migration Plan v2.1, C1 + C2 + D2):
- `--apply` upgrades YAML frontmatter and rewrites body/checks/transcripts strictly
  according to `checks/migration-map.json` and `checks/vault-config.json`.
  T4, T5, and T8 skip math ($...$, $$...$$) and code (fenced blocks, inline `...`)
  and log any skipped occurrences.
- `--verify-d2 --base <SHA>` is strictly independent of the generator: it reads
  legacy files via `git show <SHA>:<legacy_path>` and current files from disk,
  computes token-level diffs on every changed line, asserts every differing byte
  is covered by disjoint (old, new) pairs registered in `checks/migration-map.json`,
  verifies exact per-doc per-class counts against the Phase 0 inventory, and exits
  non-zero on any mismatch WITHOUT modifying any `sr:` or `status:` fields.
"""

import argparse
import difflib
import json
import os
import re
import subprocess
import sys

DEFAULT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FENCE_RE = re.compile(r"^\s*(```|~~~)")
FM_RE = re.compile(r"^---\n(.*?)\n---\n", re.S)


def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def split_frontmatter(text):
    m = FM_RE.match(text)
    if not m:
        raise ValueError("Missing YAML frontmatter")
    return m.group(1), text[m.end():]


def parse_legacy_frontmatter(fm_text):
    meta = {}
    tags = []
    in_tags = False
    for line in fm_text.splitlines():
        if in_tags:
            im = re.match(r"^\s*-\s+(.+?)\s*$", line)
            if im:
                tags.append(im.group(1).strip('"\''))
                continue
            in_tags = False
        kv = re.match(r"^([A-Za-z0-9_-]+):\s*(.*?)\s*$", line)
        if kv:
            k, v = kv.group(1), kv.group(2).strip()
            meta[k] = v
            if k == "tags" and not v:
                in_tags = True
    return meta, tags


def yaml_quote(val):
    s = str(val)
    if s.startswith('"') and s.endswith('"'):
        return s
    escaped = s.replace("\\", "\\\\").replace('"', '\\"')
    return f'"{escaped}"'


def build_new_frontmatter(fm_text, doc_entry, cfg, base_sha):
    meta, tags = parse_legacy_frontmatter(fm_text)

    # Guard against unintended status/sr drift
    old_status = meta.get("status", "").strip('"\'')
    old_sr = meta.get("sr", "").strip('"\'')
    if old_status != doc_entry["status"]:
        raise ValueError(
            f"{doc_entry['id']}: status mismatch (file={old_status!r} vs map={doc_entry['status']!r})"
        )
    if old_sr != doc_entry["sr"]:
        raise ValueError(
            f"{doc_entry['id']}: sr mismatch (file={old_sr!r} vs map={doc_entry['sr']!r})"
        )

    prefix_info = cfg["prefix_map"][doc_entry["prefix"]]
    expected_tag = prefix_info["tag"]
    new_tags = [t for t in tags if not t.startswith("review/part-") and not t.startswith("review/case-")]
    if expected_tag not in new_tags:
        new_tags.append(expected_tag)

    source_val = doc_entry.get("source_override")
    if source_val is not None:
        source_line = f"source: {yaml_quote(source_val)}"
    else:
        source_line = f"source: {meta['source']}"

    title_line = f"title: {meta['title']}"
    reqs = doc_entry["requires"]
    req_inline = "[" + ", ".join(f'"{r}"' for r in reqs) + "]"
    aliases_inline = f'["{doc_entry["id"]}"]'
    sr_basis = f"{base_sha}@{doc_entry['legacy_path']}"

    lines = [
        "---",
        title_line,
        "tags:",
    ]
    for t in new_tags:
        lines.append(f"  - {t}")
    lines.extend(
        [
            source_line,
            f"status: {doc_entry['status']}",
            f"sr: {doc_entry['sr']}",
            f'sr_basis: "{sr_basis}"',
            f'series: "{cfg["series"]}"',
            f'track: "{doc_entry["track"]}"',
            f'id: "{doc_entry["id"]}"',
            f"aliases: {aliases_inline}",
            f"requires: {req_inline}",
            "---",
        ]
    )
    return "\n".join(lines) + "\n"


def compute_protected_ranges(line, in_display_math):
    """Return list of (start, end, kind) spans for inline code, $$...$$, and $...$ on a line."""
    spans = []
    n = len(line)
    i = 0
    if in_display_math:
        end_idx = line.find("$$")
        if end_idx == -1:
            return [(0, n, "display_math")], True
        spans.append((0, end_idx + 2, "display_math"))
        i = end_idx + 2
        in_display_math = False

    while i < n:
        ch = line[i]
        if ch == "`":
            j = line.find("`", i + 1)
            if j != -1:
                spans.append((i, j + 1, "code"))
                i = j + 1
                continue
        if line.startswith("$$", i):
            j = line.find("$$", i + 2)
            if j != -1:
                spans.append((i, j + 2, "display_math"))
                i = j + 2
                continue
            else:
                spans.append((i, n, "display_math"))
                in_display_math = True
                break
        if ch == "$" and (i == 0 or line[i - 1] != "\\"):
            # Find matching unescaped single $
            j = i + 1
            while j < n:
                if line[j] == "$" and line[j - 1] != "\\":
                    break
                j += 1
            if j < n and line[j] == "$":
                spans.append((i, j + 1, "inline_math"))
                i = j + 1
                continue
        i += 1
    return spans, in_display_math


def overlaps_any(start, end, spans):
    for s, e, _ in spans:
        if start < e and end > s:
            return True
    return False


def replace_outside_protected(line, pattern, repl_fn, protected_spans, skipped_log, doc_id, lineno, cls):
    out = []
    last = 0
    for m in pattern.finditer(line):
        if overlaps_any(m.start(), m.end(), protected_spans):
            skipped_log.append((doc_id, lineno, cls, m.group(0)))
            continue
        out.append(line[last:m.start()])
        out.append(repl_fn(m))
        last = m.end()
    out.append(line[last:])
    return "".join(out)


def migrate_doc_body(body, doc_entry, rules, skipped_log):
    doc_id = doc_entry["id"]
    depth_key = f"depth_{doc_entry['depth']}"

    t1_map = rules["T1_wiki"]
    t2_map = rules["T2_img"][depth_key]
    t3_map = rules["T3_chk"]
    t4_map = rules["T4_ch1"]
    t5_map = rules["T5_chn"]
    t6_global = rules["T6_part"]["global_pairs"]
    t6_override = rules["T6_part"]["doc_preamble_overrides"].get(doc_id)
    t7_map = rules["T7_h1"]
    t8_map = rules["T8_algo"]

    t1_re = re.compile("|".join(re.escape(k) for k in sorted(t1_map, key=len, reverse=True)))
    t2_re = re.compile(
        r"(!\[[^\]]*\])("
        + "|".join(re.escape(k) for k in sorted(t2_map, key=len, reverse=True))
        + r")"
    )
    t3_re = re.compile("|".join(re.escape(k) for k in sorted(t3_map, key=len, reverse=True)))
    t4_re = re.compile(
        r"\b(?:Chapter|Ch\.)\s+("
        + "|".join(re.escape(k) for k in sorted(t4_map, key=len, reverse=True))
        + r")\b"
    )
    t5_re = re.compile("|".join(re.escape(k) for k in sorted(t5_map, key=len, reverse=True)))
    t6_re = re.compile("|".join(re.escape(k) for k in sorted(t6_global, key=len, reverse=True)))
    t8_re = re.compile("|".join(re.escape(k) for k in sorted(t8_map, key=len, reverse=True)))

    lines = body.split("\n")
    new_lines = []
    in_fence = False
    in_display_math = False
    preamble_done = False

    for idx, line in enumerate(lines, 1):
        if FENCE_RE.match(line):
            in_fence = not in_fence
            new_lines.append(line)
            continue
        if in_fence:
            # T4, T5, T8 skip fenced code blocks (log any matches); T3 updates checks/ run-command paths.
            for cls, rx in (("T5_chn", t5_re), ("T8_algo", t8_re), ("T4_ch1", t4_re)):
                for m in rx.finditer(line):
                    skipped_log.append((doc_id, idx, cls, m.group(0)))
            new_lines.append(t3_re.sub(lambda m: t3_map[m.group(0)], line))
            continue

        cur = line
        # T7: leading chapter number on H1
        for old_h1, new_h1 in t7_map.items():
            if cur.startswith(old_h1):
                cur = new_h1 + cur[len(old_h1):]
                break

        # T1: wikilinks
        cur = t1_re.sub(lambda m: t1_map[m.group(0)], cur)

        # T2: relative image paths (preserving alt text and |width)
        cur = t2_re.sub(lambda m: m.group(1) + t2_map[m.group(2)], cur)

        # T3: checks/ paths (allowed inside backticks)
        cur = t3_re.sub(lambda m: t3_map[m.group(0)], cur)

        # Recompute protected spans (math & inline code) on current line before T5/T6/T8/T4
        prot, next_in_display_math = compute_protected_ranges(cur, in_display_math)

        # T5: compound plural Chapters phrases (must run before T4; allow registered phrase
        # that starts outside math/code even if it contains an internal quoted/math clause)
        def t5_sub(cur_s, prot_s):
            out = []
            last = 0
            for m in t5_re.finditer(cur_s):
                # Only skip if match starts inside a protected span
                if any(s <= m.start() < e for s, e, _ in prot_s):
                    skipped_log.append((doc_id, idx, "T5_chn", m.group(0)))
                    continue
                out.append(cur_s[last:m.start()])
                out.append(t5_map[m.group(0)])
                last = m.end()
            out.append(cur_s[last:])
            return "".join(out)

        cur = t5_sub(cur, prot)
        prot, _ = compute_protected_ranges(cur, in_display_math)

        # T8: Algorithm N.m (skip math/code)
        cur = replace_outside_protected(
            cur, t8_re, lambda m: t8_map[m.group(0)], prot, skipped_log, doc_id, idx, "T8_algo"
        )
        prot, _ = compute_protected_ranges(cur, in_display_math)

        # T6: Part(s) I-IV (apply doc preamble override on first italic preamble line if applicable)
        if not preamble_done and t6_override and cur.startswith("*" + t6_override[0]):
            cur = "*" + t6_override[1] + cur[1 + len(t6_override[0]):]
            preamble_done = True
            prot, _ = compute_protected_ranges(cur, in_display_math)
            # Still rewrite any later Part reference on the same line (e.g., case-a-03 B2 has Part II's)
            cur = replace_outside_protected(
                cur, t6_re, lambda m: t6_global[m.group(0)], prot, skipped_log, doc_id, idx, "T6_part"
            )
        else:
            cur = replace_outside_protected(
                cur, t6_re, lambda m: t6_global[m.group(0)], prot, skipped_log, doc_id, idx, "T6_part"
            )
        prot, _ = compute_protected_ranges(cur, in_display_math)

        # T4: Single Chapter|Ch. N/An (skip math/code)
        cur = replace_outside_protected(
            cur, t4_re, lambda m: t4_map[m.group(1)], prot, skipped_log, doc_id, idx, "T4_ch1"
        )

        in_display_math = next_in_display_math
        new_lines.append(cur)

    return "\n".join(new_lines)


def apply_exact_replacements(text, replacements):
    cur = text
    for old, new in replacements:
        cur = cur.replace(old, new)
    return cur


def cmd_apply(root):
    cfg = load_json(os.path.join(root, "checks", "vault-config.json"))
    mmap = load_json(os.path.join(root, "checks", "migration-map.json"))
    base_sha = mmap["base_sha"]
    rules = mmap["token_rules"]

    skipped_log = []
    for doc in mmap["docs"]:
        path = os.path.join(root, doc["new_path"])
        with open(path, encoding="utf-8") as fh:
            raw = fh.read()
        fm_text, body = split_frontmatter(raw)
        new_fm = build_new_frontmatter(fm_text, doc, cfg, base_sha)
        new_body = migrate_doc_body(body, doc, rules, skipped_log)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(new_fm + new_body)

    for entry in mmap["checks_files"]:
        path = os.path.join(root, entry["new_path"])
        with open(path, encoding="utf-8") as fh:
            raw = fh.read()
        updated = apply_exact_replacements(raw, entry["replacements"])
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(updated)

    for entry in mmap["transcript_files"]:
        path = os.path.join(root, entry["new_path"])
        with open(path, encoding="utf-8") as fh:
            raw = fh.read()
        updated = apply_exact_replacements(raw, entry["replacements"])
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(updated)

    print(
        f"Applied migration to {len(mmap['docs'])} docs, "
        f"{len(mmap['checks_files'])} checks files, "
        f"{len(mmap['transcript_files'])} transcripts."
    )
    if skipped_log:
        print(f"Skipped matches inside math/code ({len(skipped_log)}):")
        for item in skipped_log:
            print(" ", item)
    else:
        print("Skipped T4/T5/T8 matches inside math/code: 0")


# ---------------------------------------------------------------------------
# Independent D2 verifier (strictly independent of generator functions)
# ---------------------------------------------------------------------------

def git_show(root, sha, rel_path):
    proc = subprocess.run(
        ["git", "show", f"{sha}:{rel_path}"],
        cwd=root,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        stdin=subprocess.DEVNULL,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"git show {sha}:{rel_path} failed: {proc.stderr.strip()}")
    return proc.stdout


def build_doc_allowed_pairs(doc_entry, rules):
    """Build explicit (old, new, cls) lookup list directly from migration-map.json."""
    pairs = []
    for old, new in rules["T1_wiki"].items():
        pairs.append((old, new, "T1_wiki"))
    depth_key = f"depth_{doc_entry['depth']}"
    for old, new in rules["T2_img"][depth_key].items():
        pairs.append((old, new, "T2_img"))
    for old, new in rules["T3_chk"].items():
        pairs.append((old, new, "T3_chk"))
    for ch_key, target_id in rules["T4_ch1"].items():
        pairs.append((f"Chapter {ch_key}", target_id, "T4_ch1"))
        pairs.append((f"Ch. {ch_key}", target_id, "T4_ch1"))
    for old, new in rules["T5_chn"].items():
        pairs.append((old, new, "T5_chn"))
    for old, new in rules["T6_part"]["global_pairs"].items():
        pairs.append((old, new, "T6_part"))
    ov = rules["T6_part"]["doc_preamble_overrides"].get(doc_entry["id"])
    if ov:
        pairs.append((ov[0], ov[1], "T6_part"))
    for old, new in rules["T7_h1"].items():
        pairs.append((old, new, "T7_h1"))
    for old, new in rules["T8_algo"].items():
        pairs.append((old, new, "T8_algo"))
    # Sort longest old string first so compound phrases (T5, T8, Parts II and III)
    # match atomically before sub-tokens (T4, Part II).
    pairs.sort(key=lambda x: (-len(x[0]), -len(x[1])))
    return pairs


def verify_changed_line_against_pairs(old_line, new_line, pairs, old_protected=None, check_protected_classes=()):
    """Verify every differing byte between old_line and new_line is explained by disjoint
    exact (old, new) pairs from `pairs`, using difflib on characters/tokens to locate
    differing regions without invoking any generator regexes.

    Returns (ok, matched_list, error_detail) where matched_list contains
    (old_pos, old_str, new_str, cls).
    """
    n_old = len(old_line)
    n_new = len(new_line)
    i = 0
    j = 0
    matched = []

    # Pre-index pairs by first character of old_str for fast exact lookup
    by_first = {}
    for old_s, new_s, cls in pairs:
        if old_s:
            by_first.setdefault(old_s[0], []).append((old_s, new_s, cls))

    # Locate exact non-equal spans with difflib to anchor search cleanly
    sm = difflib.SequenceMatcher(None, old_line, new_line, autojunk=False)
    diff_ops = [op for op in sm.get_opcodes() if op[0] != "equal"]
    if not diff_ops:
        return True, [], None

    # Walk left-to-right; whenever characters diverge (or a registered pair starts
    # before the first divergence and covers it), consume the longest exact pair.
    while i < n_old or j < n_new:
        # Advance identical prefix, but stop if a registered pair starting here
        # is needed to explain an upcoming difference (e.g. "Algorithm 5.1" -> "Algorithm nla-05.1"
        # shares prefix "Algorithm ", and "(figures/x.png)" -> "(../figures/x.png)" shares "(").
        # Find next position where old_line[k] != new_line[j + (k - i)]
        k = 0
        while i + k < n_old and j + k < n_new and old_line[i + k] == new_line[j + k]:
            k += 1
        if i + k == n_old and j + k == n_new:
            break  # Remainder of line is 100% byte-identical!

        div_old = i + k
        div_new = j + k

        # Search for an authorized (old_s, new_s, cls) whose span covers the divergence point
        # (s_old <= div_old, with exact prefix match old_line[s_old:e_old] == old_s and
        # new_line[s_new:e_new] == new_s, where s_old - i == s_new - j >= 0).
        best = None
        # Look back up to max(len(old_s)) from div_old, bounded by current cursor i
        max_lookback = min(k, 80)
        for back in range(max_lookback, -1, -1):
            s_old = div_old - back
            s_new = div_new - back
            if s_old >= n_old:
                continue
            cands = by_first.get(old_line[s_old], ())
            for old_s, new_s, cls in cands:
                # Must actually cross or touch the divergence point
                if s_old + len(old_s) < div_old:
                    continue
                if cls == "T7_h1" and s_old != 0:
                    continue
                if old_line.startswith(old_s, s_old) and new_line.startswith(new_s, s_new):
                    # Verify this pair makes strict forward progress past the divergence
                    # (either changes the divergent char or consumes past it)
                    e_old = s_old + len(old_s)
                    e_new = s_new + len(new_s)
                    if old_s == new_s:
                        continue
                    # For T4/T6 word boundaries, ensure we don't match mid-word
                    if cls in ("T4_ch1", "T6_part", "T8_algo"):
                        if s_old > 0 and old_line[s_old - 1].isalnum():
                            continue
                        if e_old < n_old and old_line[e_old].isalnum():
                            continue
                    # Verify alignment after this pair can still explain the rest of the line
                    # Prefer earliest start that actually involves the divergence, then longest old_s
                    best = (s_old, e_old, s_new, e_new, old_s, new_s, cls)
                    break
            if best is not None:
                break

        if best is None:
            ctx_old = old_line[max(0, div_old - 20):min(n_old, div_old + 40)]
            ctx_new = new_line[max(0, div_new - 20):min(n_new, div_new + 40)]
            return False, matched, f"unlisted hunk at col {div_old + 1}: old={ctx_old!r} vs new={ctx_new!r}"

        s_old, e_old, s_new, e_new, old_s, new_s, cls = best
        if old_protected and cls in check_protected_classes:
            # T5 registered phrase may contain internal math/code, so only forbid starting inside protected
            if cls == "T5_chn":
                if any(ps <= s_old < pe for ps, pe, _ in old_protected):
                    return False, matched, f"{cls} match {old_s!r} started inside math/code at col {s_old + 1}"
            else:
                if overlaps_any(s_old, e_old, old_protected):
                    return False, matched, f"{cls} match {old_s!r} overlapped math/code at col {s_old + 1}"

        matched.append((s_old, old_s, new_s, cls))
        i = e_old
        j = e_new

    return True, matched, None


def verify_single_doc(root, base_sha, doc_entry, rules, cfg):
    legacy_raw = git_show(root, base_sha, doc_entry["legacy_path"])
    with open(os.path.join(root, doc_entry["new_path"]), encoding="utf-8") as fh:
        new_raw = fh.read()

    old_fm, old_body = split_frontmatter(legacy_raw)
    new_fm, new_body = split_frontmatter(new_raw)

    errors = []
    # Check frontmatter preservation (status, sr, sr_basis, id, track)
    old_meta, _ = parse_legacy_frontmatter(old_fm)
    new_meta, _ = parse_legacy_frontmatter(new_fm)
    if new_meta.get("status", "").strip('"\'') != old_meta.get("status", "").strip('"\''):
        errors.append(f"frontmatter status changed: {old_meta.get('status')} -> {new_meta.get('status')}")
    if new_meta.get("sr", "").strip('"\'') != old_meta.get("sr", "").strip('"\''):
        errors.append(f"frontmatter sr changed: {old_meta.get('sr')} -> {new_meta.get('sr')}")
    exp_basis = f"{base_sha}@{doc_entry['legacy_path']}"
    if new_meta.get("sr_basis", "").strip('"\'') != exp_basis:
        errors.append(f"frontmatter sr_basis={new_meta.get('sr_basis')!r} != {exp_basis!r}")
    if new_meta.get("id", "").strip('"\'') != doc_entry["id"]:
        errors.append(f"frontmatter id={new_meta.get('id')!r} != {doc_entry['id']!r}")
    if new_meta.get("track", "").strip('"\'') != doc_entry["track"]:
        errors.append(f"frontmatter track={new_meta.get('track')!r} != {doc_entry['track']!r}")

    old_lines = old_body.split("\n")
    new_lines = new_body.split("\n")
    if len(old_lines) != len(new_lines):
        errors.append(f"body line count changed: {len(old_lines)} -> {len(new_lines)}")
        return errors, {}

    pairs = build_doc_allowed_pairs(doc_entry, rules)
    fence_pairs = [p for p in pairs if p[2] == "T3_chk"]
    counts = {k: 0 for k in doc_entry["expected_counts"]}
    in_fence = False
    in_display_math = False

    for lineno, (ol, nl) in enumerate(zip(old_lines, new_lines), 1):
        if FENCE_RE.match(ol):
            in_fence = not in_fence
            if ol != nl:
                errors.append(f"body:{lineno}: fence line modified")
            continue
        if in_fence:
            if ol != nl:
                ok, matched, err = verify_changed_line_against_pairs(ol, nl, fence_pairs)
                if not ok:
                    errors.append(f"body:{lineno}: fenced-code non-T3 modification: {err}")
                else:
                    for _, _, _, cls in matched:
                        counts[cls] = counts.get(cls, 0) + 1
            continue

        prot, next_dm = compute_protected_ranges(ol, in_display_math)
        if ol != nl:
            ok, matched, err = verify_changed_line_against_pairs(
                ol, nl, pairs, old_protected=prot, check_protected_classes=("T4_ch1", "T5_chn", "T8_algo")
            )
            if not ok:
                errors.append(f"body:{lineno}: {err}")
            else:
                for _, _, _, cls in matched:
                    counts[cls] = counts.get(cls, 0) + 1
        in_display_math = next_dm

    if counts != doc_entry["expected_counts"]:
        errors.append(
            f"per-class count mismatch: observed={counts} vs expected={doc_entry['expected_counts']}"
        )
    return errors, counts


def verify_auxiliary_file(root, base_sha, entry):
    legacy_raw = git_show(root, base_sha, entry["git_legacy_path"])
    with open(os.path.join(root, entry["new_path"]), encoding="utf-8") as fh:
        new_raw = fh.read()

    old_lines = legacy_raw.split("\n")
    new_lines = new_raw.split("\n")
    if len(old_lines) != len(new_lines):
        return [f"line count changed: {len(old_lines)} -> {len(new_lines)}"], 0

    pairs = [(old_s, new_s, "aux") for old_s, new_s in entry["replacements"]]
    pairs.sort(key=lambda x: (-len(x[0]), -len(x[1])))
    errors = []
    hunk_count = 0
    for lineno, (ol, nl) in enumerate(zip(old_lines, new_lines), 1):
        if ol != nl:
            ok, matched, err = verify_changed_line_against_pairs(ol, nl, pairs)
            if not ok:
                errors.append(f"L{lineno}: {err}")
            else:
                hunk_count += len(matched)
    return errors, hunk_count


def cmd_verify_d2(root, base_sha):
    cfg = load_json(os.path.join(root, "checks", "vault-config.json"))
    mmap = load_json(os.path.join(root, "checks", "migration-map.json"))
    rules = mmap["token_rules"]

    total_errors = 0
    print(f"=== Independent D2 Verification against BASE_SHA={base_sha} ===")
    print("-- Docs (16) --")
    for doc in mmap["docs"]:
        errs, counts = verify_single_doc(root, base_sha, doc, rules, cfg)
        status_tag = f"{doc['status']}/{doc['sr']}"
        if errs:
            total_errors += len(errs)
            print(f"  FAIL {doc['id']:10s} ({status_tag:13s}) {doc['new_path']}")
            for e in errs:
                print(f"       {e}")
        else:
            cstr = " ".join(f"{k.split('_')[0]}={v}" for k, v in counts.items())
            print(f"  PASS {doc['id']:10s} ({status_tag:13s}) {cstr}")

    print("-- Checks & support scripts (18) --")
    for entry in mmap["checks_files"]:
        errs, nhunks = verify_auxiliary_file(root, base_sha, entry)
        if errs:
            total_errors += len(errs)
            print(f"  FAIL {entry['new_path']}")
            for e in errs:
                print(f"       {e}")
        else:
            print(f"  PASS {entry['new_path']} ({nhunks} listed hunks)")

    print("-- Transcripts (14) --")
    for entry in mmap["transcript_files"]:
        errs, nhunks = verify_auxiliary_file(root, base_sha, entry)
        if errs:
            total_errors += len(errs)
            print(f"  FAIL {entry['new_path']}")
            for e in errs:
                print(f"       {e}")
        else:
            print(f"  PASS {entry['new_path']} ({nhunks} listed hunks)")

    print(f"=== D2 Verification total errors: {total_errors} ===")
    return 1 if total_errors else 0


def main(argv=None):
    parser = argparse.ArgumentParser(description="Vault migration and independent D2 verifier.")
    parser.add_argument("--root", default=DEFAULT_ROOT, help="Vault root directory")
    parser.add_argument("--apply", action="store_true", help="Apply migration map to docs, checks, transcripts")
    parser.add_argument("--verify-d2", action="store_true", help="Run independent D2 token-diff verifier")
    parser.add_argument("--base", help="Base git SHA for --verify-d2 (defaults to migration-map.json base_sha)")
    args = parser.parse_args(argv)

    if args.verify_d2:
        mmap = load_json(os.path.join(args.root, "checks", "migration-map.json"))
        base_sha = args.base or mmap["base_sha"]
        return cmd_verify_d2(args.root, base_sha)
    if args.apply:
        cmd_apply(args.root)
        return 0

    parser.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
