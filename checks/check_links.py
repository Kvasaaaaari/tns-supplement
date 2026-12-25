#!/usr/bin/env python3
"""Vault invariants, single-source track sync, and mechanical lint gate.

Run from the vault root:

    python3 checks/check_links.py                     # full lint gate
    python3 checks/check_links.py --sync              # regenerate marker-bounded MOC/README tables
    python3 checks/check_links.py --check             # fail with unified diff if MOC/README drifted
    python3 checks/check_links.py --ca                # include deterministic CA summary report
    python3 checks/check_links.py --run-julia nla-02  # run script(s) for id, track, or 'all'
    python3 checks/check_links.py --root <dir>        # lint an alternate vault root
    python3 checks/check_links.py --verbose           # per-file tag/block counts

Enforced invariants:
1. Unique append-only IDs (`id <-> path <-> track` via `checks/vault-config.json`),
   strict case-insensitive basename uniqueness across `docs/**/*.md`, resolved wikilinks
   (no basename fallback for paths containing `/`; no `../`), resolved relative Markdown
   links/images (against document directory only), no orphan figures in `docs/figures/`.
2. `$$` display-math delimiters come in pairs; fenced code blocks are closed;
   `\\tag{n}` numbers in `docs/**/*.md` appear in order 1..K; Markdown tables outside
   `reviews/archive/` have consistent column counts and forbid bare `|` or `\\|`
   inside inline math `$...$` (requiring `\\lvert`/`\\rvert`, `\\lVert`/`\\rVert`,
   `\\vert`, or `\\mid`).
3. Cross-doc ID pointers (`<id>, §k`, `<id>, Eq. (m)`, `Algorithm <id>.m`) and local
   `Eq. (m)` pointers resolve; legacy `Chapter N` / `Algorithm N.m` pointers forbidden.
4. Acyclic `requires:` DAG with body-support lint (every `requires` edge must be
   supported by at least one wikilink or ID pointer in the doc body).
5. Status monotonicity: `final` doc `requires` non-`final` -> error; `final` doc
   links/refers to `draft` -> non-fatal warning keyed by `(source_id, target_id, count)`.
6. Four-layer classification & core/case isolation (Invariant 3) across BOTH `docs/` and
   `checks/`, with anchored `case_source_tokens` and CI-enforced expiring
   `mixed_script_allowlist` (matched by section heading, expiring when all Gate 2 docs
   are `final` OR when any second case directory exists under `docs/cases/`).
7. Marker-bounded MOC/README generation (`--sync` / `--check` with unified diff).
8. Language & cleanliness: no CJK characters in `docs/**/*.md` or non-archive `reviews/*.md`;
   no `TODO`/`TBD`/`FIXME`/`XXX` in `status: final` docs; no internal helper/meta leaks.
9. Checks, numeric parity, Manifest pins, and source-project anchors across subdirectories.
10. Static Julia checks (`checks/<dir>/*.jl`): subdirectory scripts must include `common.jl`
    via `dirname(Base.active_project())`, call `banner(...)` before RNG calls, forbid
    expanded quadratic-form residuals and `isposdef=true` in stage scripts unless `# trap-demo:`.
11. `--run-julia <id|track|all>` uses `stdin=subprocess.DEVNULL` and enforces bounded,
    content-validated `nondeterministic_masks` from `checks/vault-config.json`.
"""

import argparse
import difflib
import glob
import json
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
CJK_RE = re.compile(r"[\u4e00-\u9fff]")
DRAFT_MARKER_RE = re.compile(r"\b(TODO|TBD|FIXME|XXX)\b")
DOC_FILE_RE = re.compile(r"^(\d{2})-[a-z0-9]+(?:-[a-z0-9]+)*\.md$")
LEGACY_CH_REF = re.compile(r"\b(?:Chapter|Ch\.)\s+(?:[A-Z]\d+|\d+)\b")
LEGACY_ALGO_REF = re.compile(r"\bAlgorithm\s+(?:[A-Z]\d+|\d+)\.\d+\b")
LEGACY_CASE_POINTER_RE = re.compile(r"(?:Chapters?|Ch\.)\s+(?:[^.;|\n]{0,25}?\b)?[A-Z]\d+\b|\[\[docs/[A-Z]\d-")

REQUIRED_YAML_KEYS = {
    "title",
    "tags",
    "source",
    "status",
    "sr",
    "series",
    "track",
    "id",
    "aliases",
    "requires",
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
WATCHED_PACKAGES = ("ITensors", "ITensorMPS", "KrylovKit")
INTERNAL_HELPER_RE = re.compile(
    r"\b(TrapezoidHPD|StageNonNormal|AbsResidualTol|RelResidualTol|"
    r"RelDiscardedWeightCutoff|DualQuantity|check_converged!|"
    r"assert_solver_compatible|balanced_stage_tol)\b"
)
META_LEAK_RE = re.compile(r"\b(PROJECT\.md)\b")

DEFAULT_CONFIG = {
    "series": "TNs supplement",
    "prefix_map": {
        "nla": {"dir": "nla", "track": "nla", "layer": "core", "tag": "track/nla", "label": "Track NLA — Matrix foundations", "order": 1},
        "sym": {"dir": "sym", "track": "sym", "layer": "core", "tag": "track/sym", "label": "Track Sym — Symmetry & representation theory", "order": 2},
        "tn": {"dir": "tn", "track": "tn", "layer": "core", "tag": "track/tn", "label": "Track TN — Tensor-network structure", "order": 3},
        "alg": {"dir": "alg", "track": "alg", "layer": "core", "tag": "track/alg", "label": "Track Alg — Sweep solvers", "order": 4},
        "syn": {"dir": "synthesis", "track": "synthesis", "layer": "core", "tag": "track/syn", "label": "Track Synthesis — Error budgets & failure modes", "order": 5},
        "case-a": {"dir": "cases/case-a-implicit-ite", "track": "cases", "layer": "case", "case_id": "A", "tag": "track/case-a", "label": "Case A — Implicit imaginary-time evolution (`LogGridITE`)", "order": 6},
    },
    "layers": {
        "core": {"docs_dirs": ["docs/nla", "docs/sym", "docs/tn", "docs/alg", "docs/synthesis"], "checks_dirs": ["checks/nla", "checks/sym", "checks/tn", "checks/alg", "checks/synthesis"], "invariant3": "strict"},
        "case": {"docs_root": "docs/cases", "checks_root": "checks/cases", "invariant3": "one_way_to_core"},
        "index": {"files": ["000_Index_MOC.md", "README.md"], "invariant3": "exempt"},
        "archive": {"dirs": ["reviews"], "invariant3": "historical_record"},
    },
    "case_source_tokens": {
        "A": (
            r"LogGridITE|"
            r"\bsrc/(?:trapezoid|spectral|heun)\.jl\b|"
            r"\bref/[\w.-]+\.(?:md|jl)\b|"
            r"\bdocs/(?:algorithm_overview|trapezoid|spectral|benchmarks_paper_L100|telum_migration)\.md\b|"
            r"\bscripts/compare_heisenberg\.jl\b|"
            r"\bTelum\b|\bTLArray\b"
        )
    },
    "core_script_case_tokens": r"checks/cases/|\b(?:Radau\s+IIA|Stage-MPO|stage_mps|solve_stage_probe|spectral_rule|stage\s+MPS\s+sweep|Stage\s+sweep-count)\b",
    "mixed_script_allowlist": {"expiry_policy": "", "gate2_ids": ["sym-04", "syn-01", "sym-01", "sym-02"], "entries": []},
    "nondeterministic_masks": {},
    "moc_markers": {
        "begin": "<!-- BEGIN:GENERATED_TRACK_TABLES -->",
        "end": "<!-- END:GENERATED_TRACK_TABLES -->",
    },
}


def load_config(root):
    cfg_path = os.path.join(root, "checks", "vault-config.json")
    if os.path.isfile(cfg_path):
        with open(cfg_path, encoding="utf-8") as fh:
            return json.load(fh)
    return json.loads(json.dumps(DEFAULT_CONFIG))


def prefix_for_dir(cfg):
    return {info["dir"]: (prefix, info) for prefix, info in cfg["prefix_map"].items()}


def doc_id_pattern(cfg):
    prefixes = sorted(cfg["prefix_map"].keys(), key=len, reverse=True)
    return r"(?:" + "|".join(re.escape(p) for p in prefixes) + r")-\d{2}"


def doc_sort_key(doc_id, cfg):
    m = re.match(r"^(.+)-(\d{2})$", doc_id)
    if not m:
        return (999, doc_id, 999)
    prefix, num = m.group(1), int(m.group(2))
    order = cfg["prefix_map"].get(prefix, {}).get("order", 998)
    return (order, prefix, num)


def strip_frontmatter(text):
    m = re.match(r"^---\n.*?\n---\n?", text, re.S)
    if not m:
        return text, 0
    return text[m.end():], text[:m.end()].count("\n")


def _parse_inline_list(val):
    inner = val[1:-1].strip()
    if not inner:
        return []
    items = []
    for part in inner.split(","):
        s = part.strip().strip('"\'')
        if s:
            items.append(s)
    return items


def parse_frontmatter(text):
    """Pure-stdlib YAML subset parser supporting scalars, inline `[...]` lists, and block `- item` lists."""
    m = re.match(r"^---\n(.*?)\n---", text, re.S)
    if not m:
        return {}, {}
    meta = {}
    lists = {}
    cur_list_key = None
    for line in m.group(1).splitlines():
        if cur_list_key is not None:
            im = re.match(r"^\s*-\s+(.+?)\s*$", line)
            if im:
                lists[cur_list_key].append(im.group(1).strip('"\''))
                continue
            cur_list_key = None
        kv = re.match(r"^([A-Za-z0-9_-]+):\s*(.*?)\s*$", line)
        if kv:
            k, raw_v = kv.group(1), kv.group(2)
            if raw_v.startswith("[") and raw_v.endswith("]"):
                parsed = _parse_inline_list(raw_v)
                lists[k] = parsed
                meta[k] = raw_v
            elif raw_v == "":
                lists[k] = []
                meta[k] = ""
                cur_list_key = k
            else:
                meta[k] = raw_v.strip('"\'')
    return meta, lists


def derive_display_status(meta):
    sr = meta.get("sr", "")
    if sr in SR_DISPLAY:
        return SR_DISPLAY[sr]
    return meta.get("status", "draft")


def strip_code(text):
    """Remove fenced blocks and inline backtick spans while preserving line count."""
    lines = text.split("\n")
    kept, inside = [], False
    for line in lines:
        if FENCE.match(line):
            inside = not inside
            kept.append("")
            continue
        kept.append("" if inside else re.sub(r"`[^`]*`", "", line))
    return "\n".join(kept)


def md_files(root):
    out = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in (".obsidian", ".git"))
        for name in sorted(filenames):
            if name.endswith(".md"):
                out.append(os.path.join(dirpath, name))
    return out


def resolve_wiki(root, target):
    """Resolve `[[target]]`: paths with `/` must resolve directly without basename fallback."""
    target = target.strip()
    if target.startswith(".."):
        return False
    if "/" in target:
        for cand in (target, target + ".md"):
            if os.path.isfile(os.path.join(root, cand)):
                return True
        return False
    for cand in (target, target + ".md"):
        if os.path.isfile(os.path.join(root, cand)):
            return True
    base = target + ("" if target.endswith(".md") else ".md")
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in (".obsidian", ".git")]
        if base in filenames:
            return True
    return False


def resolve_path(root, path, here):
    """Resolve relative Markdown link/image strictly against document directory `here`."""
    if path.startswith(("http://", "https://", "mailto:", "#")):
        return True
    path = path.split("#", 1)[0]
    if not path:
        return True
    return os.path.exists(os.path.join(here, path))


def discover_docs(root, cfg):
    """Discover all docs under `docs/`, validate path <-> prefix_map <-> id, and check basename uniqueness."""
    docs = {}
    problems = []
    dir_to_prefix = prefix_for_dir(cfg)
    docs_root = os.path.join(root, "docs")
    if not os.path.isdir(docs_root):
        return docs, problems

    all_md = []
    for dirpath, dirnames, filenames in os.walk(docs_root):
        dirnames[:] = sorted(d for d in dirnames if d not in (".obsidian", ".git", "figures"))
        for name in sorted(filenames):
            if name.endswith(".md"):
                all_md.append(os.path.join(dirpath, name))

    basenames_lower = {}
    for path in all_md:
        rel = os.path.relpath(path, root).replace(os.sep, "/")
        fname = os.path.basename(path)
        low = fname.lower()
        if low in basenames_lower:
            problems.append(
                f"{rel}: duplicate case-insensitive basename '{fname}' (conflicts with {basenames_lower[low]})"
            )
        else:
            basenames_lower[low] = rel

        rel_dir = os.path.relpath(os.path.dirname(path), docs_root).replace(os.sep, "/")
        if rel_dir not in dir_to_prefix:
            problems.append(f"{rel}: doc sits outside declared prefix_map directories (dir='{rel_dir}')")
            continue

        prefix, pinfo = dir_to_prefix[rel_dir]
        fm_match = DOC_FILE_RE.match(fname)
        if not fm_match:
            problems.append(f"{rel}: filename does not match NN-lowercase-slug.md")
            continue

        num_str = fm_match.group(1)
        expected_id = f"{prefix}-{num_str}"

        with open(path, encoding="utf-8") as fh:
            text = fh.read()

        body_text, fm_lines = strip_frontmatter(text)
        secs = set(re.findall(r"^#{2,3}\s+(\d+(?:\.\d+)?)\b", body_text, re.M))
        tags = set(TAG.findall(body_text))
        id_pat = doc_id_pattern(cfg)
        algos = set(re.findall(rf"^>?\s*\*\*(Algorithm\s+{id_pat}\.\d+)\b", body_text, re.M))
        meta, ylists = parse_frontmatter(text)

        if expected_id in docs:
            problems.append(f"{rel}: duplicate derived doc id '{expected_id}' (conflicts with {docs[expected_id]['rel']})")
            continue

        docs[expected_id] = {
            "id": expected_id,
            "prefix": prefix,
            "prefix_info": pinfo,
            "layer": pinfo["layer"],
            "dir": rel_dir,
            "rel": rel,
            "path": path,
            "file": fname,
            "stem": fname[:-3],
            "secs": secs,
            "tags": tags,
            "algos": algos,
            "meta": meta,
            "ylists": ylists,
            "ytags": ylists.get("tags", []),
            "aliases": ylists.get("aliases", []),
            "requires": ylists.get("requires", []),
            "display_status": derive_display_status(meta),
            "text": text,
            "body": body_text,
            "fm_lines": fm_lines,
        }

    ordered = {k: docs[k] for k in sorted(docs.keys(), key=lambda x: doc_sort_key(x, cfg))}
    return ordered, problems


def check_scripts(root, cfg):
    """Discover all track-mirrored Julia check scripts under `checks/`."""
    out = []
    checks_root = os.path.join(root, "checks")
    if not os.path.isdir(checks_root):
        return out
    for prefix, info in sorted(cfg["prefix_map"].items(), key=lambda kv: kv[1].get("order", 999)):
        sub = os.path.join(checks_root, info["dir"])
        if os.path.isdir(sub):
            for p in sorted(glob.glob(os.path.join(sub, "*.jl"))):
                out.append(p)
    return out


def script_rel_stem(root, jl_path):
    """'checks/nla/02-svd.jl' -> 'nla/02-svd'."""
    rel = os.path.relpath(jl_path, os.path.join(root, "checks")).replace(os.sep, "/")
    return rel[:-3] if rel.endswith(".jl") else rel


def script_for_doc(root, doc_info):
    """Return matching check script and transcript path (if any) for a doc."""
    # Exact stem match first, then prefix number match in same dir
    dir_rel = doc_info["dir"]
    exact_jl = os.path.join(root, "checks", dir_rel, doc_info["stem"] + ".jl")
    exact_txt = os.path.join(root, "checks", "output", dir_rel, doc_info["stem"] + ".txt")
    if os.path.isfile(exact_jl) or os.path.isfile(exact_txt):
        return (exact_jl if os.path.isfile(exact_jl) else None,
                exact_txt if os.path.isfile(exact_txt) else None)
    num = doc_info["file"].split("-", 1)[0]
    jls = sorted(glob.glob(os.path.join(root, "checks", dir_rel, f"{num}-*.jl")))
    txts = sorted(glob.glob(os.path.join(root, "checks", "output", dir_rel, f"{num}-*.txt")))
    return (jls[0] if jls else None, txts[0] if txts else None)


def check_pointer_graph(docs, cfg):
    """Validate `<id>, §k`, `<id>, Eq. (m)`, `Algorithm <id>.m`, local `Eq. (m)`, and reject legacy pointers."""
    problems = []
    id_pat = doc_id_pattern(cfg)
    id_ref_re = re.compile(
        rf"\b({id_pat})(?:[’']s)?(?:,?\s*§(\d+(?:\.\d+)?))?(?:,?\s*Eqs?\.\s*\((\d+)\))?"
    )
    algo_ref_re = re.compile(rf"\bAlgorithm\s+({id_pat})\.(\d+)\b")
    cross_eq_scrub_re = re.compile(
        rf"\b{id_pat}[^.;\n]*?Eqs?\.\s*\(\d+\)(?:\s*[–-]\s*\(\d+\))?"
    )

    for doc_id, info in docs.items():
        rel = info["rel"]
        body = strip_code(info["body"])
        offset = info["fm_lines"]
        for i, line in enumerate(body.split("\n"), 1):
            line_no = offset + i

            # Reject leftover legacy Chapter / Algorithm N.m pointers
            lm = LEGACY_CH_REF.search(line)
            if lm:
                problems.append(f"{rel}:{line_no}: legacy chapter pointer '{lm.group(0)}' (use track id)")
            la = LEGACY_ALGO_REF.search(line)
            if la:
                problems.append(f"{rel}:{line_no}: legacy algorithm pointer '{la.group(0)}' (use Algorithm <id>.m)")

            for m in id_ref_re.finditer(line):
                tid, sec, eq = m.group(1), m.group(2), m.group(3)
                if tid not in docs:
                    problems.append(f"{rel}:{line_no}: unknown doc id '{tid}' in '{m.group(0)}'")
                    continue
                target = docs[tid]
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

            for m in algo_ref_re.finditer(line):
                tid = m.group(1)
                if tid not in docs:
                    problems.append(f"{rel}:{line_no}: unknown doc id '{tid}' in '{m.group(0)}'")
                elif m.group(0) not in docs[tid]["algos"]:
                    problems.append(
                        f"{rel}:{line_no}: broken pointer '{m.group(0)}' "
                        f"(not defined in {docs[tid]['rel']})"
                    )

            # Intra-chapter Eq. (m) check (exclude cross-doc and textbook X.Y refs)
            scrub = cross_eq_scrub_re.sub("", line)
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


def check_dag_and_monotonicity(docs, cfg):
    """Validate acyclic `requires` DAG, body-support lint, and status monotonicity.

    Returns (problems, warnings) where warnings is a sorted list of
    (source_id, target_id, count) tuples for final -> draft references.
    """
    problems = []
    warnings_counts = {}
    id_pat = doc_id_pattern(cfg)
    id_token_re = re.compile(rf"\b({id_pat})\b")

    # Map basename and rel path to doc_id for wikilink resolution
    rel_to_id = {info["rel"]: did for did, info in docs.items()}
    base_to_id = {info["file"]: did for did, info in docs.items()}

    for did, info in docs.items():
        rel = info["rel"]
        reqs = info["requires"]
        body = strip_code(info["body"])
        status = info["meta"].get("status")

        # Collect all referenced target doc IDs in body (wikilinks + ID pointers) with counts
        ref_counts = {}
        for line in body.split("\n"):
            seen_on_line = []
            for wt in WIKI.findall(line):
                wt_clean = wt.strip()
                wt_md = wt_clean if wt_clean.endswith(".md") else wt_clean + ".md"
                tid = rel_to_id.get(wt_md) or base_to_id.get(os.path.basename(wt_md))
                if tid and tid != did:
                    seen_on_line.append(tid)
            # Remove wikilinks before scanning bare ID tokens so [[docs/...]] isn't double-counted
            no_wiki = WIKI.sub("", line)
            for m in id_token_re.finditer(no_wiki):
                tid = m.group(1)
                if tid in docs and tid != did:
                    seen_on_line.append(tid)
            for tid in seen_on_line:
                ref_counts[tid] = ref_counts.get(tid, 0) + 1

        # 1. Check requires targets exist, no self-loop, status monotonicity, and body-support
        for tid in reqs:
            if tid == did:
                problems.append(f"{rel}: requires contains self-loop '{tid}'")
                continue
            if tid not in docs:
                problems.append(f"{rel}: requires unknown doc id '{tid}'")
                continue
            if status == "final" and docs[tid]["meta"].get("status") != "final":
                problems.append(
                    f"{rel}: status monotonicity error — final doc requires non-final '{tid}' "
                    f"(status={docs[tid]['meta'].get('status')})"
                )
            if tid not in ref_counts:
                problems.append(
                    f"{rel}: requires '{tid}' has no supporting wikilink or ID pointer in body"
                )

        # 2. Non-fatal warnings for final doc referencing draft doc in links/prose
        if status == "final":
            for tid, cnt in ref_counts.items():
                if docs[tid]["meta"].get("status") == "draft":
                    warnings_counts[(did, tid)] = cnt

    # 3. DFS cycle check on requires DAG
    WHITE, GRAY, BLACK = 0, 1, 2
    color = {did: WHITE for did in docs}
    stack = []

    def dfs(u):
        color[u] = GRAY
        stack.append(u)
        for v in docs[u]["requires"]:
            if v not in docs or v == u:
                continue
            if color[v] == GRAY:
                cycle_start = stack.index(v)
                cyc = " -> ".join(stack[cycle_start:] + [v])
                problems.append(f"requires DAG cycle detected: {cyc}")
            elif color[v] == WHITE:
                dfs(v)
        stack.pop()
        color[u] = BLACK

    for did in docs:
        if color[did] == WHITE:
            dfs(did)

    warnings = [
        (src, tgt, warnings_counts[(src, tgt)])
        for src, tgt in sorted(
            warnings_counts.keys(),
            key=lambda pair: (doc_sort_key(pair[0], cfg), doc_sort_key(pair[1], cfg)),
        )
    ]
    return problems, warnings


def check_bookkeeping_invariants(root, docs, cfg):
    problems = []

    # Track incoming references (wikilinks or requires) for reachability
    incoming = {did: set() for did in docs}
    rel_to_id = {info["rel"]: did for did, info in docs.items()}
    base_to_id = {info["file"]: did for did, info in docs.items()}
    for did, info in docs.items():
        for req in info["requires"]:
            if req in incoming and req != did:
                incoming[req].add(did)
        for target in WIKI.findall(strip_code(info["body"])):
            wt = target.strip()
            wt_md = wt if wt.endswith(".md") else wt + ".md"
            tid = rel_to_id.get(wt_md) or base_to_id.get(os.path.basename(wt_md))
            if tid and tid != did:
                incoming[tid].add(did)

    for did, info in docs.items():
        rel = info["rel"]
        meta = info["meta"]
        pinfo = info["prefix_info"]

        missing_keys = sorted(REQUIRED_YAML_KEYS - set(meta.keys()))
        if missing_keys:
            problems.append(f"{rel}: missing YAML keys {missing_keys}")

        if meta.get("id") != did:
            problems.append(f"{rel}: YAML id='{meta.get('id')}' != derived '{did}'")

        if meta.get("track") != pinfo["track"]:
            problems.append(
                f"{rel}: YAML track='{meta.get('track')}' != expected '{pinfo['track']}'"
            )

        if meta.get("series") != cfg["series"]:
            problems.append(
                f"{rel}: YAML series='{meta.get('series')}' != expected '{cfg['series']}'"
            )

        exp_tag = pinfo["tag"]
        if exp_tag not in info["ytags"]:
            problems.append(f"{rel}: YAML tags missing expected '{exp_tag}'")

        if did not in info["aliases"]:
            problems.append(f"{rel}: YAML aliases missing expected '{did}'")

        ystatus = meta.get("status")
        if ystatus not in VALID_YAML_STATUSES:
            problems.append(
                f"{rel}: invalid YAML status='{ystatus}' "
                f"(expected one of {sorted(VALID_YAML_STATUSES)})"
            )
        ysr = meta.get("sr")
        if ysr not in VALID_SR_STATUSES:
            problems.append(
                f"{rel}: invalid YAML sr='{ysr}' "
                f"(expected one of {sorted(VALID_SR_STATUSES)})"
            )

        if ystatus == "final":
            body = strip_code(info["body"])
            for i, line in enumerate(body.split("\n"), 1):
                dm = DRAFT_MARKER_RE.search(line)
                if dm:
                    problems.append(
                        f"{rel}:{info['fm_lines'] + i}: draft marker '{dm.group(1)}' in status: final doc"
                    )

        if len(docs) > 1 and not incoming[did]:
            problems.append(f"{rel}: not linked or required by any other doc")

    return problems


def _extract_julia_sections(lines):
    """Map each 1-based line number to its enclosing `sec("...")` heading.
    Contiguous comment lines immediately above `sec("...")` (with no blank line) belong to that section.
    """
    sec_re = re.compile(r'^\s*sec\("([^"]+)"\)')
    sec_starts = []
    for idx, line in enumerate(lines):
        m = sec_re.match(line)
        if m:
            # Walk back over contiguous comment lines immediately above sec(...)
            start = idx
            while start > 0 and lines[start - 1].lstrip().startswith("#"):
                start -= 1
            sec_starts.append((start, m.group(1)))

    line_sec = [None] * len(lines)
    for k, (start, heading) in enumerate(sec_starts):
        end = sec_starts[k + 1][0] if k + 1 < len(sec_starts) else len(lines)
        for pos in range(start, end):
            line_sec[pos] = heading
    return line_sec, [h for _, h in sec_starts]


def check_layering(root, docs, cfg):
    """Enforce Invariant 3 across core docs and core checks, plus mixed_script_allowlist expiry."""
    problems = []
    case_tokens = {
        case: re.compile(pat) for case, pat in cfg.get("case_source_tokens", {}).items()
    }
    core_script_pat = cfg.get("core_script_case_tokens", "")
    core_script_re = re.compile(core_script_pat) if core_script_pat else None
    case_id_prefixes = [p for p, info in cfg["prefix_map"].items() if info["layer"] == "case"]
    case_id_re = (
        re.compile(r"\b(?:" + "|".join(re.escape(p) for p in case_id_prefixes) + r")-\d{2}\b")
        if case_id_prefixes
        else None
    )
    case_basenames = {info["file"] for info in docs.values() if info["layer"] == "case"}
    case_ids = {did for did, info in docs.items() if info["layer"] == "case"}

    allow_cfg = cfg.get("mixed_script_allowlist", {})
    allow_entries = allow_cfg.get("entries", [])

    # Build lookup maps from unified mixed_script_allowlist
    allow_scripts = {}
    allow_doc_sections = {}
    for entry in allow_entries:
        allow_scripts[entry["script"]] = set(entry.get("section_headings", []))
        sp = entry.get("core_doc_spillover")
        if sp:
            allow_doc_sections.setdefault(sp["doc"], set()).add(sp["section_heading"])

    # 1. Core docs checks (index & archive layers are explicitly exempt by C5)
    doc_spillover_re = re.compile(r"\bRadau\s+IIA\b")
    for did, info in docs.items():
        if info["layer"] != "core":
            continue
        rel = info["rel"]

        # (i) requires targeting case IDs
        for req in info["requires"]:
            if req in case_ids:
                problems.append(f"{rel}: core doc requires case doc '{req}'")

        cur_h2 = None
        allowed_h2 = allow_doc_sections.get(rel, set())
        for line_no, line in enumerate(info["text"].split("\n"), 1):
            if line.startswith("## "):
                cur_h2 = line.strip()

            # (ii) wikilinks / mdlinks resolving into docs/cases/ or case basenames
            for wt in WIKI.findall(line):
                wt_c = wt.strip()
                if "docs/cases/" in wt_c or os.path.basename(wt_c) in case_basenames:
                    problems.append(f"{rel}:{line_no}: core doc wikilinks case doc '[[{wt_c}]]'")
            for ml in MDLINK.findall(line):
                if "cases/" in ml or os.path.basename(ml.split("#", 1)[0]) in case_basenames:
                    problems.append(f"{rel}:{line_no}: core doc links case doc '{ml}'")

            # (iii) plain-text case IDs or legacy case pointers
            if case_id_re:
                cm = case_id_re.search(line)
                if cm:
                    problems.append(f"{rel}:{line_no}: core doc points to case id '{cm.group(0)}'")
            lm = LEGACY_CASE_POINTER_RE.search(line)
            if lm:
                problems.append(f"{rel}:{line_no}: core doc points to legacy case chapter '{lm.group(0)}'")

            # (iv) anchored case_source_tokens
            for case, rx in case_tokens.items():
                t = rx.search(line)
                if t:
                    problems.append(
                        f"{rel}:{line_no}: core doc cites case {case} source '{t.group(0)}'"
                    )

            # (v) mixed-script prose spillover (only allowed inside listed ## Checks section)
            sm = doc_spillover_re.search(line)
            if sm and cur_h2 not in allowed_h2:
                problems.append(
                    f"{rel}:{line_no}: unlisted core-doc case spillover '{sm.group(0)}' outside allowlist"
                )

    # 2. Core Julia scripts checks (matched by section headings, not line ranges)
    core_dirs = set(cfg.get("layers", {}).get("core", {}).get("checks_dirs", []))
    seen_scripts = set()
    for jl_path in check_scripts(root, cfg):
        rel = os.path.relpath(jl_path, root).replace(os.sep, "/")
        parent_rel = os.path.dirname(rel)
        if parent_rel not in core_dirs:
            continue
        seen_scripts.add(rel)
        with open(jl_path, encoding="utf-8") as fh:
            lines = fh.read().splitlines()
        line_sec, all_headings = _extract_julia_sections(lines)
        allowed_headings = allow_scripts.get(rel, set())

        # Verify every allowlisted heading exists in this script
        for ah in sorted(allowed_headings):
            if ah not in all_headings:
                problems.append(
                    f"{rel}: mixed_script_allowlist heading not found in script: {ah!r}"
                )

        for idx, line in enumerate(lines, 1):
            cur_sec = line_sec[idx - 1]
            # Direct case-source path/package imports forbidden EVERYWHERE in core scripts
            for case, rx in case_tokens.items():
                t = rx.search(line)
                if t:
                    problems.append(
                        f"{rel}:{idx}: core check script cites case {case} source '{t.group(0)}'"
                    )
            if core_script_re:
                m = core_script_re.search(line)
                if m and cur_sec not in allowed_headings:
                    problems.append(
                        f"{rel}:{idx}: core check script touches case-specific token '{m.group(0)}' "
                        f"outside mixed_script_allowlist (section={cur_sec!r})"
                    )

    # 3. Hard CI expiry triggers for mixed_script_allowlist (C4)
    if allow_entries:
        # Trigger (i): every present Gate 2 doc has status: final
        gate2_ids = allow_cfg.get("gate2_ids", ["sym-04", "syn-01", "sym-01", "sym-02"])
        present_gate2 = [gid for gid in gate2_ids if gid in docs]
        if present_gate2 and all(docs[gid]["meta"].get("status") == "final" for gid in present_gate2):
            problems.append(
                f"mixed_script_allowlist expired: all Gate 2 docs ({', '.join(present_gate2)}) "
                f"are status: final, but {len(allow_entries)} allowlist entries remain"
            )

        # Trigger (ii): any second case directory exists under docs/cases/
        cases_root = os.path.join(root, cfg.get("layers", {}).get("case", {}).get("docs_root", "docs/cases"))
        if os.path.isdir(cases_root):
            case_dirs = sorted(
                d for d in os.listdir(cases_root)
                if not d.startswith(".") and os.path.isdir(os.path.join(cases_root, d))
            )
            extra_cases = [d for d in case_dirs if d != "case-a-implicit-ite"]
            if extra_cases:
                problems.append(
                    f"mixed_script_allowlist expired: additional case directory {extra_cases} present "
                    f"under docs/cases/ while {len(allow_entries)} allowlist entries remain"
                )

    return problems


def render_moc_tables(docs, cfg):
    """Generate deterministic track-grouped tables for 000_Index_MOC.md."""
    by_prefix = {}
    for did, info in docs.items():
        by_prefix.setdefault(info["prefix"], []).append(info)

    blocks = []
    for prefix, pinfo in sorted(cfg["prefix_map"].items(), key=lambda kv: kv[1].get("order", 999)):
        entries = by_prefix.get(prefix, [])
        if not entries:
            continue
        blocks.append(f"### {pinfo['label']}")
        blocks.append("")
        blocks.append("| ID | Note | Status | Requires | Title |")
        blocks.append("|---|---|---|---|---|")
        for info in entries:
            req_str = ", ".join(info["requires"]) if info["requires"] else "—"
            title = info["meta"].get("title", info["stem"])
            blocks.append(
                f"| `{info['id']}` | [[{info['rel']}]] | {info['display_status']} | {req_str} | {title} |"
            )
        blocks.append("")
    return "\n".join(blocks).rstrip("\n")


def render_readme_tables(docs, cfg):
    """Generate deterministic Markdown-link track tables for README.md."""
    by_prefix = {}
    for did, info in docs.items():
        by_prefix.setdefault(info["prefix"], []).append(info)

    blocks = []
    for prefix, pinfo in sorted(cfg["prefix_map"].items(), key=lambda kv: kv[1].get("order", 999)):
        entries = by_prefix.get(prefix, [])
        if not entries:
            continue
        blocks.append(f"### {pinfo['label']}")
        blocks.append("")
        blocks.append("| ID | Note | Status | Requires | Title |")
        blocks.append("|---|---|---|---|---|")
        for info in entries:
            req_str = ", ".join(info["requires"]) if info["requires"] else "—"
            title = info["meta"].get("title", info["stem"])
            blocks.append(
                f"| `{info['id']}` | [{info['rel']}]({info['rel']}) | {info['display_status']} | {req_str} | {title} |"
            )
        blocks.append("")
    return "\n".join(blocks).rstrip("\n")


def replace_between_markers(text, begin_marker, end_marker, replacement):
    b_idx = text.find(begin_marker)
    e_idx = text.find(end_marker)
    if b_idx == -1 or e_idx == -1 or e_idx < b_idx:
        return None
    before = text[: b_idx + len(begin_marker)]
    after = text[e_idx:]
    return f"{before}\n\n{replacement}\n\n{after}"


def sync_or_check_indexes(root, docs, cfg, sync_mode=False, check_mode=False):
    """Regenerate or diff-check marker-bounded tables in 000_Index_MOC.md and README.md."""
    problems = []
    markers = cfg.get("moc_markers", DEFAULT_CONFIG["moc_markers"])
    begin_m, end_m = markers["begin"], markers["end"]

    targets = [
        ("000_Index_MOC.md", render_moc_tables(docs, cfg)),
        ("README.md", render_readme_tables(docs, cfg)),
    ]
    for fname, rendered in targets:
        fpath = os.path.join(root, fname)
        if not os.path.isfile(fpath):
            continue
        with open(fpath, encoding="utf-8") as fh:
            cur_text = fh.read()
        new_text = replace_between_markers(cur_text, begin_m, end_m, rendered)
        if new_text is None:
            problems.append(f"{fname}: missing sync markers ({begin_m} ... {end_m})")
            continue
        if sync_mode and new_text != cur_text:
            with open(fpath, "w", encoding="utf-8") as fh:
                fh.write(new_text)
            print(f"synced {fname} from chapter YAML")
            cur_text = new_text
        if new_text != cur_text:
            if check_mode:
                diff = list(
                    difflib.unified_diff(
                        cur_text.splitlines(),
                        new_text.splitlines(),
                        fromfile=fname,
                        tofile=f"generated:{fname}",
                        lineterm="",
                    )
                )
                problems.append(
                    f"{fname}: generated track tables out of sync (run --sync):\n    "
                    + "\n    ".join(diff[:40])
                )
            else:
                problems.append(f"{fname}: generated track tables out of sync with YAML (run --sync)")
    return problems


def check_orphan_figures(root, docs):
    problems = []
    fig_dir = os.path.join(root, "docs", "figures")
    if not os.path.isdir(fig_dir):
        return problems
    all_docs_text = "\n".join(info["text"] for info in docs.values())
    for name in sorted(os.listdir(fig_dir)):
        if name.startswith("."):
            continue
        if name not in all_docs_text:
            problems.append(f"docs/figures/{name}: orphan figure (not referenced in docs/**/*.md)")
    return problems


def check_language_purity(root):
    """Enforce English-only prose in docs/**/*.md and non-archive reviews/*.md."""
    problems = []
    targets = []
    docs_root = os.path.join(root, "docs")
    if os.path.isdir(docs_root):
        for dirpath, dirnames, filenames in os.walk(docs_root):
            dirnames[:] = sorted(d for d in dirnames if d not in (".obsidian", ".git"))
            for name in sorted(filenames):
                if name.endswith(".md"):
                    targets.append(os.path.join(dirpath, name))
    targets.extend(sorted(glob.glob(os.path.join(root, "reviews", "*.md"))))
    for path in targets:
        rel = os.path.relpath(path, root).replace(os.sep, "/")
        with open(path, encoding="utf-8") as fh:
            for line_no, line in enumerate(fh, 1):
                if CJK_RE.search(line):
                    problems.append(
                        f"{rel}:{line_no}: non-English CJK text in English-only document"
                    )
    return problems


TABLE_SEP_RE = re.compile(r"^\s*\|?\s*:?-{1,}:?\s*(?:\|\s*:?-{1,}:?\s*)+\|?\s*$")
INLINE_CODE_RE = re.compile(r"`([^`]+)`")
INLINE_MATH_RE = re.compile(r"(?<!\\)\$(?!\$)(.+?)(?<!\\)\$")


def _split_table_cells(row):
    """Split a Markdown table row on unescaped `|`, stripping outer boundary pipes."""
    s = row.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|") and not s.endswith(r"\|"):
        s = s[:-1]
    return re.split(r"(?<!\\)\|", s)


def check_markdown_tables(root):
    """Validate Markdown table column parity and forbid bare `|` or `\\|` inside table inline math."""
    problems = []
    for path in md_files(root):
        rel = os.path.relpath(path, root).replace(os.sep, "/")
        if rel.startswith("reviews/archive/"):
            continue
        with open(path, encoding="utf-8") as fh:
            lines = fh.read().splitlines()
        in_code = False
        i = 0
        while i < len(lines):
            ln = lines[i]
            if FENCE.match(ln):
                in_code = not in_code
                i += 1
                continue
            if in_code:
                i += 1
                continue
            if "|" in ln and i + 1 < len(lines) and TABLE_SEP_RE.match(lines[i + 1]):
                expected_cols = len(_split_table_cells(lines[i + 1]))
                j = i + 2
                while j < len(lines) and lines[j].strip() and "|" in lines[j] and not FENCE.match(lines[j]):
                    j += 1
                for idx in range(i, j):
                    if idx == i + 1:
                        continue
                    row = lines[idx]
                    line_no = idx + 1
                    cells = _split_table_cells(row)
                    if len(cells) != expected_cols:
                        problems.append(
                            f"{rel}:{line_no}: Markdown table row has {len(cells)} cells, "
                            f"expected {expected_cols} (unescaped '|' inside cell?)"
                        )
                    # Check inline code spans for unescaped pipes, then mask them before scanning $...$
                    for cm in INLINE_CODE_RE.finditer(row):
                        if re.search(r"(?<!\\)\|", cm.group(1)):
                            problems.append(
                                f"{rel}:{line_no}: unescaped '|' inside inline code in table cell "
                                f"(`{cm.group(1)[:40]}`); use <code>&#124;</code> or escape"
                            )
                    row_nocode = INLINE_CODE_RE.sub(lambda m: " " * len(m.group(0)), row)
                    for mm in INLINE_MATH_RE.finditer(row_nocode):
                        math = mm.group(1)
                        snippet = math if len(math) <= 48 else math[:45] + "..."
                        if re.search(r"(?<!\\)\|", math):
                            problems.append(
                                f"{rel}:{line_no}: unescaped '|' inside table inline math "
                                f"'${snippet}$' (use \\lvert/\\rvert, \\vert, or \\mid)"
                            )
                        if r"\|" in math:
                            problems.append(
                                f"{rel}:{line_no}: escaped '\\|' inside table inline math "
                                f"'${snippet}$' (GFM strips '\\' inside tables; use \\lVert/\\rVert or \\lvert/\\rvert)"
                            )
                    for ci, cell in enumerate(cells, 1):
                        cell_nocode = INLINE_CODE_RE.sub("", cell)
                        dollars = len(re.findall(r"(?<!\\)\$", cell_nocode))
                        if dollars % 2 == 1:
                            problems.append(
                                f"{rel}:{line_no}: table cell {ci} has odd unescaped '$' count ({dollars})"
                            )
                i = j
                continue
            i += 1
    return problems


GITHUB_BANNED_MATH_RE = re.compile(
    r"\\(?:operatorname\*?|DeclareMathOperator\*?|newcommand|renewcommand|providecommand|def|let|eqalign|hbox)(?![A-Za-z])"
)


def check_github_mathjax_macros(root):
    """Forbid LaTeX macros unsupported or banned by GitHub MathJax in docs/ and notes/."""
    problems = []
    for path in md_files(root):
        rel = os.path.relpath(path, root).replace(os.sep, "/")
        if not (rel.startswith("docs/") or rel.startswith("notes/")):
            continue
        with open(path, encoding="utf-8") as fh:
            lines = fh.read().splitlines()
        in_code = False
        for line_no, ln in enumerate(lines, 1):
            if FENCE.match(ln):
                in_code = not in_code
                continue
            if in_code:
                continue
            ln_nocode = INLINE_CODE_RE.sub(lambda m: " " * len(m.group(0)), ln)
            for m in GITHUB_BANNED_MATH_RE.finditer(ln_nocode):
                macro = m.group(0)
                hint = " (use \\mathrm{...})" if macro.startswith("\\operatorname") else ""
                problems.append(
                    f"{rel}:{line_no}: GitHub MathJax banned/unsupported macro '{macro}'{hint}"
                )
    return problems


def check_transcript_numbers(root, doc_info):
    """Compare numbers inside `## Checks` against matching `checks/output/<dir>/*.txt`."""
    m = re.search(
        r"^##\s+(?:\d+\.\s+)?Checks\b(.*?)(?=^##\s|\Z)",
        doc_info["text"],
        re.M | re.S,
    )
    _, txt_path = script_for_doc(root, doc_info)
    if not m or not txt_path:
        return None
    sec = strip_code(m.group(1))
    sec = re.sub(r"\b\d+\.\d+\.\d+\b", "", sec)
    with open(txt_path, encoding="utf-8") as fh:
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


def check_checks_parity(root, docs, cfg):
    """Enforce that every track check script has captured output, no warning spam, and ## Checks numeric parity."""
    problems = []
    for jl_path in check_scripts(root, cfg):
        rel_jl = os.path.relpath(jl_path, root).replace(os.sep, "/")
        rstem = script_rel_stem(root, jl_path)
        out_path = os.path.join(root, "checks", "output", rstem + ".txt")
        if not os.path.isfile(out_path):
            problems.append(f"{rel_jl}: missing captured output checks/output/{rstem}.txt")
        else:
            with open(out_path, encoding="utf-8", errors="ignore") as ofh:
                if "┌ Warning:" in ofh.read():
                    problems.append(
                        f"checks/output/{rstem}.txt: contains '┌ Warning:' stderr spam "
                        f"(pass verbosity = 0 to KrylovKit calls)"
                    )
    for did, info in docs.items():
        res = check_transcript_numbers(root, info)
        if res is not None:
            total, unmatched = res
            if unmatched:
                _, txt_path = script_for_doc(root, info)
                txt_rel = os.path.relpath(txt_path, root).replace(os.sep, "/") if txt_path else "checks/output"
                problems.append(
                    f"{info['rel']}: ## Checks numeric drift — {len(unmatched)}/{total} "
                    f"value(s) unmatched in {txt_rel}: {unmatched[:5]}"
                )
    return problems


def check_prose_leaks(docs):
    """Forbid internal test-harness helper names and retired spec meta-leaks in docs/**/*.md."""
    problems = []
    for _, info in docs.items():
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
            if "AGENTS.md" in line and "LogGridITE/AGENTS.md" not in line:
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


def check_manifest_and_source_anchors(root, docs):
    problems = []
    versions = parse_manifest_versions(root)
    sibling = os.path.normpath(os.path.join(root, "..", "LogGridITE"))
    has_sibling = os.path.isdir(sibling)

    src_cite_re = re.compile(
        r"`\.\./LogGridITE/([A-Za-z0-9_./-]+\.[A-Za-z0-9]+)(?::(\d+)(?:-(\d+))?)?`"
    )

    for _, info in docs.items():
        rel = info["rel"]
        for line_no, line in enumerate(info["text"].split("\n"), 1):
            for pkg, pinned in versions.items():
                for m in re.finditer(rf"\b{pkg}\s+(\d+\.\d+\.\d+)\b", line):
                    cited = m.group(1)
                    if cited != pinned:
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
                            f"{rel}:{line_no}: missing source-project anchor '../LogGridITE/{subpath}'"
                        )
                    elif s_line:
                        with open(full, encoding="utf-8", errors="ignore") as sfh:
                            nlines = sum(1 for _ in sfh)
                        lo = int(s_line)
                        hi = int(e_line) if e_line else lo
                        if lo < 1 or hi < lo or hi > nlines:
                            problems.append(
                                f"{rel}:{line_no}: out-of-range source citation "
                                f"'../LogGridITE/{subpath}:{s_line}' (file has {nlines} lines)"
                            )
    return problems


def check_julia_scripts(root, cfg):
    """Static lint of track Julia check scripts for active-project include, seeding, and measurement traps."""
    problems = []
    quad_res_re = re.compile(
        r"(?:dot\([^,\n]+,\s*[^)\n]*'\s*\*\s*\([^)\n]+\)\)\s*-\s*2\s*\*|"
        r"inner\([^,\n]+,\s*[^,\n]+,\s*[^,\n]+,\s*[^)\n]+\)\s*-\s*2\s*\*)"
    )
    rng_re = re.compile(r"\b(?:rand|randn|random_mps|randomMPS)\s*\(")
    active_proj_include_re = re.compile(
        r'include\(\s*joinpath\(\s*dirname\(\s*Base\.active_project\(\)\s*\)\s*,\s*["\']common\.jl["\']\s*\)\s*\)'
    )

    for path in check_scripts(root, cfg):
        rel = os.path.relpath(path, root).replace(os.sep, "/")
        fname = os.path.basename(path)
        with open(path, encoding="utf-8") as fh:
            lines = fh.readlines()
        full = "".join(lines)

        if 'common.jl"' not in full and "common.jl'" not in full:
            problems.append(f"{rel}: must include common.jl for reproducible banner/seed")
        elif not active_proj_include_re.search(full):
            problems.append(
                f"{rel}: subdirectory script must include common.jl via dirname(Base.active_project())"
            )

        banner_line = None
        for idx, line in enumerate(lines, 1):
            stripped = line.split("#", 1)[0]
            if banner_line is None and re.search(r"\bbanner\s*\(", stripped):
                banner_line = idx
            if rng_re.search(stripped) and banner_line is None:
                if "MersenneTwister" not in stripped and "Random.seed!" not in full[: sum(len(x) for x in lines[:idx])]:
                    problems.append(f"{rel}:{idx}: RNG call before banner() / explicit seed")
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


def apply_nondeterministic_masks(text, mask_specs, label):
    """Apply bounded, content-validated nondeterministic section masks (C3 + msg 70 note 2).

    Each mask bounds from exact `heading` to the next `^## ` heading or EOF,
    asserts >= `min_lines` non-blank lines exist, and asserts EVERY non-blank line
    in the bounded block matches `line_regex`.
    Returns (masked_text, errors).
    """
    if not mask_specs:
        return text, []

    lines = text.splitlines()
    errors = []
    for spec in mask_specs:
        heading = spec["heading"]
        line_re = re.compile(spec["line_regex"])
        min_lines = spec.get("min_lines", 1)

        try:
            h_idx = lines.index(heading)
        except ValueError:
            errors.append(f"{label}: expected masked heading not found: {heading!r}")
            continue

        # Bound to next `^## ` heading or EOF (never blindly to EOF)
        end_idx = len(lines)
        for k in range(h_idx + 1, len(lines)):
            if lines[k].startswith("## "):
                end_idx = k
                break

        nonblank = 0
        for k in range(h_idx + 1, end_idx):
            s = lines[k]
            if not s.strip():
                continue
            nonblank += 1
            if not line_re.match(s):
                errors.append(
                    f"{label}:{k + 1}: non-matching line inside masked section {heading!r}: {s!r}"
                )
            else:
                lines[k] = "<MASKED_NONDETERMINISTIC_LINE>"

        if nonblank < min_lines:
            errors.append(
                f"{label}: masked section {heading!r} has {nonblank} non-blank lines (expected >= {min_lines})"
            )

    return "\n".join(lines) + ("\n" if text.endswith("\n") else ""), errors


def select_julia_scripts(root, docs, cfg, selector):
    """Resolve --run-julia selector: 'all', doc id ('nla-02'), track/prefix ('nla', 'case-a'), or rel stem."""
    all_scripts = check_scripts(root, cfg)
    if selector == "all":
        return all_scripts
    if selector in docs:
        jl, _ = script_for_doc(root, docs[selector])
        return [jl] if jl else []
    if selector in cfg["prefix_map"]:
        sub = os.path.join(root, "checks", cfg["prefix_map"][selector]["dir"])
        return [p for p in all_scripts if os.path.dirname(p) == sub]
    # Also match relative stem (e.g. 'nla/02-svd' or 'cases/case-a-implicit-ite/03-synthesis')
    matched = [
        p for p in all_scripts
        if script_rel_stem(root, p) == selector or script_rel_stem(root, p).startswith(selector)
    ]
    return matched


def run_julia_checks(root, docs, cfg, selector):
    """Run selected Julia check script(s) with stdin=DEVNULL and diff against transcripts using declared masks."""
    scripts = select_julia_scripts(root, docs, cfg, selector)
    if not scripts:
        return [f"--run-julia: no script matching '{selector}' in checks/"]
    masks_cfg = cfg.get("nondeterministic_masks", {})
    problems = []
    for script in scripts:
        rel_jl = os.path.relpath(script, root).replace(os.sep, "/")
        rstem = script_rel_stem(root, script)
        out_rel = f"checks/output/{rstem}.txt"
        expected_path = os.path.join(root, out_rel)
        with tempfile.TemporaryFile(mode="w+", encoding="utf-8") as tf:
            proc = subprocess.run(
                ["julia", f"--project={os.path.join(root, 'checks')}", script],
                stdin=subprocess.DEVNULL,
                stdout=tf,
                stderr=subprocess.STDOUT,
                text=True,
            )
            tf.seek(0)
            captured = tf.read()
        if proc.returncode != 0:
            problems.append(f"{rel_jl}: exited with code {proc.returncode}")
            continue
        if not os.path.isfile(expected_path):
            problems.append(f"{rel_jl}: missing {out_rel}")
            continue
        with open(expected_path, encoding="utf-8") as fh:
            expected = fh.read()

        mask_specs = masks_cfg.get(out_rel, [])
        exp_masked, exp_errs = apply_nondeterministic_masks(expected, mask_specs, out_rel)
        cap_masked, cap_errs = apply_nondeterministic_masks(captured, mask_specs, f"live:{rel_jl}")
        if exp_errs or cap_errs:
            problems.extend(exp_errs)
            problems.extend(cap_errs)
            continue

        if cap_masked != exp_masked:
            diff_lines = list(
                difflib.unified_diff(
                    exp_masked.splitlines(),
                    cap_masked.splitlines(),
                    fromfile=out_rel,
                    tofile=f"live:{rel_jl}",
                    lineterm="",
                )
            )[:25]
            problems.append(
                f"{rel_jl}: output drift vs {out_rel}:\n    "
                + "\n    ".join(diff_lines)
            )
    return problems


def print_ca_report(root, docs, cfg, warnings):
    print("\n--- CA deterministic report ---")
    print("Single-source status (from chapter YAML) & Checks/transcript coverage:")
    for did, info in docs.items():
        jl, txt = script_for_doc(root, info)
        jl_str = os.path.relpath(jl, os.path.join(root, "checks")).replace(os.sep, "/") if jl else "(none)"
        txt_str = os.path.relpath(txt, os.path.join(root, "checks", "output")).replace(os.sep, "/") if txt else "(none)"
        num_res = check_transcript_numbers(root, info)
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
            f"  {did:10s}: YAML={info['meta'].get('status')}/{info['meta'].get('sr', '-')}"
            f" -> '{info['display_status']}' | script={jl_str} | output={txt_str} | nums={num_str}"
        )

    print("\nStatus monotonicity warnings (final -> draft, keyed by source, target, count):")
    if warnings:
        for src, tgt, cnt in warnings:
            print(f"  ({src}, {tgt}, {cnt})")
    else:
        print("  (none)")

    allow_cfg = cfg.get("mixed_script_allowlist", {})
    entries = allow_cfg.get("entries", [])
    print(f"\nMixed-script allowlist status ({len(entries)} active entries):")
    if entries:
        print(f"  Expiry policy: {allow_cfg.get('expiry_policy', '(unspecified)')}")
        for e in entries:
            print(f"  - {e['script']} | sections={e['section_headings']} | cited_by={e.get('cited_by_cases', [])}")
    else:
        print("  (empty — clean core/case script separation)")

    watched_symbols = {
        r"\kappa": r"\\kappa",
        r"\varepsilon/\epsilon": r"\\var?epsilon",
        "c (math)": r"(?<![A-Za-z\\])c(?![A-Za-z])",
        "s (math)": r"(?<![A-Za-z\\])s(?![A-Za-z])",
        "p (math)": r"(?<![A-Za-z\\])p(?![A-Za-z])",
        r"\Lambda": r"\\Lambda",
    }
    print("\nOverloaded symbol presence across docs (occurrence counts):")
    for label, pat in watched_symbols.items():
        rx = re.compile(pat)
        counts = []
        for did, info in docs.items():
            n = len(rx.findall(strip_code(info["body"])))
            if n:
                counts.append(f"{did}:{n}")
        print(f"  {label:20s} -> {', '.join(counts)}")


def run_all_checks(root, sync_mode=False, check_mode=False, verbose=False, ca_mode=False, run_julia=None):
    cfg = load_config(root)
    docs, problems = discover_docs(root, cfg)

    problems.extend(sync_or_check_indexes(root, docs, cfg, sync_mode=sync_mode, check_mode=check_mode))

    files = md_files(root)
    for path in files:
        rel = os.path.relpath(path, root).replace(os.sep, "/")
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
        if rel == "PROJECT.md" or rel.startswith("docs/"):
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

    problems.extend(check_pointer_graph(docs, cfg))
    dag_problems, warnings = check_dag_and_monotonicity(docs, cfg)
    problems.extend(dag_problems)
    problems.extend(check_bookkeeping_invariants(root, docs, cfg))
    problems.extend(check_orphan_figures(root, docs))
    problems.extend(check_language_purity(root))
    problems.extend(check_markdown_tables(root))
    problems.extend(check_github_mathjax_macros(root))
    problems.extend(check_checks_parity(root, docs, cfg))
    problems.extend(check_prose_leaks(docs))
    problems.extend(check_layering(root, docs, cfg))
    problems.extend(check_manifest_and_source_anchors(root, docs))
    problems.extend(check_julia_scripts(root, cfg))
    if run_julia:
        problems.extend(run_julia_checks(root, docs, cfg, run_julia))

    return files, docs, problems, warnings, cfg


def main(argv=None):
    parser = argparse.ArgumentParser(description="Vault invariants and lint gate.")
    parser.add_argument("--root", default=DEFAULT_ROOT, help="Vault root directory")
    parser.add_argument("--sync", action="store_true", help="Regenerate marker-bounded MOC/README track tables")
    parser.add_argument("--check", action="store_true", help="Fail with unified diff if MOC/README drifted from YAML")
    parser.add_argument("--ca", action="store_true", help="Print CA deterministic report")
    parser.add_argument("--verbose", action="store_true", help="Per-file counts")
    parser.add_argument("--run-julia", metavar="ID|TRACK|all", help="Run Julia check(s) and diff output")
    args = parser.parse_args(argv)

    files, docs, problems, warnings, cfg = run_all_checks(
        args.root,
        sync_mode=args.sync,
        check_mode=args.check,
        verbose=args.verbose,
        ca_mode=args.ca,
        run_julia=args.run_julia,
    )

    print(f"files checked: {len(files)}")
    if warnings:
        print(f"warnings (final -> draft): {len(warnings)} pair(s)")
    if problems:
        print(f"problems: {len(problems)}")
        for problem in problems:
            print("  " + problem)
    else:
        print("problems: 0")

    if args.ca:
        print_ca_report(args.root, docs, cfg, warnings)

    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
