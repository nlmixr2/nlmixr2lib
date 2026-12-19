#!/usr/bin/env python3
"""Model files whose `reference` names a paper other than the one the task
report that created the file was about.

Created: 2026-12-19

For every model file on origin/main, compare the first-citation DOI of its
`reference` (known_papers.primary_identifiers; its DOI cleaner is
dedup_check.clean_doi) with the DOI of the task whose report says it created
that file, then corroborate each mismatch against the path's git history: a
path added twice, the claiming task's add being the earlier one, is the
overwrite signature.  Read-only over the ingestion queue
(/home/bill/gitlab/nlmixr2lib_ingestion) and the library clone; writes only
the two TSVs below.

Usage:  python3 -I sweep_overwritten_models.py <nlmixr2lib clone> <out dir>
Writes: <out dir>/overwritten_models.tsv              (git-corroborated rows)
        <out dir>/report_citations_not_corroborated.tsv  (no commit of the
          claiming task touches the path: the report names a sibling it cites)

OBSOLETE WHEN a dedup gate rejects a second extraction into an existing model
file name, so the overwrite cannot happen.  Backstop review: 2027-06-30.
"""
import glob
import json
import os
import re
import subprocess
import sys
from collections import defaultdict

QUEUE = "/home/bill/gitlab/nlmixr2lib_ingestion"
LIB = sys.argv[1]
OUTDIR = sys.argv[2]
sys.path.insert(0, os.path.join(QUEUE, "_scripts"))
import known_papers as kp    # noqa: E402

REPORT_DIRS = ("reports", "refharvest/reports", "from_people/queue/reports")
MODEL_PATH_RE = re.compile(r"inst/modeldb/([A-Za-z0-9_]+(?:/[A-Za-z0-9_]+)*)/([A-Za-z0-9_.]+)\.R\b")
BARE_RE = re.compile(r"(?<![/\w])([A-Z][A-Za-z0-9_.]*_[0-9]{4}[a-z]?_[A-Za-z0-9_.]+\.R)\b")
# "this report's own output", not "a sibling model the report cites".
STRONG_RE = re.compile(
    r"\|\s*(?:new|added|created|new file|modified)\s*\|"
    r"|\|\s*model files?\s*\|"
    r"|^\s*\*{0,2}model files?\*{0,2}\s*[:|]"
    r"|extracted as\b|added under\b|new file\b|created as\b|written to\b"
    r"|^\s*[-*]?\s*(?:new|added|created)\s*:",
    re.I | re.M)


def read(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        return fh.read()


def git_history():
    """One traversal of inst/modeldb's history: (commits, touched, renamed_to).

    commits  [(h, date, subject, body)] newest first
    touched  path -> set of commit indices that added/modified/deleted it
    ren      commit index -> {new path: old path}
    """
    r = subprocess.run(
        ["git", "-C", LIB, "log", "--date=short", "-M", "--name-status",
         "--format=\x02%h\x1f%ad\x1f%s\x1f%B\x1e", "origin/main", "--", "inst/modeldb"],
        capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError("git log failed: " + r.stderr[:300])
    commits, touched, ren = [], defaultdict(set), defaultdict(dict)
    added = defaultdict(set)
    for chunk in r.stdout.split("\x02")[1:]:
        head, _, rest = chunk.partition("\x1e")
        h, date, subject, body = (head.split("\x1f") + ["", "", "", ""])[:4]
        i = len(commits)
        commits.append((h, date, subject, body))
        for line in rest.split("\n"):
            parts = line.split("\t")
            if len(parts) < 2 or not parts[0]:
                continue
            if parts[0][0] == "R" and len(parts) >= 3:
                touched[parts[1]].add(i)
                touched[parts[2]].add(i)
                ren[i][parts[2]] = parts[1]
            else:
                touched[parts[1]].add(i)
                if parts[0][0] == "A":
                    added[parts[1]].add(i)
    return commits, touched, ren, added


def path_history(path, commits, touched, ren, added=None):
    """[(h, date, subject, body)] for `path`, newest first, across renames."""
    cur, out, adds = path, [], []
    for i in range(len(commits)):
        if cur in touched and i in touched[cur]:
            out.append(commits[i])
            if added is not None and i in added.get(cur, ()):
                adds.append(commits[i])
            if cur in ren.get(i, {}):
                cur = ren[i][cur]
    return out, adds


def main():
    idx = kp.KnownIndex()
    kp.scan_models(idx, LIB)
    model_primary, model_ref = idx.model_primary, idx.model_reference
    full = {os.path.basename(p): p for p in
            [l for l in subprocess.run(
                ["git", "-C", LIB, "ls-tree", "-r", "--name-only", "origin/main",
                 "inst/modeldb"], capture_output=True, text=True, timeout=120
            ).stdout.split("\n") if l.endswith(".R")]}
    print("models on origin/main: %d" % len(model_primary), flush=True)

    stated = kp.task_own_by_id(QUEUE)
    task_of = kp.report_task_index(stated)

    rows, reports_scanned, claims, compared = [], 0, 0, set()
    for rel in REPORT_DIRS:
        for path in sorted(glob.glob(os.path.join(QUEUE, rel, "*.md"))):
            reports_scanned += 1
            name = os.path.basename(path)
            stem = name[: -len(".md")]
            tid = task_of.get(stem)
            text = read(path)
            head = "\n".join(text.splitlines()[: kp.REPORT_HEAD_LINES])
            own = kp.report_own_ids(name, head, stated.get(tid))
            task_dois = {d for d in (own.get("doi") or set()) if d}
            created = {}
            for line in text.splitlines():
                strong = bool(STRONG_RE.search(line))
                for _cat, base in MODEL_PATH_RE.findall(line):
                    b = base + ".R"
                    if b in model_primary:
                        created.setdefault(b, line.strip())
                if not strong:
                    continue
                for b in BARE_RE.findall(line):
                    if b in model_primary:
                        created.setdefault(b, line.strip())
            for base, line in created.items():
                claims += 1
                compared.add(base)
                mdoi = model_primary[base].get("doi")
                if not mdoi or not task_dois or mdoi in task_dois:
                    continue
                rows.append({"model_file": full.get(base, base),
                             "model_reference_doi": mdoi,
                             "task": tid or stem,
                             "task_doi": ";".join(sorted(task_dois)),
                             "report": os.path.join(rel, name),
                             "evidence_line": line[:260]})
    print("reports scanned: %d; creation claims: %d over %d distinct files; "
          "DOI mismatches: %d" % (reports_scanned, claims, len(compared), len(rows)),
          flush=True)

    commits, touched, ren, added = git_history()
    print("commits touching inst/modeldb: %d" % len(commits), flush=True)
    cache = {}
    for r in rows:
        p = r["model_file"]
        if p not in cache:
            hist, adds = path_history(p, commits, touched, ren, added)
            dois = []
            for d in kp.extract_dois("\n".join(c[3] for c in hist)):
                if d not in dois:
                    dois.append(d)
            per_commit = [(c[0], set(kp.extract_dois(c[2] + "\n" + c[3]))) for c in hist]
            cache[p] = (hist, dois, per_commit, adds)
        hist, dois, per_commit, adds = cache[p]
        tds = set(r["task_doi"].split(";"))
        # per_commit is newest first; a lower index is a later commit.
        task_at = [i for i, (_h, ds) in enumerate(per_commit) if ds & tds]
        ref_at = [i for i, (_h, ds) in enumerate(per_commit)
                  if r["model_reference_doi"] in ds]
        r["task_commit_in_path_history"] = (
            "yes: " + ",".join(per_commit[i][0] for i in task_at[:4]) if task_at else "no")
        r["ref_doi_commit_in_path_history"] = (
            "yes: " + ",".join(per_commit[i][0] for i in ref_at[:4]) if ref_at else "no")
        r["add_commits_for_path"] = "; ".join("%s %s %s" % c[:3] for c in adds)
        task_hashes = {per_commit[i][0] for i in task_at}
        add_hashes = [c[0] for c in adds]
        if len(adds) >= 2 and task_hashes & set(add_hashes[1:]):
            r["verdict"] = ("OVERWRITTEN: the path was added twice and the claiming task's add "
                            "is the earlier one")
        elif len(adds) >= 2:
            r["verdict"] = "path added twice; the claiming task is not its earlier add -- check by hand"
        elif task_at:
            r["verdict"] = ("single add: the task made this file for a paper other than its own "
                            "task DOI -- an upstream/comparator model, or a wrong task DOI")
        else:
            r["verdict"] = "report names the file but no commit of that task touches it -- probably a citation"
        r["last_commit"] = ("%s %s %s" % hist[0][:3]) if hist else ""
        r["first_commit_for_path"] = ("%s %s %s" % hist[-1][:3]) if hist else ""
        r["n_commits_touching_path"] = str(len(hist))
        others = [d for d in dois if d != r["model_reference_doi"]]
        r["earlier_version_other_paper"] = (
            "yes: the path's commit messages also cite " + ";".join(others[:4])
            if others else "no other paper's DOI in the path's commit messages")
    rank = {"OVERWRITTEN": 0, "path added twice": 1, "single add": 2}

    def tier(r):
        for k, v in rank.items():
            if r["verdict"].startswith(k):
                return v
        return 3

    cols = ["model_file", "model_reference_doi", "task", "task_doi", "verdict",
            "task_commit_in_path_history", "ref_doi_commit_in_path_history",
            "add_commits_for_path", "last_commit",
            "earlier_version_other_paper", "n_commits_touching_path",
            "first_commit_for_path", "report", "evidence_line"]
    os.makedirs(OUTDIR, exist_ok=True)

    def write(path, rs):
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in sorted(rs, key=lambda x: (tier(x), x["model_file"], x["task"])):
                fh.write("\t".join(str(r.get(c, "")).replace("\t", " ").replace("\n", " ")
                                    for c in cols) + "\n")
        print("wrote %s (%d rows)" % (path, len(rs)), flush=True)

    write(os.path.join(OUTDIR, "overwritten_models.tsv"),
          [r for r in rows if tier(r) < 3])
    write(os.path.join(OUTDIR, "report_citations_not_corroborated.tsv"),
          [r for r in rows if tier(r) == 3])


main()
