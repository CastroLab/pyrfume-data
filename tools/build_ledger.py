"""Rebuild registry/datasets.csv (and print CHANGELOG lines) from the candidate registries,
the fork's PRs and the validator counts of the archives on the current checkout.

Usage (needs gh with access to the fork):
    python tools/validate_archive.py --all --counts --json > /tmp/val.json
    python tools/build_ledger.py registry/datasets.csv --counts /tmp/val.json [--changelog-since PR#]

Rules
- One row per archive. Candidates come from registry/candidates/*.jsonl (first listing wins; later
  listings are noted). Legacy archives (on main, not created by a PR) are not listed.
- PR state per archive: merged beats open beats closed-unmerged; among equals the newest PR wins.
  PRs are paged 100 at a time until exhausted.
- license_class uses STANDARDS §12 classes. Research registries used "restricted"/"unknown" before
  v1.1: "restricted" maps to "link_only" (what policy now does with such data) and "unknown" to
  "unverified" (license not yet checked at the source); the original value is kept in notes.
- n_stimuli / n_rows (measurement rows) come from validator counts when the archive is on this checkout.
"""
import argparse
import collections
import csv
import datetime
import glob
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = "CastroLab/pyrfume-data"
RENAME = {"hvard24_2026": "hou_2026", "sset_italy_osf": "tolomeo_2024", "riteshcanfly_2021": "kumar_2021",
          "casillas_2023": "casillas_2019", "greco-vuilloud_2025": "grecovuilloud_2025",
          "bierling_2023": "bierling_2025a"}
OWNER = {"psychophysics": "thread:human-smell-ratings", "receptors": "thread:odorant-receptors",
         "neural": "thread:neural-responses", "chemdb_enose": "thread:chemistry-enose",
         "behavior_omics": "thread:behavior-omics"}
CLASS_MAP = {"restricted": "link_only", "unknown": "unverified"}
FIELDS = ["archive", "title", "doi", "license", "license_class", "organism", "data_types", "status",
          "pr_url", "owner_agent", "n_stimuli", "n_rows", "notes", "updated"]
RANK = {"merged": 3, "pr_open": 2, "rejected": 1}


def all_prs():
    out, page = [], 1
    while True:
        res = subprocess.run(["gh", "api", f"repos/{REPO}/pulls?state=all&per_page=100&page={page}"],
                             capture_output=True, text=True, check=True)
        batch = json.loads(res.stdout)
        if not batch:
            return out
        out += batch
        page += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--counts", help="validator --all --counts --json output")
    ap.add_argument("--changelog-since", type=int, default=0, help="print CHANGELOG lines for PRs merged with number > N")
    a = ap.parse_args()
    today = datetime.date.today().isoformat()
    rows = {}
    for f in sorted(glob.glob(str(ROOT / "registry/candidates/*.jsonl"))):
        dom = Path(f).stem.replace("_new", "")
        for line in open(f, encoding="utf-8"):
            if not line.strip():
                continue
            d = json.loads(line)
            arch = RENAME.get(d["id"], d["id"]).replace("-", "")
            if arch in rows:
                if f"also listed by {dom}" not in rows[arch]["notes"]:
                    rows[arch]["notes"] += f" | also listed by {dom}"
                continue
            v = int(d.get("viability", 0) or 0)
            lc = d.get("license_class", "") or ""
            note = f"viability {v}; " + (f"registry license_class {lc}; " if lc in CLASS_MAP else "")
            rows[arch] = dict(archive=arch, title=d.get("title", ""), doi=d.get("doi", ""),
                              license=(d.get("license", "") or "")[:120], license_class=CLASS_MAP.get(lc, lc),
                              organism=d.get("organism", ""), data_types=";".join(d.get("data_types", []) or []),
                              status="candidate" if v >= 2 else "rejected", pr_url="",
                              owner_agent=OWNER.get(dom, dom), n_stimuli="", n_rows="",
                              notes=(note + (d.get("notes", "") or "")).replace("\n", " ")[:300],
                              updated=d.get("verified_on", today))
    best = {}
    merged_prs = []
    for p in all_prs():
        m = re.match(r"(Add|Update) ([a-z0-9_]+)\b[^:]*:", p["title"])
        if not m:
            continue
        arch = m.group(2)
        # a PR may add several archives: "Add a (..) + b (..): ..."
        extra = re.findall(r"\+ ([a-z0-9_]+_\d{4}[a-z]?)\b", p["title"].split(":")[0])
        st = "merged" if p.get("merged_at") else ("pr_open" if p["state"] == "open" else "rejected")
        key = (RANK[st], p["number"])
        if arch not in best or key > best[arch][0]:
            best[arch] = (key, st, p)
        for x in extra:
            if x not in best or key > best[x][0]:
                best[x] = (key, st, p)
        if st == "merged":
            for x in [arch] + extra:
                merged_prs.append((p["number"], x, p["merged_at"][:10], m.group(1).lower()))
    for arch, (_, st, p) in best.items():
        r = rows.setdefault(arch, dict(archive=arch, title=p["title"], doi="", license="", license_class="",
                                       organism="", data_types="", status="", pr_url="", owner_agent="",
                                       n_stimuli="", n_rows="", notes="not in candidate registries", updated=today))
        r["status"], r["pr_url"], r["updated"] = st, p["html_url"], today
        if p.get("draft") and "draft PR" not in r["notes"]:
            r["notes"] = "draft PR; " + r["notes"]
    counts = {}
    if a.counts:
        for rep in json.load(open(a.counts))["reports"]:
            counts[rep["archive"]] = rep
    for arch, r in rows.items():
        rep = counts.get(arch)
        if rep and r["status"] in ("merged", "pr_open"):
            c = rep.get("counts", {})
            r["n_stimuli"], r["n_rows"] = c.get("n_stimuli", ""), c.get("measurement_rows", "")
            if c.get("link_only"):
                r["license_class"] = "link_only"
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        for arch in sorted(rows):
            w.writerow(rows[arch])
    print(dict(collections.Counter(r["status"] for r in rows.values())), len(rows), "rows")
    for num, arch, day, verb in sorted(merged_prs):
        if num > a.changelog_since:
            c = counts.get(arch, {}).get("counts", {})
            kind = "link-only" if c.get("link_only") else f"{c.get('measurement_rows', '?')} rows, {c.get('unique_cids', '?')} molecules"
            print(f"CHANGELOG: - {day}  {verb} {arch} ({kind}) #{num}")


if __name__ == "__main__":
    main()
