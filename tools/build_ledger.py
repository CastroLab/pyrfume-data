"""Rebuild registry/datasets.csv from registry/candidates/*.jsonl plus the fork's PRs (needs gh). Usage: python tools/build_ledger.py registry/datasets.csv"""
import json, glob, csv, subprocess, re, sys, datetime
today = datetime.date.today().isoformat()
rename = {"hvard24_2026": "hou_2026", "sset_italy_osf": "tolomeo_2024", "riteshcanfly_2021": "kumar_2021",
          "casillas_2023": "casillas_2019", "greco-vuilloud_2025": "grecovuilloud_2025", "bierling_2023": "bierling_2025a"}
owner = {"psychophysics": "thread:human-smell-ratings", "receptors": "thread:odorant-receptors",
         "neural": "thread:neural-responses", "chemdb_enose": "thread:chemistry-enose",
         "behavior_omics": "thread:behavior-omics"}
rows = {}
for f in sorted(glob.glob(str(__import__("pathlib").Path(__file__).resolve().parent.parent / "registry/candidates/*.jsonl"))):
    dom = f.split("/")[-1].split(".")[0]
    for line in open(f):
        if not line.strip():
            continue
        d = json.loads(line)
        a = rename.get(d["id"], d["id"]).replace("-", "")
        if a in rows:
            rows[a]["notes"] += f" | also listed by {dom} registry"
            continue
        v = int(d.get("viability", 0) or 0)
        rows[a] = dict(archive=a, title=d.get("title", ""), doi=d.get("doi", ""), license=d.get("license", "")[:120],
                       license_class=d.get("license_class", ""), organism=d.get("organism", ""),
                       data_types=";".join(d.get("data_types", [])), status="candidate" if v >= 2 else "rejected",
                       pr_url="", owner_agent=owner.get(dom, dom), n_stimuli=d.get("n_stimuli", "") or "",
                       n_rows="", notes=(f"viability {v}; " + (d.get("notes", "") or "")).replace("\n", " ")[:300],
                       updated=d.get("verified_on", today))
prs = json.loads(subprocess.run(["gh", "api", "repos/CastroLab/pyrfume-data/pulls?state=all&per_page=100"],
                                capture_output=True, text=True, check=True).stdout)
for p in prs:
    m = re.match(r"(Add|Update) ([a-z0-9_]+):", p["title"])
    if not m:
        continue
    a = m.group(2)
    r = rows.setdefault(a, dict(archive=a, title=p["title"], doi="", license="", license_class="", organism="",
                                data_types="", status="", pr_url="", owner_agent="", n_stimuli="", n_rows="",
                                notes="not in registry files", updated=today))
    r["status"] = "merged" if p.get("merged_at") else ("pr_open" if p["state"] == "open" else "rejected")
    r["pr_url"] = p["html_url"]
    r["updated"] = today
    if p["draft"]:
        r["notes"] = "draft PR; " + r["notes"]
w = csv.DictWriter(open(sys.argv[1], "w", newline=""), fieldnames=list(next(iter(rows.values())).keys()), lineterminator="\n")
w.writeheader()
for a in sorted(rows):
    w.writerow(rows[a])
import collections
print(collections.Counter(r["status"] for r in rows.values()), len(rows))
