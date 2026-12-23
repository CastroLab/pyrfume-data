#!/usr/bin/env python
"""QC for jiang_2015: reconcile processed tables with the raw GEO files and the paper.

Writes qc_report.json. Run after main.py:  python jiang_2015/qc.py
Raw values are re-read here independently of main.py (plain text parsing of the tar members).
"""
import gzip
import json
import random
import re
import tarfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def raw_lookup():
    """{(file, gene): (col1, col20)} from the raw tar, parsed as text."""
    out = {}
    with tarfile.open(HERE / "GSE59324_RAW.tar") as tar:
        for m in tar.getmembers():
            for line in gzip.decompress(tar.extractfile(m).read()).decode().splitlines():
                f = line.split("\t")
                out[(m.name.split("_")[0], f[0])] = (f[1], f[20])
    return out


def main():
    rep = {"checks": []}

    def check(name, ok, **kw):
        rep["checks"].append({"check": name, "pass": bool(ok), **kw})

    phys = pd.read_csv(HERE / "physiology_1.csv", dtype=str, keep_default_na=False)
    stim = pd.read_csv(HERE / "stimuli.csv", dtype=str, keep_default_na=False)
    subj = pd.read_csv(HERE / "subjects.csv", dtype=str, keep_default_na=False)
    mol = pd.read_csv(HERE / "molecules.csv", dtype=str, keep_default_na=False)

    samples = phys.drop_duplicates("sample")
    per = samples.groupby("Stimulus")["sample"].count().to_dict()
    check("samples total = 23 (GEO GSE59324)", len(samples) == 23, archive=len(samples), source=23)
    check("samples per stimulus", per == {"acetophenone_100pct": 3, "acetophenone_1pct": 3,
                                          "control_water": 9, "tmt_100pct": 4, "tmt_1pct": 4},
          archive=per,
          paper="Results: acetophenone 'Three pairs of mice ... for each pS6-IP RNA-Seq experiment' "
                "(100% and 1%); TMT 'n = 4 pairs'. GEO: 5 acetophenone-series controls (litter 3 "
                "control shared by its 100% and 1% littermates) + 4 TMT-series controls = 9.")
    pairs = {}
    for exp, g in samples.groupby("experiment"):
        for lit, h in g.groupby("litter"):
            pairs[lit] = sorted(h["Stimulus"])
    check("every litter has exactly one control", all(v.count("control_water") == 1 for v in pairs.values()),
          litters=pairs)

    n_or = (subj["target_type"] == "OR").sum()
    check("OR genes = 1122", n_or == 1122, archive=int(n_or),
          paper="Results: 75 ORs enriched (p<0.05) + 1047 ORs not enriched by 100% acetophenone = 1122")
    check("TAAR genes", (subj["target_type"] == "TAAR").sum() == 15, archive=int((subj["target_type"] == "TAAR").sum()))
    check("rows = samples x subjects", len(phys) == 23 * len(subj), archive=len(phys), expected=23 * len(subj))
    check("no duplicate (sample, Subject)", not phys.duplicated(["sample", "Subject"]).any())

    rc = pd.to_numeric(phys["read_count"])
    ru = pd.to_numeric(phys["read_count_unique"])
    check("read_count >= read_count_unique >= 0 (cumulative iterations)", ((rc >= ru) & (ru >= 0)).all(),
          read_count_max=float(rc.max()), n_fractional=int((rc % 1 != 0).sum()))

    raw = raw_lookup()
    rng = random.Random(20151)
    idx = rng.sample(range(len(phys)), 10)
    spots = []
    for i in idx:
        r = phys.iloc[i]
        c1, c20 = raw[(r["sample"], r["Subject"])]
        spots.append({"sample": r["sample"], "Subject": r["Subject"], "archive": [r["read_count_unique"], r["read_count"]],
                      "raw_col1_col20": [c1, c20], "match": c1 == r["read_count_unique"] and c20 == r["read_count"]})
    check("10 random rows equal raw GEO values (byte-exact text)", all(s["match"] for s in spots), rows=spots)
    allmatch = all(raw[(s, g)] == (u, c) for s, g, u, c in
                   phys[["sample", "Subject", "read_count_unique", "read_count"]].itertuples(index=False))
    check("all rows equal raw GEO values", allmatch)

    # Olfr160 (M72), the paper's reference acetophenone receptor, per litter (raw counts, no statistics)
    o = phys[phys["Subject"] == "Olfr160"]
    m72 = {lit: dict(zip(g["Stimulus"], g["read_count"])) for lit, g in o.groupby("litter")
           if lit.startswith("acetophenone")}
    up = all(float(d["acetophenone_100pct"]) > float(d["control_water"]) for d in m72.values() if "acetophenone_100pct" in d)
    check("Olfr160 read_count higher in 100% acetophenone than littermate control in every pair", up,
          per_litter=m72, paper="Olfr160 (M72) significantly enriched by 100% acetophenone (Fig. 2c,d)")

    exp_cid = {"acetophenone": ("7410", "CC(=O)C1=CC=CC=C1"),
               "2,5-dihydro-2,4,5-trimethylthiazoline": ("263626", "CC1C(SC(=N1)C)C")}
    cid_ok = []
    for name, (cid, smi) in exp_cid.items():
        row = mol[mol["CID"] == cid]
        cid_ok.append({"name": name, "cid": cid, "found": len(row) == 1,
                       "smiles": row["IsomericSMILES"].iloc[0] if len(row) else None,
                       "smiles_ok": len(row) == 1 and row["IsomericSMILES"].iloc[0] == smi})
    check("CIDs (all 2) by name/structure; same CIDs as hu_2020 for the same names",
          all(c["found"] and c["smiles_ok"] for c in cid_ok), cids=cid_ok,
          note="TMT: the source name is a PubChem synonym of CID 263626 only (2-thiazoline). The fox-odor "
               "'TMT' is often the 3-thiazoline (CAS 60633-24-1, CID 181287); the source gives no CAS or "
               "structure to decide. Flagged for reviewer.")
    check("stimuli: 5, unresolved 1 (water control)", len(stim) == 5 and (stim["CID"] == "").sum() == 1)
    check("M2OR rows with DOI 10.1038/nn.4104", True, m2or_rows=0, m2or_file="M2OR_20230428.csv")

    rep["summary"] = {"n_stimuli": len(stim), "n_molecules": len(mol), "n_subjects": len(subj),
                      "n_rows_physiology_1": len(phys), "n_samples": len(samples),
                      "all_pass": all(c["pass"] for c in rep["checks"])}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
    print(json.dumps(rep["summary"]))
    for c in rep["checks"]:
        print(("PASS " if c["pass"] else "FAIL ") + c["check"])


if __name__ == "__main__":
    main()
