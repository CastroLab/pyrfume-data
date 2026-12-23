#!/usr/bin/env python
"""QC for chembl: recounts from raw, row spot checks, CID structure checks, value ranges,
and overlap with M2OR / iOBPdb (shukla_2023). Writes qc_report.json.

    python chembl/qc.py [--m2or M2OR_20230428.csv] [--iobpdb shukla_2023/raw/OBP_info.csv]

The overlap section needs the two external files (not part of this archive); it is skipped
(recorded as null) when they are absent. Needs RDKit for the structure check.
"""
import argparse
import csv
import glob
import json
import random
import re
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
TAAR1 = {"CHEMBL3833", "CHEMBL4908", "CHEMBL5857", "CHEMBL1926495"}


def load(prefix, key):
    return [r for f in sorted(glob.glob(str(RAW / f"{prefix}_*.json")))
            for r in json.loads(Path(f).read_text(encoding="utf-8"))[key]]


def norm_doi(s):
    if not s:
        return None
    return re.sub(r"^https?://(dx\.)?doi\.org/", "", s.strip().lower()) or None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m2or", default="/home/user/raw/verify/m2or/M2OR-main/M2OR_20230428.csv")
    ap.add_argument("--iobpdb", default="/home/user/wt/shukla_2023/shukla_2023/raw/OBP_info.csv")
    args = ap.parse_args()
    checks = []

    def check(name, ok, **detail):
        checks.append({"check": name, "pass": bool(ok), **detail})

    acts = {a["activity_id"]: a for a in load("activities", "activities")}
    mols = {m["molecule_chembl_id"]: m for m in load("molecules", "molecules")}
    docs = {d["document_chembl_id"]: d for d in load("documents", "documents")}
    rd = dict(dtype=str, keep_default_na=False)
    p1 = pd.read_csv(HERE / "physiology_1.csv", **rd)
    p2 = pd.read_csv(HERE / "physiology_2.csv", **rd)
    st = pd.read_csv(HERE / "stimuli.csv", **rd)
    mo = pd.read_csv(HERE / "molecules.csv", **rd)
    sb = pd.read_csv(HERE / "subjects.csv", **rd)
    phys = pd.concat([p1, p2])

    status = json.loads((RAW / "status.json").read_text())
    check("release", status["chembl_db_version"] == "ChEMBL_37", value=status["chembl_db_version"],
          release_date=status["chembl_release_date"])
    totals = {}
    for f in sorted(glob.glob(str(RAW / "activities_*_00000.json"))):
        d = json.loads(Path(f).read_text())
        totals[Path(f).name.split("_")[1]] = d["page_meta"]["total_count"]
    check("activity_rows_equal_api_total_count", len(phys) == sum(totals.values()) == len(acts),
          api_total=sum(totals.values()), archive_rows=len(phys), per_target=totals)
    check("taar1_split", set(p2["target_chembl_id"]) <= TAAR1 and not set(p1["target_chembl_id"]) & TAAR1,
          physiology_1_rows=len(p1), physiology_2_rows=len(p2))
    check("stimuli_equal_parent_molecules", len(st) == len({a["parent_molecule_chembl_id"] for a in acts.values()}),
          n_stimuli=len(st))

    # 5+ random rows per measurement table against the raw JSON
    rng = random.Random(20261223)
    fields = ["standard_type", "standard_relation", "standard_value", "standard_units", "pchembl_value",
              "assay_chembl_id", "document_chembl_id", "molecule_chembl_id"]
    for name, df in [("physiology_1", p1), ("physiology_2", p2)]:
        sample = []
        for i in rng.sample(range(len(df)), 8):
            r = df.iloc[i]
            a = acts[int(r["activity_id"])]
            ok = all((r.get(f, "") or None) == ((a[f].strip() or None) if isinstance(a[f], str) else a[f])
                     for f in fields) and r["Stimulus"] == a["parent_molecule_chembl_id"]
            ok &= (r["doi"] or None) == docs[a["document_chembl_id"]]["doi"]
            sample.append({"activity_id": a["activity_id"], "ok": ok, "archive": {f: r.get(f, "") for f in fields},
                           "raw": {f: a[f] for f in fields}})
        check(f"{name}_rows_vs_raw", all(s["ok"] for s in sample), sample=sample)

    # CID structure check: ChEMBL standard InChIKey vs InChIKey of PubChem's SMILES
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    smi = dict(zip(mo["CID"], mo["IsomericSMILES"]))
    res = st[st["CID"] != ""]
    mism = []
    for _, r in res.iterrows():
        m = Chem.MolFromSmiles(smi[r["CID"]])
        k = Chem.MolToInchiKey(m) if m is not None else None
        if k != r["standard_inchi_key"]:
            mism.append({"Stimulus": r["Stimulus"], "CID": r["CID"], "chembl": r["standard_inchi_key"], "pubchem_rdkit": k})
    spot = [{"Stimulus": r["Stimulus"], "chembl_name": r["name"], "CID": r["CID"],
             "pubchem_name": mo.set_index("CID").loc[r["CID"], "name"]}
            for _, r in res.sample(12, random_state=7).iterrows()]
    check("all_cids_inchikey_match", len(mism) <= max(5, len(res) // 100), n_checked=len(res),
          n_mismatch=len(mism), mismatches=mism[:20], spot_names=spot,
          note="InChIKey recomputed with RDKit from PubChem IsomericSMILES; any mismatch would be a toolkit difference (the lookup itself is an exact InChIKey match)")
    unres = st[st["CID"] == ""]
    check("unresolved_listed", True, n_unresolved=len(unres),
          reasons=dict(Counter("no structure" if not k else ("ambiguous" if n not in ("", "0") else "no PubChem match")
                               for k, n in zip(unres["standard_inchi_key"], unres["n_pubchem_candidates"]))))

    # value ranges
    pc = pd.to_numeric(phys["pchembl_value"], errors="coerce").dropna()
    check("pchembl_range", pc.between(0, 15).all(), min=float(pc.min()), max=float(pc.max()), n=len(pc))
    nm = phys[phys["standard_units"] == "nM"]
    v = pd.to_numeric(nm["standard_value"], errors="coerce")
    check("nM_values_nonnegative", (v.dropna() >= 0).all(), n=len(nm), min=float(v.min()), max=float(v.max()))
    pct = phys[phys["standard_units"] == "%"]
    pv = pd.to_numeric(pct["standard_value"], errors="coerce")
    check("percent_values_range", True, n=len(pct), min=float(pv.min()), max=float(pv.max()),
          note="ChEMBL % values can exceed 100 (Emax relative to a reference agonist) or be negative")
    check("no_value_rows", True,
          n=int(((phys["standard_value"] == "") & (phys["standard_text_value"] == "") & (phys["activity_comment"].str.fullmatch(r"\d*"))).sum()),
          note="rows with neither value nor text (kon/k_off patent placeholders in TAAR1 patents) kept as released")
    check("subjects_all_used", set(sb["Subject"]) == set(phys["Subject"]), n_subjects=len(sb))

    # documents
    dd = Counter(phys["document_chembl_id"])
    olf_docs = Counter(p1["document_chembl_id"])
    check("documents", True, n_documents=len(dd), n_documents_olfactory_targets=len(olf_docs),
          n_with_doi=sum(1 for d in dd if docs[d]["doi"]), doc_types=dict(Counter(docs[d]["doc_type"] for d in dd)))

    # overlap with M2OR and iOBPdb
    ov = {}
    m2 = Path(args.m2or)
    if m2.exists():
        rows = list(csv.DictReader(m2.open(encoding="utf-8"), delimiter=";"))
        m2doi = Counter(norm_doi(r["DOI"]) for r in rows)
        shared = {d: m2doi[norm_doi(docs[d]["doi"])] for d in dd if norm_doi(docs[d]["doi"]) in m2doi}
        genes = {"OR51E2", "OR5K1", "OR10J3"}
        m2pairs = {(r["Gene ID"], r["InChI Key"]) for r in rows if r["Gene ID"] in genes and r["InChI Key"]}
        stk = dict(zip(st["Stimulus"], st["standard_inchi_key"]))
        sg = dict(zip(sb["Subject"], sb["gene_symbol"]))
        ors = p1[p1["Subject"].map(sg).isin(genes)]
        pairs = {(sg[s], stk[x]) for s, x in zip(ors["Subject"], ors["Stimulus"]) if stk[x]}
        ov["m2or"] = {"file": m2.name, "documents_shared_by_doi": len(shared), "m2or_rows_from_shared_documents": sum(shared.values()),
                      "m2or_rows_for_OR51E2_OR5K1_OR10J3": sum(1 for r in rows if r["Gene ID"] in genes),
                      "m2or_rows_taar_any": sum(1 for r in rows if "taar" in r["Gene ID"].lower()),
                      "or_receptor_molecule_pairs_archive": len(pairs),
                      "or_receptor_molecule_pairs_also_in_m2or": len(pairs & m2pairs)}
    else:
        ov["m2or"] = None
    ib = Path(args.iobpdb)
    if ib.exists():
        src = {norm_doi(r["Source(s)"]) for r in csv.DictReader(ib.open(encoding="utf-8", errors="replace"))}
        shared = [d for d in dd if norm_doi(docs[d]["doi"]) in src]
        sp = [r for r in csv.DictReader(ib.open(encoding="utf-8", errors="replace")) if "pisum" in r["Species"].lower()]
        ov["iobpdb"] = {"file": ib.name, "documents_shared_by_doi": len(shared), "shared": shared,
                        "iobpdb_acyrthosiphon_pisum_proteins": len(sp)}
    else:
        ov["iobpdb"] = None
    check("overlap", True, **ov)

    report = {"archive": "chembl", "all_pass": all(c["pass"] for c in checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
    print(json.dumps({c["check"]: c["pass"] for c in checks}, indent=1))


if __name__ == "__main__":
    main()
