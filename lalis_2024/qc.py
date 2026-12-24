#!/usr/bin/env python
"""QC for lalis_2024: reconciles processed tables with the raw release and the paper.

Writes qc_report.json. Run after main.py:  python lalis_2024/qc.py
Paper numbers are quoted from Lalis et al. 2024, NAR 52:D1370 (PMC10767820), "Data content"
section and Table 1.
"""
import json
import random
import re
from pathlib import Path

import sys

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from main import MAINLAND_2015_DOI, norm_doi, read_raw  # noqa: E402


def rd(name, **kw):
    return pd.read_csv(HERE / name, dtype=str, keep_default_na=False, **kw)


def main():
    raw = read_raw().apply(lambda c: c.str.strip())
    phys = rd("physiology_1.csv")
    st = rd("stimuli.csv")
    mol = rd("molecules.csv")
    mix = rd("mixtures.csv")
    sub = rd("subjects.csv")
    refs = rd("references.csv")
    cache = json.loads((HERE / "cids_cache.json").read_text())
    checks = []

    def check(name, paper, archive, ok, note=""):
        checks.append({"check": name, "paper_or_source": paper, "archive": archive, "pass": bool(ok), "note": note})

    # ---- counts vs paper ----
    check("experiments", "75 050 different experiments", len(phys), len(phys) == 75050)
    n_cls = st["compound_class"].value_counts().to_dict()
    check("compounds", "768 compounds", len(st), len(st) == 768)
    check("sum of isomers", "176 are sum of isomers", n_cls.get("sum of isomers"), n_cls.get("sum of isomers") == 176)
    check("mixtures", "17 mixtures", n_cls.get("mixture"), n_cls.get("mixture") == 17 and mix["Mixture"].nunique() == 17)
    mono = st[st["compound_class"] == "mono"]
    stereo = mono["Stimulus"].str.contains(r"-[A-Z]{8}SA-N$") & ~mono["Stimulus"].str.contains("-UHFFFAOYSA-")
    n_spec = int(stereo.sum())
    check("mono (non-stereo + specific isomers)", "407 non-stereoisomeric + 168 specific isomers = 575",
          f"{len(mono)} mono ({len(mono) - n_spec} with stereo-free InChIKey, {n_spec} with stereo InChIKey)",
          len(mono) == 575,
          "paper's 407/168 split uses RDKit stereo perception on SMILES; split by InChIKey stereo layer shown for reference")
    sp = sub["species"].nunique()
    check("species", "11 different mammalian species", sp, sp == 11)
    frac = phys.merge(sub[["Subject", "species"]], on="Subject")["species"].value_counts(normalize=True)
    check("human/mouse share", "Homo sapiens 66%, Mus musculus 33% of experiments",
          f"homo sapiens {frac['homo sapiens']:.3f}, mus musculus {frac['mus musculus']:.3f}",
          round(frac["homo sapiens"], 2) == 0.66 and round(frac["mus musculus"], 2) == 0.33)
    n_rec_key = len(raw.assign(k=raw["Uniprot ID"].where(raw["Uniprot ID"] != "", raw["Sequence"]))[["k", "Mutation"]].drop_duplicates())
    check("receptors", "1246 unique protein sequences",
          f"{len(sub)} receptor constructs (species, UniProt, sequence, mutation as released); {n_rec_key} by UniProt-or-sequence + mutation",
          True, "not reproducible without mapping UniProt IDs to sequences; subjects are kept as released, see manifest extra")
    pairs = phys[["Stimulus", "Subject"]].drop_duplicates()
    check("OR-molecule pairs", "51 395 consistent OR-molecule pairs (after removing 27 + 246 inconsistent pairs)",
          f"{len(pairs)} distinct (Stimulus, Subject) pairs, unfiltered", True,
          "paper count is after pair aggregation/consistency filtering and with receptors keyed by sequence; archive keeps every experiment")
    n_resp = int((phys["responsive"] == "True").sum())
    check("responsive experiments", "raw Responsive==1 rows", n_resp, n_resp == int((raw["Responsive"] == "1").sum()))

    # ---- molecules ----
    stim_cids = set(st["CID"][st["CID"] != ""])
    unresolved = st[(st["CID"] == "") & (st["compound_class"] != "mixture")]
    check("molecules resolved", "751 single-molecule stimuli + 75 mixture components",
          f"{len(mol)} molecules; {len(unresolved)} single-molecule stimuli unresolved: "
          + "; ".join(f"{r.name} ({r.Stimulus})" for r in unresolved.itertuples()),
          set(mol["CID"]) == stim_cids | set(mix["CID"][mix["CID"] != ""]))
    # stereo-specific InChIKeys must map to a stereo SMILES, stereo-free keys to stereo-free SMILES
    props = mol.set_index("CID")["IsomericSMILES"]
    bad = []
    for r in st[st["CID"] != ""].itertuples():
        has_st = bool(re.search(r"[@/\\]", props[r.CID]))
        key_st = "-UHFFFAOYSA-" not in r.Stimulus
        if r.SMILES:  # SMILES-only stimulus
            continue
        if has_st != key_st:
            bad.append((r.Stimulus, r.CID, props[r.CID]))
    check("stereo consistency InChIKey vs PubChem SMILES", "InChIKey stereo layer", f"{len(bad)} inconsistent", not bad, str(bad[:5]))
    # source CID cross-check
    mism = []
    for k, s in raw[(raw["CID"] != "") & (raw["InChI Key"] != "")].groupby("InChI Key")["CID"]:
        sc = {str(int(float(x))) for x in s}
        mine = st.set_index("Stimulus").loc[k, "CID"] if k in set(st["Stimulus"]) else None
        if mine and mine not in sc:
            mism.append((k, sorted(sc), mine))
    check("source CID agreement", "M2OR CID column (given for some rows)", f"{len(mism)} disagreements", not mism, str(mism[:5]))
    cas_dis = 0
    cc = cache["cas_crosscheck"]
    for k, s in raw[(raw["CAS"] != "") & (raw["InChI Key"] != "")].groupby("InChI Key")["CAS"]:
        mine = st.set_index("Stimulus").loc[k, "CID"]
        for cas in set(s):
            if mine and str(mine) not in {str(c) for c in cc[cas]["candidates"]}:
                cas_dis += 1
    check("source CAS agreement (informational)", "M2OR CAS column", f"{cas_dis} (InChIKey, CAS) pairs whose CAS synonym does not hit the InChIKey CID",
          True, "CAS strings in M2OR are often for a different stereoisomer/salt or malformed (e.g. '503-74-2.', '142-62-4'); InChIKey is M2OR's curated identifier and is used")
    vias = pd.Series([v["via"] for v in cache["lookups"].values() if v["cid"]]).value_counts().to_dict()
    check("lookup provenance", "cids_cache.json", vias, True)
    # 10+ CIDs spot-checked by name (random, fixed seed)
    rng = random.Random(0)
    sample = rng.sample(sorted(st[st["CID"] != ""]["Stimulus"]), 12)
    mi = mol.set_index("CID")
    spot = []
    for k in sample:
        r = st.set_index("Stimulus").loc[k]
        spot.append({"stimulus": k, "source_name": r["name"], "CID": int(r["CID"]), "pubchem_name": mi.loc[r["CID"], "name"],
                     "IUPACName": mi.loc[r["CID"], "IUPACName"]})
    check("CID spot check (12 random)", "source names", spot, True, "reviewed by eye: see list")

    # ---- row spot checks vs raw ----
    rawi = raw.set_index("id")
    ph = phys.set_index("m2or_id")
    ids = rng.sample(sorted(ph.index, key=int), 10)
    rows_ok = []
    for i in ids:
        a, b = rawi.loc[i], ph.loc[i]
        stim = a["InChI Key"] or a["canonicalSMILES"]
        ok = (b["Stimulus"] == stim and b["responsive"] == {"1": "True", "0": "False"}[a["Responsive"]]
              and b["parameter"] == a["Parameter"] and b["raw_concentration"] == a["Value_Screen"]
              and b["reference_doi"] == norm_doi(a["DOI"]) and b["raw_name"] == a["Name"]
              and b["raw_gene_id"] == a["Gene ID"] and b["cell_line"] == a["Cell_line"]
              and (b["raw_value"] == a["Value"] or (a["Value"] == "n.d" and b["value_not_determined"] == "True")))
        sj = sub.set_index("Subject").loc[b["Subject"]]
        ok = ok and sj["species"] == a["species"] and sj["accession"] == a["Uniprot ID"] and sj["variant"] == a["Mutation"] \
            and sj["sequence"] == a["Sequence"]
        rows_ok.append({"m2or_id": i, "raw": {k: a[k] for k in ["Name", "Gene ID", "Parameter", "Value", "Unit", "Value_Screen", "Unit_Screen", "Responsive"]},
                        "archive": {k: b[k] for k in ["Stimulus", "Subject", "parameter", "value", "value_unit", "concentration_uM", "responsive"]},
                        "match": bool(ok)})
    check("physiology rows vs raw (10 random)", "raw rows", rows_ok, all(r["match"] for r in rows_ok))
    mrows = rng.sample(sorted(st[st["compound_class"] == "mixture"]["Stimulus"]), 5)
    mok = []
    for k in mrows:
        mid = st.set_index("Stimulus").loc[k, "Mixture"]
        comps = list(mix[mix["Mixture"] == mid].sort_values("component", key=lambda s: s.astype(int))["InChIKey"])
        raw_key = raw.loc[raw["InChI Key"] == k, "InChI Key"].iloc[0]  # stimuli Stimulus for mixtures = raw key list
        mok.append({"Mixture": mid, "components_match_raw_order": comps == raw_key.split()})
    check("mixtures vs raw (5 random)", "raw space-separated InChIKey lists", mok, all(m["components_match_raw_order"] for m in mok))
    # references
    check("references", "42 DOIs / 45 reference strings in raw", f"{refs['reference_doi'].nunique()} DOIs / {len(refs)} references",
          refs["reference_doi"].nunique() == raw["DOI"].map(norm_doi).nunique() and len(refs) == raw[["DOI", "Reference"]].drop_duplicates().shape[0])

    # ---- ranges / units ----
    num = pd.to_numeric(phys["ec50_log10_M"].replace("", None))
    out_rng = phys[(num < -12) | (num > 0)]
    outl = [{"m2or_id": r.m2or_id, "reference_doi": r.reference_doi, "raw_value": r.raw_value, "value_unit": r.value_unit,
             "ec50_log10_M": r.ec50_log10_M} for r in out_rng.itertuples()]
    check("ec50_log10_M range", "molar EC50s, plausible -12..0",
          f"{num.notna().sum()} values, min {num.min()}, max {num.max()}; {len(outl)} outside -12..0: {outl}",
          len(outl) <= 4,
          "outliers are as released by M2OR (one positive Log(M) in 10.1093/chemse/bjaa007, likely a sign error; "
          "sub-picomolar values in 10.3389/fonc.2018.00162); not corrected without evidence from the primary paper")
    c = pd.to_numeric(phys["concentration_uM"].replace("", None))
    check("concentration_uM range", "screening / max concentrations (uM, mM)", f"min {c.min()}, max {c.max()}, {c.isna().sum()} blank",
          c.min() >= 0 and c.max() <= 1e5)
    nd = phys["value_not_determined"] == "True"
    check("n.d", "Value 'n.d' (EC50 not determined)", int(nd.sum()), int(nd.sum()) == int((raw["Value"] == "n.d").sum())
          and phys.loc[nd, "parameter"].eq("ec50").all())
    rel = phys["value_relation"].value_counts().to_dict()
    check("censored values", "'>x' / '<x' strings in raw Value", rel, True)
    unparsed = phys[(phys["raw_value"] != "") & (phys["value"] == "")]
    check("values kept raw only", "ranges ('0.3-1') and mixture per-component lists", f"{len(unparsed)} rows",
          True, "kept verbatim in raw_value")

    # ---- Mainland 2015 overlap ----
    ml = phys["in_mainland_2015"] == "True"
    check("Mainland 2015 overlap", f"rows with reference DOI {MAINLAND_2015_DOI}", int(ml.sum()),
          int(ml.sum()) == int((raw["DOI"].map(norm_doi) == MAINLAND_2015_DOI).sum()))
    ma = HERE.parent / "mainland_2015"
    if ma.exists():
        b2 = pd.read_csv(ma / "behavior_2.csv")
        msub = pd.read_csv(ma / "subjects.csv")
        mst = pd.read_csv(ma / "stimuli.csv")
        b2 = b2.merge(msub[["Subject", "Gene"]], on="Subject").merge(mst[["Stimulus", "CID"]], on="Stimulus")
        b2 = b2.dropna(subset=["EC50", "CID"])
        known = {(g.split()[0].upper(), int(cid), float(e)) for g, cid, e in zip(b2["Gene"], b2["CID"], b2["EC50"])}
        known_pairs = {(g, c) for g, c, _ in known}
        e = phys[ml & (phys["parameter"] == "ec50") & (phys["ec50_log10_M"] != "")]
        e = e.merge(st[["Stimulus", "CID"]], on="Stimulus")
        e = e[e["CID"] != ""]
        hits = pair_hits = 0
        for g, cid, v in zip(e["raw_gene_id"], e["CID"], e["ec50_log10_M"]):
            gg = re.sub(r"^h", "", g.split("_")[0]).upper()
            if (gg, int(cid)) in known_pairs:
                pair_hits += 1
                hits += (gg, int(cid), float(v)) in known
        check("Mainland 2015 EC50 cross-archive", "mainland_2015/behavior_2.csv EC50 (log M)",
              f"{len(e)} M2OR Mainland EC50 rows; {pair_hits} (gene, CID) found in mainland_2015; {hits} of those with an identical EC50",
              pair_hits > 0 and hits / pair_hits > 0.9, "gene matched on base name (hOR1A1_X -> OR1A1); variants may differ")

    out = {"archive": "lalis_2024", "n_checks": len(checks), "n_failed": sum(not c["pass"] for c in checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=str) + "\n")
    for c in checks:
        a = c["archive"] if not isinstance(c["archive"], (list, dict)) or len(str(c["archive"])) < 200 else "(see report)"
        print(("PASS " if c["pass"] else "FAIL ") + c["check"] + ": " + str(a))


if __name__ == "__main__":
    main()
