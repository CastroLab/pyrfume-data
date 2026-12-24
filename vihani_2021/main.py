#!/usr/bin/env python
"""Processing workflow for vihani_2021 (in vivo pS6-IP-seq of mouse olfactory receptors).

Regenerates every [processed] file in manifest.toml from the [raw] files. Deterministic and
offline: molecule properties come from cids_cache.json (built by build_cids_cache.py).

Raw inputs (repo avihani/Deorphanization @ ddf80189769e1c17bd64cf85e4959a1ec87b1432):
- raw/olfr_de/pS6_DE_<conc>_<odor>.csv: 72 edgeR tables (one per odorant x concentration
  condition), 1,102 Olfr genes each: logFC, logCPM, LR, PValue, FDR and read counts of
  3 control (No1-3) and 3 odor-stimulated (ST1-3) pS6-IP samples.
- raw/filename_cid.csv: the source's map from condition file to PubChem CID.
- raw/cid_odornames.csv: the source's display names and chemical classes (52 of 61 CIDs).
- raw/Supplementary_table_1_pS6_data.csv: the paper's Supplementary Table 1 (Olfr, logFC, FDR,
  concentration, odor, cid), compiled by the authors from olfr_de/. Used only as a cross-check.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
READ_KW = dict(float_precision="round_trip")

# Concentration labels used in the source file names. '%' labels are percent dilutions (the
# source does not state v/v or the solvent); molar labels are molar concentrations.
PCT = {"p01": 0.01, "p1": 0.1, "1p": 1.0, "10p": 10.0, "77p": 77.0, "100p": 100.0}
MOLAR = {"100uM": 1e-4, "3mM": 3e-3, "10mM": 1e-2, "100mM": 1e-1, "1M": 1.0}

STATS = {"logFC": "log2FC", "logCPM": "log2CPM", "LR": "LR", "PValue": "PValue", "FDR": "FDR"}
COUNTS = {"No1": ("control", 1), "No2": ("control", 2), "No3": ("control", 3),
          "ST1": ("odor", 1), "ST2": ("odor", 2), "ST3": ("odor", 3)}


def load_conditions():
    fc = pd.read_csv(RAW / "filename_cid.csv")
    assert fc["filename"].is_unique
    files = sorted(p.name for p in (RAW / "olfr_de").glob("pS6_DE_*.csv"))
    assert sorted(fc["filename"]) == files, "filename_cid.csv must cover exactly the olfr_de files"
    parts = fc["filename"].str.removeprefix("pS6_DE_").str.removesuffix(".csv").str.split("_", n=1)
    fc["concentration_label"] = parts.str[0]
    fc["source_label"] = parts.str[1]
    # Stimulus ID = the source's own condition name (file name without prefix/suffix)
    fc["Stimulus"] = fc["concentration_label"] + "_" + fc["source_label"]
    unknown = set(fc["concentration_label"]) - set(PCT) - set(MOLAR)
    assert not unknown, unknown
    return fc.sort_values("Stimulus").reset_index(drop=True)


def load_de(conds):
    frames = []
    for _, c in conds.iterrows():
        x = pd.read_csv(RAW / "olfr_de" / c["filename"], index_col=0, **READ_KW)
        assert len(x) == 1102 and x["symbol"].is_unique, c["filename"]
        x.insert(0, "Stimulus", c["Stimulus"])
        frames.append(x.reset_index(drop=True))
    return pd.concat(frames, ignore_index=True)


def cross_check_supp_table(de, conds):
    """Supplementary Table 1 must equal the olfr_de logFC/FDR/CID values (authors compiled it from them)."""
    s1 = pd.read_csv(RAW / "Supplementary_table_1_pS6_data.csv", index_col=0, **READ_KW)
    s1["Stimulus"] = s1["concentration"] + "_" + s1["odor"]
    m = de.merge(s1, left_on=["Stimulus", "symbol"], right_on=["Stimulus", "Olfr"],
                 how="outer", validate="one_to_one", indicator=True)
    assert (m["_merge"] == "both").all(), "Supp. Table 1 and olfr_de rows differ"
    # Values agree to float precision (R wrote olfr_de with 15 significant digits, pandas
    # re-wrote Supp. Table 1), so compare with a relative tolerance of 1e-12.
    for col in ("logFC", "FDR"):
        a, b = m[f"{col}_x"], m[f"{col}_y"]
        assert ((a - b).abs() <= 1e-12 * b.abs()).all(), f"Supp. Table 1 {col} differs from olfr_de"
    cid = m["Stimulus"].map(conds.set_index("Stimulus")["cid"])
    assert (cid == m["cid"]).all(), "Supp. Table 1 CIDs differ from filename_cid.csv"


def control_groups(de):
    """Derived label: conditions whose three control samples have identical read counts for all
    1,102 ORs share one control group (the source does not name these groups)."""
    sig = {}
    for stim, g in de.sort_values(["Stimulus", "ensembl_gene_id"]).groupby("Stimulus", sort=True):
        key = tuple(g[["No1", "No2", "No3"]].to_numpy().ravel().tolist())
        sig.setdefault(key, []).append(stim)
    out = {}
    for i, stims in enumerate(sorted(sig.values(), key=lambda s: s[0]), start=1):
        for s in stims:
            out[s] = f"C{i:02d}"
    return out


def main():
    cache = json.loads((HERE / "cids_cache.json").read_text())
    props = cache["properties"]
    conds = load_conditions()
    de = load_de(conds)
    cross_check_supp_table(de, conds)

    # Molecules: all source CIDs (every one has PubChem properties in the cache)
    cids = sorted(set(int(c) for c in conds["cid"]))
    assert all(cache["lookups"][str(c)]["cid"] == c for c in cids)
    cols = ["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]
    molecules = pd.DataFrame([props[str(c)] for c in cids])[cols].set_index("CID").sort_index()

    # Stimuli: one per odorant x concentration condition
    names = pd.read_csv(RAW / "cid_odornames.csv", index_col=0).set_index("cid")
    groups = control_groups(de)
    stimuli = pd.DataFrame({
        "Stimulus": conds["Stimulus"],
        "CID": conds["cid"].astype("Int64"),
        "name": conds["cid"].map(molecules["name"]),
        "source_label": conds["source_label"],
        "source_name": conds["cid"].map(names["name"]),
        "odor_category": conds["cid"].map(names["category"]),
        "concentration_pct": conds["concentration_label"].map(PCT),
        "concentration_M": conds["concentration_label"].map(MOLAR),
        "concentration_label": conds["concentration_label"],
        "control_group_derived": conds["Stimulus"].map(groups),
        "source_file": "olfr_de/" + conds["filename"],
    }).set_index("Stimulus").sort_index()

    # Subjects: the 1,102 Olfr genes, with the source's Ensembl gene IDs and descriptions
    subj = de[["symbol", "ensembl_gene_id", "name"]].drop_duplicates()
    assert subj["symbol"].is_unique and subj["ensembl_gene_id"].is_unique
    subjects = pd.DataFrame({
        "Subject": subj["symbol"],
        "gene_symbol": subj["symbol"],
        "species": "Mus musculus",
        "accession": subj["ensembl_gene_id"],
        "accession_db": "Ensembl",
        "description": subj["name"],
    }).set_index("Subject").sort_index()

    # physiology_1: edgeR statistics, one row per condition x OR
    p1 = de.rename(columns={"symbol": "Subject", **STATS})[["Stimulus", "Subject", *STATS.values()]]
    p1 = p1.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    # physiology_2: pS6-IP read counts per sample, long form
    p2 = de.melt(id_vars=["Stimulus", "symbol"], value_vars=list(COUNTS), var_name="source_column",
                 value_name="read_count").rename(columns={"symbol": "Subject"})
    assert (p2["read_count"] % 1 == 0).all()
    p2["read_count"] = p2["read_count"].astype("int64")
    p2.insert(2, "group", p2["source_column"].map(lambda c: COUNTS[c][0]))
    p2.insert(3, "replicate", p2["source_column"].map(lambda c: COUNTS[c][1]))
    p2 = p2.sort_values(["Stimulus", "Subject", "group", "replicate"]).set_index("Stimulus")
    p2 = p2[["Subject", "group", "replicate", "read_count", "source_column"]]

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    p1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    p2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
