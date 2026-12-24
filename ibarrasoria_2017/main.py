#!/usr/bin/env python
"""Processing workflow for ibarrasoria_2017.

Ibarra-Soria X et al. (2017) eLife 6:e21476. Mouse whole olfactory mucosa (WOM) RNA-seq.
Only the odor-exposure experiments are in scope:
  * Figure 5 source data 1: B6 mice given a mixture of (R)-carvone, heptanal, acetophenone
    and eugenol in the drinking water, 24 weeks, vs controls (n = 6 + 6).
  * Figure 6 source data 1: B6 mice given (R)-carvone, heptanal, or both in the drinking
    water, 10 weeks, vs water controls (n = 6 per group).
The strain atlas (Fig 2), the Olfr2>Olfr1507 line (Fig 4) and the promoter motif tables
(Fig 4 data 2) have no odor stimulus and are left out (see manifest `extra`).

Outputs (all regenerated from [raw] files; offline, deterministic):
  molecules.csv, stimuli.csv, mixtures.csv, subjects.csv,
  physiology_1.csv  DESeq2 differential expression, exposed vs control, per OR gene
  physiology_2.csv  per-animal normalized OR expression (long form)
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

FIG5 = HERE / "elife-21476-fig5-data1.xlsx"
FIG6 = HERE / "elife-21476-fig6-data1.xlsx"
SUPP1 = HERE / "elife-21476-supp1.xlsx"

RAW_SHA256 = {
    "PMC5404925.1.xml": "97c071e9dae57bd7e5c9cce01e78c9db1a489e677b1147755a4091727f5f8a8f",
    "elife-21476-fig5-data1.xlsx": "4c1f16c9f643b46aa3985e86f3bdc2eea150030fe02d7edd31a376442e8af025",
    "elife-21476-fig6-data1.xlsx": "6477ead70d1fa09c128b8fa8deb2ba0eb1e8805f60be6b6734ad1e049e9c9cd9",
    "elife-21476-supp1.xlsx": "756b3dc27a616628ab83f77e0938314595e505badf22661c33813c2a5705b4d8",
}

GENE_COLS = ["source_gene_id", "gene", "chr", "start", "end", "strand", "length"]

# Stimulus definitions. Concentrations and vehicles are from Methods ("Odor-exposure in vivo"):
#  Fig 5: "a mix of heptanal, (R)-carvone, eugenol and acetophenone at 1 mM concentration each,
#   diluted in mineral oil ... added to the water bottles ...; mineral oil alone was used for
#   controls". (Results text calls these "water-exposed controls"; we follow Methods.)
#  Fig 6: "The final concentration of each odorant was 1 mM. The odorants were directly added to
#   the water bottles, without dilution in mineral oil. Therefore, the controls were kept with
#   pure water." Age at collection from Supplementary file 1 (24 weeks / 10 weeks).
STIMULI = [
    # Stimulus, odorant names (source spelling) or [], name, solvent, age_weeks, exposure start, figure
    ("mix4_24wk", ["(R)-carvone", "heptanal", "acetophenone", "eugenol"],
     "(R)-carvone + heptanal + acetophenone + eugenol", "mineral oil", 24, "from at least E14.5", "fig5"),
    ("control_24wk", [], "vehicle control (mineral oil only)", "mineral oil", 24, "from at least E14.5", "fig5"),
    ("carvone_10wk", ["(R)-carvone"], "(R)-carvone", "water", 10, "from at least E16.5", "fig6"),
    ("heptanal_10wk", ["heptanal"], "heptanal", "water", 10, "from at least E16.5", "fig6"),
    ("carvone_heptanal_10wk", ["(R)-carvone", "heptanal"], "(R)-carvone + heptanal", "water", 10,
     "from at least E16.5", "fig6"),
    ("control_10wk", [], "vehicle control (water only)", "water", 10, "from at least E16.5", "fig6"),
]

# Sample-column prefix in the source workbooks -> Stimulus
FIG5_GROUPS = {"control": "control_24wk", "exposed": "mix4_24wk"}
FIG6_GROUPS = {"control": "control_10wk", "carvone": "carvone_10wk", "heptanal": "heptanal_10wk",
               "both": "carvone_heptanal_10wk"}
# DE comparison header in fig6 'OR DE analysis' -> Stimulus
FIG6_DE = {"carvone vs controls": "carvone_10wk", "heptanal vs controls": "heptanal_10wk",
           "both vs controls": "carvone_heptanal_10wk"}
# Supplementary file 1 section titles for the two exposure experiments, and the sample-name
# prefix used there. Supp1 names the Fig 5 exposed animals "odour1-6"; the Fig 5 workbook names
# them "exposed1-6". Matching is by group and replicate number (exposedN <-> odourN).
SUPP1_SECTIONS = {
    "WOM of mice exposed to (R)-carvone+heptanal+acetophenone+eugenol": (
        "fig5", {"control": "control", "odour": "exposed"}),
    "WOM of mice exposed to (R)-carvone, heptanal or the combination of the two": (
        "fig6", {"control": "control", "carvone": "carvone", "heptanal": "heptanal", "both": "both"}),
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_raw():
    for fname, digest in RAW_SHA256.items():
        got = sha256(HERE / fname)
        if got != digest:
            raise SystemExit(f"sha256 mismatch for {fname}: {got}")


def na_to_nan(df):
    # The workbooks write DESeq2 missing values as the string 'NA'; missing must be blank (§8).
    return df.replace("NA", np.nan).infer_objects()


def read_expr(path):
    df = pd.read_excel(path, sheet_name="OR expr odor-exposed mice", header=6)
    df = df.rename(columns={df.columns[0]: "source_gene_id"})
    return df


def read_de_fig5():
    df = pd.read_excel(FIG5, sheet_name="OR DE analysis", header=5)
    df = df.rename(columns={df.columns[0]: "source_gene_id"})
    return na_to_nan(df)


def read_de_fig6():
    df = pd.read_excel(FIG6, sheet_name="OR DE analysis", header=[5, 6])
    flat = []
    for top, sub in df.columns:
        if str(top).startswith("Unnamed"):
            flat.append(None)
        elif str(sub).startswith("Unnamed"):
            flat.append(top)
        else:
            flat.append((top, sub))
    flat[0] = "source_gene_id"
    # Second-level header cells are empty for gene columns; the comparison label (top) is only
    # set on the first stat column of each block, so carry it forward.
    cur = None
    out = []
    for c in flat:
        if isinstance(c, tuple):
            top, sub = c
            if not str(top).startswith("Unnamed:") and top in FIG6_DE:
                cur = top
            out.append((cur, sub))
        else:
            out.append(c)
    df.columns = out
    return na_to_nan(df)


def read_supp1():
    raw = pd.read_excel(SUPP1, sheet_name="Sheet1", header=None)
    rows = []
    section = None
    for _, r in raw.iterrows():
        first = r.iloc[0]
        if isinstance(first, str) and pd.isna(r.iloc[2]):
            section = first.strip()
            continue
        if section in SUPP1_SECTIONS and isinstance(first, str) and pd.notna(r.iloc[8]):
            fig, prefixes = SUPP1_SECTIONS[section]
            name = first.strip()
            prefix = name.rstrip("0123456789")
            rep = name[len(prefix):]
            rows.append({
                "fig": fig,
                "source_col": prefixes[prefix] + rep,
                "supp1_sample_name": name,
                "strain": str(r.iloc[2]).strip(),
                "age_weeks": int(str(r.iloc[3]).strip().split()[0]),
                "sex": str(r.iloc[4]).strip(),
                "ena_sample_accession": str(r.iloc[8]).strip(),
            })
    return pd.DataFrame(rows)


def build_subjects(expr5, expr6, de5, de6):
    genes = expr5[GENE_COLS].copy()
    # All four tables describe the same 1249 gene models with identical coordinates.
    for other in (expr6, de5, de6):
        o = other[GENE_COLS].copy()
        m = genes.merge(o, on=GENE_COLS, how="outer", indicator=True)
        assert (m["_merge"] == "both").all() and len(m) == len(genes), "gene tables disagree"
    genes = genes.rename(columns={"source_gene_id": "Subject", "gene": "gene_symbol",
                                  "chr": "chromosome", "start": "start_grcm38",
                                  "end": "end_grcm38", "length": "transcript_length_bp"})
    genes["chromosome"] = genes["chromosome"].astype(str)
    genes["species"] = "Mus musculus"
    # CUFFORG_* are the authors' own OR gene models (Ibarra-Soria et al. 2014); only Ensembl gene
    # IDs are public accessions.
    genes["accession"] = genes["Subject"].where(genes["Subject"].str.startswith("ENSMUSG"))
    # Expression was quantified against the C57BL/6J reference annotation in B6 mice.
    genes["variant"] = "C57BL/6J reference"
    genes["pseudogene"] = genes["gene_symbol"].str.contains("-ps", regex=False)
    cols = ["Subject", "gene_symbol", "species", "accession", "variant", "pseudogene",
            "chromosome", "start_grcm38", "end_grcm38", "strand", "transcript_length_bp"]
    return genes[cols].sort_values("Subject").set_index("Subject")


def build_physiology_1(de5, de6):
    stat_names = {"baseMean": "base_mean_normalized_count", "log2FC": "log2_fold_change",
                  "lfcSE": "log2_fold_change_se", "stat": "wald_stat", "pvalue": "p_value",
                  "padj": "padj_bh"}
    parts = []
    d = de5[["source_gene_id"] + list(stat_names)].rename(columns=stat_names)
    d.insert(0, "Stimulus", "mix4_24wk")
    d.insert(2, "control_stimulus", "control_24wk")
    parts.append(d)
    for label, stim in FIG6_DE.items():
        d = pd.DataFrame({"Stimulus": stim, "source_gene_id": de6["source_gene_id"],
                          "control_stimulus": "control_10wk",
                          # fig6 baseMean is one column shared by all three comparisons
                          "base_mean_normalized_count": de6["baseMean"]})
        for s in ["log2FC", "lfcSE", "stat", "pvalue", "padj"]:
            d[stat_names[s]] = pd.to_numeric(de6[(label, s)])
        parts.append(d)
    out = pd.concat(parts, ignore_index=True).rename(columns={"source_gene_id": "Subject"})
    for c in stat_names.values():
        out[c] = pd.to_numeric(out[c]).astype(float)
    return out.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")


def build_physiology_2(expr5, expr6, samples):
    parts = []
    for fig, expr, groups in (("fig5", expr5, FIG5_GROUPS), ("fig6", expr6, FIG6_GROUPS)):
        cols = [c for c in expr.columns if c.rstrip("0123456789") in groups and c[-1].isdigit()]
        assert len(cols) == 6 * len(groups), (fig, cols)
        long = expr.melt(id_vars=["source_gene_id"], value_vars=cols, var_name="source_col",
                         value_name="normalized_expression")
        long["Stimulus"] = long["source_col"].str.rstrip("0123456789").map(groups)
        long["fig"] = fig
        parts.append(long)
    out = pd.concat(parts, ignore_index=True)
    out = out.merge(samples, on=["fig", "source_col"], how="left", validate="many_to_one")
    assert out["ena_sample_accession"].notna().all(), "sample without Supplementary file 1 metadata"
    out["sample"] = out["fig"] + "_" + out["source_col"]
    out = out.rename(columns={"source_gene_id": "Subject"})
    out["normalized_expression"] = out["normalized_expression"].astype(float)
    cols = ["Stimulus", "Subject", "sample", "ena_sample_accession", "sex", "normalized_expression"]
    return out[cols].sort_values(["Stimulus", "sample", "Subject"]).set_index("Stimulus")


def main():
    check_raw()
    cache = json.loads(CACHE.read_text())
    lookups = cache["lookups"]

    expr5, expr6 = read_expr(FIG5), read_expr(FIG6)
    de5, de6 = read_de_fig5(), read_de_fig6()
    samples = read_supp1()

    # Stimuli + mixtures
    stim_rows, mix_rows = [], []
    for sid, odorants, name, solvent, age, start, fig in STIMULI:
        row = {"Stimulus": sid, "CID": None, "Mixture": None, "name": name,
               "concentration_mM": 1.0 if odorants else None, "solvent": solvent,
               "exposure_route": "drinking water", "exposure_start": start,
               "age_at_collection_weeks": age, "is_control": not odorants,
               "source_figure": fig}
        if len(odorants) == 1:
            row["CID"] = lookups[odorants[0]]["cid"]
        elif len(odorants) > 1:
            row["Mixture"] = sid
            for o in odorants:
                mix_rows.append({"Mixture": sid, "CID": lookups[o]["cid"], "name": o,
                                 "concentration_mM": 1.0, "solvent": solvent})
        stim_rows.append(row)
    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus").sort_index()
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    mixtures = pd.DataFrame(mix_rows).sort_values(["Mixture", "name"]).set_index("Mixture")
    mixtures["CID"] = mixtures["CID"].astype("Int64")

    # Molecules: from the frozen cache only
    used = sorted(set(stimuli["CID"].dropna().astype(int)) | set(mixtures["CID"].dropna().astype(int)))
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in used])
    molecules = molecules[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    molecules = molecules.sort_values("CID").set_index("CID")

    subjects = build_subjects(expr5, expr6, de5, de6)
    phys1 = build_physiology_1(de5, de6)
    phys2 = build_physiology_2(expr5, expr6, samples)

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
