#!/usr/bin/env python
"""Processing workflow for hu_2020.

Hu XS et al. (2020) Concentration-Dependent Recruitment of Mammalian Odorant Receptors.
eNeuro 7(2):ENEURO.0103-19.2019. Extended Data (CC BY 4.0) -> pyrfume tables.

Regenerates every [processed] file in manifest.toml from the committed [raw] xlsx files.
Deterministic; offline (molecules come from the frozen cids_cache.json, built by
build_cids_cache.py). See STANDARDS.md §10.

Raw file -> Extended Data (ED) mapping (from the article's ED list, in order):
  s09..s12  ED 2-2..2-5  pS6-IP-Seq edgeR, ACT 0.01 / 0.1 / 1 / 100 % (v/v)
  s13..s16  ED 2-6..2-9  pS6-IP-Seq edgeR, TMT 0.01 / 0.1 / 1 / 100 % (v/v)
  s17       ED 2-10      dorsal vs ventral olfactory epithelium RNA-Seq + OR annotation
  s18, s19  ED 2-11/2-12 subsets of s09..s16 (enriched ORs), used only for QC
  s20, s21  ED 3-3/3-4   subsets (138 ACT / 80 TMT ORs), used only for QC
  s22       ED 4-1       in vitro luciferase (Hana3A) for 516 ORs at 3/30/300 uM ACT
  s23       ED 4-2       Jiang et al. 2015 fastq re-analysis, 86 Jiang ACT ORs + Olfr888, 1/100 % ACT
  s24       ED 5-2       DREAM vs pS6 comparison (45 ORs), subset, raw only
  s25       ED 5-3       edgeR re-analysis of von der Weid et al. 2015 DREAM data, 5% ACT
  s26       ED 1         R code for the differential expression analysis (zip)

Outputs
  physiology_1.csv  pS6-IP-Seq in vivo (8 stimuli x 1088 ORs), long form
  physiology_2.csv  luciferase in vitro (3 stimuli x 516 ORs), long form
  physiology_3.csv  DREAM re-analysis in vivo (1 stimulus x 1087 ORs)
  physiology_4.csv  Jiang et al. 2015 pS6-IP-Seq fastq re-analysed (2 stimuli x 87 ORs x 2 pipelines)
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW = "enu-eN-NWR-0103-19-s{:02d}.xlsx"

ACT, TMT = "acetophenone", "2,5-dihydro-2,4,5-trimethylthiazoline"

# pS6-IP-Seq files: raw file number -> (stimulus id, odorant, % v/v starting concentration)
PS6 = {
    9: ("ACT_0.01pct", ACT, 0.01), 10: ("ACT_0.1pct", ACT, 0.1),
    11: ("ACT_1pct", ACT, 1.0), 12: ("ACT_100pct", ACT, 100.0),
    13: ("TMT_0.01pct", TMT, 0.01), 14: ("TMT_0.1pct", TMT, 0.1),
    15: ("TMT_1pct", TMT, 1.0), 16: ("TMT_100pct", TMT, 100.0),
}
# Luciferase columns in s22 -> (stimulus id, uM)
LUC = {
    "FoldLuciferaseInduction3uM": ("ACT_3uM", 3.0),
    "FoldLuciferaseInduction30uM": ("ACT_30uM", 30.0),
    "FoldLuciferaseInduction300uM": ("ACT_300uM", 300.0),
}
DREAM = ("ACT_5pct_DREAM", ACT, 5.0)
# ED 4-2 (s23): Jiang et al. 2015 pS6-IP-Seq fastq (polyclonal antibody, separate experiment from
# s09-s12), re-analysed by Hu et al. with two pipelines. Separate stimulus IDs because the exposure
# experiment differs from this paper's ACT_1pct / ACT_100pct (same odorant and % v/v).
# (stimulus id, % v/v, first column of the 9-column block for this concentration)
JIANG = [("ACT_1pct_Jiang2015", 1.0, 0), ("ACT_100pct_Jiang2015", 100.0, 10)]
# Within a block: +0 id, then (logFC, FDR) pairs at these offsets; the third pair ('Current 2019
# fastq UTR+STAR') repeats physiology_1 ACT_1pct / ACT_100pct (checked in qc.py) and is not copied.
JIANG_PIPELINES = [("CDS+Bowtie", 1), ("UTR+STAR", 4)]
JIANG_EXTRA_OR = "Olfr888"  # sheet title '86 Jiang ACT ORs Olfr888': last row, not one of Jiang's 86

EDGER_COLS = {
    "id": "Subject",
    "logFoldChange": "log2_fold_change",
    "PValueRaw": "p_value",
    "PValueFDRadjusted": "p_value_fdr",
    "baseMean": "base_mean_norm_counts",
    "baseMeanA": "base_mean_control_norm_counts",
    "baseMeanB": "base_mean_odor_norm_counts",
}


def read_edger(n):
    """Read one edgeR sheet (row 0 = group banner, row 1 = header, then one row per OR).

    Columns: edgeR stats, then raw read counts for 3 control (No1-3) and 3 odor-exposed
    replicates (Ac1-3 for ACT and DREAM, TMT1-3 for TMT).
    """
    df = pd.read_excel(HERE / RAW.format(n), header=1, engine="openpyxl")
    cols = list(df.columns)
    assert cols[:7] == list(EDGER_COLS), (n, cols)
    assert cols[7:10] == ["No1", "No2", "No3"], (n, cols)
    assert len(cols) == 13
    ren = dict(EDGER_COLS)
    for i, c in enumerate(cols[7:10], 1):
        ren[c] = f"reads_control_{i}"
    for i, c in enumerate(cols[10:13], 1):
        ren[c] = f"reads_odor_{i}"
    df = df.rename(columns=ren)
    assert df["Subject"].is_unique and df["Subject"].notna().all()
    for c in [c for c in df.columns if c.startswith("reads_")]:
        df[c] = df[c].astype("int64")
    return df


def physiology_ps6():
    parts = []
    for n, (stim, _, _) in PS6.items():
        df = read_edger(n)
        assert len(df) == 1088, (n, len(df))  # paper: 1088 intact ORs
        df.insert(0, "Stimulus", stim)
        parts.append(df)
    out = pd.concat(parts, ignore_index=True)
    return out.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")


def physiology_luciferase():
    df = pd.read_excel(HERE / RAW.format(22), header=0, engine="openpyxl")
    assert list(df.columns[9:]) == list(LUC), df.columns.tolist()
    assert len(df) == 516 and df["id"].is_unique  # paper Fig. 4A: 516 of 1088 ORs
    # Columns 1-8 of s22 repeat the in vivo FDR values of s09-s12 (and their -log10); they are
    # already in physiology_1 and are not duplicated here.
    long = df.melt(id_vars="id", value_vars=list(LUC), var_name="col",
                   value_name="luciferase_response_norm_pct")
    long["Stimulus"] = long["col"].map({k: v[0] for k, v in LUC.items()})
    long = long.rename(columns={"id": "Subject"})[["Stimulus", "Subject", "luciferase_response_norm_pct"]]
    return long.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")


def physiology_dream():
    df = read_edger(25)
    assert len(df) == 1087, len(df)  # paper: re-analysis over 1087 ORs (Olfr329 absent)
    df.insert(0, "Stimulus", DREAM[0])
    return df.sort_values("Subject").set_index("Stimulus")


def physiology_jiang():
    """ED 4-2 (s23). Row 0 = condition banner, row 1 = header, then 87 ORs. Two side-by-side
    blocks (1 % ACT cols 0-8, 100 % ACT cols 10-18), each: label/id, then logFC + FDR for
    'Jiang et al. 2015 fastq, CDS+Bowtie alignment', 'Jiang et al. 2015 fastq, UTR+STAR
    alignment', 'Current 2019 fastq, UTR+STAR alignment'.
    """
    # keep_default_na=False so that the one literal 'NA' string (Olfr1245, 1 % ACT, CDS+Bowtie
    # logFC; edgeR NA, FDR = 1) is converted explicitly below rather than by pandas' NA heuristics.
    raw = pd.read_excel(HERE / RAW.format(23), header=None, engine="openpyxl", keep_default_na=False)
    raw = raw.mask(raw.eq(""))  # empty cells (blank spacer columns 9, 19)
    na_cells = raw.iloc[2:].eq("NA")
    assert int(na_cells.values.sum()) == 1, int(na_cells.values.sum())
    raw = raw.mask(raw.eq("NA"))  # missing value -> empty cell (STANDARDS §8)
    banner, hdr, body = raw.iloc[0], raw.iloc[1], raw.iloc[2:].reset_index(drop=True)
    assert len(body) == 87, len(body)  # 86 Jiang 2015 ACT ORs + Olfr888
    assert body.iloc[-1, 0] == JIANG_EXTRA_OR
    parts = []
    for stim, pct, c0 in JIANG:
        assert str(banner[c0]).strip() == f"{pct:g}% ACT", banner[c0]
        ids = body[c0]
        # every block repeats the OR id; all must agree row by row
        for off in (3, 6):
            assert hdr[c0 + off] == "id" and (body[c0 + off] == ids).all()
        assert ids.is_unique and ids.notna().all()
        for pipe, off in JIANG_PIPELINES:
            # banner over each pair: 'Jiang et al. 2015 fastq' | '<pipeline> alignment'
            assert "Jiang" in str(banner[c0 + off]), banner[c0 + off]
            assert str(banner[c0 + off + 1]).startswith(pipe), banner[c0 + off + 1]
            assert hdr[c0 + off] == "logFoldChange" and hdr[c0 + off + 1] == "PValueFDRadjusted"
            parts.append(pd.DataFrame({
                "Stimulus": stim, "Subject": ids.values, "alignment_pipeline": pipe,
                "log2_fold_change": body[c0 + off].astype(float).values,
                "p_value_fdr": body[c0 + off + 1].astype(float).values,
                "jiang2015_act_responsive": (ids != JIANG_EXTRA_OR).values,
            }))
    out = pd.concat(parts, ignore_index=True)
    return out.sort_values(["Stimulus", "Subject", "alignment_pipeline"]).set_index("Stimulus")


def zone_annotation():
    """Per-OR annotation from ED 2-10 (s17).

    Block A (cols 0-9): 970 ORs classified dorsal/ventral (FDR < 0.05).
    Block B (cols 11-23): 117 ORs not classified (FDR > 0.05).
    Block C (cols 25-31): gene list with strand, locus, class I flag, inferred zone index
    (Tan & Xie 2018, as given), dorsal/ventral label; 1417 rows, 6 names occur twice.
    logFC in blocks A/B is log2(ventral/dorsal) (e.g. Olfr26: dorsal reads 6,4,11, ventral 0,
    logFC -5.85, labelled Dorsal).
    """
    z = pd.read_excel(HERE / RAW.format(17), header=None, engine="openpyxl").iloc[1:]
    a = z.iloc[:, [0, 1, 2, 9]].dropna(how="all")
    a.columns = ["Subject", "dv_log2FC_ventral_vs_dorsal", "dv_p_value_fdr", "dv_class"]
    b = z.iloc[:, [11, 12, 13]].dropna(how="all")
    b.columns = ["Subject", "dv_log2FC_ventral_vs_dorsal", "dv_p_value_fdr"]
    # Block B is the set the paper calls "unclassified" (FDR > 0.05 or low expression)
    b["dv_class"] = "unclassified"
    ab = pd.concat([a, b], ignore_index=True)
    ab["dv_class"] = ab["dv_class"].str.strip().str.lower()  # source has 'Dorsal ' with trailing space
    assert ab["Subject"].is_unique
    ab = ab.set_index("Subject")
    for c in ["dv_log2FC_ventral_vs_dorsal", "dv_p_value_fdr"]:
        ab[c] = ab[c].astype(float)

    c = z.iloc[:, 25:32].dropna(how="all")
    c.columns = ["Subject", "gene_strand", "gene_locus", "is_or", "class_I", "zone_raw", "dv_raw"]
    c = c[["Subject", "gene_strand", "gene_locus", "class_I", "zone_raw"]].copy()
    c["class_I"] = c["class_I"].map({"yes": True, "no": False})
    num = pd.to_numeric(c["zone_raw"], errors="coerce")
    c["inferred_zone_index"] = num
    # Non-numeric entries ('low expression', 'unusual') kept verbatim in a note column
    c["inferred_zone_index_note"] = c["zone_raw"].where(num.isna())
    c = c.drop(columns="zone_raw")
    # 6 gene names appear twice (two loci). Keep a field only where all rows of that name agree;
    # otherwise blank (no choosing between loci).
    def agree(s):
        u = s.dropna().unique()
        return u[0] if len(u) == 1 else None
    c = c.groupby("Subject", sort=True).agg(agree)
    return ab, c


def subjects_table(ids):
    ab, c = zone_annotation()
    sb = pd.DataFrame(index=pd.Index(sorted(ids), name="Subject"))
    # Source OR names are MGI symbols as used in 2019 (Olfr*). They are not remapped to the
    # current Or* nomenclature because the source provides no mapping table (receptor brief).
    sb["gene_symbol"] = sb.index
    sb["species"] = "Mus musculus"
    sb = sb.join(ab).join(c)
    sb["class_I"] = sb["class_I"].astype("boolean")
    return sb


def stimuli_table(cache):
    cid = {k: v["cid"] for k, v in cache["lookups"].items()}
    rows = []
    for stim, odor, pct in PS6.values():
        rows.append(dict(Stimulus=stim, name=odor, concentration_pct_v_v=pct,
                         # Methods: "10 ul of tested odorant diluted with dW (v/v)"; 100% is neat
                         solvent="water" if pct < 100 else None,
                         assay="pS6-IP-Seq in vivo (starting concentration on blotting paper)"))
    for stim, um in LUC.values():
        rows.append(dict(Stimulus=stim, name=ACT, concentration_uM=um,
                         assay="cAMP luciferase reporter in Hana3A cells (data of Jiang et al. 2015)"))
    rows.append(dict(Stimulus=DREAM[0], name=DREAM[1], concentration_pct_v_v=DREAM[2],
                     assay="DREAM in vivo (von der Weid et al. 2015 data, re-analysed)"))
    for stim, pct, _ in JIANG:
        # solvent left blank: Hu et al. do not state the dilution solvent of the Jiang 2015 exposures
        rows.append(dict(Stimulus=stim, name=ACT, concentration_pct_v_v=pct,
                         assay="pS6-IP-Seq in vivo (Jiang et al. 2015 data, fastq re-analysed)"))
    st = pd.DataFrame(rows)
    st.insert(1, "CID", st["name"].map(cid).astype("Int64"))
    st = st[["Stimulus", "CID", "name", "concentration_pct_v_v", "concentration_uM", "solvent", "assay"]]
    return st.sort_values("Stimulus").set_index("Stimulus")


def molecules_table(cache, cids):
    rows = [cache["properties"][str(int(c))] for c in sorted(set(cids))]
    df = pd.DataFrame(rows).set_index("CID").sort_index()
    return df[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]


def main():
    cache = json.loads((HERE / "cids_cache.json").read_text())
    p1 = physiology_ps6()
    p2 = physiology_luciferase()
    p3 = physiology_dream()
    p4 = physiology_jiang()
    stimuli = stimuli_table(cache)
    molecules = molecules_table(cache, stimuli["CID"].dropna())
    ids = set(p1["Subject"]) | set(p2["Subject"]) | set(p3["Subject"]) | set(p4["Subject"])
    subjects = subjects_table(ids)

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    p1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    p2.to_csv(HERE / "physiology_2.csv", **CSV_KW)
    p3.to_csv(HERE / "physiology_3.csv", **CSV_KW)
    p4.to_csv(HERE / "physiology_4.csv", **CSV_KW)


if __name__ == "__main__":
    main()
