#!/usr/bin/env python
"""Processing workflow for floreshorgue_2022.

Flores Horgue L, Assens A, Fodoulian L, ... Carleton A, Rodriguez I (2022). Transcriptional
adaptation of olfactory sensory neurons to GPCR identity and activity. Nat Commun 13:2929.

Regenerates every [processed] file in manifest.toml from the committed [raw] files.
Deterministic; offline (reads cids_cache.json only). See STANDARDS.md §10.

Scope: every source-data table in which an odor-exposure condition is compared to its vehicle
control.
- physiology_1.csv  DESeq2 results (exposed vs DMSO control), one row per gene x OSN population /
                    tissue x read feature x exposure.
                    Fig 3 summary sheets (FACS-seq, gene-level), Fig 5 raw data (FACS-seq,
                    exon-only / intron-only, protein-coding annotation), Fig 5i (bulk MOE RNA-seq,
                    ethyl isobutyrate, exonic = OR genes only, intronic = all genes).
- physiology_2.csv  DESeq2-normalized counts per sample (same sources), long form.
- physiology_3.csv  In situ hybridization, one row per source spreadsheet row (cell): RNAscope
                    Fig 3r-t (lyral) and Supp Fig 10d-f (acetophenone) in Olfr16 OSNs, and
                    Fig 5j (Olfr171 transcription foci, ethyl isobutyrate).
Not included (no odor-vs-control contrast): scRNA-seq at rest (Figs 1-2, Supp Figs 1-8),
between-population comparisons (Fig 4, Supp Data 2), raw count matrices (kept in the committed
raw zip and on GEO GSE185168). Supp Data 1 and 3 are thresholded subsets of the Fig 3 results;
they are used for QC (qc.py), not re-tabulated.
"""
import hashlib
import io
import json
import zipfile
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
ZIP = HERE / "41467_2022_30511_MOESM7_ESM.zip"
ZIP_SHA256 = "039c2a12f891bac5a980fbeb01d13cb5ee17e9bd6d6ee1d5158cdd95db71586b"

# ---------------------------------------------------------------- stimuli / subjects (Methods)
# Methods, "Odorant exposure": 5 h, cotton swab with 200 uL of 5% odorant in DMSO placed in the
# home cage; controls got 200 uL DMSO only. "In situ hybridization": C57BL/6J males exposed for 1 h
# (ethyl isobutyrate vs DMSO). Bulk RNA-seq (Fig 5i) re-analyses reads "previously published in
# von der Weid et al." (ref 25); the exposure protocol of that experiment is not restated here, so
# concentration and duration are left blank for those two stimuli.
STIMULI = [
    # Stimulus, odorant name (cache key) or None, conc %, volume uL, duration h, is_control, figures
    ("acetophenone_5h", "acetophenone", 5.0, 200.0, 5.0, False,
     "Fig 3d-g; Fig 5b-d; Supp Data 1, 3; Supp Fig 10 (RNAscope)"),
    ("lyral_5h", "lyral", 5.0, 200.0, 5.0, False,
     "Fig 3j-t; Fig 5e-g; Supp Data 1, 3"),
    ("dmso_5h", None, None, 200.0, 5.0, True,
     "vehicle control for acetophenone_5h and lyral_5h"),
    ("ethyl_isobutyrate_1h", "ethyl isobutyrate", 5.0, 200.0, 1.0, False, "Fig 5j (in situ hybridization)"),
    ("dmso_1h", None, None, 200.0, 1.0, True, "vehicle control for ethyl_isobutyrate_1h"),
    ("ethyl_isobutyrate_bulk", "ethyl isobutyrate", None, None, None, False,
     "Fig 5i (bulk RNA-seq; exposure as in von der Weid et al. 2015)"),
    ("dmso_bulk", None, None, None, None, True, "vehicle control for ethyl_isobutyrate_bulk"),
]
SUPPLIER = {
    "acetophenone": "Sigma-Aldrich 42163",
    "ethyl isobutyrate": "Sigma-Aldrich W242802",
    "lyral": "gift from Firmenich (C. Margot)",
}

SUBJECTS = [
    # Subject, gene_symbol, alias, variant, population, sampling
    ("olfr151_osn", "Olfr151", "M71", "Olfr151-IRES-tauGFP knock-in, homozygous (Olfr151 GFP/GFP)",
     "OSNs transcribing Olfr151",
     "GFP+ OSNs FAC-sorted from whole MOE; 7-week-old males; 3 samples x 4 pooled mice per condition"),
    ("olfr16_osn", "Olfr16", "MOR23", "Olfr16-IRES-tauGFP knock-in, homozygous (Olfr16 GFP/GFP)",
     "OSNs transcribing Olfr16",
     "FACS-seq: GFP+ OSNs from whole MOE, 7-week-old males, 3 samples x 4 pooled mice per condition; "
     "RNAscope: Olfr16+ cells on MOE sections, 5-week-old males and females"),
    ("olfr171_osn", "Olfr171", "", "C57BL/6J (wild type)", "OSNs transcribing Olfr171",
     "in situ hybridization (Olfr171 probe) on MOE sections; adult males, 4 exposed + 4 control mice"),
    ("wt_moe", "", "", "wild type (von der Weid et al. 2015)", "whole main olfactory epithelium",
     "bulk RNA-seq of 8-week-old male MOE (reads from von der Weid et al. 2015); 3 exposed + 3 control"),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_sheet(zf, member, sheet):
    wb = openpyxl.load_workbook(io.BytesIO(zf.read(member)), read_only=True, data_only=False)
    rows = [list(r) for r in wb[sheet].iter_rows(values_only=True)]
    wb.close()
    return rows


def gene_fields(v):
    """Gene names as given. Some names were converted by Excel into date serial numbers
    (e.g. 37316 = 2002-03-01, shown as '1-Mar', which can be Marchf1 or Mtarc1). Those cannot be
    mapped back unambiguously, so gene is blank and the serial is kept in gene_excel_serial."""
    if isinstance(v, str):
        return v.strip(), None
    return None, int(v)


def block(rows, first_data_row, col0, names, n_header_cols):
    """Extract a contiguous table: rows from first_data_row (0-based) while col0 is non-empty."""
    out = []
    for r in rows[first_data_row:]:
        if r[col0] is None:
            continue
        vals = r[col0:col0 + n_header_cols]
        out.append(dict(zip(names, vals)))
    return out


def num(v):
    if v is None or v == "NA":
        return None
    return float(v)


SAMPLES = ["control1", "control2", "control3", "exposed1", "exposed2", "exposed3"]


def deseq_tables(zf):
    """Return (results, normalized) lists of dicts."""
    results, norm = [], []

    def add(recs, stim, ctrl, subj, feature, sheet, has_base, has_stat, flag_key):
        for rec in recs:
            gene, serial = gene_fields(rec["GeneName"])
            key = dict(Stimulus=stim, Subject=subj, gene=gene, gene_excel_serial=serial,
                       read_feature=feature)
            results.append(dict(
                key, control_stimulus=ctrl,
                base_mean_normalized_count=num(rec.get("baseMean")) if has_base else None,
                log2_fold_change=num(rec["log2FoldChange"]),
                log2_fold_change_se=num(rec["lfcSE"]),
                wald_stat=num(rec.get("stat")) if has_stat else None,
                p_value=num(rec.get("pvalue")),
                padj_bh=num(rec["padj"]),
                source_modulation=rec[flag_key].strip() if rec.get(flag_key) else None,
                source_sheet=sheet))
            for s in SAMPLES:
                norm.append(dict(
                    Stimulus=ctrl if s.startswith("control") else stim, Subject=subj,
                    gene=gene, gene_excel_serial=serial, read_feature=feature,
                    sample=s,
                    normalized_count=num(rec[s]), source_sheet=sheet))

    # Fig 3 summary sheets: header on row 3 (index 2), columns A..M
    f3 = "Figure3_SourceData.xlsx"
    names3 = ["GeneName", "log2FoldChange", "lfcSE", "padj"] + SAMPLES + \
        ["control_log2mean", "exposed_log2mean", "modulation"]
    for sheet, stim, subj in [("summary Figure 3d-g", "acetophenone_5h", "olfr151_osn"),
                              ("summary Figure 3j-m", "lyral_5h", "olfr16_osn")]:
        rows = load_sheet(zf, f3, sheet)
        hdr = [str(x).strip() if x is not None else None for x in rows[2][:13]]
        assert hdr == ["GeneName", "log2FoldChange", "lfcSE", "padj", "control 1", "control 2",
                       "control 3", "exposed 1", "exposed 2", "exposed 3", "control_log2mean",
                       "exposed_log2mean", "modulation"], hdr
        add(block(rows, 3, 0, names3, 13), stim, "dmso_5h", subj, "gene", f"{f3}:{sheet}",
            False, False, "modulation")

    # Fig 5 raw data: four DESeq2 blocks; header row 4 (index 3) for the first, row 3 for others
    f5 = "Figure5_SourceData.xlsx"
    rows = load_sheet(zf, f5, "Figure 5 raw data")
    names5 = ["GeneName", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"] + SAMPLES + \
        ["control_log2mean", "exposed_log2mean", "significance", "state_flag", "color_flag"]
    for col0, hdr_row, label, stim, subj, feature in [
            (0, 3, "Olfr151 population exons:", "acetophenone_5h", "olfr151_osn", "exon"),
            (26, 2, "Olfr 151 population introns:", "acetophenone_5h", "olfr151_osn", "intron"),
            (52, 2, "Olfr16 population exons:", "lyral_5h", "olfr16_osn", "exon"),
            (78, 2, "Olfr16 population introns:", "lyral_5h", "olfr16_osn", "intron")]:
        assert rows[0][col0] == label, (rows[0][col0], label)
        hdr = [str(x).strip() for x in rows[hdr_row][col0:col0 + 17]]
        assert hdr == names5, hdr
        add(block(rows, hdr_row + 1, col0, names5, 17), stim, "dmso_5h", subj, feature,
            f"{f5}:Figure 5 raw data", True, False, "state_flag")

    # Fig 5i: bulk MOE RNA-seq, ethyl isobutyrate. Exonic results (OR genes only) at column O
    # (header row 4, index 3); intronic results (all genes) at column AP (header row 3, index 2).
    rows = load_sheet(zf, f5, "Figure 5i")
    names5i = ["GeneName", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"] + \
        SAMPLES + ["control_log2mean", "exposed_log2mean", "significance", "state_flag", "color_flag"]
    for col0, hdr_row, label_row, label, feature in [
            (14, 3, 1, "All data for exonic reads Figure 5i:", "exon"),
            (41, 2, 0, "All data for intronic reads Figure 5i:", "intron")]:
        assert rows[label_row][col0] == label
        hdr = [str(x).strip() for x in rows[hdr_row][col0:col0 + 18]]
        assert hdr == names5i, hdr
        add(block(rows, hdr_row + 1, col0, names5i, 18), "ethyl_isobutyrate_bulk", "dmso_bulk",
            "wt_moe", feature, f"{f5}:Figure 5i", True, True, "state_flag")
    return results, norm


def ish_table(zf):
    out = []
    cols = ["mustn1_puncta_per_cell", "olfr16_labeled_pixels_per_cell",
            "olfr16_total_pixel_intensity_au"]

    def side_by_side(rows, first, col_ctrl, col_exp, stim, experiment, sheet):
        # col_* are the three (panel) column indices for control / exposed
        for cond_cols, s in [(col_ctrl, "dmso_5h"), (col_exp, stim)]:
            for i, r in enumerate(rows[first:]):
                vals = [r[c] if c < len(r) else None for c in cond_cols]
                if all(v is None for v in vals):
                    continue
                out.append(dict(Stimulus=s, Subject="olfr16_osn", experiment=experiment,
                                source_sheet=sheet, source_row=first + i + 1,
                                **{k: num(v) for k, v in zip(cols, vals)}))

    rows = load_sheet(zf, "Figure3_SourceData.xlsx", "Figure 3r-3t")
    assert rows[2][:8] == ["control", "lyral", None, "control", "lyral", None, "control", "lyral"]
    side_by_side(rows, 3, (0, 3, 6), (1, 4, 7), "lyral_5h", "rnascope_lyral",
                 "Figure3_SourceData.xlsx:Figure 3r-3t")
    rows = load_sheet(zf, "SupplementaryFigure10_SourceData.xlsx", "Supplementary Figure 10d-f")
    assert rows[3][:10] == ["control", "acetophenone", None, None, "control", "acetophenone",
                            None, None, "control", "acetophenone"]
    side_by_side(rows, 4, (0, 4, 8), (1, 5, 9), "acetophenone_5h", "rnascope_acetophenone",
                 "SupplementaryFigure10_SourceData.xlsx:Supplementary Figure 10d-f")

    rows = load_sheet(zf, "Figure5_SourceData.xlsx", "Figure 5j")
    assert rows[3][0] == "ethyl isobutyrate"
    for i, r in enumerate(rows[4:]):
        if r[0] is None:
            continue
        out.append(dict(Stimulus="ethyl_isobutyrate_1h", Subject="olfr171_osn",
                        experiment="ish_olfr171_foci", source_sheet="Figure5_SourceData.xlsx:Figure 5j",
                        source_row=i + 5, olfr171_foci_intensity_rel_control_mean=num(r[0]),
                        reference_stimulus="dmso_1h"))
    df = pd.DataFrame(out)
    return df[["Stimulus", "Subject", "experiment", "source_row", *cols,
               "olfr171_foci_intensity_rel_control_mean", "reference_stimulus", "source_sheet"]]


def main():
    assert sha256(ZIP) == ZIP_SHA256, "source data zip checksum mismatch"
    cache = json.loads((HERE / "cids_cache.json").read_text())
    assert cache["resolver"] == "pubchem_bulk"

    # stimuli.csv
    st = []
    for sid, odor, conc, vol, dur, ctrl, figs in STIMULI:
        cid = cache["lookups"][odor]["cid"] if odor else None
        st.append(dict(Stimulus=sid, CID=cid,
                       name=odor if odor else ("vehicle control (DMSO only)" if vol
                                               else "vehicle control (protocol of von der Weid et al. 2015)"),
                       concentration_pct_in_solvent=conc,
                       # bulk RNA-seq exposure (von der Weid et al. 2015) is not restated: solvent blank
                       solvent="dmso" if vol else None, volume_uL=vol,
                       exposure_duration_h=dur,
                       delivery="cotton swab in home cage" if vol else None,
                       supplier=SUPPLIER.get(odor), is_control=ctrl, source_figures=figs))
    stimuli = pd.DataFrame(st).set_index("Stimulus").sort_index()
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # molecules.csv (from the cache only)
    cids = sorted({int(c) for c in stimuli["CID"].dropna()})
    mol = pd.DataFrame([cache["properties"][str(c)] for c in cids])
    mol = mol[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    mol = mol.set_index("CID").sort_index()

    subjects = pd.DataFrame(SUBJECTS, columns=["Subject", "gene_symbol", "alias", "variant",
                                               "population", "sampling"])
    subjects.insert(2, "species", "Mus musculus")
    # no accession column: the source gives no RefSeq/UniProt/Ensembl IDs (STANDARDS §8 "when the
    # source gives it"); an all-blank column would fail the no-empty-column rule
    subjects = subjects.set_index("Subject").sort_index()

    zf = zipfile.ZipFile(ZIP)
    res, norm = deseq_tables(zf)
    key = ["Stimulus", "Subject", "read_feature", "gene", "gene_excel_serial"]
    p1 = pd.DataFrame(res)
    p1["gene_excel_serial"] = p1["gene_excel_serial"].astype("Int64")
    p1 = p1.sort_values(key + ["log2_fold_change"], na_position="last", kind="mergesort")
    p1 = p1[["Stimulus", "Subject", "gene", "gene_excel_serial", "read_feature", "control_stimulus",
             "base_mean_normalized_count", "log2_fold_change", "log2_fold_change_se", "wald_stat",
             "p_value", "padj_bh", "source_modulation", "source_sheet"]]
    p2 = pd.DataFrame(norm)
    p2["gene_excel_serial"] = p2["gene_excel_serial"].astype("Int64")
    # stable: keep source order inside duplicated Excel serials (e.g. two genes -> 37316)
    p2["_ord"] = range(len(p2))
    p2 = p2.sort_values(["Subject", "read_feature", "gene", "gene_excel_serial", "_ord"],
                        na_position="last", kind="mergesort").drop(columns="_ord")
    p2 = p2[["Stimulus", "Subject", "gene", "gene_excel_serial", "read_feature", "sample",
             "normalized_count", "source_sheet"]]
    p3 = ish_table(zf).sort_values(["experiment", "Stimulus", "source_row"], kind="mergesort")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mol.to_csv(HERE / "molecules.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    p1.to_csv(HERE / "physiology_1.csv", index=False, **CSV_KW)
    p2.to_csv(HERE / "physiology_2.csv", index=False, **CSV_KW)
    p3.to_csv(HERE / "physiology_3.csv", index=False, **CSV_KW)
    print(f"stimuli {len(stimuli)}, molecules {len(mol)}, subjects {len(subjects)}, "
          f"physiology_1 {len(p1)}, physiology_2 {len(p2)}, physiology_3 {len(p3)}")


if __name__ == "__main__":
    main()
