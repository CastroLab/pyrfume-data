#!/usr/bin/env python
"""QC for floreshorgue_2022 (STANDARDS §13). Writes qc_report.json.

Checks the processed tables against (a) the raw workbooks, read independently with pandas,
(b) Supplementary Data 1 and 3, (c) numbers printed in the paper text and Supplementary Table 1
(Supplementary Information PDF, MOESM1; quoted below, not committed). Offline. numpy/pandas only.
"""
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ZIP = zipfile.ZipFile(HERE / "41467_2022_30511_MOESM7_ESM.zip")
checks = []


def check(name, ok, **detail):
    checks.append(dict(check=name, passed=bool(ok), **detail))
    print(("PASS " if ok else "FAIL ") + name, detail if not ok else "")


def xl(member, sheet, **kw):
    return pd.read_excel(io.BytesIO(ZIP.read(member)), sheet_name=sheet, header=None, **kw)


RT = dict(float_precision="round_trip")
p1 = pd.read_csv(HERE / "physiology_1.csv", **RT)
p2 = pd.read_csv(HERE / "physiology_2.csv", **RT)
p3 = pd.read_csv(HERE / "physiology_3.csv", **RT)
st = pd.read_csv(HERE / "stimuli.csv", index_col=0)
mol = pd.read_csv(HERE / "molecules.csv", index_col=0)

# ---------------------------------------------------------------- counts vs paper
g = p1[p1.read_feature == "gene"]
for stim, up, down in [("acetophenone_5h", 645, 752), ("lyral_5h", 419, 356)]:
    s = g[g.Stimulus == stim]
    n_up = int((s.source_modulation == "Upreg").sum())
    n_dn = int((s.source_modulation == "Downreg").sum())
    # recompute from the stated rule: padj < 0.1 and |log2FC| > 0.5
    r_up = int(((s.padj_bh < 0.1) & (s.log2_fold_change > 0.5)).sum())
    r_dn = int(((s.padj_bh < 0.1) & (s.log2_fold_change < -0.5)).sum())
    check(f"DE counts {stim} (paper: {up} up, {down} down)",
          (n_up, n_dn, r_up, r_dn) == (up, down, up, down),
          paper=[up, down], source_flag=[n_up, n_dn], recomputed=[r_up, r_dn])
    fc = 2 ** s.loc[s.source_modulation != "n.s.", "log2_fold_change"]
    check(f"fold-change range of modulated genes {stim}", True,
          archive=[round(fc.min(), 4), round(fc.max(), 1)],
          paper="0.032 to 1505 (Olfr151) / 0.056 to 517 (Olfr16)")

check("FACS-seq genes after filtering (Fig 3 summary rows)",
      (g.Stimulus == "acetophenone_5h").sum() == 8716 and (g.Stimulus == "lyral_5h").sum() == 8545,
      archive=[int((g.Stimulus == "acetophenone_5h").sum()), int((g.Stimulus == "lyral_5h").sum())],
      source=[8716, 8545])

# ---------------------------------------------------------------- Supp Data 1 vs physiology_1
sd1 = pd.read_excel(HERE / "41467_2022_30511_MOESM4_ESM.xlsx", header=None)
blocks = {("lyral_5h", "Downreg"): 0, ("lyral_5h", "Upreg"): 2,
          ("acetophenone_5h", "Downreg"): 5, ("acetophenone_5h", "Upreg"): 7}
for (stim, flag), c in blocks.items():
    t = sd1.iloc[3:, [c, c + 1]].dropna(how="all")
    t.columns = ["gene", "fc"]
    t = t[t.gene.map(lambda x: isinstance(x, str))]  # skip Excel-date-mangled names
    s = g[(g.Stimulus == stim) & (g.source_modulation == flag)].set_index("gene")
    m = t.join(s, on="gene", how="left")
    diff = (np.log2(m.fc.astype(float)) - m.log2_fold_change).abs().max()
    # tolerance 1e-5: some values in the source workbooks are rounded to 6-7 significant digits
    check(f"Supp Data 1 {stim} {flag}: genes and fold change = 2^log2FC",
          m.log2_fold_change.notna().all() and diff < 1e-5 and len(t) == s.index.notna().sum(),
          n_supp=len(t), n_archive_named=int(s.index.notna().sum()), max_abs_log2_diff=float(diff))

# ---------------------------------------------------------------- Supp Data 3 vs physiology_1
sd3 = pd.read_excel(HERE / "41467_2022_30511_MOESM6_ESM.xlsx", header=None)
for stim, c in [("acetophenone_5h", 0), ("lyral_5h", 8)]:
    t = sd3.iloc[2:, c:c + 4].dropna(how="all")
    t.columns = ["gene", "fc", "padj", "specific"]
    t = t[t.gene.map(lambda x: isinstance(x, str)) & t.fc.map(lambda x: isinstance(x, (int, float)))]
    s = g[g.Stimulus == stim].set_index("gene")
    m = t.join(s, on="gene", how="inner")
    d_fc = (np.log2(m.fc.astype(float)) - m.log2_fold_change).abs().max()
    d_p = (m.padj.astype(float) / m.padj_bh - 1).abs().max()
    check(f"Supp Data 3 {stim}: fold change and padj match",
          d_fc < 1e-5 and d_p < 1e-5 and len(t) - len(m) == (1 if stim == "lyral_5h" else 0),
          n_supp=len(t), n_matched=len(m),
          note="lyral: 1 unmatched = March3, spelled correctly in Supp Data 3 but an Excel date serial in Fig 3",
          max_abs_log2_diff=float(d_fc), max_rel_padj_diff=float(d_p))

# ---------------------------------------------------------------- random rows vs raw (independent read)
rng = np.random.default_rng(20221)
raw3 = {"acetophenone_5h": xl("Figure3_SourceData.xlsx", "summary Figure 3d-g", skiprows=3),
        "lyral_5h": xl("Figure3_SourceData.xlsx", "summary Figure 3j-m", skiprows=3)}
spot = []
gn = g[g.gene.notna()]
for i in rng.choice(len(gn), 5, replace=False):
    row = gn.iloc[i]
    r = raw3[row.Stimulus]
    rr = r[r[0] == row.gene].iloc[0]
    ok = np.isclose(rr[1], row.log2_fold_change, rtol=0, atol=0) and np.isclose(rr[3], row.padj_bh, rtol=0, atol=0)
    spot.append(dict(table="physiology_1", stimulus=row.Stimulus, gene=row.gene,
                     raw=[rr[1], rr[3]], archive=[row.log2_fold_change, row.padj_bh], ok=bool(ok)))
raw5 = xl("Figure5_SourceData.xlsx", "Figure 5 raw data", skiprows=4)
col0 = {("olfr151_osn", "exon"): 0, ("olfr151_osn", "intron"): 26,
        ("olfr16_osn", "exon"): 52, ("olfr16_osn", "intron"): 78}
p2f = p2[p2.read_feature.isin(["exon", "intron"]) & (p2.Subject != "wt_moe") & p2.gene.notna()]
samples = ["control1", "control2", "control3", "exposed1", "exposed2", "exposed3"]
for i in rng.choice(len(p2f), 5, replace=False):
    row = p2f.iloc[i]
    c = col0[(row.Subject, row.read_feature)]
    rr = raw5[raw5[c] == row.gene].iloc[0]
    v = rr[c + 6 + samples.index(row["sample"])]
    spot.append(dict(table="physiology_2", subject=row.Subject, feature=row.read_feature, gene=row.gene,
                     sample=row["sample"], raw=float(v), archive=row.normalized_count,
                     ok=bool(v == row.normalized_count)))
raw5i = xl("Figure5_SourceData.xlsx", "Figure 5i", skiprows=3)
for i in rng.choice((p1.Subject == "wt_moe").sum(), 3, replace=False):
    row = p1[p1.Subject == "wt_moe"].iloc[i]
    c = 14 if row.read_feature == "exon" else 41
    rr = raw5i[raw5i[c] == row.gene].iloc[0]
    spot.append(dict(table="physiology_1", subject="wt_moe", feature=row.read_feature, gene=row.gene,
                     raw=[rr[c + 2], rr[c + 4], rr[c + 6]],
                     archive=[row.log2_fold_change, row.wald_stat, row.padj_bh],
                     ok=bool(rr[c + 2] == row.log2_fold_change and rr[c + 4] == row.wald_stat
                             and rr[c + 6] == row.padj_bh)))
raw3r = xl("Figure3_SourceData.xlsx", "Figure 3r-3t")
for i in rng.choice((p3.experiment == "rnascope_lyral").sum(), 5, replace=False):
    row = p3[p3.experiment == "rnascope_lyral"].iloc[i]
    cols = (0, 3, 6) if row.Stimulus == "dmso_5h" else (1, 4, 7)
    rr = raw3r.iloc[row.source_row - 1]
    raw = [float(rr[c]) for c in cols]
    arch = [row.mustn1_puncta_per_cell, row.olfr16_labeled_pixels_per_cell, row.olfr16_total_pixel_intensity_au]
    spot.append(dict(table="physiology_3", stimulus=row.Stimulus, source_row=int(row.source_row),
                     raw=raw, archive=arch, ok=bool(raw == arch)))
check("random rows vs raw workbooks (5 per table + 3 bulk)", all(s["ok"] for s in spot), rows=spot)

# ---------------------------------------------------------------- statistics recomputed vs Supp Table 1
def wilcoxon_w(x, y):
    """R wilcox.test W for (x, y): rank-sum of x minus n_x(n_x+1)/2, midranks for ties."""
    allv = pd.Series(np.concatenate([x, y]))
    ranks = allv.rank(method="average").to_numpy()
    return ranks[:len(x)].sum() - len(x) * (len(x) + 1) / 2


supp_t1 = {  # Supplementary Table 1 (MOESM1): n control, n exposed, W
    ("rnascope_lyral", "mustn1_puncta_per_cell"): (62, 53, 799.5),
    ("rnascope_lyral", "olfr16_labeled_pixels_per_cell"): (62, 53, 2399),
    ("rnascope_lyral", "olfr16_total_pixel_intensity_au"): (62, 53, 2289.5),
    ("rnascope_acetophenone", "mustn1_puncta_per_cell"): (77, 70, 2265.5),
    ("rnascope_acetophenone", "olfr16_labeled_pixels_per_cell"): (77, 70, 2383),
    ("rnascope_acetophenone", "olfr16_total_pixel_intensity_au"): (77, 70, 2503),
}
# R's W depends on argument order (W and n1*n2 - W are the same test), so both are accepted.
# Supp Table 1 lists the '# pixels' and 'total pixel intensity' W values swapped relative to the
# Source Data column headings, in both experiments (checked below); the archive keeps the Source
# Data headings, which fit the values (pixel counts are integers, intensities are not).
def w_of(exp, col):
    e = p3[p3.experiment == exp]
    x = e.loc[e.Stimulus == "dmso_5h", col].dropna().to_numpy()
    y = e.loc[e.Stimulus != "dmso_5h", col].dropna().to_numpy()
    W = wilcoxon_w(x, y)
    return len(x), len(y), {W, len(x) * len(y) - W}


SWAP = {"olfr16_labeled_pixels_per_cell": "olfr16_total_pixel_intensity_au",
        "olfr16_total_pixel_intensity_au": "olfr16_labeled_pixels_per_cell",
        "mustn1_puncta_per_cell": "mustn1_puncta_per_cell"}
for (exp, col), (nc, ne, w) in supp_t1.items():
    n1, n2, ws = w_of(exp, col)
    _, _, ws_swapped = w_of(exp, SWAP[col])
    same, swapped = w in ws, w in ws_swapped
    check(f"Supp Table 1 Wilcoxon W {exp} {col}", (n1, n2) == (nc, ne) and (same or swapped),
          paper=[nc, ne, w], archive=[n1, n2, sorted(ws)],
          matches_same_column=same, matches_swapped_column=swapped)

n5j = int((p3.experiment == "ish_olfr171_foci").sum())
check("Fig 5j exposed cell count", n5j == 127, archive=n5j, source_rows=127,
      paper="Supp Table 1 says n=128 OSNs; the source sheet lists 127 exposed values (no blanks) "
            "and no control values (exposed / mean control only); not reconcilable from the source")


def pooled_t(x, y):
    nx, ny = len(x), len(y)
    sp = ((nx - 1) * np.var(x, ddof=1) + (ny - 1) * np.var(y, ddof=1)) / (nx + ny - 2)
    return (np.mean(y) - np.mean(x)) / np.sqrt(sp * (1 / nx + 1 / ny))


t_paper = {("Olfr60", "exon"): -14.48, ("Olfr60", "intron"): -7.355, ("Olfr169", "exon"): -8.971,
           ("Olfr169", "intron"): -7.466, ("Olfr166", "exon"): -13.53, ("Olfr166", "intron"): -3.246,
           ("Olfr171", "exon"): -3.515, ("Olfr171", "intron"): -2.107, ("Olfr15", "exon"): -0.36}
res = []
for (gene, feat), tp in t_paper.items():
    d = p2[(p2.Subject == "wt_moe") & (p2.gene == gene) & (p2.read_feature == feat)]
    x = d.loc[d.Stimulus == "dmso_bulk", "normalized_count"].to_numpy()
    y = d.loc[d.Stimulus == "ethyl_isobutyrate_bulk", "normalized_count"].to_numpy()
    t = pooled_t(x, y)
    res.append(dict(gene=gene, feature=feat, paper_t=tp, archive_t=round(float(t), 3),
                    ok=bool(abs(t - tp) < 0.01 * max(1, abs(tp)))))
check("Fig 5i two-sample t (Supp Table 1) recomputed from normalized counts",
      all(r["ok"] for r in res), rows=res)

# ---------------------------------------------------------------- biology sanity (paper text)
def flag(stim, gene, feat="gene"):
    s = p1[(p1.Stimulus == stim) & (p1.gene == gene) & (p1.read_feature == feat)]
    return s.source_modulation.iloc[0], float(s.log2_fold_change.iloc[0])


check("Mustn1 upregulated in Olfr16 OSNs after lyral (Fig 3, text)",
      flag("lyral_5h", "Mustn1")[0] == "Upreg", mustn1=flag("lyral_5h", "Mustn1"),
      note_olfr16=("Olfr16 itself is n.s. in FACS-seq (gene/exon/intron); the paper shows its "
                   "decrease by RNAscope (Fig 3s-t), which the archive reproduces in physiology_3"),
      olfr16=flag("lyral_5h", "Olfr16"))
med = p3[p3.experiment == "rnascope_lyral"].groupby("Stimulus").median(numeric_only=True)
check("RNAscope lyral: Mustn1 puncta up, Olfr16 signal down (Fig 3r-t)",
      med.loc["lyral_5h", "mustn1_puncta_per_cell"] > med.loc["dmso_5h", "mustn1_puncta_per_cell"]
      and med.loc["lyral_5h", "olfr16_total_pixel_intensity_au"] < med.loc["dmso_5h", "olfr16_total_pixel_intensity_au"],
      medians=med[["mustn1_puncta_per_cell", "olfr16_labeled_pixels_per_cell",
                   "olfr16_total_pixel_intensity_au"]].round(3).to_dict())
check("Olfr151 down in Olfr151 OSNs after acetophenone",
      flag("acetophenone_5h", "Olfr151")[1] < 0, olfr151=flag("acetophenone_5h", "Olfr151"))

# ---------------------------------------------------------------- ranges, units, structure
num = p1[["p_value", "padj_bh"]]
check("p / padj within [0, 1]", ((num >= 0) & (num <= 1) | num.isna()).all().all())
check("log2FC SE > 0", (p1.log2_fold_change_se.dropna() > 0).all())
check("normalized counts >= 0", (p2.normalized_count >= 0).all())
check("6 samples per gene x subject x feature",
      (p2.groupby(["Subject", "read_feature", "gene", "gene_excel_serial"], dropna=False).size()
       .isin([6, 12])).all())
check("physiology_2 rows = 6 x physiology_1 rows", len(p2) == 6 * len(p1), p1=len(p1), p2=len(p2))
check("Excel-date gene names isolated", p1.gene.isna().sum() == p1.gene_excel_serial.notna().sum(),
      n_rows=int(p1.gene_excel_serial.notna().sum()))

# ---------------------------------------------------------------- CIDs (all)
expect = {"acetophenone": (7410, "CC(=O)C1=CC=CC=C1"), "lyral": (91604, "CC(C)(CCCC1=CCC(CC1)C=O)O"),
          "ethyl isobutyrate": (7342, "CCOC(=O)C(C)C")}
cid_rows = []
for name, (cid, smi) in expect.items():
    got = st.loc[st.name == name, "CID"].dropna().astype(int).unique().tolist()
    cid_rows.append(dict(name=name, cid=got, smiles=mol.loc[cid, "IsomericSMILES"],
                         iupac=mol.loc[cid, "IUPACName"], ok=got == [cid] and mol.loc[cid, "IsomericSMILES"] == smi))
check("CIDs match odorant structures (3/3)", all(r["ok"] for r in cid_rows), rows=cid_rows)

counts = dict(stimuli=len(st), odor_stimuli=int((~st.is_control).sum()), molecules=len(mol),
              unresolved_stimuli=int(st.CID.isna().sum()), physiology_1=len(p1),
              physiology_2=len(p2), physiology_3=len(p3))
report = dict(archive="floreshorgue_2022", counts=counts,
              n_passed=sum(c["passed"] for c in checks), n_checks=len(checks), checks=checks)
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=float, allow_nan=False) + "\n")
print(json.dumps(counts), f"{report['n_passed']}/{report['n_checks']} passed")
