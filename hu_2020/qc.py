#!/usr/bin/env python
"""QC for hu_2020: reconcile processed tables with the paper and the raw xlsx; writes qc_report.json.

Reads raw files independently with openpyxl (not via main.py) so spot checks are not circular.
Paper values are quoted from the article text / figure legends (PMC7189481).
"""
import json
import random
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = "enu-eN-NWR-0103-19-s{:02d}.xlsx"
checks = []


def check(name, paper, archive, ok, note=""):
    checks.append(dict(check=name, paper=paper, archive=archive, ok=bool(ok), note=note))


def raw_rows(n, header_row):
    ws = openpyxl.load_workbook(HERE / RAW.format(n), read_only=True, data_only=True).worksheets[0]
    rows = list(ws.iter_rows(values_only=True))
    hdr = rows[header_row]
    return hdr, [r for r in rows[header_row + 1:] if r[0] is not None]


p1 = pd.read_csv(HERE / "physiology_1.csv")
p2 = pd.read_csv(HERE / "physiology_2.csv")
p3 = pd.read_csv(HERE / "physiology_3.csv")
p4 = pd.read_csv(HERE / "physiology_4.csv")
st = pd.read_csv(HERE / "stimuli.csv")
sb = pd.read_csv(HERE / "subjects.csv")
mol = pd.read_csv(HERE / "molecules.csv")

# --- counts --------------------------------------------------------------------------------
check("pS6 ORs per condition", "1088 intact OR genes (Methods)",
      p1.groupby("Stimulus").size().to_dict(), (p1.groupby("Stimulus").size() == 1088).all())
check("luciferase ORs", "516 out of the 1088 ... ORs (Fig. 4A legend)", p2.Subject.nunique(),
      p2.Subject.nunique() == 516)
check("DREAM re-analysis ORs", "1087 ORs (verification note; Ext. Data 5-3)", len(p3), len(p3) == 1087)
check("stimuli", "ACT, TMT x 0.01/0.1/1/100 % (pS6); ACT 3/30/300 uM (in vitro); 5 % ACT (DREAM); "
      "ACT 1/100 % (Jiang 2015 re-analysis)", len(st), len(st) == 14)
check("measurement rows", "8x1088 + 3x516 + 1087 + 2x87x2 = 11687", len(p1) + len(p2) + len(p3) + len(p4),
      len(p1) + len(p2) + len(p3) + len(p4) == 11687)

# --- enriched-OR counts vs Fig. 2B/D and text ------------------------------------------------
paper_005 = {"ACT_0.01pct": 6, "ACT_0.1pct": 9, "ACT_1pct": 33, "ACT_100pct": 115,
             "TMT_0.01pct": 3, "TMT_0.1pct": 15, "TMT_1pct": 41, "TMT_100pct": 68}
paper_0001 = {"ACT_0.01pct": 3, "ACT_0.1pct": 8, "ACT_100pct": 34,
              "TMT_0.01pct": 3, "TMT_0.1pct": 9, "TMT_1pct": 30, "TMT_100pct": 33}
enr = p1[(p1.p_value_fdr < 0.05) & (p1.log2_fold_change > 0)]
n005 = enr.groupby("Stimulus").size().to_dict()
check("ORs FDR<0.05 & logFC>0 per condition", f"Fig. 2B/D legends: {paper_005}", n005,
      all(n005.get(k) == v for k, v in paper_005.items()))
enr3 = p1[(p1.p_value_fdr < 0.001) & (p1.log2_fold_change > 0)]
n0001 = enr3.groupby("Stimulus").size().to_dict()
check("ORs FDR<0.001 & logFC>0 per condition", f"Fig. 2B/D legends (1% ACT not legible): {paper_0001}",
      n0001, all(n0001.get(k) == v for k, v in paper_0001.items()))
act_union = enr[enr.Stimulus.str.startswith("ACT")].Subject.nunique()
tmt_union = enr[enr.Stimulus.str.startswith("TMT")].Subject.nunique()
check("union of enriched ORs", "138 ACT enriched ORs (Ext. Data 3-3), 80 TMT (Ext. Data 3-4)",
      {"ACT": act_union, "TMT": tmt_union}, act_union == 138 and tmt_union == 80)

# --- spot values quoted in the text ----------------------------------------------------------
def v(stim, subj, col, df=p1):
    return float(df[(df.Stimulus == stim) & (df.Subject == subj)][col].iloc[0])

o923 = (v("ACT_0.01pct", "Olfr923", "p_value_fdr"), v("ACT_0.01pct", "Olfr923", "log2_fold_change"))
check("Olfr923 at 0.01% ACT", "FDR corrected p = 1.56 x 10^-13, Log2FC = 2.96", o923,
      abs(o923[0] - 1.56e-13) < 0.01e-13 and abs(o923[1] - 2.96) < 0.005)
o983 = (v("ACT_0.01pct", "Olfr983", "p_value_fdr"), v("ACT_0.01pct", "Olfr983", "log2_fold_change"))
check("Olfr983 at 0.01% ACT", "FDR corrected p = 2.55 x 10^-9, Log2FC = 1.88", o983,
      abs(o983[0] - 2.55e-9) < 0.01e-9 and abs(o983[1] - 1.88) < 0.005)
top = {s: p1[p1.Stimulus == s].sort_values("p_value_fdr").Subject.iloc[0]
       for s in ["ACT_1pct", "ACT_100pct", "TMT_100pct"]}
check("most significant OR", "Olfr376 most significant at 1% ACT; Olfr30 at 100% ACT; Olfr531 at 100% TMT",
      top, top == {"ACT_1pct": "Olfr376", "ACT_100pct": "Olfr30", "TMT_100pct": "Olfr531"})
hdr24, rows24 = raw_rows(24, 1)
dream45 = [r[0] for r in rows24]  # Ext. Data 5-2: the DREAM 5% ACT ORs of von der Weid 2015
d45 = p3[p3.Subject.isin(dream45)].sort_values("log2_fold_change").reset_index(drop=True)
rank923 = int(d45.index[d45.Subject == "Olfr923"][0]) + 1
check("Olfr923 rank in DREAM re-analysis", "Olfr923 now ranks fifth ... 5% ACT DREAM (Discussion)",
      rank923, rank923 == 5, f"rank by log2FC (most negative first) among the {len(d45)} DREAM ORs of Ext. Data 5-2")
fdr24 = {r[0]: r[2] for r in rows24}
d = max(abs(v("ACT_5pct_DREAM", k, "log2_fold_change", p3) - r[1]) for k, r in ((r[0], r) for r in rows24))
check("Ext. Data 5-2 DREAM logFC equals Ext. Data 5-3", "same values", d, d < 1e-9,
      "FDR values in Ext. Data 5-2 differ slightly from 5-3 (e.g. Olfr145 2.39e-10 vs 1.88e-10); archive uses 5-3, the full table")

# --- luciferase ----------------------------------------------------------------------------
check("luciferase normalization anchor", "100% = Olfr1126 at 300 uM ACT (Fig. 4 legend)",
      v("ACT_300uM", "Olfr1126", "luciferase_response_norm_pct", p2),
      v("ACT_300uM", "Olfr1126", "luciferase_response_norm_pct", p2) == 100.0)
act300 = p2[p2.Stimulus == "ACT_300uM"]
n_act = int((act300.luciferase_response_norm_pct > 2.33).sum())
check("in vitro activated ORs (300 uM > 2.33)", "105 in vitro activated ORs (Results)", n_act, n_act == 105,
      "KNOWN DISCREPANCY: Ext. Data 4-1 gives 106 ORs above 2.33 at 300 uM (106th: Olfr736 = 2.48); "
      "the extra OR is not in vivo enriched, so the 46-overlap count still matches. Data kept as released.")
r923 = int(act300.sort_values("luciferase_response_norm_pct", ascending=False).Subject.tolist().index("Olfr923")) + 1
check("Olfr923 in vitro rank at 300 uM", "Olfr923 ranked 32nd out of the 105 responsive ORs (Discussion)",
      r923, r923 == 32)
act_enr = set(enr[enr.Stimulus.str.startswith("ACT")].Subject)
tested = act_enr & set(act300.Subject)
both = act_enr & set(act300[act300.luciferase_response_norm_pct > 2.33].Subject)
check("in vivo enriched tested / activated in vitro", "89 out of the 138 ... tested in vitro and 46 (52%) were activated",
      (len(tested), len(both)), len(tested) == 89 and len(both) == 46)

# --- Ext. Data 4-2: Jiang et al. 2015 fastq re-analysis (physiology_4) ----------------------
hdr23, rows23 = raw_rows(23, 1)
check("Jiang re-analysis rows vs source", "Ext. Data 4-2: 86 Jiang ACT ORs + Olfr888 (87 rows) x 2 conc x 2 pipelines",
      {"rows": len(p4), "raw_ORs": len(rows23), "ORs": p4.Subject.nunique(),
       "jiang_flagged": p4[p4.jiang2015_act_responsive].Subject.nunique()},
      len(rows23) == 87 and len(p4) == 87 * 2 * 2 and p4.Subject.nunique() == 87
      and p4[p4.jiang2015_act_responsive].Subject.nunique() == 86
      and set(p4[~p4.jiang2015_act_responsive].Subject) == {"Olfr888"})
jiang86 = set(p4[p4.jiang2015_act_responsive].Subject)
ov = len(jiang86 & act_enr)
check("Jiang 86 ORs also enriched here", "Out of the total 86 ACT responsive ORs reported by Jiang et al. (2015), "
      "51 of these ORs were also identified by our current study (Discussion)", ov, ov == 51,
      "enriched = FDR < 0.05 and logFC > 0 at any ACT concentration in physiology_1")
# 'Current 2019 fastq UTR+STAR' columns of ED 4-2 (cols 7-8 / 17-18) must equal physiology_1
d = 0.0
for stim, c in [("ACT_1pct", 7), ("ACT_100pct", 17)]:
    for r in rows23:
        d = max(d, abs(v(stim, r[c - 1], "log2_fold_change") - r[c]),
                abs(v(stim, r[c - 1], "p_value_fdr") - r[c + 1]) / max(abs(r[c + 1]), 1e-300))
check("Ext. Data 4-2 '2019 fastq' columns equal physiology_1", "same edgeR results", d, d < 1e-9,
      "max abs logFC diff or relative FDR diff; these columns are therefore not copied into physiology_4")
na_raw = [(r[0], c) for r in rows23 for c, x in enumerate(r) if x == "NA"]
na_arch = p4[p4.log2_fold_change.isna()][["Stimulus", "Subject", "alignment_pipeline"]].values.tolist()
check("physiology_4 missing values", "Ext. Data 4-2 has one literal 'NA' (edgeR NA logFC, FDR = 1)",
      {"raw_NA_cells": na_raw, "archive_blank": na_arch},
      na_raw == [("Olfr1245", 1)] and na_arch == [["ACT_1pct_Jiang2015", "Olfr1245", "CDS+Bowtie"]])
ok4 = (p4.p_value_fdr.between(0, 1).all() and p4.drop(columns="log2_fold_change").isna().sum().sum() == 0
       and set(p4.alignment_pipeline) == {"CDS+Bowtie", "UTR+STAR"}
       and set(p4.Stimulus) == {"ACT_1pct_Jiang2015", "ACT_100pct_Jiang2015"}
       and not p4.duplicated(["Stimulus", "Subject", "alignment_pipeline"]).any())
check("physiology_4 ranges", "FDR in [0,1]; no blanks; unique Stimulus x Subject x pipeline",
      {"logFC_min": p4.log2_fold_change.min(), "logFC_max": p4.log2_fold_change.max()}, ok4)

# --- subjects --------------------------------------------------------------------------------
dv = sb.dv_class.value_counts().to_dict()
check("dorsal/ventral classification", "412 and 558 ORs ... dorsal and ventral; 117 unclassified", dv,
      dv.get("dorsal") == 412 and dv.get("ventral") == 558 and dv.get("unclassified") == 117)

# --- ranges ----------------------------------------------------------------------------------
for name, df in [("physiology_1", p1), ("physiology_3", p3)]:
    rc = [c for c in df.columns if c.startswith("reads_")]
    ok = (df.p_value.between(0, 1).all() and df.p_value_fdr.between(0, 1).all()
          and (df[rc] >= 0).all().all() and (df.p_value_fdr >= df.p_value - 1e-12).all()
          and df.isna().sum().sum() == 0)
    check(f"{name} ranges", "p, FDR in [0,1]; FDR >= raw p; reads >= 0 integers; no blanks",
          {"logFC_min": df.log2_fold_change.min(), "logFC_max": df.log2_fold_change.max()}, ok)
check("physiology_2 range", "normalized % (can be negative per source)",
      {"min": p2.luciferase_response_norm_pct.min(), "max": p2.luciferase_response_norm_pct.max()},
      p2.luciferase_response_norm_pct.notna().all())

# --- precision cross-check against the summary sheets s18/s19 -------------------------------
maxdiff = {}
for n, cond in [(18, ["ACT_0.01pct", "ACT_0.1pct", "ACT_1pct", "ACT_100pct"]),
                (19, ["TMT_0.01pct", "TMT_0.1pct", "TMT_1pct", "TMT_100pct"])]:
    hdr, rows = raw_rows(n, 2)
    for k, stim in enumerate(cond):
        sub = p1[p1.Stimulus == stim].set_index("Subject")
        md = 0.0
        # four side-by-side blocks, one per concentration; each starts at an 'id' header cell
        idpos = [i for i, h in enumerate(hdr) if h == "id"]
        s = idpos[k]
        for r in rows:
            if r[s] is None:
                continue
            a = sub.loc[r[s]]
            md = max(md, abs(a.log2_fold_change - r[s + 1]),
                     abs(a.p_value_fdr - r[s + 3]) / max(abs(r[s + 3]), 1e-300))
        maxdiff[stim] = md
check("per-condition files vs summary sheets (Ext. Data 2-11/2-12)",
      "same edgeR results (summary has more digits)", maxdiff,
      all(d < 0.01 for d in maxdiff.values()),
      "max abs logFC diff or relative FDR diff; non-zero only from rounding in s10/s13")
s20h, s20 = raw_rows(20, 0)
dmax = max(abs(v("ACT_5pct_DREAM", r[0].strip(), "log2_fold_change", p3) - r[9]) for r in s20)
check("Ext. Data 3-3 '5% ACT' columns equal DREAM re-analysis", "same values", dmax, dmax < 1e-9)

# --- random row spot checks against raw (independent openpyxl read) -------------------------
rng = random.Random(2020)
spots = []
fmap = {"ACT_0.01pct": 9, "ACT_0.1pct": 10, "ACT_1pct": 11, "ACT_100pct": 12,
        "TMT_0.01pct": 13, "TMT_0.1pct": 14, "TMT_1pct": 15, "TMT_100pct": 16}
for name, df, conv in [("physiology_1", p1, None), ("physiology_3", p3, None)]:
    for i in rng.sample(range(len(df)), 5):
        row = df.iloc[i]
        n = fmap.get(row.Stimulus, 25)
        hdr, rows = raw_rows(n, 1)
        r = next(x for x in rows if x[0] == row.Subject)
        arch = [row.log2_fold_change, row.p_value, row.p_value_fdr, row.reads_control_1, row.reads_odor_3]
        rawv = [r[1], r[2], r[3], r[7], r[12]]
        spots.append(dict(table=name, Stimulus=row.Stimulus, Subject=row.Subject, archive=arch, raw=rawv,
                          ok=all(float(a) == float(b) for a, b in zip(arch, rawv))))
hdr, rows22 = raw_rows(22, 0)
col = {"ACT_3uM": 9, "ACT_30uM": 10, "ACT_300uM": 11}
for i in rng.sample(range(len(p2)), 5):
    row = p2.iloc[i]
    r = next(x for x in rows22 if x[0] == row.Subject)
    spots.append(dict(table="physiology_2", Stimulus=row.Stimulus, Subject=row.Subject,
                      archive=row.luciferase_response_norm_pct, raw=r[col[row.Stimulus]],
                      ok=float(row.luciferase_response_norm_pct) == float(r[col[row.Stimulus]])))
jcol = {("ACT_1pct_Jiang2015", "CDS+Bowtie"): 1, ("ACT_1pct_Jiang2015", "UTR+STAR"): 4,
        ("ACT_100pct_Jiang2015", "CDS+Bowtie"): 11, ("ACT_100pct_Jiang2015", "UTR+STAR"): 14}
for i in rng.sample(range(len(p4)), 5):
    row = p4.iloc[i]
    c = jcol[(row.Stimulus, row.alignment_pipeline)]
    r = next(x for x in rows23 if x[c - 1] == row.Subject)
    arch, rawv = [row.log2_fold_change, row.p_value_fdr], [r[c], r[c + 1]]
    spots.append(dict(table="physiology_4", Stimulus=row.Stimulus, Subject=row.Subject,
                      pipeline=row.alignment_pipeline, archive=arch, raw=rawv,
                      ok=all((pd.isna(a) and b == "NA") or float(a) == float(b) for a, b in zip(arch, rawv))))
hdr, rows17 = raw_rows(17, 0)
for i in rng.sample(range(len(sb)), 5):
    row = sb.iloc[i]
    r = next((x for x in rows17 if x[0] == row.Subject), None) or next(
        (x for x in rows17 if x[11] == row.Subject), None)
    if r is None:
        rawv = None
        ok = pd.isna(row.dv_log2FC_ventral_vs_dorsal)
    else:
        rawv = r[1] if r[0] == row.Subject else r[12]
        ok = float(rawv) == float(row.dv_log2FC_ventral_vs_dorsal)
    spots.append(dict(table="subjects", Subject=row.Subject, archive=row.dv_log2FC_ventral_vs_dorsal,
                      raw=rawv, ok=bool(ok)))
check("random row spot checks (5 per table)", "raw xlsx", f"{sum(s['ok'] for s in spots)}/{len(spots)} match",
      all(s["ok"] for s in spots))

# --- molecules -------------------------------------------------------------------------------
check("CIDs", "acetophenone; 2,5-dihydro-2,4,5-trimethylthiazoline (Fig. 2A structures)",
      mol[["CID", "IsomericSMILES", "name"]].to_dict("records"), sorted(mol.CID) == [7410, 263626],
      "both confirmed by InChIKey of Fig. 2A structure (cids_cache.json)")

report = dict(archive="hu_2020", n_checks=len(checks), n_failed=sum(not c["ok"] for c in checks),
              checks=checks, spot_checks=spots)
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=float) + "\n")
for c in checks:
    print(("OK  " if c["ok"] else "FAIL"), c["check"], "|", c["archive"])
