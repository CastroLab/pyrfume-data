#!/usr/bin/env python
"""QC for jones_2019a: checks the locally built tables against the raw files, the paper text,
the legacy jones_2019 archive (paper Table mmc2.xlsx) and M2OR. Writes qc_report.json.

Usage: python qc.py [--built-dir DIR] [--raw-dir DIR] [--m2or PATH_TO_M2OR_CSV] [--out FILE]
Defaults follow main.py: --built-dir $PYRFUME_BUILD_DIR/jones_2019a (default
~/.cache/pyrfume-data/jones_2019a), --raw-dir <built-dir>/raw, --out <built-dir>/qc_report.json
(outside the repository; link-only archives commit no data-derived files).
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DOI = "10.1016/j.cels.2019.02.009"


def main():
    ap = argparse.ArgumentParser()
    default = Path(os.environ.get("PYRFUME_BUILD_DIR", Path.home() / ".cache" / "pyrfume-data")) / HERE.name
    ap.add_argument("--built-dir", type=Path, default=default)
    ap.add_argument("--raw-dir", type=Path, help="default <built-dir>/raw")
    ap.add_argument("--m2or", default="")
    ap.add_argument("--out", type=Path, help="default <built-dir>/qc_report.json")  # never the archive dir
    a = ap.parse_args()
    b = a.built_dir.expanduser().resolve()
    r = (a.raw_dir or b / "raw").expanduser().resolve()
    a.out = a.out or b / "qc_report.json"
    rd = lambda n, **k: pd.read_csv(b / n, **k)
    stim, subj, mol = rd("stimuli.csv"), rd("subjects.csv"), rd("molecules.csv")
    p1, p2, p3 = rd("physiology_1.csv"), rd("physiology_2.csv", dtype={"plate": str}), rd("physiology_3.csv", dtype={"plate": str})
    edger = pd.read_csv(r / "EdgeROutput_AllConditions.csv")
    inter = pd.read_csv(r / "AllInteractionData.csv", dtype={"plate": str})
    counts = pd.read_csv(r / "AllCountDataToPublish.csv", dtype={"plate": str})
    checks = []

    def chk(name, ok, **kw):
        checks.append({"check": name, "pass": bool(ok), **kw})

    # ---- counts vs paper
    odor = stim[stim.stimulus_type == "odorant"]
    ed_stim = stim[stim.in_edger_output]
    n_odor_edger = int((ed_stim.stimulus_type != "control").sum())
    chk("edgeR stimuli = 182 odorant/mixture names + Control_1, Control_2, Nothing", len(ed_stim) == 185 and n_odor_edger == 182,
        archive=len(ed_stim), odorant_or_mixture_names=n_odor_edger,
        paper="181 odorants (abstract, Results, Fig. 2A)",
        note="182 names - 1 duplicate: 'Methyl eugenol' and 'Eugenol methyl ether' are the same compound (same CAS 93-15-2 in the dilution guide); the authors' Rmd drops 'Methyl eugenol' when counting -> 181")
    me = stim.set_index("Stimulus").loc[["Methyl eugenol", "Eugenol methyl ether"], "CID"]
    chk("Methyl eugenol and Eugenol methyl ether resolve to the same CID", me.nunique() == 1 and me.notna().all(), cids=[None if pd.isna(x) else int(x) for x in me])
    ed_subj = subj[subj.in_edger_output]
    chk("edgeR receptors = 40 (39 in paper + duplicate line 131_1)", len(ed_subj) == 40 and int(subj.in_paper_analysis.sum()) == 39,
        archive=len(ed_subj), in_paper_analysis=int(subj.in_paper_analysis.sum()),
        paper="'all but 3 ORs passed quality filtering'; 39-member OR library; filtered MOR172-1, MOR176-1, MOR181-1")
    filt = sorted(subj[~subj.in_edger_output].Subject)
    chk("receptors only in count tables are the 3 filtered ORs", filt == ["MOR172-1", "MOR176-1", "MOR181-1"], archive=filt)
    chk("physiology_1 rows = 40 x (184 x 3 + 1)", len(p1) == 40 * (184 * 3 + 1) == len(edger), archive=len(p1), raw=len(edger))
    chk("physiology_2 rows = raw AllInteractionData rows", len(p2) == len(inter), archive=len(p2), raw=len(inter))
    chk("physiology_3 rows = raw count rows minus 15 OR=NA zero rows", len(p3) == len(counts) - 15 == 3 * len(inter),
        archive=len(p3), raw=len(counts))
    na = counts[counts.OR.isna()]
    chk("dropped OR=NA count rows all have Counts 0", len(na) == 15 and (na.Counts == 0).all())

    # ---- uniqueness and ranges
    chk("physiology_1 key unique", not p1.duplicated(["Stimulus", "Subject", "concentration_uM"]).any())
    chk("physiology_2 key unique", not p2.duplicated(["Stimulus", "Subject", "concentration_uM", "plate"]).any())
    chk("physiology_3 key unique", not p3.duplicated(["Stimulus", "Subject", "concentration_uM", "plate", "rep"]).any())
    chk("concentrations in {10,100,1000} uM or blank", set(p1.concentration_uM.dropna().astype(int)) <= {10, 100, 1000}
        and set(p2.concentration_uM.dropna().astype(int)) <= {10, 100, 1000},
        blank_rows_p1=int(p1.concentration_uM.isna().sum()), blank_rows_p2=int(p2.concentration_uM.isna().sum()))
    chk("p and FDR in [0,1], FDR >= p", p1.p_value.between(0, 1).all() and p1.fdr_bh.between(0, 1).all() and (p1.fdr_bh >= p1.p_value - 1e-300).all(),
        logFC_range=[float(p1.log2_fold_change.min()), float(p1.log2_fold_change.max())])
    chk("barcode reads >= 0 and <= well total", (p3.barcode_reads >= 0).all() and (p3.barcode_reads <= p3.well_total_reads).all())
    s = p3.groupby(["Stimulus", "concentration_uM", "plate", "rep"], dropna=False).agg(sr=("barcode_reads", "sum"), tot=("well_total_reads", "first"))
    chk("sum of OR barcode reads <= well total (unassigned barcodes make up the rest)", (s.sr <= s.tot).all(),
        median_fraction_assigned=float((s.sr / s.tot.replace(0, np.nan)).median()))
    # rep frequencies reproduce reads / well total
    m = p3.pivot_table(index=["Stimulus", "Subject", "concentration_uM", "plate"], columns="rep",
                       values=["barcode_reads", "well_total_reads"], dropna=False).reset_index()
    m.columns = ["_".join(str(x) for x in c if str(x)) for c in m.columns]
    j = p2.merge(m, on=["Stimulus", "Subject", "concentration_uM", "plate"], how="left")
    worst = 0.0
    for k in (1, 2, 3):
        f = j[f"barcode_reads_{k}"] / j[f"well_total_reads_{k}"]
        ok = j[f"rep{k}_freq"].notna()
        worst = max(worst, float((f[ok] - j.loc[ok, f"rep{k}_freq"]).abs().max()))
    chk("rep*_freq == barcode_reads / well_total_reads", worst < 1e-9, max_abs_diff=worst)

    # ---- spot checks vs raw (5 random rows per table, fixed seed)
    sub = subj.set_index("source_or_code").Subject
    rs = np.random.RandomState(0)
    spot = []
    for i in rs.choice(len(edger), 5, replace=False):
        e = edger.iloc[i]
        row = p1[(p1.Stimulus == e.Odorant.replace("\xa0", " ").strip()) & (p1.Subject == sub[e.OR]) &
                 ((p1.concentration_uM == e.Conc_uM) | (p1.concentration_uM.isna() & (e.Conc_uM == -999)))]
        spot.append({"table": "physiology_1", "raw": [e.Odorant.strip(), e.OR, int(e.Conc_uM), e.logFC, e.FDR],
                     "archive": [row.Stimulus.iat[0], row.Subject.iat[0], row.log2_fold_change.iat[0], row.fdr_bh.iat[0]],
                     "match": bool(len(row) == 1 and row.log2_fold_change.iat[0] == e.logFC and row.fdr_bh.iat[0] == e.FDR)})
    for i in rs.choice(len(inter), 5, replace=False):
        e = inter.iloc[i]
        row = p2[(p2.Stimulus == e.Odorant.replace("\xa0", " ").strip()) & (p2.Subject == sub[e.OR]) & (p2.plate == e.plate) &
                 ((p2.concentration_uM == e.Concentration_uM) | (p2.concentration_uM.isna() & (e.Concentration_uM == -999)))]
        a_, b_ = row.corrected_fold_induction.iat[0], e.corrected_fold_induction
        spot.append({"table": "physiology_2", "raw": [e.Odorant.strip(), e.OR, e.plate, int(e.Concentration_uM), None if pd.isna(b_) else b_],
                     "archive": [row.Subject.iat[0], None if pd.isna(a_) else a_],
                     "match": bool(len(row) == 1 and ((pd.isna(a_) and pd.isna(b_)) or a_ == b_))})
    cc = counts[counts.OR.notna()].reset_index(drop=True)
    for i in rs.choice(len(cc), 5, replace=False):
        e = cc.iloc[i]
        row = p3[(p3.Stimulus == e.Odorant.replace("\xa0", " ").strip()) & (p3.Subject == sub[e.OR]) & (p3.plate == e.plate) &
                 (p3.rep == int(e.Replicate[-1])) &
                 ((p3.concentration_uM == e.Concentration_uM) | (p3.concentration_uM.isna() & (e.Concentration_uM == -999)))]
        spot.append({"table": "physiology_3", "raw": [e.Odorant.strip(), e.OR, e.plate, e.Replicate, int(e.Counts)],
                     "archive": [row.Subject.iat[0], int(row.barcode_reads.iat[0])],
                     "match": bool(len(row) == 1 and row.barcode_reads.iat[0] == e.Counts)})
    chk("15 random raw rows (5 per table) reproduced exactly", all(x["match"] for x in spot), rows=spot)

    # ---- the paper's 112 hits (legacy jones_2019 = mmc2.xlsx) vs edgeR output at the MAC
    mm = pd.read_excel(HERE.parent / "jones_2019" / "mmc2.xlsx")
    mm["Stimulus"] = mm.Odorant.astype(str).str.replace("\xa0", " ").str.strip()
    j = mm.merge(p1, left_on=["Stimulus", "OR Name (Mouse OR Convention)", "Minimum Activating Concentration [M]"],
                 right_on=["Stimulus", "Subject", "concentration_uM"], how="left")
    found = j.log2_fold_change.notna()
    d_fc = (j.loc[found, "log2(Fold Change)"] - j.loc[found, "log2_fold_change"]).abs()
    rel_fdr = ((j.loc[found, "FDR"] - j.loc[found, "fdr_bh"]).abs() / j.loc[found, "FDR"])
    chk("paper Table (mmc2, 112 hits): every hit found in physiology_1 at its MAC with matching logFC (2 dp) and FDR (3 sig. fig.)",
        int(found.sum()) == len(mm) == 112 and (d_fc <= 0.0051).all() and (rel_fdr < 0.006).all(),
        n_hits=len(mm), found=int(found.sum()), max_abs_logFC_diff=float(d_fc.max()), max_rel_FDR_diff=float(rel_fdr.max()),
        unmatched=j.loc[~found, ["Stimulus", "OR Name (Mouse OR Convention)", "Minimum Activating Concentration [M]"]].values.tolist(),
        examples=[{"paper": [x["Stimulus"], x["OR Name (Mouse OR Convention)"], int(x["Minimum Activating Concentration [M]"]),
                             x["log2(Fold Change)"], x["FDR"]], "archive": [x["log2_fold_change"], x["fdr_bh"]]}
                  for _, x in j[found].head(5).iterrows()])
    hits_ors = mm["OR Name (Mouse OR Convention)"].nunique()
    hits_od = mm.Stimulus.nunique()
    chk("paper: '28 of 39 receptors' and '67 of 181 odorants' have >= 1 hit (Table S3 / mmc2)", hits_ors == 28 and hits_od in (67, 68),
        archive_receptors=hits_ors, archive_odorant_names=hits_od,
        note="mmc2 names count; any difference of 1 comes from source naming (see qc notes)")
    # reproduce the authors' calling rule from physiology_1: FDR < 1% at 1000 uM or at >= 2 concentrations, logFC > 0
    # The authors drop the controls, the duplicate line 131_1 and 'Methyl eugenol' (duplicate of
    # 'Eugenol methyl ether', same CAS; Rmd: filter(... Odorant != "Methyl eugenol" ...)).
    q = p1[p1.concentration_uM.notna() & ~p1.Stimulus.isin(["Control_1", "Control_2", "Methyl eugenol"])
           & (p1.Subject != "MOR131-1_line_131_1")]
    sig = q[(q.fdr_bh < 0.01) & (q.log2_fold_change > 0)]
    g = sig.groupby(["Stimulus", "Subject"]).concentration_uM.apply(lambda s: (1000 in set(s)) or len(s) >= 2)
    called = set(g[g].index)
    paper = set(zip(mm.Stimulus, mm["OR Name (Mouse OR Convention)"]))
    chk("authors' hit rule (FDR < 1% at 1000 uM or at >= 2 conc., logFC > 0) re-applied to physiology_1 recovers exactly the 112 paper hits", called == paper,
        n_called=len(called), n_paper=len(paper), only_called=sorted(map(list, called - paper)), only_paper=sorted(map(list, paper - called)))

    # ---- molecules / CIDs
    chk("every stimulus CID is in molecules.csv", set(stim.CID.dropna().astype(int)) == set(mol.CID))
    unres = stim[(stim.stimulus_type == "odorant") & stim.CID.isna()]
    chk("odorant resolution", True, n_odorant_names=len(odor), resolved=int(odor.CID.notna().sum()),
        unresolved=unres[["Stimulus", "note"]].values.tolist(), unique_cids=len(mol),
        mixtures=sorted(stim[stim.stimulus_type == "mixture"].Stimulus), controls=sorted(stim[stim.stimulus_type == "control"].Stimulus))
    cache = json.loads((HERE / "cids_cache.json").read_text())
    sm = odor[odor.CID.notna()].sample(12, random_state=1).merge(mol, on="CID", suffixes=("", "_pubchem"))
    chk("12 random CIDs: source name vs PubChem record (manual review in PR)", True,
        rows=[[x.Stimulus, None if pd.isna(x.CAS) else x.CAS, int(x.CID), x.name_pubchem, x.IsomericSMILES,
               cache["lookups"][x.Stimulus]["via"]] for _, x in sm.iterrows()])

    # ---- M2OR overlap
    if a.m2or:
        m2 = pd.read_csv(a.m2or, sep=";", low_memory=False)
        m2 = m2[m2.DOI.astype(str).str.contains(DOI, regex=False)]
        chk("M2OR rows from this DOI", True, m2or_rows=len(m2), m2or_receptors=int(m2["Gene ID"].nunique()),
            m2or_inchikeys=int(m2["InChI Key"].nunique()), m2or_responsive=int((m2.Responsive == 1).sum()),
            m2or_value_columns_nonblank=int(m2.Value.notna().sum()),
            m2or_concentrations=sorted(m2.Value_Screen.astype(str).unique()),
            archive_measurement_rows=len(p1) + len(p2) + len(p3),
            note="M2OR stores binary Responsive per OR x odorant x screening concentration (Parameter norm_other, Value blank); "
                 "this archive adds continuous logFC/logCPM/LR/p/FDR, per-plate frequencies and fold induction, per-replicate counts, "
                 "the 3 filtered ORs, mixtures/perfumes and controls")

    rep = {"archive": "jones_2019a", "built_from_commit": "97d11d8acd1e6ea3d35c8e20e5ad807034c913e9",
           "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks,
           "counts": {"stimuli": len(stim), "odorant_names": len(odor), "resolved": int(odor.CID.notna().sum()),
                      "molecules": len(mol), "subjects": len(subj),
                      "physiology_1": len(p1), "physiology_2": len(p2), "physiology_3": len(p3)}}
    Path(a.out).write_text(json.dumps(rep, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)) + "\n")
    for c in checks:
        print("PASS" if c["pass"] else "FAIL", c["check"])
    print(rep["counts"])


if __name__ == "__main__":
    main()
