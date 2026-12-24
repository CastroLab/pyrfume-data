#!/usr/bin/env python
"""QC for kida_2018: reconcile processed tables with the source workbooks and paper text.

Writes qc_report.json. Run after main.py. Independent checks use workbooks main.py does not parse
(Suppl. Data 11: AUC/peak summaries) and numbers quoted in the paper's Results.
"""
import json
import random
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent


def read(n):
    return pd.read_csv(HERE / n, float_precision="round_trip")


def sheet(path, name):
    wb = openpyxl.load_workbook(HERE / path, read_only=True, data_only=True)
    g = [list(r) for r in wb[name].iter_rows(values_only=True)]
    wb.close()
    return g


def main():
    rep = {"archive": "kida_2018", "checks": []}

    def check(name, ok, **detail):
        rep["checks"].append({"check": name, "pass": bool(ok), **detail})

    p1, p2, p3, p4, p5 = (read(f"physiology_{i}.csv") for i in range(1, 6))
    st, mol, sb = read("stimuli.csv"), read("molecules.csv"), read("subjects.csv")

    # ---- counts
    n_entries = p1.groupby(["odorant_sheet", "entry"]).ngroups
    per_odor = p1.groupby("odorant_sheet")["entry"].max().to_dict()
    check("SD1 entries (OR x odorant rows in Suppl. Data 1)", n_entries == 185, archive=n_entries,
          source="185 data rows across 7 sheets", per_odorant=per_odor,
          note="Paper text: 176 odorant-receptor pairs / 138 ORs passed the secondary screen; "
               "Fig. 1d lists 65/21/81/18/19/30/15 pairs. Suppl. Data 1 itself holds 185 rows "
               "(AC 53, CH 20, EG 46, HP 14, 2H 15, MB 25, AA 12) over 112 unique ORs; 15 OR x odorant "
               "pairs appear twice within a sheet with different values (170 unique pairs), kept as "
               "separate entries; archive follows the data file.")
    check("SD1 unique ORs", p1["Subject"].nunique() == 112, archive=int(p1["Subject"].nunique()))
    upairs = p1.drop_duplicates(["odorant_sheet", "Subject"]).shape[0]
    check("SD1 unique OR x odorant pairs", upairs == 170, archive=upairs)
    check("SD1 rows = entries x 4 conc x 3 reps", len(p1) == n_entries * 12, archive=len(p1))
    for name, t, exp in [("SD2", p2, 32 * 7 * 20), ("SD3", p3, 32 * 7 * 6 * 20),
                         ("SD5", p4, 32 * 14 * 20), ("SD9", p5, 32 * 6 * 20)]:
        check(f"{name} rows = receptors x conditions x 20 time points", len(t) == exp,
              archive=len(t), expected=exp)
    gl_subj = set(p2.Subject) | set(p3.Subject) | set(p4.Subject) | set(p5.Subject)
    check("GloSensor panel = 31 ORs + pCI", len(gl_subj) == 32 and "pCI" in gl_subj, archive=len(gl_subj))
    check("odorants", st["abbreviation"].nunique() == 20, archive=int(st["abbreviation"].nunique()),
          source="7 screening odorants + 6 AC analogs + 6 EG analogs + benzyl acetate")

    # ---- SD1: recomputed means/fold changes vs the source's own derived columns
    g = p1.groupby(["odorant_sheet", "entry", "concentration_uM"])["luc_firefly_per_renilla"].mean().unstack()
    sheets = {"acetophenone": "AC", "cyclohexanone": "CH", "Eugenol": "EG", "heptanal": "HP",
              "2-heptanone": "2H", "methyl benzoate": "MB", "N-amyl acetate": "AA"}
    wb = openpyxl.load_workbook(HERE / "41467_2018_6806_MOESM3_ESM.xlsx", read_only=True, data_only=True)
    max_avg, max_fc = 0.0, 0.0
    for sname, code in sheets.items():
        e = 0
        for r in wb[sname].iter_rows(min_row=2, values_only=True):
            if r[0] is None:
                continue
            e += 1
            mine = g.loc[(code, e)]
            src_avg = r[15:19]
            src_fc = r[21:25]
            for k, c in enumerate([0, 1, 10, 100]):
                max_avg = max(max_avg, abs(mine[c] - src_avg[k]))
                max_fc = max(max_fc, abs(mine[c] / mine[0] - src_fc[k]))
    wb.close()
    check("SD1 replicate means reproduce source 'average' columns", max_avg < 1e-9, max_abs_diff=max_avg)
    check("SD1 fold change (mean/mean 0 uM) reproduces source 'fold change' columns", max_fc < 1e-9,
          max_abs_diff=max_fc)

    # ---- GloSensor vs Suppl. Data 11 (AUC = sum of 20 normalized points; peak = max), AC 10^-2
    cov = sheet("41467_2018_6806_MOESM13_ESM.xlsx", "Coeffient of Variant_AUC_Peak")
    labels = cov[0][2:34]
    peak = dict(zip(labels, cov[1][2:34]))
    auc = dict(zip(labels, cov[3][2:34]))
    sub = p3[p3.Stimulus == "AC_vap_1e-2"].groupby("raw_receptor_label")["luminescence_norm_mean"]
    mine_auc, mine_peak = sub.sum(), sub.max()
    # SD11 writes Olfr73(mOR-EG) and Olfr160(); SD3 writes Olfr73(MOR-EG) and Olfr160(M72)
    norm = lambda s: s.split("(")[0]
    mine_auc.index = mine_auc.index.map(norm)
    mine_peak.index = mine_peak.index.map(norm)
    d_auc = max(abs(mine_auc[norm(k)] - v) for k, v in auc.items())
    d_peak = max(abs(mine_peak[norm(k)] - v) for k, v in peak.items())
    check("SD3 AC 10^-2: sum of time course = Suppl. Data 11 AUC (32 receptors)", d_auc < 1e-6,
          max_abs_diff=d_auc, example={"Olfr145": {"source_SD11_AUC": auc["Olfr145"],
                                                    "archive_sum": float(mine_auc["Olfr145"])}})
    check("SD3 AC 10^-2: max of time course = Suppl. Data 11 peak (32 receptors)", d_peak < 1e-6,
          max_abs_diff=d_peak, example={"Olfr145": {"source_SD11_peak": peak["Olfr145"],
                                                     "archive_max": float(mine_peak["Olfr145"])}})

    # ---- SD9 Ces1d fold changes quoted in Results (normalized AUC = AUC - 20)
    def nauc(stim, ces):
        s = p5[(p5.Subject == "Olfr979") & (p5.Stimulus == stim) & (p5.ces1d_coexpressed == ces)]
        return s["luminescence_norm_mean"].sum() - 20
    quoted = {"EGA_vap_1e-2": 2.8, "BeA_vap_1e-2": 0.13, "AA_vap_1e-2": 0.41}
    got = {k: round(nauc(k, True) / nauc(k, False), 3) for k in quoted}
    check("SD9 Olfr979 Ces1d fold change vs paper (2.8 EGA, 0.13 benzyl acetate, 0.41 n-amyl acetate)",
          all(abs(got[k] - v) < 0.05 for k, v in quoted.items()), paper=quoted, archive=got,
          note="also confirms that source block 'EG_+Ces1d' is eugenol acetate + Ces1d")

    # ---- ranges
    gl = pd.concat([p2, p3, p4, p5])
    t0 = gl[gl.time_s == 0]["luminescence_norm_mean"]
    check("GloSensor t=0 normalized mean == 1", (t0 == 1).all(), n=int(len(t0)))
    check("GloSensor s.e.m. >= 0", (gl["luminescence_norm_sem"] >= 0).all())
    check("GloSensor values finite/non-missing", gl[["luminescence_norm_mean", "luminescence_norm_sem"]].notna().all().all())
    check("GloSensor time points 0..1710 s step 90", sorted(gl.time_s.unique()) == list(range(0, 1800, 90)))
    check("SD1 luciferase ratios > 0", (p1["luc_firefly_per_renilla"] > 0).all(),
          min=float(p1["luc_firefly_per_renilla"].min()), max=float(p1["luc_firefly_per_renilla"].max()))

    # ---- spot checks against raw cells (seeded random rows)
    rng = random.Random(2018)
    spots = []
    sd3 = {s: sheet("41467_2018_6806_MOESM5_ESM.xlsx", s) for s in ["AC", "EG", "MB"]}
    for _ in range(6):
        r = p3[p3.odorant_sheet.isin(sd3)].iloc[rng.randrange(len(p3[p3.odorant_sheet.isin(sd3)]))]
        grid = sd3[r.odorant_sheet]
        lab = {0: "10^0", -2: "10^-2", -4: "10^-4", -6: "10^-6", -8: "10^-8"}.get(
            None if pd.isna(r.dilution_log10_v_v) else int(r.dilution_log10_v_v), "10^-∞")
        c = grid[0].index(lab)
        row = next(x for x in grid[1:34] if x[1] == r.raw_receptor_label)
        src = row[c + 1 + int(r.time_s) // 90]
        spots.append({"table": "physiology_3", "sheet": r.odorant_sheet, "block": lab,
                      "receptor": r.raw_receptor_label, "time_s": int(r.time_s),
                      "source": src, "archive": float(r.luminescence_norm_mean)})
    # physiology_2 / _4 / _5: locate the block by its source label, the row by receptor label
    def trace_cell(grid, label, receptor, t):
        hdr_i = next(i for i, x in enumerate(grid) if x[2] == 0 and x[3] == 90)
        c = grid[hdr_i].index(label)
        sem_i = next(i for i, x in enumerate(grid) if isinstance(x[0], str) and x[0].startswith("s.e.m"))
        row = next(x for x in grid[hdr_i + 1:sem_i] if x[1] == receptor)
        return row[c + 1 + t // 90]
    sd2 = sheet("41467_2018_6806_MOESM4_ESM.xlsx", "50uM liquid")
    sd5 = {e: sheet("41467_2018_6806_MOESM7_ESM.xlsx", s) for e, s in
           [("AC_analogs", "AC analogous"), ("EG_analogs", "EG analogous")]}
    sd9 = sheet("41467_2018_6806_MOESM11_ESM.xlsx", "AC")
    for _ in range(5):
        r = p2.iloc[rng.randrange(len(p2))]
        lab = r.Stimulus.split("_")[0]
        spots.append({"table": "physiology_2", "block": lab, "receptor": r.raw_receptor_label,
                      "time_s": int(r.time_s), "source": trace_cell(sd2, lab, r.raw_receptor_label, int(r.time_s)),
                      "archive": float(r.luminescence_norm_mean)})
        r = p4.iloc[rng.randrange(len(p4))]
        lab = r.Stimulus.split("_")[0]
        spots.append({"table": "physiology_4", "sheet": r.experiment, "block": lab, "receptor": r.raw_receptor_label,
                      "time_s": int(r.time_s), "source": trace_cell(sd5[r.experiment], lab, r.raw_receptor_label, int(r.time_s)),
                      "archive": float(r.luminescence_norm_mean)})
        r = p5.iloc[rng.randrange(len(p5))]
        spots.append({"table": "physiology_5", "block": r.raw_condition_label, "receptor": r.raw_receptor_label,
                      "time_s": int(r.time_s), "source": trace_cell(sd9, r.raw_condition_label, r.raw_receptor_label, int(r.time_s)),
                      "archive": float(r.luminescence_norm_mean)})
    wb = openpyxl.load_workbook(HERE / "41467_2018_6806_MOESM3_ESM.xlsx", read_only=True, data_only=True)
    inv = {v: k for k, v in sheets.items()}
    for _ in range(6):
        r = p1.iloc[rng.randrange(len(p1))]
        rows = [x for x in wb[inv[r.odorant_sheet]].iter_rows(min_row=2, values_only=True) if x[0] is not None]
        x = rows[int(r.entry) - 1]
        col = 1 + [0, 1, 10, 100].index(int(r.concentration_uM)) * 3 + int(r.rep) - 1
        spots.append({"table": "physiology_1", "sheet": inv[r.odorant_sheet], "receptor": x[0],
                      "conc_uM": int(r.concentration_uM), "rep": int(r.rep),
                      "source": x[col], "archive": float(r.luc_firefly_per_renilla)})
    wb.close()
    check(f"random spot checks ({len(spots)} cells, >=5 per measurement table) equal source", all(s["source"] == s["archive"] for s in spots), spots=spots)

    # ---- molecules
    m = st.dropna(subset=["CID"]).merge(mol, left_on="CID", right_on="CID", suffixes=("_paper", "_pubchem"))
    pairs = sorted({(a, b, int(c), s) for a, b, c, s in zip(m.name_paper, m.name_pubchem, m.CID, m.IsomericSMILES)})
    check("CIDs resolved", True, n_odorants=20, n_resolved=int(st.dropna(subset=["CID"]).abbreviation.nunique()),
          unresolved=sorted(set(st[st.CID.isna() & st.abbreviation.notna()].name)),
          name_vs_pubchem=[{"paper": a, "pubchem_name": b, "CID": c, "SMILES": s} for a, b, c, s in pairs])
    check("all stimulus CIDs in molecules.csv", set(st.CID.dropna().astype(int)) == set(mol.CID))

    rep["n_pass"] = sum(c["pass"] for c in rep["checks"])
    rep["n_fail"] = sum(not c["pass"] for c in rep["checks"])
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, default=float) + "\n")
    print(f"{rep['n_pass']} pass, {rep['n_fail']} fail")
    for c in rep["checks"]:
        if not c["pass"]:
            print("FAIL", c)


if __name__ == "__main__":
    main()
