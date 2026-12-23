#!/usr/bin/env python
"""QC for arya_2015 (STANDARDS §13): writes qc_report.json. Run after main.py; offline.

Re-reads the raw xlsx independently of main.py (pandas, positional cells) and checks counts
against the paper, random rows against the raw tables, value ranges, and the CIDs.
"""
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
S1 = "supp_bjv001_Table_S1._Mean_response_scores_of_186_DGRP_lines_to_14_odorants_TFCM_Edits.xlsx"
S6 = ("supp_bjv001_Table_S6._Effects_of_disruption_of_genetic_network_components_on_olfactory_"
      "discrimination_TFCM_edits_10_23_14.xlsx")


def main():
    rng = random.Random(2015)
    stim = pd.read_csv(HERE / "stimuli.csv", index_col="Stimulus")
    mol = pd.read_csv(HERE / "molecules.csv", index_col="CID")
    subj = pd.read_csv(HERE / "subjects.csv", index_col="Subject", keep_default_na=False)
    rt = dict(float_precision="round_trip")  # exact float parsing for equality checks
    b1 = pd.read_csv(HERE / "behavior_1.csv", **rt)
    b2 = pd.read_csv(HERE / "behavior_2.csv", **rt)
    cache = json.loads((HERE / "cids_cache.json").read_text())
    checks = []

    def check(name, ok, **detail):
        checks.append(dict(check=name, passed=bool(ok), **detail))

    # --- counts vs paper -------------------------------------------------------------------
    n_lines = b1["Subject"].nunique()
    check("n_stimuli", len(stim) == 14, paper="14 odorants (Abstract)", archive=len(stim))
    check("n_dgrp_lines", n_lines == 186, paper="186 DGRP lines (Abstract)", archive=n_lines)
    check("behavior_1_rows", len(b1) == 186 * 14 * 2, expected="186 lines x 14 odorants x 2 sexes = 5208",
          archive=len(b1))
    n_missing = int(b1["response_score_0_5"].isna().sum())
    check("behavior_1_missing", n_missing == 2, archive=n_missing,
          note="Table S1 has '.' for DGRP_319 acetophenone (male, female)",
          rows=b1[b1["response_score_0_5"].isna()][["Stimulus", "Subject", "sex"]].to_dict("records"))
    flies = 186 * 14 * 2 * 10 * 5
    check("n_flies_implied", flies == 260400,
          paper="260400 flies (Abstract); 5 flies/replicate, 10 replicates/sex (Methods)",
          archive=f"186 x 14 x 2 x 10 x 5 = {flies}")
    s6 = subj[subj["source_table"].str.startswith("S6")]
    by_panel = s6.groupby("source_table").size().to_dict()
    check("s6_genotypes", by_panel == {"S6A": 14, "S6B": 16, "S6C": 6},
          paper="13 Mi{ET1} lines + co-isogenic control; 7 UAS-RNAi x {repo,elav}-GAL4 + 2 controls; "
                "2 UAS-RNAi x {OK107,c739}-GAL4 + 2 controls (Methods)", archive=by_panel)
    name = stim["name"].to_dict()
    b2p = b2.merge(subj[["source_table"]], left_on="Subject", right_index=True)
    odors = {p: sorted(name[s] for s in g["Stimulus"].unique()) for p, g in b2p.groupby("source_table")}
    paper_odors = {
        "S6A": sorted(["1-hexanol", "2-heptanone", "acetophenone", "citral", "d-carvone", "ethyl acetate",
                       "helional", "hexanal"]),
        "S6B": sorted(["1-hexanol", "2-heptanone", "acetophenone", "citral", "ethyl acetate", "hexanal"]),
        "S6C": sorted(["2-phenyl ethyl alcohol", "acetophenone", "benzaldehyde", "citral", "eugenol",
                       "l-carvone", "methyl salicylate"]),
    }
    check("s6_odorants_per_panel", odors == paper_odors, paper="odorant lists in Methods (Functional validation)",
          archive=odors)
    check("behavior_2_rows", len(b2) == 14 * 8 * 2 + 16 * 6 * 2 + 6 * 7 * 2,
          expected="14x8x2 + 16x6x2 + 6x7x2 = 500", archive=len(b2))

    # --- ranges ----------------------------------------------------------------------------
    for col, df in (("response_score_0_5", b1), ("response_score_0_5_mean", b2)):
        v = df[col].dropna()
        check(f"range_{col}", v.between(0, 5).all(), scale="0-5 flies (5 flies per vial)",
              min=float(v.min()), max=float(v.max()))
    se = b2["response_score_0_5_se"]
    check("range_se", se.notna().all() and (se > 0).all() and (se < 1).all(), min=float(se.min()), max=float(se.max()))
    check("no_duplicate_keys", not b1.duplicated(["Stimulus", "Subject", "sex"]).any()
          and not b2.duplicated(["Stimulus", "Subject", "sex"]).any())

    # --- spot checks against raw (independent positional read) --------------------------
    r1 = pd.read_excel(HERE / S1, header=None)
    s1_rows = {str(r1.iat[i, 0]).strip(): i for i in range(7, len(r1)) if isinstance(r1.iat[i, 0], str)}
    spots = []
    for idx in sorted(rng.sample(range(len(b1)), 8)):
        row = b1.iloc[idx]
        col = 1 + 2 * (int(row["Stimulus"]) - 1) + (0 if row["sex"] == "male" else 1)
        raw = r1.iat[s1_rows[row["Subject"]], col]
        raw = None if raw == "." else float(raw)
        arch = None if pd.isna(row["response_score_0_5"]) else float(row["response_score_0_5"])
        spots.append(dict(table="behavior_1", Stimulus=int(row["Stimulus"]), Subject=row["Subject"], sex=row["sex"],
                          raw_cell=f"row {s1_rows[row['Subject']] + 1}, col {col + 1}", raw=raw, archive=arch,
                          match=raw == arch))
    # fixed spot: first data row of Table S1
    spots.append(dict(table="behavior_1", note="Table S1 DGRP_101 hexanal male (cell B8) = 3.24", raw=3.24,
                      archive=float(b1.query("Subject=='DGRP_101' and Stimulus==1 and sex=='male'")
                                    ["response_score_0_5"].iloc[0]),
                      match=float(b1.query("Subject=='DGRP_101' and Stimulus==1 and sex=='male'")
                                  ["response_score_0_5"].iloc[0]) == 3.24))
    r6 = pd.read_excel(HERE / S6, header=None)
    s6_pos, panel_odor = {}, {}
    for i in range(len(r6)):
        a = r6.iat[i, 0]
        if not isinstance(a, str):
            continue
        if a.strip() in ("(A)", "(B)", "(C)"):
            panel_odor = {str(r6.iat[i, c]).strip().lower(): c for c in range(1, r6.shape[1])
                          if isinstance(r6.iat[i, c], str)}
        elif a.strip() != "Genotype":
            s6_pos[a.strip()] = (i, dict(panel_odor))
    for idx in sorted(rng.sample(range(len(b2)), 8)):
        row = b2.iloc[idx]
        i, po = s6_pos[row["Subject"]]
        c = po[name[int(row["Stimulus"])]] + (0 if row["sex"] == "male" else 2)
        raw_m, raw_se = float(r6.iat[i, c]), float(r6.iat[i, c + 1])
        spots.append(dict(table="behavior_2", Stimulus=int(row["Stimulus"]), Subject=row["Subject"], sex=row["sex"],
                          raw_mean=raw_m, raw_se=raw_se, archive_mean=float(row["response_score_0_5_mean"]),
                          archive_se=float(row["response_score_0_5_se"]),
                          match=bool(raw_m == row["response_score_0_5_mean"] and raw_se == row["response_score_0_5_se"])))
    check("spot_checks_raw", all(s["match"] for s in spots), n=len(spots), rows=spots)

    # --- CIDs ------------------------------------------------------------------------------
    cid_rows = []
    xc = cache["crosscheck_cas_not_from_source"]
    for s, r in stim.iterrows():
        cid = int(r["CID"])
        cas = xc[r["name"]]
        cid_rows.append(dict(Stimulus=int(s), name=r["name"], CID=cid, pubchem_name=mol.loc[cid, "name"],
                             IUPACName=mol.loc[cid, "IUPACName"], IsomericSMILES=mol.loc[cid, "IsomericSMILES"],
                             cas_crosscheck=cas["cas"], cas_cids=cas["cids"], cas_agrees=cas["cids"] == [cid]))
    check("cids_all_resolved", stim["CID"].notna().all(), unresolved=int(stim["CID"].isna().sum()))
    check("cid_cas_crosscheck", all(r["cas_agrees"] for r in cid_rows),
          note="CAS numbers are not in the source; used only to cross-check the name-derived CIDs", rows=cid_rows)
    check("molecules_match_stimuli", sorted(mol.index) == sorted(stim["CID"].dropna().astype(int).unique()))

    report = dict(archive="arya_2015", all_passed=all(c["passed"] for c in checks), checks=checks)
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
    for c in checks:
        print(("PASS" if c["passed"] else "FAIL"), c["check"])


if __name__ == "__main__":
    main()
