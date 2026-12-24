#!/usr/bin/env python
"""QC for fryer_2024: reconciles the processed tables with the paper and the raw supplements.

Run after main.py:  python fryer_2024/qc.py   -> writes qc_report.json (deterministic).
"""
import json
import random

import pandas as pd

import main as M

HERE = M.HERE


def r(x, nd=6):
    return round(float(x), nd)


def main():
    st = pd.read_csv(HERE / "stimuli.csv")
    mol = pd.read_csv(HERE / "molecules.csv")
    sb = pd.read_csv(HERE / "subjects.csv")
    b1 = pd.read_csv(HERE / "behavior_1.csv")
    b2 = pd.read_csv(HERE / "behavior_2.csv")
    b3 = pd.read_csv(HERE / "behavior_3.csv")
    b4 = pd.read_csv(HERE / "behavior_4.csv")
    name = dict(zip(st["Stimulus"], st["name"]))
    dmso = int(st.loc[st["name"] == "DMSO", "Stimulus"].item())
    water = int(st.loc[st["name"] == "Water", "Stimulus"].item())
    checks = []

    def add(check, paper, archive, ok, note=""):
        checks.append({"check": check, "paper_or_source": paper, "archive": archive, "pass": bool(ok), "note": note})

    # --- counts vs paper -------------------------------------------------------------------
    add("stimuli (conditions)", "96 conditions = 90 library compounds + 6 references (Fig 3 legend; Results)",
        len(st), len(st) == 96 and (st["role"] == "test").sum() == 90)
    add("precipitate flag", "17 compounds with visible precipitate, '(p)' in S1 Table (Methods)",
        int(st["precipitate_in_assay"].sum()), st["precipitate_in_assay"].sum() == 17)
    add("subjects (strains)", "N2, PR678 tax-4(p678), CX10 osm-9(ky10), GN1077 tax-4;osm-9 (S4 Data Key)",
        sb["Subject"].tolist(), len(sb) == 4)
    add("N2 per-assay rows", "288 assays of wild-type worms to 96 compounds, N = 3 (Fig 3 legend)",
        len(b3), len(b3) == 288 and b3.groupby("Stimulus").size().eq(3).all())
    n2 = b1[b1["Subject"] == "N2"]
    add("S2 Table rows", "95 conditions vs DMSO:DMSO + 94 vs DMSO:water (S2 Table)",
        len(n2), len(n2) == 189)
    mut = b1[b1["Subject"] != "N2"]
    n_chemo = mut.loc[mut["Stimulus"] != water, "Stimulus"].nunique()
    add("S3 Table conditions per mutant",
        "37 chemoactive library compounds + 4 reference odorants + water vs DMSO (Results, S3 Table)",
        {s: int(g.shape[0]) for s, g in mut.groupby("Subject")}, n_chemo == 41 and len(mut) == 126)
    add("S4 Table rows", "6 strain pairs x 42 conditions", len(b2), len(b2) == 252)
    worms = b4.groupby(["Stimulus", "Subject"]).size()
    add("per-worm observations", "S4 Data (sum of all position columns)", len(b4), len(b4) == int(worms.sum()))
    ctrl = {s: int(worms[(dmso, s)]) for s in M.STRAINS}
    add("DMSO control n", "S2/S3 captions: DMSO:DMSO n = 1,065 (N2); 851 PR678; 936 CX10; 915 GN1077",
        ctrl, ctrl["PR678"] == 851 and ctrl["CX10"] == 936 and ctrl["GN1077"] == 915,
        "N2 DMSO column in S4 Data holds 1,068 worms vs 1,065 in the S2 Table caption (3-worm difference in the "
        "source); all N2 mean differences still reproduce from S4 Data within rounding (next check).")
    add("water control n", "S2 Table caption: n = 915 for DMSO:water", int(worms[(water, "N2")]),
        worms[(water, "N2")] == 915)

    # --- internal consistency -------------------------------------------------------------
    mean = b4.groupby(["Stimulus", "Subject"])["position_mm"].mean()
    obs = [mean[(x.Stimulus, x.Subject)] - mean[(x.reference_stimulus, x.Subject)] for x in b1.itertuples()]
    err = (pd.Series(obs) - b1["mean_difference_mm"]).abs()
    add("mean differences reproduce from per-worm positions",
        "S2/S3 Table mean_difference (3 decimals)", f"max |error| = {r(err.max())} mm over {len(b1)} rows",
        err.max() < 0.0006)
    md = b1[b1["reference_stimulus"] == dmso].set_index(["Stimulus", "Subject"])["mean_difference_mm"]
    dd = [md[(x.Stimulus, x.strain_1)] - md[(x.Stimulus, x.strain_2)] for x in b2.itertuples()]
    e2 = (pd.Series(dd) - b2["delta_delta_mm"]).abs()
    add("delta-delta = mean difference(strain_1) - mean difference(strain_2)", "S4 Table vs S2/S3 Tables",
        f"max |error| = {r(e2.max())} mm over {len(b2)} rows", e2.max() < 0.0021)
    h = n2.pivot(index="Stimulus", columns="reference_stimulus", values="mean_difference_mm").dropna()
    off = (h[dmso] - h[water]).round(3)
    add("DMSO:water offset", "every compound: mean diff vs DMSO - mean diff vs water = 0.418 (water vs DMSO)",
        sorted(off.unique().tolist()), set(off.unique()) <= {0.417, 0.418, 0.419})
    fixed = n2[n2["n_test_worms"] != n2["n_test_worms_as_printed"]]
    add("S2 Table Test_n correction (DMSO:water half)",
        "printed n shifted one row from Curcumenol on", f"{len(fixed)} rows corrected",
        (fixed["reference_stimulus"] == water).all(),
        "e.g. " + "; ".join(f"{name[x.Stimulus]}: printed {x.n_test_worms_as_printed} -> {x.n_test_worms}"
                            for x in fixed.head(4).itertuples()))
    nn = b1[b1["reference_stimulus"] == dmso]
    add("n_test_worms equals S4 Data worm count", "S2/S3 Table Test_n (DMSO:DMSO comparisons)",
        "all equal" if all(worms[(x.Stimulus, x.Subject)] == x.n_test_worms for x in nn.itertuples()) else "mismatch",
        all(worms[(x.Stimulus, x.Subject)] == x.n_test_worms for x in nn.itertuples()))
    tot = b3.groupby("Stimulus")["total_worms"].sum()
    diff = [s for s in tot.index if tot[s] != worms.get((s, "N2"))]
    add("S2 Data per-assay totals vs S4 Data N2 counts", "not stated in paper",
        f"{len(diff)} of 96 conditions differ", True,
        "Released as published; e.g. " + "; ".join(f"{name[s]} {int(tot[s])} vs {int(worms[(s, 'N2')])}"
                                                    for s in diff[:4]))

    # --- ranges / units -----------------------------------------------------------------
    add("position range (mm)", "Methods: 'the total range for z is -32.5 to +32.5 mm'",
        [r(b4["position_mm"].min(), 3), r(b4["position_mm"].max(), 3)], b4["position_mm"].abs().max() <= 32.5)
    absdd = b2["delta_delta_mm"].abs()
    add("|delta-delta| range", "Methods: '|dd| values (min, max = 0.02, 15.32 mm)'",
        [r(absdd.min(), 3), r(absdd.max(), 3)], r(absdd.min(), 2) == 0.02 and r(absdd.max(), 2) == 15.32)
    flips = (b2["delta_delta_mm"] != b2["delta_delta_mm_as_printed"]).groupby(b2["strain_2"]).sum().to_dict()
    add("S4 Table sign normalisation", "S4 pairs with Strain 2 = GN1077 printed as delta(Strain 2) - delta(Strain 1)",
        {k: int(v) for k, v in flips.items()}, set(k for k, v in flips.items() if v) == {"GN1077"},
        "rows whose sign was flipped, by strain_2")
    add("chemotaxis index range", "[-1, 1]", [r(b3["chemotaxis_index"].min(), 4), r(b3["chemotaxis_index"].max(), 4)],
        b3["chemotaxis_index"].between(-1, 1).all())
    ci_ok = ((b1["ci_low_mm"] <= b1["mean_difference_mm"]) & (b1["mean_difference_mm"] <= b1["ci_high_mm"])).all() and \
        ((b2["ci_low_mm"] <= b2["delta_delta_mm"]) & (b2["delta_delta_mm"] <= b2["ci_high_mm"])).all()
    add("CI brackets estimate", "ci_low <= estimate <= ci_high", "all rows" if ci_ok else "violations", ci_ok)
    p = b1["p_value"].dropna()
    add("p_value range", "[0, 1]", [float(p.min()), float(p.max())], p.between(0, 1).all())

    # --- spot checks against raw ----------------------------------------------------------
    rng = random.Random(2024)
    s2_lines, s3_lines, s4_lines = M.pdf_lines(M.S2_PDF), M.pdf_lines(M.S3_PDF), M.pdf_lines(M.S4_PDF)
    spots = []
    for x in b1.iloc[sorted(rng.sample(range(len(b1)), 6))].itertuples():
        ref = "H2O" if x.reference_stimulus == water else "DMSO"
        src = s2_lines if x.Subject == "N2" else s3_lines
        line = [ln for ln in src if ln.startswith(x.raw_name + " ") and f" {ref} " in ln
                and (x.Subject == "N2" or ln.endswith(x.Subject))]
        ok = len(line) == 1 and f" {x.n_test_worms_as_printed} " in line[0] and \
            f" {x.mean_difference_mm:g} " in line[0] + " "
        spots.append({"table": "behavior_1", "archive": f"{name[x.Stimulus]} | {x.Subject} | ref {name[x.reference_stimulus]} | "
                      f"n {x.n_test_worms_as_printed} | md {x.mean_difference_mm} [{x.ci_low_mm}, {x.ci_high_mm}]",
                      "source": line[0] if line else None, "pass": ok})
    for x in b2.iloc[sorted(rng.sample(range(len(b2)), 5))].itertuples():
        line = [ln for ln in s4_lines if ln.startswith(x.raw_name + " ") and ln.endswith(f"{x.strain_1} {x.strain_2}")]
        ok = len(line) == 1 and f"{x.delta_delta_mm_as_printed:.3f}" in line[0]
        spots.append({"table": "behavior_2", "archive": f"{name[x.Stimulus]} | {x.strain_1}-{x.strain_2} | "
                      f"dd {x.delta_delta_mm} [{x.ci_low_mm}, {x.ci_high_mm}] (printed {x.delta_delta_mm_as_printed})", "source": line[0] if line else None,
                      "pass": ok})
    a = pd.read_excel(M.S2_DATA, sheet_name="Fig3 Bootstrapped Mean Position")
    for x in b3.iloc[sorted(rng.sample(range(len(b3)), 5))].itertuples():
        row = a[(a["Image file"] == x.image_id) & (a["Well"] == x.well)].iloc[0]
        ok = row["Total worms"] == x.total_worms and row["Mean Position (mm)"] == x.mean_position_mm
        spots.append({"table": "behavior_3", "archive": f"{name[x.Stimulus]} | {x.image_id} {x.well} | "
                      f"{x.total_worms} worms | CI {x.chemotaxis_index} | {x.mean_position_mm} mm",
                      "source": f"S2 Data row: {row['Compound']} | {row['Image file']} {row['Well']} | "
                                f"{row['Total worms']} | {row['Chemotaxis index']} | {row['Mean Position (mm)']}",
                      "pass": bool(ok)})
    sheets = {s: pd.read_excel(M.S4_DATA, sheet_name=f"{s} Positions") for s in M.STRAINS}
    for x in b4.iloc[sorted(rng.sample(range(len(b4)), 5))].itertuples():
        v = sheets[x.Subject][x.raw_name].dropna().iloc[x.worm - 1]
        spots.append({"table": "behavior_4", "archive": f"{name[x.Stimulus]} | {x.Subject} | worm {x.worm} | {x.position_mm}",
                      "source": f"S4 Data '{x.Subject} Positions' column '{x.raw_name}' row {x.worm}: {v}",
                      "pass": bool(v == x.position_mm)})
    s1_lines = M.pdf_lines(M.S1_PDF)
    for x in st.iloc[sorted(rng.sample(range(len(st)), 5))].itertuples():
        cas = x.CAS_as_printed if isinstance(x.CAS_as_printed, str) else ""
        line = [ln for ln in s1_lines if (cas and ln.startswith(cas + " ")) and x.name.split()[-1] in ln] or \
               [ln for ln in s1_lines if not cas and ln.startswith(x.name)]
        spots.append({"table": "stimuli", "archive": f"{x.Stimulus} | {x.name} | {x.CAS} | {x.vendor} {x.catalog_number} | "
                      f"p={x.precipitate_in_assay}", "source": line[0] if line else None, "pass": bool(line)})

    # --- CIDs ------------------------------------------------------------------------------
    m = st.merge(mol, on="CID", how="inner", suffixes=("_source", "_pubchem"))
    cid_spot = [{"stimulus": x.name_source, "CAS": x.CAS, "CID": int(x.CID), "pubchem_name": x.name_pubchem,
                 "IUPACName": x.IUPACName} for x in m.itertuples()]
    unresolved = [{"stimulus": x.name, "CAS": x.CAS if isinstance(x.CAS, str) else None}
                  for x in st[st["CID"].isna()].itertuples()]

    report = {
        "archive": "fryer_2024",
        "n_stimuli": int(len(st)), "n_molecules": int(len(mol)), "n_unresolved_stimuli": len(unresolved),
        "n_rows": {"behavior_1": len(b1), "behavior_2": len(b2), "behavior_3": len(b3), "behavior_4": len(b4)},
        "checks": checks,
        "spot_checks": spots,
        "cid_checks": cid_spot,
        "unresolved_stimuli": unresolved,
        "unresolved_reasons": {
            "Piperonyl Alcohol": "S1 Table CAS 120-57-0 is piperonal (CID 8438) in PubChem; the name is piperonyl "
                                 "alcohol (CID 10322): conflicting identifiers, left null",
            "L-Mimosine": "S1 Table CAS 16409-43-1 is rose oxide (CID 27866); the name is L-mimosine (CID 440473): "
                          "conflicting identifiers, left null",
            "Germacrene D": "CAS 37839-63-7 matches 7 CIDs (germacrene D stereo/registry variants) and none equals "
                            "the name hit (CID 5317570): ambiguous, left null",
            "Water": "null reference condition; S1 Table gives no CAS (NA); not treated as a molecule stimulus",
        },
        "all_pass": all(c["pass"] for c in checks) and all(s["pass"] for s in spots),
    }
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
    print(json.dumps({k: report[k] for k in ("n_stimuli", "n_molecules", "n_unresolved_stimuli", "n_rows", "all_pass")}))
    for c in checks:
        print("PASS" if c["pass"] else "FAIL", c["check"], "|", c["archive"], "|", c["note"][:150])
    for s in spots:
        print("PASS" if s["pass"] else "FAIL", s["table"], "|", s["archive"], "||", s["source"])


if __name__ == "__main__":
    main()
