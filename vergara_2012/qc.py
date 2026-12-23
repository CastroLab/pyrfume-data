#!/usr/bin/env python
"""QC for vergara_2012: reconciles processed tables with the raw zip and the published counts.

Writes qc_report.json. Run after main.py. Deterministic (fixed random seed for spot checks).
"""
import json
import sys
import random
import zipfile
from pathlib import Path

import pandas as pd

sys.dont_write_bytecode = True  # keep the archive directory free of __pycache__
import main as M  # noqa: E402

HERE = Path(__file__).resolve().parent

# Fonollosa et al. 2015 (Data in Brief 3:85-89) Table 2 / UCI #270 page, as printed, columns headed
# "Ethanol, Ethylene, Ammonia, Acetaldehyde, Acetone, Toluene".
PUBLISHED_TABLE2 = {
    1: [83, 30, 70, 98, 90, 74], 2: [100, 109, 532, 334, 164, 5], 3: [216, 240, 275, 490, 365, 0],
    4: [12, 30, 12, 43, 64, 0], 5: [20, 46, 63, 40, 28, 0], 6: [110, 29, 606, 574, 514, 467],
    7: [360, 744, 630, 662, 649, 568], 8: [40, 33, 143, 30, 30, 18], 9: [100, 75, 78, 55, 61, 101],
    10: [600, 600, 600, 600, 600, 600],
}
# Published per-gas concentration ranges, ppmv (UCI #270; Fonollosa et al. 2015 Table 1).
PUBLISHED_RANGES = {"Ammonia": (50, 1000), "Acetaldehyde": (5, 500), "Acetone": (12, 1000),
                    "Ethylene": (10, 300), "Ethanol": (10, 600), "Toluene": (10, 100)}
TABLE_HEADER_ORDER = ["Ethanol", "Ethylene", "Ammonia", "Acetaldehyde", "Acetone", "Toluene"]


def main():
    checks = []

    def check(name, expected, observed, ok=None, note=""):
        ok = (expected == observed) if ok is None else ok
        checks.append({"check": name, "expected": expected, "observed": observed, "pass": bool(ok), "note": note})

    stim = pd.read_csv(HERE / "stimuli.csv", index_col=0)
    subj = pd.read_csv(HERE / "subjects.csv", index_col=0)
    mol = pd.read_csv(HERE / "molecules.csv", index_col=0)
    phys = pd.read_csv(HERE / "physiology_1.csv")
    bat = pd.read_csv(HERE / "batches.csv", index_col=0)

    check("n_measurements (UCI: 13910)", 13910, int(phys["measurement"].nunique()))
    check("n_rows physiology_1 = 13910 x 16", 13910 * 16, len(phys))
    check("n_sensors (UCI: 16)", 16, len(subj))
    check("sensor models 4 of each (Fonollosa 2015)", {"TGS2600": 4, "TGS2602": 4, "TGS2610": 4, "TGS2620": 4},
          subj["sensor_model"].value_counts().sort_index().to_dict())
    check("n_gases (UCI: 6)", 6, int(stim["CID"].nunique()))
    check("n_molecules", 6, len(mol))
    check("n_stimuli (gas x concentration pairs)", 233, len(stim),
          note="not stated by source; derived from distinct (class, ppmv) pairs")
    check("features finite / no missing", 0, int(phys[M.FEATURES].isna().sum().sum()))
    check("each measurement has 16 sensors", True, bool((phys.groupby("measurement").size() == 16).all()))
    check("n uci_2013_corrected lines (UCI: last 120 lines of batch10)", 120,
          int(phys.loc[phys["uci_2013_corrected"], "measurement"].nunique()))

    # Per-batch counts: as printed vs files, under the documented class-code legend.
    obs = {b: [int(bat.loc[b, f"n_{g.lower()}"]) for g in TABLE_HEADER_ORDER] for b in bat.index}
    check("per-batch gas counts match Table 2 under printed column headers", PUBLISHED_TABLE2, obs,
          note="FAILS as expected: the printed headers are inconsistent with the UCI class-code legend")
    alt = ["Ammonia", "Acetaldehyde", "Acetone", "Ethylene", "Ethanol", "Toluene"]
    obs_alt = {b: [int(bat.loc[b, f"n_{g.lower()}"]) for g in alt] for b in bat.index}
    check("per-batch counts match Table 2 if its columns are read as Ammonia, Acetaldehyde, Acetone, "
          "Ethylene, Ethanol, Toluene", PUBLISHED_TABLE2, obs_alt)
    check("batch totals", {b: sum(v) for b, v in PUBLISHED_TABLE2.items()},
          {int(b): int(n) for b, n in bat["n_measurements"].items()})

    # Concentration ranges under the legend vs. under the Table-2-header reading.
    recs = M.read_raw()
    legend = M.CLASSES
    table = {1: "Acetone", 2: "Acetaldehyde", 3: "Ethanol", 4: "Ethylene", 5: "Ammonia", 6: "Toluene"}

    def n_out(mapping):
        return sum(1 for r in recs if not PUBLISHED_RANGES[mapping[r[2]]][0] <= r[3] <= PUBLISHED_RANGES[mapping[r[2]]][1])
    out_l, out_t = n_out(legend), n_out(table)
    check("legend mapping fits published ppmv ranges better than table-header mapping", True, out_l < out_t,
          note=f"out-of-range measurements: legend {out_l}, table-header reading {out_t}")
    per_gas = {}
    for g in PUBLISHED_RANGES:
        v = stim.loc[stim["name"] == g.lower(), "concentration_ppmv"]
        per_gas[g] = {"published": list(PUBLISHED_RANGES[g]), "archive_min": float(v.min()), "archive_max": float(v.max())}
    check("observed ppmv range per gas (informational)", None, per_gas, ok=True,
          note="Fonollosa 2015: 'a few measurements, mainly in batch 7, appear at lower concentration levels'")

    # Spot checks: 10 random (measurement, sensor) cells re-parsed straight from the raw text.
    rng = random.Random(20121)
    spots, ok_all = [], True
    with zipfile.ZipFile(M.RAW_ZIP) as zf:
        for _ in range(10):
            m = rng.randrange(1, 13911)
            j = rng.randrange(1, 17)
            row = phys[(phys["measurement"] == m) & (phys["Subject"] == j)].iloc[0]
            lines = [ln for ln in zf.read(f"batch{row['batch']}.dat").decode().split("\n") if ln.strip()]
            tok = lines[row["batch_line"] - 1].split()
            code, conc = tok[0].split(";")
            raw_vals = [float(t.split(":")[1]) for t in tok[1 + 8 * (j - 1): 1 + 8 * j]]
            s = stim.loc[row["Stimulus"]]
            ok = (raw_vals == [row[f] for f in M.FEATURES] and int(code) == s["uci_class_code"]
                  and float(conc) == s["concentration_ppmv"])
            ok_all &= ok
            spots.append({"measurement": int(m), "sensor": j, "raw_head": tok[0], "raw_first_feature": tok[1 + 8 * (j - 1)],
                          "archive_gas": s["name"], "archive_ppmv": float(s["concentration_ppmv"]),
                          "archive_delta_R": float(row["delta_R"]), "match": bool(ok)})
    check("10 random cells re-parsed from raw match", True, ok_all)

    # UCI example line: "1;10.000000 1:15596.162100 2:1.868245 3:2.371604 ... 128:-2.654529"
    first = phys[phys["measurement"] == 1]
    s1 = stim.loc[first.iloc[0]["Stimulus"]]
    check("UCI example line = measurement 1 (ethanol, 10 ppmv, feature1=15596.1621, feature128=-2.654529)",
          ["ethanol", 10.0, 15596.1621, -2.654529],
          [s1["name"], float(s1["concentration_ppmv"]), float(first.iloc[0]["delta_R"]),
           float(first[first["Subject"] == 16].iloc[0]["ema_decay_alpha_0p1"])])

    cids = {"ethanol": 702, "ethylene": 6325, "ammonia": 222, "acetaldehyde": 177, "acetone": 180, "toluene": 1140}
    check("CID spot check (all 6) name/structure", cids, {n: int(c) for n, c in zip(mol["name"], mol.index)},
          note="SMILES: N, CC=O, CC(=O)C, C=C, CCO, CC1=CC=CC=C1 verified by eye; CAS cross-check in cids_cache.json")

    report = {"archive": "vergara_2012", "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks),
              "expected_failures": ["per-batch gas counts match Table 2 under printed column headers"],
              "checks": checks, "spot_checks": spots}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True, default=str) + "\n")
    for c in checks:
        print("PASS" if c["pass"] else "FAIL", c["check"], "" if c["pass"] else f"| obs={c['observed']}")


if __name__ == "__main__":
    main()
