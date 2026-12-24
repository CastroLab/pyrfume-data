#!/usr/bin/env python
"""QC for fonollosa_2016: reconcile counts with UCI #361 / the paper and re-derive random values
straight from the raw zip with an independent (float, pandas) parser. Writes qc_report.json.

Run after main.py:  python qc.py   (raw zip from $FONOLLOSA_2016_RAW_DIR, default this directory)
"""
import io
import json
import os
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = Path(os.environ.get("FONOLLOSA_2016_RAW_DIR", HERE)) / "uci361_twin_gas_sensor_arrays.zip"
checks = []


def check(name, expected, observed, ok=None, source=""):
    ok = bool(expected == observed) if ok is None else bool(ok)
    checks.append(dict(check=name, expected=expected, observed=observed, passed=ok, source=source))


def raw_trial(z, trial):
    df = pd.read_csv(io.BytesIO(z.read(f"data1/{trial}.txt")), sep=r"\s+", header=None)
    return df[0].to_numpy(), df.iloc[:, 1:].to_numpy()


def main():
    rd = lambda f: pd.read_csv(HERE / f, keep_default_na=False, na_values=[""])
    mol, st, sb, tr, p1, p2 = (rd(f) for f in ["molecules.csv", "stimuli.csv", "subjects.csv",
                                               "trials.csv", "physiology_1.csv", "physiology_2.csv"])
    uci = "https://archive.ics.uci.edu/dataset/361/twin+gas+sensor+arrays"
    check("n_trials (UCI '# Instances')", 640, len(tr), source=uci + " (# Instances: 640)")
    check("n_trials (paper: 640 measurements over 22 days)", 640,
          int(sum(len(d.split(";")) for d in sb.drop_duplicates("board")["board_test_days"]) * 40),
          source="paper Sec. 2.3 / Table 3: 16 unit-days x 40 conditions")
    check("trials per board (4,4,4,2,2 test days x 40)", {"1": 160, "2": 160, "3": 160, "4": 80, "5": 80},
          {str(k): int(v) for k, v in tr["board"].value_counts().sort_index().items()}, source=uci)
    check("n_stimuli (4 gases x 10 levels)", 40, len(st), source=uci)
    check("trials per stimulus = 16 (every condition once per unit-day)", [16],
          sorted(set(tr["Stimulus"].value_counts().tolist())), source="paper Sec. 2.3")
    check("n_subjects (5 units x 8 sensors)", 40, len(sb), source=uci)
    check("physiology_1 rows = trials x 8", 5120, len(p1))
    check("physiology_2 rows = trials x 600 s", 384000, len(p2))
    check("concentrations ethanol/ethylene ppm", [12.5 * i for i in range(1, 11)],
          sorted(st.loc[st.source_gas_code == "Ea", "concentration_ppmv"].tolist()), source=uci)
    check("concentrations CO/methane ppm", [25.0 * i for i in range(1, 11)],
          sorted(st.loc[st.source_gas_code == "CO", "concentration_ppmv"].tolist()), source=uci)
    check("UCI example B1_GEa_F040_R2 = ethanol 50 ppm", ["ethanol", 50.0],
          st.set_index("Stimulus").loc["GEa_F040", ["name", "concentration_ppmv"]].tolist(), source=uci)
    exp_cids = {"ethanol": 702, "methane": 297, "carbon monoxide": 281, "ethylene": 6325}
    check("CIDs (name -> PubChem)", exp_cids, dict(zip(st.name, st.CID.astype(int))),
          source="PubChem: ethanol CCO 702, methane C 297, carbon monoxide [C-]#[O+] 281, ethylene C=C 6325")
    check("molecules.csv SMILES", {702: "CCO", 297: "C", 281: "[C-]#[O+]", 6325: "C=C"},
          dict(zip(mol.CID, mol.IsomericSMILES)))
    check("unit 5 methane trials flagged as discarded by paper", 20,
          int(tr.paper_excluded_corrupted.sum()), source="paper Sec. 4.3")
    num = p1[["R0_baseline_kOhm", "Rss_exposure_kOhm", "Rmin_exposure_kOhm", "Rend_kOhm"]]
    check("all resistances > 0 and finite", True, bool(np.isfinite(num).all().all() and (num > 0).all().all()))
    check("Rmin_exposure <= Rss_exposure", True, bool((p1.Rmin_exposure_kOhm <= p1.Rss_exposure_kOhm + 1e-9).all()))
    hi = p1[p1.Stimulus.str.endswith("F100")]
    frac = float((hi.Rss_over_R0 < 1).mean())
    check("reducing gases lower MOX resistance: fraction of top-level rows with Rss/R0 < 1", ">= 0.9",
          round(frac, 4), ok=frac >= 0.9)
    # independent re-derivation from raw
    rng = np.random.default_rng(361)
    z = zipfile.ZipFile(RAW)
    bad = []
    for i in rng.choice(len(p1), 12, replace=False):
        r = p1.iloc[i]
        t, R = raw_trial(z, r.Trial)
        y = R[:, r.channel]
        ref = dict(R0_baseline_kOhm=y[(t >= 0) & (t < 50)].mean(), Rss_exposure_kOhm=y[(t >= 140) & (t < 150)].mean(),
                   Rmin_exposure_kOhm=y[(t >= 50) & (t < 150)].min(), Rend_kOhm=y[(t >= 590) & (t < 600)].mean())
        for k, v in ref.items():
            if abs(v - r[k]) > 6e-5:
                bad.append((r.Trial, int(r.channel), k, float(v), float(r[k])))
    check("12 random physiology_1 rows re-derived from raw (4 features each, tol 6e-5 kOhm)", [], bad)
    bad = []
    for i in rng.choice(len(p2), 12, replace=False):
        r = p2.iloc[i]
        t, R = raw_trial(z, r.Trial)
        m = (t >= r.time_s) & (t < r.time_s + 1)
        if int(m.sum()) != r.n_samples:
            bad.append((r.Trial, int(r.time_s), "n", int(m.sum()), int(r.n_samples)))
        for ch in range(8):
            v = R[m, ch].mean()
            if abs(v - r[f"R_kOhm_ch{ch}"]) > 6e-4:
                bad.append((r.Trial, int(r.time_s), ch, float(v), float(r[f"R_kOhm_ch{ch}"])))
    check("12 random physiology_2 rows (8 channels each) re-derived from raw (tol 6e-4)", [], bad)
    bad = []
    for i in rng.choice(len(tr), 6, replace=False):
        r = tr.iloc[i]
        t, R = raw_trial(z, r.Trial)
        if len(t) != r.n_samples:
            bad.append((r.Trial, len(t), int(r.n_samples)))
    check("6 random trials: n_samples equals raw line count", [], bad)
    report = dict(archive="fonollosa_2016", n_checks=len(checks),
                  n_passed=sum(c["passed"] for c in checks), checks=checks)
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    for c in checks:
        print("PASS" if c["passed"] else "FAIL", c["check"], "" if c["passed"] else (c["expected"], c["observed"]))


if __name__ == "__main__":
    main()
