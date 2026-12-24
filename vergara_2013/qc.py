#!/usr/bin/env python
"""QC for vergara_2013: reconcile processed tables with the UCI #251 page and Dennler et al. 2022,
and spot-check processed values against the raw zip with an independent parser.

Usage: python qc.py   (needs the processed CSVs and the raw zip at $VERGARA2013_RAW)
Writes qc_report.json. Deterministic (fixed random seed).
"""
import json
import os
import random
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = Path(os.environ.get("VERGARA2013_RAW", Path.home() / ".cache/pyrfume/vergara_2013/uci251.zip"))
checks = []


def js(o):
    """JSON-safe copy: str keys, plain Python scalars."""
    if isinstance(o, dict):
        return {str(k): js(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [js(v) for v in o]
    if isinstance(o, np.generic):
        return o.item()
    return o


def check(name, expected, observed, ok, note=""):
    checks.append({"check": name, "expected": js(expected), "observed": js(observed),
                   "pass": bool(ok), "note": note})


def parse_raw(z, name):
    """Independent parser: pure-Python split, not pandas (main.py uses pandas)."""
    txt = z.read(name).decode("utf-8").replace("\u200e", "")
    rows = [[float(x) for x in ln.split("\t")[:92]] for ln in txt.splitlines() if ln.strip()]
    return np.array(rows)


def main():
    trials = pd.read_csv(HERE / "trials.csv", index_col="Trial")
    stim = pd.read_csv(HERE / "stimuli.csv", index_col="Stimulus")
    subj = pd.read_csv(HERE / "subjects.csv", index_col="Subject")
    mol = pd.read_csv(HERE / "molecules.csv", index_col="CID")
    feats = pd.concat([pd.read_csv(HERE / f"physiology_{i}.csv") for i in range(1, 12)],
                      ignore_index=True)
    ds = pd.concat([pd.read_csv(HERE / f"physiology_{i}.csv") for i in (12, 13)], ignore_index=True)
    valid = trials[trials["valid"]]

    # --- counts vs UCI page
    check("trial files (UCI file list: 18,151 files incl. 1 non-measurement 'batch_execution')",
          18150, len(trials), len(trials) == 18150)
    check("UCI '# Instances' 18000", 18000, len(trials), False,
          "18,150 measurement files: 9 stimuli x 1800 + Butanol_100 1500 + CO_1000 450. "
          "18,000 = 10 gases x 1800; Butanol has no L6 folder (300 short) and CO_1000 is an extra "
          "partial set (450). Expected failure, documented in extra.")
    per_stim = trials.groupby("Stimulus").size().to_dict()
    check("trials per stimulus", "1800 each except Butanol_100 and CO_1000", per_stim,
          all(v == 1800 for k, v in per_stim.items() if k not in ("Butanol_100", "CO_1000")))
    ct = trials.groupby(["Stimulus", "location"]).size().unstack(fill_value=0)
    check("files per stimulus x location (UCI: 300 per location folder)", 300,
          ct.to_dict(orient="index"),
          (ct.drop(index=["Butanol_100", "CO_1000"]) == 300).all().all(),
          "Butanol_100 has no L6 folder; CO_1000 has fewer files (see observed)")
    full = trials.groupby(["Stimulus", "location", "heater_setpoint_V", "fan_setpoint_code"]).size()
    full = full.drop(index=["CO_1000"], level=0)
    check("repetitions per stimulus x location x heater V x fan (Dennler 2022: 20)", 20,
          {str(k): int(v) for k, v in full[full != 20].items()} or "all 20", (full == 20).all())
    check("stimuli", 11, len(stim), len(stim) == 11, "10 analytes; CO at 1000 and 4000 ppmv")
    check("sensors (UCI: 9 modules x 8)", 72, len(subj), len(subj) == 72)
    check("heater set-points (UCI: 4-6 V in 0.5 V steps)", [4.0, 4.5, 5.0, 5.5, 6.0],
          sorted(trials["heater_setpoint_V"].unique().tolist()),
          sorted(trials["heater_setpoint_V"].unique().tolist()) == [4.0, 4.5, 5.0, 5.5, 6.0])
    check("fan set-point codes (UCI: 000/060/100)", ["000", "060", "100"],
          sorted(trials["fan_setpoint_code"].astype(str).str.zfill(3).unique().tolist()),
          sorted(trials["fan_setpoint_code"].astype(str).str.zfill(3).unique()) == ["000", "060", "100"])

    # --- validity / sampling
    inv = trials[~trials["valid"]]
    check("invalid trials (file holds a single sample line)", "documented",
          {"n": len(inv), "by": {str(k): int(v) for k, v in inv.groupby(["Stimulus", "location"]).size().items()}, "n_samples": sorted(inv["n_samples"].unique().tolist())},
          len(inv) == 228 and set(inv["Stimulus"]) == {"CO_4000"},
          "no features or series rows for these trials")
    check("duration (UCI: 260 s)", "t_last_s ~ 260",
          {"min": valid["t_last_s"].min(), "max": valid["t_last_s"].max()},
          valid["t_last_s"].between(259, 261).all())
    check("samples per valid trial (UCI: 26,000 at 100 Hz)", 26000,
          {"min": int(valid["n_samples"].min()), "median": float(valid["n_samples"].median()),
           "max": int(valid["n_samples"].max())}, False,
          "Expected failure: sampling is irregular (~10-11 ms steps with gaps); most files hold "
          "fewer than 26,000 lines. Features use time windows on the raw time column, not indices.")
    check("time-column steps with dt <= 0 (documented, not altered)", "documented",
          {"total": int(valid["n_nonincreasing_time"].sum()),
           "trials_with_any": int((valid["n_nonincreasing_time"] > 0).sum())}, True,
          "repeated or backward timestamps in the raw time column; kept as released")
    check("gas release window (Dennler 2022: 20 s to 200 s)", "gas_on ~20 s, gas_off ~200 s",
          {"gas_on_s": [valid["gas_on_s"].min(), valid["gas_on_s"].median(), valid["gas_on_s"].max()],
           "gas_off_s": [valid["gas_off_s"].min(), valid["gas_off_s"].median(), valid["gas_off_s"].max()],
           "n_no_release": int(valid["gas_on_s"].isna().sum())},
          valid["gas_on_s"].between(19, 23).mean() > 0.99 and valid["gas_off_s"].between(199, 203).mean() > 0.99)
    check("T / RH ranges", "plausible lab air", {
        "T_degC": [valid["T_degC_median"].min(), valid["T_degC_median"].max()],
        "RH_pct": [valid["RH_pct_median"].min(), valid["RH_pct_median"].max()]},
        valid["T_degC_median"].between(10, 40).all() and valid["RH_pct_median"].between(0, 100).all())

    # --- measurement table integrity
    n_exp = len(valid) * 72
    check("feature rows = valid trials x 72", n_exp, len(feats), len(feats) == n_exp)
    check("series rows = valid trials x 8 (board 5)", len(valid) * 8, len(ds), len(ds) == len(valid) * 8)
    fc = ["r0_kohm", "baseline_kohm", "steady_kohm", "recovery_kohm", "exposure_min_1s_kohm",
          "exposure_max_1s_kohm"]
    rng = [float(feats[fc].min().min()), float(feats[fc].max().max())]
    check("feature value range (raw 12-bit readings, 0-4095)", [0, 4095], rng, 0 <= rng[0] and rng[1] <= 4095)
    check("missing feature cells", 0, int(feats[fc].isna().sum().sum()), feats[fc].isna().sum().sum() == 0)
    check("missing series cells", "few", int(ds.iloc[:, 3:].isna().sum().sum()), True,
          "a 5-s bin is empty only if the raw file has no sample in it")
    low = feats[(feats[fc] < 100).any(axis=1)]
    check("traces with any feature < 100 kOhm (sensor faults / glitches; kept as released)",
          "documented", low[["Trial", "Subject"] + fc].to_dict(orient="records"), True,
          "e.g. B5S1 reads 1 kOhm throughout two Methane_1000 trials")
    sat = feats[feats["n_samples_at_4095"] > 0].groupby("Subject").size().sort_values(ascending=False)
    check("traces touching the 4095 ceiling (by sensor, top 10)", "documented",
          sat.head(10).astype(int).to_dict(), True,
          f"{int((feats['n_samples_at_4095'] > 0).sum())} of {len(feats)} traces")

    # --- molecules
    exp = {"acetaldehyde": 177, "acetone": 180, "ammonia": 222, "benzene": 241, "butanol": 263,
           "carbon monoxide": 281, "ethylene": 6325, "methane": 297, "methanol": 887, "toluene": 1140}
    got = dict(zip(stim["name"], stim["CID"]))
    check("CIDs vs well-known PubChem records (all analytes)", exp,
          {k: (None if pd.isna(v) else int(v)) for k, v in got.items()},
          all((pd.isna(got[k]) or int(got[k]) == v) for k, v in exp.items()),
          "null = name lookup ambiguous in PubChem synonyms, left unresolved by rule")
    check("molecules.csv SMILES", "documented", mol["IsomericSMILES"].to_dict(), True)

    # --- spot checks against raw with an independent parser
    rs = random.Random(20131)
    with zipfile.ZipFile(RAW) as z:
        picks = rs.sample(list(valid.index), 12)
        mism = []
        for t in picks:
            a = parse_raw(z, valid.loc[t, "file"])
            tt = a[:, 0] / 1000
            for sname in rs.sample(list(subj.index), 3):
                col = int(subj.loc[sname, "raw_column"]) - 1
                x = a[:, col]
                row = feats[(feats["Trial"] == t) & (feats["Subject"] == sname)].iloc[0]
                calc = {"r0_kohm": np.median(x[tt < 1]), "baseline_kohm": np.median(x[tt < 20]),
                        "steady_kohm": np.median(x[(tt >= 190) & (tt < 200)]),
                        "recovery_kohm": np.median(x[tt >= 250]),
                        "exposure_min_1s_kohm": min(np.median(x[np.floor(tt) == k]) for k in range(20, 200)),
                        "exposure_max_1s_kohm": max(np.median(x[np.floor(tt) == k]) for k in range(20, 200))}
                for k, v in calc.items():
                    if float(v) != float(row[k]):
                        mism.append([int(t), sname, k, float(v), float(row[k])])
            # board-5 series: 3 random bins x 2 sensors
            for sname in rs.sample([f"B5S{i}" for i in range(1, 9)], 2):
                col = int(subj.loc[sname, "raw_column"]) - 1
                row = ds[(ds["Trial"] == t) & (ds["Subject"] == sname)].iloc[0]
                for k in rs.sample(range(52), 3):
                    m = (tt >= 5 * k) & (tt < 5 * (k + 1)) if k < 51 else (tt >= 255)
                    v = np.median(a[m, col]) if m.any() else np.nan
                    if not (np.isnan(v) and pd.isna(row.iloc[3 + k])) and float(v) != float(row.iloc[3 + k]):
                        mism.append([int(t), sname, ds.columns[3 + k], float(v), float(row.iloc[3 + k])])
            # trial metadata
            on = np.nonzero(a[:, 3] > 0)[0]
            if abs(tt[on[0]] - valid.loc[t, "gas_on_s"]) > 1e-9 or len(a) != valid.loc[t, "n_samples"]:
                mism.append([int(t), "meta", "gas_on_s/n_samples", None, None])
        check("raw spot check: 12 trials x (3 sensors x 6 features + 2 sensors x 3 bins + metadata)",
              0, mism, not mism, f"trials {sorted(int(p) for p in picks)}")

        # UCI page example line (time 22250 ms, T 22.22, RH 63.43, MFC reads 103/103/105).
        line = "22250\t0\t0\t100\t100\t100\t103\t103\t105\t22.22\t63.43\t1\t476\t555\t803\t497"
        cand = valid[(valid["fan_setpoint_code"].astype(str).str.zfill(3) == "000")
                     & (valid["T_degC_median"].sub(22.22).abs() < 0.3)
                     & (valid["RH_pct_median"].sub(63.43).abs() < 0.6)]
        found = [int(t) for t in cand.index
                 if ("\n" + line) in z.read(cand.loc[t, "file"]).decode("utf-8")]
        check("UCI page example line located in the raw files", ">=1 file", found or
              f"not found among {len(cand)} candidate files (fan 000, T~22.2, RH~63.4)", bool(found),
              "UCI example shows the first 16 fields of a line; searched in files with matching conditions")

    # --- Dennler et al. 2022 confound, reproduced from the data
    valid = valid.assign(date=pd.to_datetime(valid["datetime_local"]))
    rngs = valid.groupby("Stimulus")["date"].agg(["min", "max"]).sort_values("min")
    days = valid.groupby("Stimulus")["date"].apply(lambda s: sorted(set(s.dt.strftime("%Y-%m-%d"))))
    shared = {f"{a}|{b}": len(set(days[a]) & set(days[b]))
              for i, a in enumerate(days.index) for b in days.index[i + 1:]
              if set(days[a]) & set(days[b])}
    check("recording dates per stimulus (Dennler 2022: gases recorded in temporal blocks)",
          "documented", {s: [str(r["min"].date()), str(r["max"].date()), len(days[s])]
                         for s, r in rngs.iterrows()}, True,
          f"[first day, last day, n recording days]; stimulus pairs sharing a recording day: {shared or 'none'}")
    # Pre-release baseline alone predicts the stimulus (nearest centroid, log baseline of board 5,
    # 5-fold CV with fixed seed): high accuracy = time/drift confound, not chemistry.
    b5 = feats[feats["Subject"].str.startswith("B5")].pivot(index="Trial", columns="Subject",
                                                              values="baseline_kohm")
    y = valid.loc[b5.index, "Stimulus"].values
    X = np.log(b5.values)
    idx = np.random.default_rng(0).permutation(len(y))
    folds = np.array_split(idx, 5)
    correct = 0
    for f in folds:
        tr = np.setdiff1d(idx, f)
        labs = np.unique(y[tr])
        cent = np.stack([X[tr][y[tr] == l].mean(0) for l in labs])
        mu, sd = X[tr].mean(0), X[tr].std(0)
        d = (((X[f] - mu) / sd)[:, None, :] - ((cent - mu) / sd)[None]) ** 2
        correct += (labs[d.sum(-1).argmin(1)] == y[f]).sum()
    acc = correct / len(y)
    check("baseline-only stimulus decoding (pre-release, board 5, nearest centroid, 5-fold CV)",
          f"chance ~{1 / 11:.3f}", round(float(acc), 4), True,
          "Reproduces the Dennler et al. 2022 finding qualitatively: the stimulus is predictable "
          "before any gas is released, because analytes were recorded in separate time blocks "
          "and the sensors drift. Use trial dates / baselines when benchmarking.")

    out = {"archive": "vergara_2013", "n_checks": len(checks),
           "n_pass": sum(c["pass"] for c in checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    for c in checks:
        print("PASS" if c["pass"] else "FAIL", c["check"], "|", str(c["observed"])[:200])


if __name__ == "__main__":
    main()
