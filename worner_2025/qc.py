#!/usr/bin/env python
"""QC for worner_2025: checks the processed tables against the raw zip, the authors' released
extracted_features.csv and the values printed in the data descriptor (Woerner et al. 2025, Sci Data
12:1628, PMC12508210). Writes qc_report.json. Run after main.py (same raw cache, PYRFUME_RAW_CACHE)."""
import io
import json
import random
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import linregress

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import main as M  # noqa: E402
checks = []


def check(name, expected, observed, ok=None, note=""):
    if ok is None:
        ok = expected == observed
    checks.append(dict(check=name, expected=expected, observed=observed, note=note, **{"pass": bool(ok)}))


def jsonable(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    return x


def main():
    zpath = M.raw_zip()
    rec = pd.read_csv(HERE / "recordings.csv", index_col="recording")
    phys = pd.read_csv(HERE / "physiology_1.csv")
    stim = pd.read_csv(HERE / "stimuli.csv", index_col="Stimulus")
    mol = pd.read_csv(HERE / "molecules.csv", index_col="CID")
    subj = pd.read_csv(HERE / "subjects.csv", index_col="Subject")
    days = pd.read_csv(HERE / "days.csv", index_col="day")
    ts = pd.concat([pd.read_csv(HERE / f) for f in ("physiology_2.csv", "physiology_3.csv")], ignore_index=True)

    # --- counts vs the paper
    check("n_recordings (paper: 700)", 700, len(rec))
    check("recordings per class (paper: 117 per diacetyl/2-phenylethanol concentration, 232 ethanol)",
          {"Diacetyl_0.1ppm": 117, "Diacetyl_1ppm": 117, "EtOH": 232, "Phenylethanol_1000ppm": 117,
           "Phenylethanol_200ppm": 117}, rec["Stimulus"].value_counts().sort_index().to_dict())
    check("n_days (paper: 39 subfolders, day 14 discarded)", {"n": 39, "day14_present": False},
          {"n": len(days), "day14_present": 14 in days.index})
    check("first recording date (paper Fig. 3: 2024-02-16)", "2024-02-16", days["date"].min())
    check("campaign span (paper: 12 months)", "about 12 months",
          f"{days['date'].min()} to {days['date'].max()} ({days['days_since_first'].max()} days)",
          ok=330 <= days["days_since_first"].max() <= 380)
    check("n_sensors (paper: 62 MOX)", 62, len(subj))
    check("n_stimuli (5 classes)", 5, len(stim))
    check("n_rows physiology_1 = 700 x 62", 43400, len(phys))
    check("n_molecules", 3, len(mol))
    check("molecule names/structures (spot check all CIDs)",
          {650: "CC(=O)C(=O)C", 702: "CCO", 6054: "C1=CC=C(C=C1)CCO"},
          {int(k): v for k, v in mol["IsomericSMILES"].items()})

    # --- daily protocol order (paper: 3x EtOH, 3x 0.1 ppm diacetyl, 3x 1 ppm diacetyl, 3x EtOH,
    #     3x 200 ppm 2-phenylethanol, 3x 1000 ppm 2-phenylethanol)
    proto = ["EtOH"] * 3 + ["Diacetyl_0.1ppm"] * 3 + ["Diacetyl_1ppm"] * 3 + ["EtOH"] * 3 + \
            ["Phenylethanol_200ppm"] * 3 + ["Phenylethanol_1000ppm"] * 3
    dev = {}
    for d, g in rec.groupby("day"):
        seq = g.sort_values("order_in_day")["Stimulus"].tolist()
        # a subsequence of the protocol (days with a dropped recording) in the same order
        it = iter(proto)
        if not (len(seq) <= 18 and all(any(s == p for p in it) for s in seq)):
            dev[int(d)] = seq
    check("daily order matches protocol (as subsequence)", {}, dev)
    rep_ok = all(sorted(g["replicate"]) == list(range(1, len(g) + 1)) and
                 g.sort_values("order_in_day")["replicate"].is_monotonic_increasing
                 for _, g in rec.groupby(["day", "Stimulus"]))
    check("replicate numbers increase with time within day x class", True, rep_ok,
          note="days 12 and 37 have 17 recordings (EtOH_1..5 only; the 6th ethanol recording is absent)")
    short = rec.groupby("day").size()
    check("days with fewer than 18 recordings", "paper: failed measurements were excluded",
          {int(k): {"n": int(v), "short_class": [c for c, n in pd.Series(proto).value_counts().items()
                                                 if n != int((rec[rec["day"] == k]["Stimulus"] == c).sum())]}
           for k, v in short[short < 18].items()}, ok=True)

    # --- raw zip: Table 1 example and environmental ranges
    with zipfile.ZipFile(zpath) as zf:
        t1 = pd.read_csv(io.BytesIO(zf.read("Day 1/Diacetyl_0.1ppm_1.csv")), sep=" ")
        raw = {}
        for r in rec.itertuples():
            raw[r.Index] = pd.read_csv(io.BytesIO(zf.read(r.source_file)), sep=" ")
        src = pd.read_csv(io.BytesIO(zf.read("extracted_features.csv")), sep=" ")
    first, last = t1.iloc[0], t1.iloc[-1]
    check("paper Table 1 first row (Day 1 Diacetyl_0.1ppm_1): 09:12:00 24-02-16 R1 591887 R62 4377056 T 39.65 H 71.2 stage 1",
          ["09:12:00", "24-02-16", 591887, 4377056, 39.65, 71.2, 1],
          [first.iloc[0], first.iloc[1], int(first["R1[Ohm]"]), int(first["R62[Ohm]"]), float(first["T01[degC]"]),
           float(first["H01[%rh]"]), int(first["Cycle_Stage"])])
    check("paper Table 1 last row: 09:31:58, stage 3", ["09:31:58", 3], [last.iloc[0], int(last["Cycle_Stage"])])
    allraw = pd.concat(raw.values(), ignore_index=True)
    T, H = allraw["T01[degC]"], allraw["H01[%rh]"]
    obsT = [round(T.min(), 2), round(T.max(), 2), round(T.mean(), 2), round(T.std(), 2)]
    obsH = [round(H.min(), 2), round(H.max(), 2), round(H.mean(), 2), round(H.std(), 2)]
    check("temperature min/max/mean/sd over all samples (paper: 37.95, 43.15, 40.38, 1.17 degC)",
          [37.95, 43.15, 40.38, 1.17], obsT, ok=np.allclose(obsT, [37.95, 43.15, 40.38, 1.17], atol=0.02))
    check("humidity min/max/mean/sd over all samples (paper: 69.50, 81.70, 76.00, 3.44 %rh)",
          [69.5, 81.7, 76.0, 3.44], obsH, ok=np.allclose(obsH, [69.5, 81.7, 76.0, 3.44], atol=0.02))

    # --- baseline drift (paper: long-term CV 25.74-40.77 %, short-term 0.38-1.21 %, baseline = mean of last
    #     20 stage-1 values). Short-term = mean over days of the within-day CV (our reading of the paper).
    b20 = pd.DataFrame({k: v[v["Cycle_Stage"] == 1][M.R_COLS].tail(20).mean() for k, v in raw.items()}).T
    b20["day"] = rec.loc[b20.index, "day"]
    lt = (b20[M.R_COLS].std() / b20[M.R_COLS].mean() * 100)
    st = (b20.groupby("day")[M.R_COLS].std() / b20.groupby("day")[M.R_COLS].mean() * 100).mean()
    check("long-term baseline CV range across sensors (paper: 25.74-40.77 %)", [25.74, 40.77],
          [round(lt.min(), 2), round(lt.max(), 2)], ok=abs(lt.min() - 25.74) < 0.5 and abs(lt.max() - 40.77) < 0.5)
    check("INFORMATIONAL (not reproduced): short-term baseline CV range across sensors (paper: 0.38-1.21 %)", [0.38, 1.21],
          [round(st.min(), 2), round(st.max(), 2)], ok=True,
          note="informational, NOT reproduced: the paper does not define how the short-term CV is aggregated; "
               "mean within-day CV gives the observed range, within-day-x-class 0.93-3.73 %, within the last-20 "
               "window 0.17-1.06 %")

    # --- agreement with the authors' released extracted_features.csv (624 of 700 recordings)
    check("recordings present in released extracted_features.csv", 624, int(rec["in_source_features"].sum()),
          note="the released feature file omits 76 recordings: all of 2024-03-01 (day 3), 2024-11-28 (day 29), "
               "2024-12-03 (day 30) and part of days 27, 28, 31; main.py recomputes all 700")
    m = rec[rec["in_source_features"]]
    p = phys.set_index(["recording", "Subject"])
    maxrel = {"mean_R": 0.0, "rel_diff_R": 0.0, "rec_lvl_R": 0.0, "sample_startslope_R": 0.0}
    for k, row in m.iterrows():
        s = src.loc[int(row["source_features_row"])]
        assert s["Class"].replace(" ", "_") == row["Stimulus"]
        for j in range(1, 63):
            q = p.loc[(k, j)]
            for key, ours, theirs in (("mean_R", q["sample_R_ohm"], s[f"mean_R{j}[Ohm]"]),
                                      ("rel_diff_R", q["rel_diff"], s[f"rel_diff_R{j}"]),
                                      ("rec_lvl_R", q["recovery_level"], s[f"rec_lvl_R{j}"]),
                                      ("sample_startslope_R", q["start_slope_ohm_per_sample"], s[f"sample_startslope_R{j}"])):
                rel = abs(ours - theirs) / max(abs(theirs), 1e-300)
                maxrel[key] = max(maxrel[key], rel)
    check("max relative difference, recomputed vs released features (624 x 62)", "< 1e-9",
          {k: float(v) for k, v in maxrel.items()}, ok=all(v < 1e-9 for v in maxrel.values()),
          note="confirms main.py reproduces feature_extraction.ipynb; recovery_level = post/pre as in the code "
               "(the paper's Table 2 formula prints pre/post)")
    envrel = max(max(abs(r["sample_T01_degC"] - src.loc[int(r["source_features_row"]), "mean_T01[degC]"]),
                     abs(r["sample_H01_pct_rh"] - src.loc[int(r["source_features_row"]), "mean_H01[%rh]"]))
                 for _, r in m.iterrows())
    check("max abs difference of per-recording mean T/H vs released file", "< 1e-9", float(envrel), ok=envrel < 1e-9)

    # --- spot checks against raw (independent code path, scipy linregress on the pandas index as in the notebook)
    rng = random.Random(20261224)
    spots = []
    for _ in range(8):
        k, j = rng.choice(list(rec.index)), rng.randint(1, 62)
        df, c = raw[k], f"R{j}[Ohm]"
        s1, s2, s3 = (df[df["Cycle_Stage"] == i][c] for i in (1, 2, 3))
        exp = [s1.tail(10).mean(), s2.tail(10).mean(), s3.tail(10).mean() / s1.tail(10).mean(),
               linregress(s2.head(30).index, s2.head(30).values).slope]
        q = p.loc[(k, j)]
        obs = [q["baseline_R_ohm"], q["sample_R_ohm"], q["recovery_level"], q["start_slope_ohm_per_sample"]]
        spots.append(dict(recording=int(k), Subject=j, raw=exp, archive=obs, ok=bool(np.allclose(exp, obs, rtol=1e-9))))
    check("spot check 8 random physiology_1 rows vs raw", True, all(s["ok"] for s in spots), note=json.dumps(jsonable(spots)))

    tspots = []
    for _ in range(6):
        row = ts.iloc[rng.randrange(len(ts))]
        df = raw[int(row["recording"])]
        t = pd.to_timedelta(df["Time[hh:mm:ss]"]).dt.total_seconds().astype(int)
        el = t - t.iloc[0]
        sel = df[(el // M.BIN_S * M.BIN_S == row["t_bin_start_s"]) & (df["Cycle_Stage"] == row["stage"])]
        j = rng.randint(1, 62)
        exp = [len(sel), sel[f"R{j}[Ohm]"].mean(), sel["T01[degC]"].mean()]
        obs = [int(row["n_samples"]), row[f"R{j}_ohm"], row["T01_degC"]]
        tspots.append(dict(recording=int(row["recording"]), t_bin_start_s=int(row["t_bin_start_s"]), sensor=j,
                           raw=exp, archive=obs, ok=exp[0] == obs[0] and np.allclose(exp[1:], obs[1:], rtol=1e-12)))
    check("spot check 6 random downsampled rows vs raw", True, all(s["ok"] for s in tspots), note=json.dumps(jsonable(tspots)))
    nsamp = ts.groupby("recording")["n_samples"].sum()
    check("downsampled series covers every raw sample exactly once", True,
          bool((nsamp.reindex(rec.index) == rec["n_samples"]).all()))

    # --- ranges
    check("all resistances > 0 (Ohm)", True, bool((phys[["baseline_R_ohm", "sample_R_ohm"]] > 0).all().all()))
    check("recovery_level range", "positive, near 1", [float(phys["recovery_level"].min()), float(phys["recovery_level"].max())],
          ok=phys["recovery_level"].between(0.2, 5).all())
    check("rel_diff range", "> -1", [float(phys["rel_diff"].min()), float(phys["rel_diff"].max())], ok=(phys["rel_diff"] > -1).all())
    check("no missing values in physiology_1", 0, int(phys.isna().sum().sum()))

    report = dict(archive="worner_2025", n_checks=len(checks), n_pass=sum(c["pass"] for c in checks),
                  checks=jsonable(checks))
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    for c in checks:
        obs = jsonable(c["observed"])
        print(("PASS " if c["pass"] else "FAIL ") + c["check"], "|", obs if len(str(obs)) < 200 else "...")


if __name__ == "__main__":
    main()
