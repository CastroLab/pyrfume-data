#!/usr/bin/env python
"""Processing workflow for worner_2025 (Woerner, Eimler & Pein-Hackelbusch 2025, Sci Data 12:1628;
Zenodo 10.5281/zenodo.15681119): one-year drift dataset of a 62-sensor UV-excited SnO2 nanowire
electronic nose (Smelldect), 700 recordings of diacetyl, 2-phenylethanol and 5% v/v aqueous ethanol.

Regenerates every [processed] file in manifest.toml from the remote raw file Dataset.zip
(141,110,296 B, too large to commit). The zip is downloaded once into a cache outside the archive
(env PYRFUME_RAW_CACHE, default ~/.cache/pyrfume-data/worner_2025/) and its sha256 is verified.
Molecule properties come from cids_cache.json (built by build_cids_cache.py), so with the zip
present the workflow is offline and deterministic.

Raw format: "Day N/<Class>_<k>.csv", space separated, 1 header line:
    Time[hh:mm:ss] Date[yyyy-mm-dd] R1[Ohm] ... R62[Ohm] T01[degC] H01[%rh] Cycle_Stage
Date values are actually yy-mm-dd ("24-02-16" = 2024-02-16, the first day per the paper's Fig. 3).
Sampling is nominally 1 Hz with occasional 2 s steps (more on day 36) and two repeated timestamps (day 39).
Cycle_Stage: 1 baseline (clean air), 2 sample exposure, 3 recovery (clean air).

Per-recording x sensor features (physiology_1.csv) re-implement the authors' feature_extraction.ipynb
(shipped in the zip) exactly, for all 700 recordings; the authors' released extracted_features.csv
covers only 624 of them (see manifest extra and qc_report.json, which checks agreement).
"""
import hashlib
import io
import json
import os
import re
import sys
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_NAME = "Dataset.zip"
RAW_URL = "https://zenodo.org/api/records/15681119/files/Dataset.zip/content"
RAW_SHA256 = "6962b58ee95da3853982dabc444eb0a30ea907c1b97f817bc7369b62cd3ed247"
RAW_SIZE = 141110296
RAW_DIR = Path(os.environ.get("PYRFUME_RAW_CACHE", "~/.cache/pyrfume-data/worner_2025")).expanduser()

N_SENSORS = 62
R_COLS = [f"R{j}[Ohm]" for j in range(1, N_SENSORS + 1)]
T_COL, H_COL, STAGE = "T01[degC]", "H01[%rh]", "Cycle_Stage"
FIRST_DAY = pd.Timestamp("2024-02-16")
BIN_S = 10  # downsampling window (seconds) for the time series in physiology_2/3

# Stimuli = the five sample classes (file-name stems). Concentrations "refer to the concentration in the
# solution" (paper, Methods); diacetyl and 2-phenylethanol were diluted in 5% v/v aqueous ethanol, which
# was also measured on its own ("EtOH", sample and blank). The ppm basis (v/v or w/v) is not stated.
STIMULI = [
    # Stimulus, analyte (cids_cache key), concentration_ppm, concentration_pct_v_v, solvent
    ("Diacetyl_0.1ppm", "diacetyl", 0.1, None, "5% v/v ethanol in water"),
    ("Diacetyl_1ppm", "diacetyl", 1.0, None, "5% v/v ethanol in water"),
    ("EtOH", "ethanol", None, 5.0, "water"),
    ("Phenylethanol_200ppm", "2-phenylethanol", 200.0, None, "5% v/v ethanol in water"),
    ("Phenylethanol_1000ppm", "2-phenylethanol", 1000.0, None, "5% v/v ethanol in water"),
]
FILE_RE = re.compile(r"^Day (\d+)/(Diacetyl_0\.1ppm|Diacetyl_1ppm|Phenylethanol_200ppm|Phenylethanol_1000ppm|EtOH)_(\d+)\.csv$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def raw_zip():
    """Return the path of the verified raw zip, downloading it if absent (STANDARDS §10)."""
    path = RAW_DIR / RAW_NAME
    if not path.exists():
        RAW_DIR.mkdir(parents=True, exist_ok=True)
        print(f"downloading {RAW_URL} ({RAW_SIZE / 1e6:.0f} MB) -> {path}", file=sys.stderr)
        tmp = path.with_suffix(".part")
        urllib.request.urlretrieve(RAW_URL, tmp)
        tmp.rename(path)
    assert path.stat().st_size == RAW_SIZE, "raw zip size mismatch"
    assert sha256(path) == RAW_SHA256, "raw zip sha256 mismatch"
    return path


def slope(y):
    """Least-squares slope of y against x = 0..n-1 (scipy.stats.linregress slope; the authors regress on
    the pandas row index, an offset that does not change the slope). Units: Ohm per sample (~ per s)."""
    x = np.arange(len(y), dtype=float)
    xm = x - x.mean()
    return float((xm * (y - y.mean())).sum() / (xm * xm).sum())


def read_recordings(zpath):
    recs = []
    with zipfile.ZipFile(zpath) as zf:
        names = sorted(n for n in zf.namelist() if n.lower().endswith(".csv") and n.startswith("Day "))
        for name in names:
            m = FILE_RE.match(name)
            assert m, f"unexpected file name {name}"
            df = pd.read_csv(io.BytesIO(zf.read(name)), sep=" ")
            assert list(df.columns) == ["Time[hh:mm:ss]", "Date[yyyy-mm-dd]"] + R_COLS + [T_COL, H_COL, STAGE], name
            assert df[R_COLS].dtypes.map(lambda d: d.kind == "i").all(), name
            assert df[STAGE].isin([1, 2, 3]).all() and df[STAGE].is_monotonic_increasing, name
            assert df["Date[yyyy-mm-dd]"].nunique() == 1, name
            recs.append(dict(day=int(m.group(1)), cls=m.group(2), rep=int(m.group(3)), file=name, df=df))
        feats = pd.read_csv(io.BytesIO(zf.read("extracted_features.csv")), sep=" ")
    return recs, feats


def recording_features(df):
    """Authors' four features per gas sensor (feature_extraction.ipynb), plus the stage-1 baseline."""
    s1, s2, s3 = (df[df[STAGE] == k] for k in (1, 2, 3))
    out = {}
    for j, c in enumerate(R_COLS, start=1):
        base = s1[c].tail(10).mean()       # mean of last 10 baseline values
        samp = s2[c].tail(10).mean()       # 'mean': mean of last 10 sample-stage values
        post = s3[c].tail(10).mean()       # mean of last 10 recovery values
        out[j] = dict(baseline_R_ohm=base, sample_R_ohm=samp,
                      rel_diff=(samp - base) / base,             # 'rel_diff'
                      recovery_level=post / base,                # 'recovery_level' (code: post / pre)
                      start_slope_ohm_per_sample=slope(s2[c].head(30).to_numpy(dtype=float)))
    env = {}
    for c, key in ((T_COL, "T01_degC"), (H_COL, "H01_pct_rh")):
        b, s = s1[c].tail(10).mean(), s2[c].tail(10).mean()
        env[f"sample_{key}"] = s
        env[f"rel_diff_{key.split('_')[0]}"] = (s - b) / b
    return out, env


def binned_series(df, rec_id, stim):
    """Deterministic downsampling: non-overlapping BIN_S-second windows of elapsed time (from the
    recording's first timestamp), split at stage boundaries; each row is the arithmetic mean of the raw
    samples in (window, stage). Means are computed from exact integers (R in Ohm, T in 0.01 degC, H in
    0.1 %rh) so the CSV carries no float noise. Not low-pass filtered beyond the window mean."""
    t = pd.to_timedelta(df["Time[hh:mm:ss]"]).dt.total_seconds().astype(int)
    el = (t - t.iloc[0]).to_numpy()
    # Timestamps are non-decreasing; 2 recordings (day 39) repeat one second once (kept, see recordings.csv).
    assert (np.diff(el) >= 0).all()
    ints = df[R_COLS].astype("int64").copy()
    ints[T_COL] = (df[T_COL] * 100).round().astype("int64")
    ints[H_COL] = (df[H_COL] * 10).round().astype("int64")
    ints["stage"] = df[STAGE].to_numpy()
    ints["bin"] = el // BIN_S
    g = ints.groupby(["stage", "bin"], sort=True)
    sums, n = g.sum(), g.size()
    out = pd.DataFrame(index=sums.index)
    for j, c in enumerate(R_COLS, start=1):
        out[f"R{j}_ohm"] = sums[c] / n
    out["T01_degC"] = sums[T_COL] / (n * 100)
    out["H01_pct_rh"] = sums[H_COL] / (n * 10)
    out = out.reset_index()
    out.insert(0, "n_samples", n.to_numpy())
    out.insert(0, "t_bin_start_s", out.pop("bin") * BIN_S)
    out.insert(0, "stage", out.pop("stage"))
    out.insert(0, "recording", rec_id)
    out.insert(0, "Stimulus", stim)
    return out.sort_values(["t_bin_start_s", "stage"], kind="mergesort")


def main():
    zpath = raw_zip()
    recs, src_feats = read_recordings(zpath)
    cache = json.loads(CACHE.read_text())

    # --- recordings: order by date, then start time (global recording id 1..700)
    for r in recs:
        df = r["df"]
        yy, mm, dd = df["Date[yyyy-mm-dd]"].iloc[0].split("-")
        r["date"] = pd.Timestamp(f"20{yy}-{mm}-{dd}")
        r["start"] = df["Time[hh:mm:ss]"].iloc[0]
    recs.sort(key=lambda r: (r["date"], r["start"], r["file"]))
    day_dates = {}
    for r in recs:
        day_dates.setdefault(r["day"], set()).add(r["date"])
    assert all(len(v) == 1 for v in day_dates.values()), "a day folder spans several dates"

    rec_rows, phys_rows, series = [], [], []
    order_in_day = {}
    for k, r in enumerate(recs, start=1):
        df = r["df"]
        order_in_day[r["day"]] = order_in_day.get(r["day"], 0) + 1
        t = pd.to_timedelta(df["Time[hh:mm:ss]"]).dt.total_seconds().astype(int)
        dur = int(t.iloc[-1] - t.iloc[0])
        n_dup = int((t.diff() == 0).sum())  # repeated timestamps (2 recordings on day 39, one each)
        feats, env = recording_features(df)
        r["id"], r["feats"] = k, feats
        rec_rows.append(dict(
            recording=k, Stimulus=r["cls"], day=r["day"], date=r["date"].date().isoformat(),
            days_since_first=(r["date"] - FIRST_DAY).days, start_time=r["start"],
            order_in_day=order_in_day[r["day"]], replicate=r["rep"], source_file=r["file"],
            n_samples=len(df), duration_s=dur, n_missing_s=dur + 1 - (len(df) - n_dup),
            n_repeated_timestamps=n_dup,
            n_stage1=int((df[STAGE] == 1).sum()), n_stage2=int((df[STAGE] == 2).sum()),
            n_stage3=int((df[STAGE] == 3).sum()), **env))
        for j, f in feats.items():
            phys_rows.append(dict(Stimulus=r["cls"], Subject=j, recording=k, day=r["day"],
                                  days_since_first=(r["date"] - FIRST_DAY).days, **f))
        series.append(binned_series(df, k, r["cls"]))

    recordings = pd.DataFrame(rec_rows).set_index("recording")

    # --- which recordings are in the authors' extracted_features.csv (624 of 700 rows)?
    # Match on Class + date + all 62 'mean' values (rtol 1e-9); each source row must match exactly one.
    src = src_feats.copy()
    src["Stimulus"] = src["Class"].str.replace(" ", "_")
    src["date"] = ["20" + d for d in src["Date[yyyy-mm-dd]"]]
    in_src = {}
    for i, row in src.iterrows():
        cands = [r for r in recs if r["cls"] == row["Stimulus"] and r["date"].date().isoformat() == row["date"]
                 and np.allclose([r["feats"][j]["sample_R_ohm"] for j in range(1, 63)],
                                 [row[f"mean_R{j}[Ohm]"] for j in range(1, 63)], rtol=1e-9, atol=0)]
        assert len(cands) == 1, f"source feature row {i} matches {len(cands)} recordings"
        assert cands[0]["id"] not in in_src
        in_src[cands[0]["id"]] = i
    recordings["in_source_features"] = [k in in_src for k in recordings.index]
    recordings["source_features_row"] = pd.array([in_src.get(k) for k in recordings.index], dtype="Int64")

    # --- stimuli / molecules / subjects
    stimuli = pd.DataFrame([dict(Stimulus=s, CID=cache["lookups"][a]["cid"], name=a, concentration_ppm=c,
                                 concentration_pct_v_v=p, solvent=sol,
                                 n_recordings=int((recordings["Stimulus"] == s).sum()))
                            for s, a, c, p, sol in STIMULI]).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    subjects = pd.DataFrame({
        "Subject": range(1, N_SENSORS + 1),
        "channel": [f"R{j}" for j in range(1, N_SENSORS + 1)],
        "sensor_type": "UV-excited SnO2 nanowire metal oxide (MOX)",
        "device": "Smelldect e-nose (Smelldect GmbH)",
    }).set_index("Subject")

    # --- per-day table (long-term drift structure)
    g = recordings.groupby("day")
    days = pd.DataFrame({
        "date": g["date"].first(), "days_since_first": g["days_since_first"].first(),
        "n_recordings": g.size(), "first_start_time": g["start_time"].min(),
        "n_in_source_features": g["in_source_features"].sum(),
        "mean_sample_T01_degC": g["sample_T01_degC"].mean(), "mean_sample_H01_pct_rh": g["sample_H01_pct_rh"].mean(),
    })
    days.index.name = "day"

    phys = pd.DataFrame(phys_rows).set_index("Stimulus")
    ts = pd.concat(series, ignore_index=True).set_index("Stimulus")
    # Split the downsampled series by date so each file stays well under 50 MB (STANDARDS §11).
    split_date = "2024-09-01"
    early = recordings.index[recordings["date"] < split_date]

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    recordings.to_csv(HERE / "recordings.csv", **CSV_KW)
    days.to_csv(HERE / "days.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    ts[ts["recording"].isin(early)].to_csv(HERE / "physiology_2.csv", **CSV_KW)
    ts[~ts["recording"].isin(early)].to_csv(HERE / "physiology_3.csv", **CSV_KW)


if __name__ == "__main__":
    main()
