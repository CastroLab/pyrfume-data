#!/usr/bin/env python
"""Processing workflow for fonollosa_2015 (UCI #322, gas sensor array under dynamic gas mixtures).

Regenerates every [processed] file in manifest.toml from the UCI zip, deterministically and offline
(molecule properties come from cids_cache.json, built once by build_cids_cache.py).

The UCI zip (369 MB; 1.28 GB of text) is too large to commit, so it stays remote (manifest [raw]).
It is looked for in $FONOLLOSA_2015_RAW_DIR (default ~/.cache/pyrfume-data/fonollosa_2015/),
downloaded there if absent, and always sha256-verified before use. The two text files are read
straight from the zip; nothing is extracted to disk.

Definitions (also in manifest.toml):
- series: one of the two continuous recordings (one text file each): "ethylene_co", "ethylene_methane".
- step: a maximal run of consecutive samples of one series with identical set points of both gases.
  Steps are numbered from 0 within each series in time order.
- Sensor values are the released values S_i, unchanged (UCI: "Sensors' readings can be converted to
  KOhms by 40.000/S_i"). All values in the files have exactly two decimals, so they are handled as
  integer hundredths (centi-units) and every mean below is an exact integer sum divided once.
- Times have two decimals and are handled as integer centiseconds for the same reason.
"""
import hashlib
import json
import os
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_URL = "https://archive.ics.uci.edu/static/public/322/gas+sensor+array+under+dynamic+gas+mixtures.zip"
RAW_NAME = "uci322_gas_sensor_array_under_dynamic_gas_mixtures.zip"
RAW_SHA256 = "8b6323b801363e11343ba1a5a7718e76666b715e753b3a40dbdfd1838d953fe7"
RAW_SIZE = 369001314
RAW_DIR = Path(os.environ.get("FONOLLOSA_2015_RAW_DIR",
                              Path.home() / ".cache" / "pyrfume-data" / "fonollosa_2015"))

# series id -> (zip member, name of the second gas in column 2, header line expected in the file)
SERIES = {
    "ethylene_co": ("ethylene_CO.txt", "carbon monoxide",
                    "Time (seconds), CO conc (ppm), Ethylene conc (ppm), sensor readings (16 channels)"),
    "ethylene_methane": ("ethylene_methane.txt", "methane",
                         "Time (seconds), Methane conc (ppm), Ethylene conc (ppm), sensor readings (16 channels)"),
}
# Short labels used in Stimulus IDs
SHORT = {"ethylene": "ethylene", "carbon monoxide": "co", "methane": "methane"}

# Sensor order as stated on the UCI page ("The order of the sensors in the files is as follows").
SENSOR_MODELS = ["TGS2602", "TGS2602", "TGS2600", "TGS2600", "TGS2610", "TGS2610", "TGS2620", "TGS2620",
                 "TGS2602", "TGS2602", "TGS2600", "TGS2600", "TGS2610", "TGS2610", "TGS2620", "TGS2620"]
SENSORS = [f"CH{i}" for i in range(16)]  # same channel naming as vergara_2012


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def raw_zip():
    path = RAW_DIR / RAW_NAME
    if not path.exists():
        RAW_DIR.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        print(f"downloading {RAW_URL} -> {path}")
        urllib.request.urlretrieve(RAW_URL, tmp)
        tmp.rename(path)
    if path.stat().st_size != RAW_SIZE or sha256(path) != RAW_SHA256:
        raise SystemExit(f"{path}: size/sha256 mismatch with manifest; refusing to process")
    return path


def fmt_ppm(v):
    """Set point as written in the source (two decimals), trailing zeros dropped: 200.00 -> '200'."""
    return ("%.2f" % v).rstrip("0").rstrip(".")


def stimulus_id(ethylene, other_gas, other):
    parts = []
    if other > 0:
        parts.append(f"{SHORT[other_gas]}_{fmt_ppm(other)}ppm")
    if ethylene > 0:
        parts.append(f"ethylene_{fmt_ppm(ethylene)}ppm")
    return "+".join(parts) if parts else "air"


def read_series(zf, member, header):
    with zf.open(member) as fh:
        first = fh.readline().decode("ascii").strip()
        if first != header:
            raise SystemExit(f"{member}: unexpected header {first!r}")
        df = pd.read_csv(fh, sep=r"\s+", header=None, engine="c", dtype=np.float64)
    if df.shape[1] != 19 or df.isna().any().any():
        raise SystemExit(f"{member}: expected 19 complete numeric columns, got {df.shape}")
    a = df.to_numpy()
    c = np.rint(a * 100).astype(np.int64)
    # Every value in the source has two decimals; check, so integer arithmetic below is exact.
    if np.abs(a * 100 - c).max() > 1e-6:
        raise SystemExit(f"{member}: values with more than two decimals")
    t = c[:, 0]
    if (np.diff(t) < 0).any():
        raise SystemExit(f"{member}: time is not monotonic")
    return c  # integer hundredths: time in cs, set points in 0.01 ppm, sensors in 0.01 units


def cs(v):
    """Integer hundredths -> float with a clean repr (e.g. 9999 -> 99.99)."""
    return np.asarray(v, dtype=np.int64) / 100


def process_series(sid, c, other_gas):
    t, other, eth, S = c[:, 0], c[:, 1], c[:, 2], c[:, 3:]
    n = len(t)
    change = np.flatnonzero((np.diff(other) != 0) | (np.diff(eth) != 0)) + 1
    starts = np.r_[0, change]
    ends = np.r_[change, n]  # exclusive sample index
    step_of_sample = np.repeat(np.arange(len(starts)), ends - starts)
    stim = [stimulus_id(eth[s] / 100, other_gas, other[s] / 100) for s in starts]

    # ---- per-step table (one row per step) ----
    t_end = np.r_[t[starts[1:]], t[-1]]  # next step's first sample; last step: its last sample
    steps = pd.DataFrame({
        "Stimulus": stim,
        "series": sid,
        "step": np.arange(len(starts)),
        "t_start_s": cs(t[starts]),
        "t_end_s": cs(t_end),
        "duration_s": cs(t_end - t[starts]),
        "n_samples": ends - starts,
        "ethylene_setpoint_ppm": cs(eth[starts]),
        f"{SHORT[other_gas]}_setpoint_ppm": cs(other[starts]),
    })

    # ---- per-step x sensor features (long form) ----
    rows = []
    csum = np.vstack([np.zeros((1, 16), dtype=np.int64), np.cumsum(S, axis=0)])
    for k, (s, e) in enumerate(zip(starts, ends)):
        # first second of the step: samples with t < t_start + 1.00 s
        f_end = s + int(np.searchsorted(t[s:e], t[s] + 100, side="left"))
        # last second of the step: samples with t > t_last - 1.00 s
        l_start = s + int(np.searchsorted(t[s:e], t[e - 1] - 100, side="right"))
        seg = S[s:e]
        first_mean = (csum[f_end] - csum[s]) / (100 * (f_end - s))
        last_mean = (csum[e] - csum[l_start]) / (100 * (e - l_start))
        mean = (csum[e] - csum[s]) / (100 * (e - s))
        rows.append(pd.DataFrame({
            "Stimulus": stim[k], "Subject": SENSORS, "series": sid, "step": k,
            "n_samples_first_1s": f_end - s, "n_samples_last_1s": e - l_start,
            "value_first_1s_mean": first_mean, "value_last_1s_mean": last_mean,
            "value_mean": mean, "value_min": cs(seg.min(axis=0)), "value_max": cs(seg.max(axis=0)),
            "value_last_minus_first": last_mean - first_mean,
        }))
    feats = pd.concat(rows, ignore_index=True)

    # ---- 1 Hz downsampled series (bin means), wide: one column per sensor ----
    b = t // 100  # bin k holds samples with k <= t < k+1 s
    bstart = np.r_[0, np.flatnonzero(np.diff(b)) + 1]
    bend = np.r_[bstart[1:], n]
    nb = bend - bstart
    means = (csum[bend] - csum[bstart]) / (100 * nb[:, None])
    first_step = step_of_sample[bstart]
    last_step = step_of_sample[bend - 1]
    ds = pd.DataFrame({
        "Stimulus": [stim[k] for k in first_step],
        "series": sid,
        "t_bin_start_s": b[bstart],
        "n_samples": nb,
        "step": first_step,
        "setpoint_change_in_bin": last_step != first_step,
    })
    ds = pd.concat([ds, pd.DataFrame(means, columns=SENSORS)], axis=1)

    info = {
        "series": sid, "file": None, "second_gas": other_gas, "n_samples": n,
        "t_first_s": cs(t[0]).item(), "t_last_s": cs(t[-1]).item(), "n_steps": len(starts),
        "n_bins_1hz": len(bstart),
        "max_ethylene_setpoint_ppm": cs(eth.max()).item(),
        "max_second_gas_setpoint_ppm": cs(other.max()).item(),
        "n_sample_intervals_zero": int((np.diff(t) == 0).sum()),
        "max_sample_interval_s": cs(np.diff(t).max()).item(),
    }
    return steps, feats, ds, info


def main():
    cache = json.loads(CACHE.read_text())
    name_to_cid = {k: v["cid"] for k, v in cache["lookups"].items()}

    zpath = raw_zip()
    all_steps, all_feats, all_ds, infos = [], [], [], []
    with zipfile.ZipFile(zpath) as zf:
        for sid, (member, other_gas, header) in SERIES.items():
            c = read_series(zf, member, header)
            steps, feats, ds, info = process_series(sid, c, other_gas)
            info["file"] = member
            h = hashlib.sha256()
            with zf.open(member) as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            info["file_sha256"] = h.hexdigest()
            del c
            all_steps.append(steps); all_feats.append(feats); all_ds.append(ds); infos.append(info)

    steps = pd.concat(all_steps, ignore_index=True)
    for col in ["co_setpoint_ppm", "methane_setpoint_ppm"]:
        steps[col] = steps[col].fillna(0.0)  # the gas not used in a series has set point 0

    # ---- stimuli: unique (ethylene, CO, methane) set point combinations over both series ----
    g = steps.groupby("Stimulus", sort=False)
    stimuli = pd.DataFrame({
        "concentration_ethylene_ppm": g["ethylene_setpoint_ppm"].first(),
        "concentration_co_ppm": g["co_setpoint_ppm"].first(),
        "concentration_methane_ppm": g["methane_setpoint_ppm"].first(),
        "n_steps": g.size(),
        "total_duration_s": g["duration_s"].sum().round(2),
        "series": g["series"].apply(lambda s: ";".join(sorted(set(s)))),
    })
    # A stimulus id must identify exactly one composition
    assert not g[["ethylene_setpoint_ppm", "co_setpoint_ppm", "methane_setpoint_ppm"]].nunique().gt(1).any().any()
    stimuli.index.name = "Stimulus"
    comp_cols = {"ethylene": "concentration_ethylene_ppm", "carbon monoxide": "concentration_co_ppm",
                 "methane": "concentration_methane_ppm"}
    cids, mixes, names, mix_rows = [], [], [], []
    for sid_, r in stimuli.iterrows():
        present = [gas for gas, col in comp_cols.items() if r[col] > 0]
        if not present:
            cids.append(pd.NA); mixes.append(pd.NA); names.append("air (no analyte)")
        elif len(present) == 1:
            cids.append(name_to_cid[present[0]]); mixes.append(pd.NA); names.append(present[0])
        else:
            cids.append(pd.NA); mixes.append(sid_); names.append(" + ".join(present))
            for gas in present:
                mix_rows.append({"Mixture": sid_, "CID": name_to_cid[gas], "concentration_ppm": r[comp_cols[gas]],
                                 "solvent": "air", "name": gas})
    stimuli.insert(0, "CID", pd.array(cids, dtype="Int64"))
    stimuli.insert(1, "Mixture", pd.array(mixes, dtype="string"))
    stimuli.insert(2, "name", names)
    stimuli.insert(6, "solvent", "air")
    stimuli = stimuli.sort_values(["concentration_co_ppm", "concentration_methane_ppm",
                                   "concentration_ethylene_ppm"], kind="mergesort")
    mixtures = pd.DataFrame(mix_rows).sort_values(["Mixture", "CID"], kind="mergesort").set_index("Mixture")

    # ---- molecules: from the frozen cache only ----
    used = sorted({int(c) for c in stimuli["CID"].dropna()} | {int(c) for c in mixtures["CID"]})
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in used]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---- subjects: the 16 sensors ----
    subjects = pd.DataFrame({
        "Subject": SENSORS,
        "file_column": range(4, 20),  # 1-based column in the text files
        "model": SENSOR_MODELS,
        "manufacturer": "Figaro",
        "technology": "metal oxide (MOX)",
        "heater_voltage_V": 5.0,
    }).set_index("Subject")

    series = pd.DataFrame(infos).set_index("series")

    feats = pd.concat(all_feats, ignore_index=True).set_index("Stimulus")
    ds = pd.concat(all_ds, ignore_index=True).set_index("Stimulus")
    steps = steps.set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    series.to_csv(HERE / "series.csv", **CSV_KW)
    steps.to_csv(HERE / "steps.csv", **CSV_KW)
    feats.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    ds.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
