#!/usr/bin/env python
"""Processing workflow for vergara_2013 (UCI #251, gas sensor arrays in open sampling settings).

Regenerates every [processed] file in manifest.toml from the raw UCI zip. Deterministic; runs
offline once cids_cache.json is complete and the raw zip is present. See STANDARDS.md §10.

The raw zip (8.4 GB, 107 GB uncompressed) is NOT committed. It is read from
$VERGARA2013_RAW (default ~/.cache/pyrfume/vergara_2013/uci251.zip), downloaded from UCI if
absent, and always sha256-verified. Members are streamed from the zip; nothing is extracted.

Usage: python main.py [--jobs N]   (default 2 worker processes)

Raw file layout (UCI page): one tab-separated text file per trial, 93 columns:
  0 time_ms, 1 fan_setpoint, 2 fan_reading, 3-5 mfc1..3 setpoint, 6-8 mfc1..3 reading,
  9 T (degC), 10 RH (%), then for boards 1..9: a separator column equal to 1 followed by
  8 sensor resistances (kOhm); the trailing tab makes an empty 93rd column.
"""
import argparse
import hashlib
import io
import json
import os
import re
import sys
import urllib.request
import zipfile
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_URL = "https://archive.ics.uci.edu/static/public/251/gas+sensor+arrays+in+open+sampling+settings.zip"
RAW_SHA256 = "11a89338cc921b7f48a423341f987596855ed1507e0ebe571fcce44d36d02864"
RAW_SIZE = 8368611437
RAW_PATH = Path(os.environ.get("VERGARA2013_RAW",
                               Path.home() / ".cache/pyrfume/vergara_2013/uci251.zip"))

# File name grammar documented on the UCI page, e.g.
# WTD_upload/Toluene_200/L4/201106060617_board_setPoint_500V_fan_setPoint_060_mfc_setPoint_Toluene_200ppm_p7
NAME_RE = re.compile(
    r"^WTD_upload/(?P<folder>[A-Za-z]+_\d+)/L(?P<loc>\d)/(?P<dt>\d{12})_board_setPoint_(?P<v>\d{3})V"
    r"_fan_setPoint_(?P<fan>\d{3})_mfc_setPoint_(?P<gas>[A-Za-z]+)_(?P<ppm>\d+)ppm_p(?P<p>\d+)$")
# UCI page: fan code -> nominal rotational speed of the exhaust fan.
FAN_RPM = {"000": 1500, "060": 3900, "100": 5500}
# UCI page: position code pN is shifted; p1,p3,...,p11 are line locations L1..L6.
P_TO_L = {1: 1, 3: 2, 5: 3, 7: 4, 9: 5, 11: 6}

# Analyte names in the folder names -> name used for the PubChem lookup (exact source spelling,
# except "CO", which the UCI page spells out as "Carbon Monoxide").
ANALYTE_LOOKUP = {
    "Acetaldehyde": "acetaldehyde", "Acetone": "acetone", "Ammonia": "ammonia",
    "Benzene": "benzene", "Butanol": "butanol", "CO": "carbon monoxide", "Ethylene": "ethylene",
    "Methane": "methane", "Methanol": "methanol", "Toluene": "toluene",
}

# Sensor models per position within each 8-sensor module (Figaro TGS), as tabulated in
# Dennler et al. 2022 (arXiv 2108.08793v1, Table 1), which reproduces Vergara et al. 2013.
SENSOR_MODELS = ["TGS2611", "TGS2612", "TGS2610", "TGS2602", "TGS2600", "TGS2600", "TGS2620", "TGS2620"]
N_BOARDS, N_POS = 9, 8
SENSOR_COLS = [11 + 9 * b + 1 + s for b in range(N_BOARDS) for s in range(N_POS)]
SEP_COLS = [11 + 9 * b for b in range(N_BOARDS)]
SUBJECTS = [f"B{b + 1}S{s + 1}" for b in range(N_BOARDS) for s in range(N_POS)]
ADC_MAX = 4095  # 12-bit ceiling observed in the raw values; counted per trace, never altered

# Feature windows (seconds from the first sample). Gas release per Dennler et al. 2022 and the
# MFC set-point columns: ~20 s to ~200 s (measured per trial in trials.csv gas_on_s/gas_off_s).
WIN = {
    "r0_kohm": (0, 1),               # median, first second (zero-offset reference)
    "baseline_kohm": (0, 20),        # median, pre-release
    "steady_kohm": (190, 200),       # median, last 10 s of release
    "recovery_kohm": (250, np.inf),  # median, last 10 s of the trial
}
EXPO = (20, 200)                     # exposure window for min / max of 1-s medians
DS_BOARD = 5                         # central board (UCI: on the plume axis)
DS_BIN_S = 5                         # downsampled-series bin width (s)
DS_NBINS = 52                        # 0-260 s; samples at t >= 255 s go to the last bin


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def get_raw():
    if not RAW_PATH.exists():
        RAW_PATH.parent.mkdir(parents=True, exist_ok=True)
        tmp = RAW_PATH.with_suffix(".part")
        print(f"downloading {RAW_URL} -> {RAW_PATH}", file=sys.stderr)
        with urllib.request.urlopen(RAW_URL) as r, open(tmp, "wb") as fh:
            while chunk := r.read(1 << 22):
                fh.write(chunk)
        tmp.rename(RAW_PATH)
    if RAW_PATH.stat().st_size != RAW_SIZE or sha256(RAW_PATH) != RAW_SHA256:
        sys.exit(f"{RAW_PATH}: size/sha256 mismatch with manifest")
    return RAW_PATH


def _median(x):
    return float(np.median(x)) if len(x) else np.nan


LRM = "\u200e".encode("utf-8")
LRM_FILE = ("WTD_upload/CO_4000/L1/201105240921_board_setPoint_600V_fan_setPoint_100"
            "_mfc_setPoint_CO_4000ppm_p1")
def binned_medians(X, keys, kvals):
    """Column-wise median of the rows of X for each key value in kvals (NaN row if no sample)."""
    order = np.argsort(keys, kind="stable")
    ks, Xs = keys[order], X[order]
    out = np.full((len(kvals), X.shape[1]), np.nan)
    for i, k in enumerate(kvals):
        lo, hi = np.searchsorted(ks, k, "left"), np.searchsorted(ks, k, "right")
        if hi > lo:
            out[i] = np.median(Xs[lo:hi], axis=0)
    return out


_ZIP = None  # per-process handle on the raw zip


def parse_member(name):
    """Parse one trial file -> (trial metadata dict, features array (72, 7), ds array (8, 52))."""
    global _ZIP
    if _ZIP is None:
        _ZIP = zipfile.ZipFile(RAW_PATH)
    info = _ZIP.getinfo(name)
    raw = _ZIP.read(name)
    if LRM in raw:
        # Raw typo: one file carries a single U+200E (left-to-right mark) before the time value
        # 74710 of one line (full-archive byte scan, 2026-12-23). The mark is removed; the
        # number itself is kept. Any other occurrence is an error.
        assert name == LRM_FILE and raw.count(LRM) == 1, name
        raw = raw.replace(LRM, b"")
    meta = {"file": name, "size_bytes": info.file_size, "crc32_hex": f"{info.CRC:08x}"}
    feats = np.full((len(SUBJECTS), len(WIN) + 3), np.nan)
    ds = np.full((N_POS, DS_NBINS), np.nan)
    a = pd.read_csv(io.BytesIO(raw), sep="\t", header=None, usecols=range(92), dtype=float).values
    if np.isnan(a).any():
        raise ValueError(f"{name}: missing values in the raw table")
    meta["n_samples"] = int(a.shape[0])
    if a.shape[0] < 2:
        # e.g. 228 CO_4000/L2 files hold a single sample line: no time series to summarise.
        meta["valid"] = False
        return meta, feats, ds
    meta["valid"] = True
    if not (a[:, SEP_COLS] == 1).all():
        raise ValueError(f"{name}: board separator columns are not all 1")
    t = a[:, 0] / 1000.0
    dt = np.diff(a[:, 0])
    meta.update(t_first_s=t[0], t_last_s=t[-1], max_gap_ms=float(dt.max()),
                n_nonincreasing_time=int((dt <= 0).sum()))
    on = np.nonzero(a[:, 3] > 0)[0]
    meta["gas_on_s"] = t[on[0]] if len(on) else np.nan
    meta["gas_off_s"] = t[on[-1]] if len(on) else np.nan
    for k, c in (("mfc1_setpoint_max", 3), ("mfc2_setpoint_max", 4), ("mfc3_setpoint_max", 5),
                 ("fan_setpoint_max", 1)):
        meta[k] = float(a[:, c].max())
    meta["T_degC_median"] = _median(a[:, 9])
    meta["RH_pct_median"] = _median(a[:, 10])
    S = a[:, SENSOR_COLS]
    for j, (lo, hi) in enumerate(WIN.values()):
        m = (t >= lo) & (t < hi)
        if m.any():
            feats[:, j] = np.median(S[m], axis=0)
    # Exposure extremes over 1-s bin medians, not single samples: the raw traces carry sporadic
    # one-sample glitches (e.g. a lone 3 among values of ~815), which would dominate min/max.
    meds = binned_medians(S, np.floor(t).astype(int), range(EXPO[0], EXPO[1]))
    meds = meds[~np.isnan(meds[:, 0])]
    if len(meds):
        feats[:, len(WIN)] = meds.min(axis=0)
        feats[:, len(WIN) + 1] = meds.max(axis=0)
    feats[:, len(WIN) + 2] = (S >= ADC_MAX).sum(axis=0)
    b = np.minimum((t // DS_BIN_S).astype(int), DS_NBINS - 1)
    B = S[:, (DS_BOARD - 1) * N_POS: DS_BOARD * N_POS]
    ds[:] = binned_medians(B, b, range(DS_NBINS)).T
    return meta, feats, ds


def load_cache():
    return json.loads(CACHE.read_text())


def main(jobs):
    raw = get_raw()
    with zipfile.ZipFile(raw) as z:
        names = sorted(i.filename for i in z.infolist() if not i.is_dir())
    # 'WTD_upload/Benzene_200/L6/batch_execution' is a 231-byte acquisition script listing
    # (three 'test' set-point lines), not a measurement: excluded, documented in the manifest.
    skipped = [n for n in names if not NAME_RE.match(n)]
    assert skipped == ["WTD_upload/Benzene_200/L6/batch_execution"], skipped
    names = [n for n in names if NAME_RE.match(n)]

    with Pool(jobs) as pool:
        results = pool.map(parse_member, names, chunksize=8)

    # ---- trials.csv
    rows = []
    for trial, (name, (meta, _, _)) in enumerate(zip(names, results), start=1):
        g = NAME_RE.match(name).groupdict()
        # Sanity: folder / file-name analyte and concentration, folder L vs pN, all must agree.
        assert g["folder"] == f"{g['gas']}_{g['ppm']}", name
        assert P_TO_L[int(g["p"])] == int(g["loc"]), name
        d = g["dt"]
        rows.append({
            "Trial": trial, "Stimulus": g["folder"],
            "datetime_local": f"{d[:4]}-{d[4:6]}-{d[6:8]}T{d[8:10]}:{d[10:12]}",
            "location": f"L{g['loc']}", "position_code": f"p{g['p']}",
            "heater_setpoint_V": int(g["v"]) / 100, "fan_setpoint_code": g["fan"],
            "fan_speed_rpm": FAN_RPM[g["fan"]], **meta})
    trials = pd.DataFrame(rows).set_index("Trial")
    cols = ["Stimulus", "datetime_local", "location", "position_code", "heater_setpoint_V",
            "fan_setpoint_code", "fan_speed_rpm", "valid", "n_samples", "t_first_s", "t_last_s",
            "max_gap_ms", "n_nonincreasing_time", "gas_on_s", "gas_off_s", "mfc1_setpoint_max",
            "mfc2_setpoint_max", "mfc3_setpoint_max", "fan_setpoint_max", "T_degC_median",
            "RH_pct_median", "file", "size_bytes", "crc32_hex"]
    trials = trials[cols]
    for c in ["n_nonincreasing_time"]:
        trials[c] = trials[c].astype("Int64")

    # ---- stimuli.csv / molecules.csv from the frozen bulk-PubChem cache
    cache = load_cache()
    stim = (trials[["Stimulus"]].drop_duplicates().set_index("Stimulus").sort_index())
    analyte = stim.index.str.rsplit("_", n=1).str[0]
    stim["name"] = [ANALYTE_LOOKUP[a] for a in analyte]
    stim.insert(0, "CID", pd.array([cache["lookups"][n]["cid"] for n in stim["name"]], dtype="Int64"))
    stim["concentration_ppmv"] = stim.index.str.rsplit("_", n=1).str[1].astype(int)
    stim["carrier"] = "air"
    stim["source_id"] = stim.index
    stim["n_trials"] = trials.groupby("Stimulus").size()
    stim["n_valid_trials"] = trials[trials["valid"]].groupby("Stimulus").size()
    cids = sorted(int(c) for c in stim["CID"].dropna().unique())
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---- subjects.csv
    subjects = pd.DataFrame({
        "Subject": SUBJECTS,
        "board": [b + 1 for b in range(N_BOARDS) for _ in range(N_POS)],
        "position_in_board": [s + 1 for _ in range(N_BOARDS) for s in range(N_POS)],
        "raw_column": [c + 1 for c in SENSOR_COLS],  # 1-based column in the raw text file
        "model": SENSOR_MODELS * N_BOARDS,
        "manufacturer": "Figaro",
        "technology": "metal oxide (MOX)",
    }).set_index("Subject")

    # ---- physiology_1..11: per-trial x sensor features, one file per stimulus
    fcols = list(WIN) + ["exposure_min_1s_kohm", "exposure_max_1s_kohm", "n_samples_at_4095"]
    valid = trials.index[trials["valid"]]
    F = np.stack([results[t - 1][1] for t in valid])            # (n_valid, 72, 7)
    feat = pd.DataFrame(F.reshape(-1, len(fcols)), columns=fcols)
    feat.insert(0, "Subject", np.tile(SUBJECTS, len(valid)))
    feat.insert(0, "Trial", np.repeat(valid.values, len(SUBJECTS)))
    feat.insert(0, "Stimulus", trials.loc[feat["Trial"], "Stimulus"].values)
    feat["n_samples_at_4095"] = feat["n_samples_at_4095"].astype("Int64")
    stim_files = {s: f"physiology_{i}.csv" for i, s in enumerate(stim.index, start=1)}
    for s, fn in stim_files.items():
        feat[feat["Stimulus"] == s].set_index("Stimulus").to_csv(HERE / fn, **CSV_KW)

    # ---- physiology_12/13: board-5 series, 5-s bin medians, wide (one column per bin)
    D = np.stack([results[t - 1][2] for t in valid])             # (n_valid, 8, 52)
    bcols = [f"t{DS_BIN_S * k:03d}_{DS_BIN_S * (k + 1):03d}s_kohm" for k in range(DS_NBINS)]
    bcols[-1] = f"t{DS_BIN_S * (DS_NBINS - 1):03d}_end_kohm"
    ds = pd.DataFrame(D.reshape(-1, DS_NBINS), columns=bcols)
    ds.insert(0, "Subject", np.tile(SUBJECTS[(DS_BOARD - 1) * N_POS: DS_BOARD * N_POS], len(valid)))
    ds.insert(0, "Trial", np.repeat(valid.values, N_POS))
    ds.insert(0, "Stimulus", trials.loc[ds["Trial"], "Stimulus"].values)
    # Split in two files to stay well under the 50 MB per-file limit (STANDARDS §11):
    # physiology_12 = stimuli 1-6 of stimuli.csv order, physiology_13 = stimuli 7-11.
    ds = ds.set_index("Stimulus")
    first = list(stim.index[:6])
    ds[ds.index.isin(first)].to_csv(HERE / "physiology_12.csv", **CSV_KW)
    ds[~ds.index.isin(first)].to_csv(HERE / "physiology_13.csv", **CSV_KW)

    trials.to_csv(HERE / "trials.csv", **CSV_KW)
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    main(ap.parse_args().jobs)
