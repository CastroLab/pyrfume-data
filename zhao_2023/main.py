#!/usr/bin/env python
"""Processing workflow for zhao_2023 (UCI #1081 "Gas sensor array low-concentration").

Regenerates every [processed] file in manifest.toml from the committed raw zip, deterministically
and offline (molecule properties come from cids_cache.json, built by build_cids_cache.py).

Raw format (gsalc.csv inside the zip, no header, 90 rows x 9002 columns), per the UCI page:
    col 1 = gas label, col 2 = concentration label ("50ppb" | "100ppb" | "200ppb"),
    cols 3..9002 = 9000 response points = 10 sensors x 900 points, concatenated in sensor order
    TGS2603, TGS2630, TGS813, TGS822, MQ-135, MQ-137, MQ-138, 2M012, VOCS-P, 2SH12.
UCI: "baseline (5 minutes), injection (10 minutes), and cleaning (15 minutes), with a sampling
frequency of 1Hz. This dataset provides the response of the baseline and injection stages."
-> 900 points per sensor at 1 Hz = 300 s baseline + 600 s injection; point k (0-based) is t = k s.
Response values are copied verbatim (as strings) from the source; their unit is not stated.
"""
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci1081_gas_sensor_array_low_concentration.zip"
RAW_SHA256 = "813ebb7d00ed9172114b68d27ab3213170d6c220b8b23907dce91e9838cd48ab"
RAW_MEMBER = "gsalc.csv"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Sensor order within each 9000-point row (UCI #1081 "Variable Information").
SENSORS = ["TGS2603", "TGS2630", "TGS813", "TGS822", "MQ-135", "MQ-137", "MQ-138", "2M012", "VOCS-P", "2SH12"]
N_POINTS = 900            # points per sensor per sample (1 Hz)
N_BASELINE = 300          # "baseline (5 minutes)" at 1 Hz; points 300..899 = "injection (10 minutes)"
# Gas order as listed on the UCI page (also the row order of gsalc.csv) and concentrations in ppb.
GASES = ["ethanol", "acetone", "toluene", "ethyl acetate", "isopropanol", "hexane"]
CONC_LABELS = {"50ppb": 50, "100ppb": 100, "200ppb": 200}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_raw():
    """Return the raw table as strings (verbatim values), shape (90, 9002)."""
    assert sha256(RAW_ZIP) == RAW_SHA256, "raw zip checksum mismatch"
    with zipfile.ZipFile(RAW_ZIP) as zf:
        assert zf.namelist() == [RAW_MEMBER], zf.namelist()
        text = zf.read(RAW_MEMBER).decode("ascii")
    raw = pd.read_csv(io.StringIO(text), header=None, dtype=str, keep_default_na=False)
    assert raw.shape == (90, 2 + len(SENSORS) * N_POINTS), raw.shape
    assert set(raw[0]) == set(GASES) and set(raw[1]) == set(CONC_LABELS)
    return raw


def main():
    raw = read_raw()
    cache = json.loads(CACHE.read_text())

    # Stimuli: one per (gas, concentration), gas in UCI order, then increasing concentration.
    pairs = [(g, c) for g in GASES for c in sorted(CONC_LABELS.values())]
    stim_id = {p: k for k, p in enumerate(pairs, start=1)}
    label_of = {v: k for k, v in CONC_LABELS.items()}
    stimuli = pd.DataFrame(
        [{"Stimulus": stim_id[(g, c)],
          "CID": cache["lookups"][g]["cid"],
          "name": "n-hexane" if g == "hexane" else g,  # UCI page text says "n-hexane"
          "concentration_ppb": c,
          "raw_gas_label": g,
          "raw_concentration_label": label_of[c]} for g, c in pairs]
    ).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # Molecules from the frozen cache only.
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # Subjects: the 10 sensors, in raw column-block order.
    subjects = pd.DataFrame({
        "Subject": range(1, len(SENSORS) + 1),
        "sensor_model": SENSORS,
        "technology": "metal oxide semiconductor (MOS)",  # UCI abstract: "10 metal oxide semiconductor sensors"
        "raw_point_first": [s * N_POINTS + 1 for s in range(len(SENSORS))],   # 1-based within the 9000 points
        "raw_point_last": [(s + 1) * N_POINTS for s in range(len(SENSORS))],
    }).set_index("Subject")

    # Samples: one per raw row (1..90); rep = order of appearance within its stimulus.
    samples = pd.DataFrame({
        "sample": np.arange(1, len(raw) + 1),
        "Stimulus": [stim_id[(g, CONC_LABELS[c])] for g, c in zip(raw[0], raw[1])],
    })
    samples["rep"] = samples.groupby("Stimulus").cumcount() + 1

    # physiology_1: full time series, long form: one row per sample x sensor x time point.
    vals = raw.iloc[:, 2:].to_numpy().reshape(len(raw), len(SENSORS), N_POINTS)  # strings, verbatim
    n = len(raw) * len(SENSORS) * N_POINTS
    t = np.tile(np.arange(N_POINTS), len(raw) * len(SENSORS))
    phys1 = pd.DataFrame({
        "Stimulus": np.repeat(samples["Stimulus"].to_numpy(), len(SENSORS) * N_POINTS),
        "Subject": np.tile(np.repeat(np.arange(1, len(SENSORS) + 1), N_POINTS), len(raw)),
        "sample": np.repeat(samples["sample"].to_numpy(), len(SENSORS) * N_POINTS),
        "rep": np.repeat(samples["rep"].to_numpy(), len(SENSORS) * N_POINTS),
        "time_s": t,
        "phase": np.where(t < N_BASELINE, "baseline", "injection"),
        "response": vals.reshape(n),
    }).set_index("Stimulus")

    # physiology_2: per sample x sensor summary features (derived here, not by the source).
    f = vals.astype(float)
    base, inj = f[:, :, :N_BASELINE], f[:, :, N_BASELINE:]
    bmean = base.mean(axis=2)
    feats = {
        "baseline_mean": bmean,                       # mean over t = 0..299 s
        "baseline_sd": base.std(axis=2, ddof=1),      # sample SD over t = 0..299 s
        "injection_mean": inj.mean(axis=2),           # mean over t = 300..899 s
        "injection_max": inj.max(axis=2),
        "injection_min": inj.min(axis=2),
        "injection_last": inj[:, :, -1],              # value at t = 899 s
        "delta_max": inj.max(axis=2) - bmean,         # injection_max - baseline_mean
        "delta_mean": inj.mean(axis=2) - bmean,       # injection_mean - baseline_mean
        "ratio_max": inj.max(axis=2) / bmean,         # injection_max / baseline_mean
    }
    phys2 = pd.DataFrame({
        "Stimulus": np.repeat(samples["Stimulus"].to_numpy(), len(SENSORS)),
        "Subject": np.tile(np.arange(1, len(SENSORS) + 1), len(raw)),
        "sample": np.repeat(samples["sample"].to_numpy(), len(SENSORS)),
        "rep": np.repeat(samples["rep"].to_numpy(), len(SENSORS)),
        **{k: v.reshape(-1) for k, v in feats.items()},
    }).set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
