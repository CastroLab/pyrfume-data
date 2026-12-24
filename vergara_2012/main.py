#!/usr/bin/env python
"""Processing workflow for vergara_2012 (UCI #270 Gas Sensor Array Drift at Different Concentrations).

Regenerates every [processed] file in manifest.toml from the committed raw zip, deterministically
and offline (molecule properties come from cids_cache.json, built by build_cids_cache.py).

Raw format (one line per measurement, libsvm-like):
    "<class>;<concentration_ppmv> 1:<v> 2:<v> ... 128:<v>"
Feature k (1..128) belongs to sensor j = (k-1)//8 + 1 and feature f = (k-1)%8 in FEATURES order.
"""
import hashlib
import io
import json
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci270_gas_sensor_array_drift_at_different_concentrations.zip"
RAW_SHA256 = "98fe3a30981a222dd4518fbcc3dddd45d5c0ce9b03ef6dc6fe5cf7a04cfbff5e"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Class codes as documented on both UCI pages (#224 and #270):
# "1: Ethanol; 2: Ethylene; 3: Ammonia; 4: Acetaldehyde; 5: Acetone; 6: Toluene".
# NOTE: the per-batch count table on the #270 page / Fonollosa et al. 2015 Table 2 is headed in this
# same order but its numbers match the files only if its columns are read as Ammonia, Acetaldehyde,
# Acetone, Ethylene, Ethanol, Toluene. We keep the explicit code legend because the observed
# concentration ranges per code agree with the published per-gas ranges far better under the legend
# (238 vs 793 out-of-range measurements; see qc_report.json). Flagged for the reviewer.
CLASSES = {1: "Ethanol", 2: "Ethylene", 3: "Ammonia", 4: "Acetaldehyde", 5: "Acetone", 6: "Toluene"}

# The 8 features per sensor, in source order (UCI: DR, |DR|, EMAi0.001, EMAi0.01, EMAi0.1,
# EMAd0.001, EMAd0.01, EMAd0.1). Units are not stated by the source.
FEATURES = [
    "delta_R",                 # DR: maximal resistance change w.r.t. baseline
    "delta_R_norm",            # |DR|: normalized DR
    "ema_rise_alpha_0p001",    # EMAi0.001: max of EMA of rising transient, alpha=0.001
    "ema_rise_alpha_0p01",     # EMAi0.01
    "ema_rise_alpha_0p1",      # EMAi0.1
    "ema_decay_alpha_0p001",   # EMAd0.001: min of EMA of decaying transient, alpha=0.001
    "ema_decay_alpha_0p01",    # EMAd0.01
    "ema_decay_alpha_0p1",     # EMAd0.1
]
N_SENSORS = 16

# Sensor models, CH0..CH15 = dataset sensor 1..16 (Fonollosa et al. 2015, Data in Brief 3:85-89).
SENSOR_MODELS = ["TGS2602", "TGS2602", "TGS2600", "TGS2600", "TGS2610", "TGS2610", "TGS2620", "TGS2620"] * 2

# Batch -> months of the 36-month campaign (UCI #224/#270 "Dataset organization details").
BATCH_MONTHS = {1: "1;2", 2: "3;4;8;9;10", 3: "11;12;13", 4: "14;15", 5: "16", 6: "17;18;19;20",
                7: "21", 8: "22;23", 9: "24;30", 10: "36"}
# UCI #224: "Batch10.dat was updated on 10/14/2013 to correct some corrupted values in the last
# 120 lines of the file." Those lines carry fewer decimals; flagged per measurement.
BATCH10_CORRECTED_LAST_N = 120


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_raw():
    assert sha256(RAW_ZIP) == RAW_SHA256, "raw zip checksum mismatch"
    recs = []
    with zipfile.ZipFile(RAW_ZIP) as zf:
        for batch in range(1, 11):
            text = zf.read(f"batch{batch}.dat").decode("ascii")
            lines = [ln for ln in text.split("\n") if ln.strip()]
            n = len(lines)
            for i, ln in enumerate(lines, start=1):
                tok = ln.split()
                code, conc = tok[0].split(";")
                keys = [int(t.split(":")[0]) for t in tok[1:]]
                assert keys == list(range(1, 129)), (batch, i)
                vals = [float(t.split(":")[1]) for t in tok[1:]]
                recs.append((batch, i, int(code), float(conc),
                             batch == 10 and i > n - BATCH10_CORRECTED_LAST_N, vals))
    return recs


def main():
    recs = read_raw()
    cache = json.loads(CACHE.read_text())

    # Stimuli: one per (gas, concentration_ppmv), sorted by class code then concentration.
    pairs = sorted({(r[2], r[3]) for r in recs})
    stim_id = {p: k for k, p in enumerate(pairs, start=1)}
    stimuli = pd.DataFrame(
        [{"Stimulus": stim_id[(c, v)],
          "CID": cache["lookups"][CLASSES[c]]["cid"],
          "name": CLASSES[c].lower(),
          "concentration_ppmv": v,
          "solvent": "synthetic dry air",
          "uci_class_code": c} for c, v in pairs]
    ).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # Molecules from the frozen cache only.
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # Subjects: the 16 MOX sensors.
    subjects = pd.DataFrame({
        "Subject": range(1, N_SENSORS + 1),
        "channel": [f"CH{j}" for j in range(N_SENSORS)],
        "sensor_model": SENSOR_MODELS,
        "sensor_type": "metal oxide (MOX)",
    }).set_index("Subject")

    # Measurements: one row per measurement x sensor, the 8 features as columns (documented wide).
    rows = []
    for m, (batch, line, code, conc, corrected, vals) in enumerate(recs, start=1):
        s = stim_id[(code, conc)]
        for j in range(N_SENSORS):
            rows.append([s, j + 1, m, batch, line, corrected] + vals[8 * j: 8 * j + 8])
    phys = pd.DataFrame(rows, columns=["Stimulus", "Subject", "measurement", "batch", "batch_line",
                                       "uci_2013_corrected"] + FEATURES).set_index("Stimulus")

    # Batch table: months and measurement counts per gas (for the batch/time confound).
    meas = pd.DataFrame([(r[0], CLASSES[r[2]].lower()) for r in recs], columns=["batch", "gas"])
    counts = meas.groupby(["batch", "gas"]).size().unstack(fill_value=0)
    counts = counts[[CLASSES[c].lower() for c in sorted(CLASSES)]].add_prefix("n_")
    batches = counts.copy()
    batches.insert(0, "months", pd.Series(BATCH_MONTHS))
    batches.insert(1, "n_measurements", meas.groupby("batch").size())
    batches.index.name = "batch"

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    batches.to_csv(HERE / "batches.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
