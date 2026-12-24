#!/usr/bin/env python
"""Processing workflow for huerta_2016 (UCI #362, Gas sensors for home activity monitoring).

Regenerates every [processed] file in manifest.toml from the committed UCI zip, reading the
nested zip in memory (nothing is extracted). Deterministic, no network, no PubChem: the stimuli
are natural products (wine, banana) and a no-stimulus background condition, none of which is a
molecule. See STANDARDS.md §10 and the manifest for column definitions.
"""
import hashlib
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci362_gas_sensors_for_home_activity_monitoring.zip"
RAW_SHA256 = "7c143b9f4402a8205ebe8072c2ce0967c25741f1865e23d650e981053294f395"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

MOX = ["R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8"]
BIN_S = 10  # width of the downsampling bins in physiology_2.csv, seconds
WINDOW_H = 1.0  # length of the pre- and post-stimulus windows, hours (source: 1 h before and after)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_raw():
    """Return (time series, metadata) exactly as parsed from the UCI files."""
    assert sha256(RAW_ZIP) == RAW_SHA256, "raw zip sha256 mismatch"
    with zipfile.ZipFile(RAW_ZIP) as outer:
        meta_bytes = outer.read("HT_Sensor_metadata.dat")
        inner_bytes = outer.read("HT_Sensor_dataset.zip")
    with zipfile.ZipFile(io.BytesIO(inner_bytes)) as inner:
        ts_bytes = inner.read("HT_Sensor_dataset.dat")
    # Both files are whitespace-delimited; the metadata header has a double tab after 'date'.
    # round_trip parsing gives the exact nearest double of each printed decimal.
    ts = pd.read_csv(io.BytesIO(ts_bytes), sep=r"\s+", float_precision="round_trip")
    meta = pd.read_csv(io.BytesIO(meta_bytes), sep=r"\s+", dtype={"date": str},
                       float_precision="round_trip")
    assert list(ts.columns) == ["id", "time"] + MOX + ["Temp.", "Humidity"], ts.columns
    assert list(meta.columns) == ["id", "date", "class", "t0", "dt"], meta.columns
    ts["id"] = ts["id"].astype(int)
    return ts, meta


def stimuli_table():
    rows = [
        ("background", "background home activity, no stimulus presented",
         "Recording of ambient home air with no stimulus placed near the array (control condition)"),
        ("banana", "banana",
         "A banana placed close to the sensor array; variety, ripeness and amount not reported"),
        ("wine", "wine",
         "Wine placed close to the sensor array (paper: 'a banana or glass of wine'); type and volume not reported"),
    ]
    df = pd.DataFrame(rows, columns=["Stimulus", "name", "description"])
    df["source_class"] = df["Stimulus"]  # value of column 'class' in HT_Sensor_metadata.dat
    df["is_control"] = df["Stimulus"] == "background"
    return df.set_index("Stimulus")


def subjects_table():
    # Models from the UCI page (Attribute Information) and the paper's Table 1.
    models = ["TGS2611", "TGS2612", "TGS2610", "TGS2600", "TGS2602", "TGS2602", "TGS2620", "TGS2620"]
    rows = [(r, r, "Figaro", m, "metal oxide (MOX) chemiresistor", "sensor resistance", "kOhm")
            for r, m in zip(MOX, models)]
    rows += [
        ("Temp", "Temp.", "Sensirion", "SHT75", "digital temperature and humidity sensor",
         "temperature", "degC"),
        ("Humidity", "Humidity", "Sensirion", "SHT75", "digital temperature and humidity sensor",
         "relative humidity", "pct_RH"),
    ]
    cols = ["Subject", "source_column", "manufacturer", "model", "technology", "quantity", "unit"]
    return pd.DataFrame(rows, columns=cols).set_index("Subject")


def inductions_table(ts, meta):
    m = meta.copy()
    # Dates are printed mm-dd-yy (UCI says "day, month and year", but values such as 07-15-15
    # and 09-17-15 are only valid month-first). Parse strictly; any failure raises.
    m["date"] = pd.to_datetime(m["date"], format="%m-%d-%y").dt.strftime("%Y-%m-%d")
    m["raw_date"] = meta["date"]
    g = ts.groupby("id")["time"]
    stats = pd.DataFrame({
        "n_samples": g.size(),
        "t_first_h": g.min(),
        "t_last_h": g.max(),
        "n_duplicate_timestamps": ts.duplicated(["id", "time"]).groupby(ts["id"]).sum(),
    })
    m = m.merge(stats, left_on="id", right_index=True, how="left")
    m["in_timeseries"] = m["n_samples"].notna()
    m["n_samples"] = m["n_samples"].astype("Int64")
    m["n_duplicate_timestamps"] = m["n_duplicate_timestamps"].astype("Int64")
    # True when the recording ends before the end of the stimulus window (t < dt).
    m["stim_window_truncated"] = (m["t_last_h"] < m["dt"]).where(m["in_timeseries"])
    m = m.rename(columns={"id": "Induction", "class": "Stimulus", "t0": "t0_hour_of_day",
                          "dt": "dt_h"})
    cols = ["Induction", "Stimulus", "date", "raw_date", "t0_hour_of_day", "dt_h", "in_timeseries",
            "n_samples", "t_first_h", "t_last_h", "n_duplicate_timestamps", "stim_window_truncated"]
    return m[cols].sort_values("Induction").set_index("Induction")


def features_table(ts, ind):
    """physiology_1: one row per (induction, MOX sensor) with windowed summary features."""
    d = ts.merge(ind[["Stimulus", "dt_h"]], left_on="id", right_index=True)
    pre = (d["time"] >= -WINDOW_H) & (d["time"] < 0)
    stim = (d["time"] >= 0) & (d["time"] <= d["dt_h"])
    post = (d["time"] > d["dt_h"]) & (d["time"] <= d["dt_h"] + WINDOW_H)
    out = []
    for i, grp in d.groupby("id", sort=True):
        p, s, q = grp[pre[grp.index]], grp[stim[grp.index]], grp[post[grp.index]]
        context = {
            "temp_pre_mean_C": p["Temp."].mean(), "temp_stim_mean_C": s["Temp."].mean(),
            "rh_pre_mean_pct": p["Humidity"].mean(), "rh_stim_mean_pct": s["Humidity"].mean(),
        }
        for r in MOX:
            pre_mean = p[r].mean()
            row = {
                "Stimulus": grp["Stimulus"].iloc[0], "Induction": i, "Subject": r,
                "n_pre": len(p), "n_stim": len(s), "n_post": len(q),
                "R_pre_mean_kOhm": pre_mean,
                "R_stim_mean_kOhm": s[r].mean(),
                "R_stim_min_kOhm": s[r].min(),
                "R_stim_max_kOhm": s[r].max(),
                "R_stim_last_kOhm": s[r].iloc[-1] if len(s) else np.nan,
                "R_post_mean_kOhm": q[r].mean(),
                "R_stim_min_over_pre_mean": s[r].min() / pre_mean if len(s) and len(p) else np.nan,
            }
            row.update(context)
            out.append(row)
    return pd.DataFrame(out).set_index("Stimulus")


def binned_table(ts, ind):
    """physiology_2: 10-s bin means of every channel, wide form (native layout of the source)."""
    d = ts.merge(ind[["Stimulus"]], left_on="id", right_index=True)
    d["time_bin_start_s"] = (np.floor(d["time"] * 3600.0 / BIN_S) * BIN_S).astype(int)
    keys = ["Stimulus", "id", "time_bin_start_s"]
    chans = MOX + ["Temp.", "Humidity"]
    g = d.groupby(keys, sort=False)
    b = g[chans].mean()
    b.insert(0, "n_samples", g.size())
    b = b.reset_index().sort_values(["id", "time_bin_start_s"])
    b = b.rename(columns={"id": "Induction", "Temp.": "temp_C", "Humidity": "rh_pct",
                          **{r: f"{r}_kOhm" for r in MOX}})
    return b.set_index("Stimulus")


def main():
    ts, meta = read_raw()
    stimuli = stimuli_table()
    subjects = subjects_table()
    ind = inductions_table(ts, meta)
    assert set(ind["Stimulus"]) == set(stimuli.index)
    phys1 = features_table(ts, ind)
    phys2 = binned_table(ts, ind)

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    ind.to_csv(HERE / "inductions.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
