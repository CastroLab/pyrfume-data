#!/usr/bin/env python
"""Processing workflow for fonollosa_2014.

Fonollosa J, Rodriguez-Lujan I, Trincavelli M, Vergara A, Huerta R (2014). Chemical discrimination
in turbulent gas mixtures with MOX sensors validated by gas chromatography-mass spectrometry.
Sensors 14(10):19336-19353. Data: UCI ML Repository #309 (doi 10.24432/C5JS5P).

Regenerates every [processed] file in manifest.toml from the committed raw UCI zip.
Deterministic; runs offline (cids_cache.json is complete; molecules.csv is built from it alone).
Reads the zip members directly (no extraction). See STANDARDS.md §10.

Raw layout (UCI page, "Variable Information"): 180 headerless CSV text files in
dataset_twosources_raw/, one per measurement, 11 columns:
    Time (s), Temperature (oC), Relative Humidity (%), then 8 sensor readings A (ADC counts) in the
    order TGS2600, TGS2602, TGS2602, TGS2620, TGS2612, TGS2620, TGS2611, TGS2610.
Sensor resistance: Rs(kOhm) = 10*(3110-A)/A (UCI page). File name NNN_Et_<e>_<g>_<i>:
    NNN local id (not measurement order), <e> ethylene level, <g> interferent (Me = methane,
    CO = carbon monoxide), <i> interferent level; levels n = zero, L/M/H = low/medium/high.
The UCI 100 ms down-sampled copy (dataset_twosources_downsampled/) is kept in the raw zip and is
not re-processed here (qc.py checks that it is a row subset of the 20 ms files).
"""
import hashlib
import io
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci309_gas_sensor_array_exposed_to_turbulent_gas_mixtures.zip"
RAW_SHA256 = "5e9b707e7a44b3dcaf39b62bb46597403fcdd98ec89814b15e4876694db5f41e"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_DIR = "dataset_twosources_raw/"
NAME_RE = re.compile(r"^(\d{3})_Et_([nLMH])_(Me|CO)_([nLMH])$")

# Sensor order as stated on the UCI page; channel = 0-based position among the 8 sensor columns.
SENSOR_MODELS = ["TGS2600", "TGS2602", "TGS2602", "TGS2620", "TGS2612", "TGS2620", "TGS2611", "TGS2610"]
CHANNELS = [f"CH{i}" for i in range(8)]
RAW_COLS = ["time", "temp", "rh"] + CHANNELS

LEVEL_WORD = {"n": "zero", "L": "low", "M": "medium", "H": "high"}
GAS = {"Et": "ethylene", "Me": "methane", "CO": "carbon monoxide"}

# Mean concentration at the sensor array estimated by GC-MS (ppm): UCI page and paper Table 3.
EST_PPM = {
    "Et": {"L": 31, "M": 46, "H": 96},
    "CO": {"L": 270, "M": 397, "H": 460},
    "Me": {"L": 51, "M": 115, "H": 131},
}
# Flow released at the source (sccm): paper Table 2 (the table of the 180 measurements).
# NOTE: paper Table 3 lists the CO GC-MS samples at 200/180/140 sccm, i.e. different medium/low CO
# flows from Table 2 (200/140/80). Table 2 is used because it describes this dataset; the
# discrepancy is documented in manifest `extra`.
FLOW_SCCM = {
    "Et": {"L": 8, "M": 14, "H": 20},
    "CO": {"L": 80, "M": 140, "H": 200},
    "Me": {"L": 100, "M": 200, "H": 300},
}
# Certified cylinder concentration in medical dry air (ppm), paper section 2.3.
CYLINDER_PPM = {"Et": 2500, "Me": 1000, "CO": 4000}

# Lookup keys in cids_cache.json (names as written in the source).
LOOKUP_NAME = {"Et": "Ethylene", "Me": "Methane", "CO": "Carbon Monoxide"}

# Protocol windows (s), paper section 2.3: release from t=60 s for 180 s; 300 s total.
T_RELEASE_ON, T_RELEASE_OFF, T_END = 60.0, 240.0, 300.0


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rs_kohm(a):
    """Sensor resistance from ADC reading A (UCI page): Rs(kOhm) = 10*(3110-A)/A."""
    return 10.0 * (3110.0 - a) / a


def read_trial(zf, member):
    """Read one raw file as integer hundredths (exact: every value has 2 decimals)."""
    df = pd.read_csv(io.BytesIO(zf.read(member)), header=None, names=RAW_COLS, dtype=str)
    assert df.shape[1] == 11 and not df.isna().any().any(), member
    for c in RAW_COLS:
        assert df[c].str.fullmatch(r"-?\d+\.\d{2}").all(), (member, c)
    ints = df.apply(lambda s: s.str.replace(".", "", regex=False).astype(np.int64))
    return ints  # values x100


def molecules_from_cache(cache):
    rows = [cache["properties"][str(c)] for c in sorted(int(k) for k in cache["properties"])]
    df = pd.DataFrame(rows)[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    return df.set_index("CID").sort_index()


def main():
    assert sha256(RAW_ZIP) == RAW_SHA256, "raw zip sha256 mismatch"
    cache = json.loads(CACHE.read_text())
    cid = {k: cache["lookups"][v]["cid"] for k, v in LOOKUP_NAME.items()}

    zf = zipfile.ZipFile(RAW_ZIP)
    members = sorted(m for m in zf.namelist() if m.startswith(RAW_DIR) and m != RAW_DIR)
    assert len(members) == 180, len(members)

    trials, feats, series = [], [], []
    for m in members:
        fname = m[len(RAW_DIR):]
        mt = NAME_RE.match(fname)
        assert mt, fname
        trial, e_lvl, gas, g_lvl = int(mt.group(1)), mt.group(2), mt.group(3), mt.group(4)
        stim = f"Et_{e_lvl}_{gas}_{g_lvl}"
        x = read_trial(zf, m)
        t = x["time"].to_numpy() / 100.0
        dt = np.diff(x["time"].to_numpy())
        assert (dt >= 0).all(), f"{fname}: time not monotonic"
        trials.append({
            "Trial": trial, "Stimulus": stim, "source_file": fname,
            "n_samples": len(x),
            "t_first_s": t[0], "t_last_s": t[-1],
            "n_repeated_timestamps": int((dt == 0).sum()),
            "max_sampling_gap_s": dt.max() / 100.0,
            "temperature_degC_median": float(np.median(x["temp"])) / 100.0,
            "rh_pct_median": float(np.median(x["rh"])) / 100.0,
        })

        # 1-s bins [k, k+1) for k = 0..299; bins without samples are omitted (no row).
        sec = x["time"] // 100
        keep = sec < int(T_END)
        g = x[keep].groupby(sec[keep])
        med = g[["temp", "rh"] + CHANNELS].median()  # medians of x100 integers
        ts = pd.DataFrame({"Stimulus": stim, "Trial": trial, "time_s": med.index.astype(int),
                           "n_samples": g.size().to_numpy()})
        ts["temperature_degC"] = med["temp"].to_numpy() / 100.0
        ts["rh_pct"] = med["rh"].to_numpy() / 100.0
        for ch in CHANNELS:
            ts[f"{ch}_A"] = med[ch].to_numpy() / 100.0
        series.append(ts)

        base = t < T_RELEASE_ON
        late = (t >= T_RELEASE_OFF - 60.0) & (t < T_RELEASE_OFF)
        end = (t >= T_END - 10.0) & (t < T_END)
        resp = (ts["time_s"] >= int(T_RELEASE_ON)) & (ts["time_s"] < int(T_END))
        assert base.sum() > 0 and late.sum() > 0 and end.sum() > 0 and resp.sum() > 0, fname
        for i, ch in enumerate(CHANNELS):
            a = x[ch].to_numpy() / 100.0
            a0 = float(np.median(a[base]))
            a_late = float(np.median(a[late]))
            a_end = float(np.median(a[end]))
            r = ts.loc[resp, ["time_s", f"{ch}_A"]]
            j = int(np.argmax(r[f"{ch}_A"].to_numpy()))  # first maximum
            a_pk = float(r[f"{ch}_A"].iloc[j])
            feats.append({
                "Stimulus": stim, "Trial": trial, "Subject": ch,
                "A_baseline": a0, "A_peak_1s": a_pk, "A_late_release": a_late, "A_end": a_end,
                "t_peak_s": int(r["time_s"].iloc[j]),
                "R0_kohm": rs_kohm(a0), "Rmin_kohm": rs_kohm(a_pk),
                "R_late_release_kohm": rs_kohm(a_late), "R_end_kohm": rs_kohm(a_end),
                "R0_over_Rmin": rs_kohm(a0) / rs_kohm(a_pk),
            })

    trials = pd.DataFrame(trials).set_index("Trial").sort_index()
    phys1 = pd.DataFrame(feats).sort_values(["Trial", "Subject"]).set_index("Stimulus")
    phys2 = pd.concat(series, ignore_index=True).sort_values(["Trial", "time_s"]).set_index("Stimulus")

    # Stimuli: the 30 source configurations. One-gas configurations (one level = n) get a CID;
    # two-gas configurations reference mixtures.csv.
    stim_rows, mix_rows = [], []
    for stim in sorted(trials["Stimulus"].unique()):
        _, e_lvl, gas, g_lvl = stim.split("_")
        comps = [(k, lvl) for k, lvl in (("Et", e_lvl), (gas, g_lvl)) if lvl != "n"]
        row = {"Stimulus": stim, "CID": pd.NA, "Mixture": pd.NA, "name": " + ".join(GAS[k] for k, _ in comps),
               "concentration_ppm": pd.NA,
               "ethylene_level": LEVEL_WORD[e_lvl], "interferent": GAS[gas], "interferent_level": LEVEL_WORD[g_lvl],
               "ethylene_ppm": EST_PPM["Et"].get(e_lvl, 0), "interferent_ppm": EST_PPM[gas].get(g_lvl, 0),
               "ethylene_flow_sccm": FLOW_SCCM["Et"].get(e_lvl, 0), "interferent_flow_sccm": FLOW_SCCM[gas].get(g_lvl, 0),
               "solvent": "air", "n_trials": int((trials["Stimulus"] == stim).sum())}
        if len(comps) == 1:
            k, lvl = comps[0]
            row["CID"] = cid[k]
            row["concentration_ppm"] = EST_PPM[k][lvl]
        else:
            row["Mixture"] = stim
            for k, lvl in comps:
                mix_rows.append({"Mixture": stim, "CID": cid[k], "concentration_ppm": EST_PPM[k][lvl],
                                 "solvent": "air", "name": GAS[k], "level": LEVEL_WORD[lvl],
                                 "flow_sccm": FLOW_SCCM[k][lvl], "source_concentration_ppm": CYLINDER_PPM[k]})
        stim_rows.append(row)
    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    stimuli["concentration_ppm"] = stimuli["concentration_ppm"].astype("Int64")
    mixtures = pd.DataFrame(mix_rows).set_index("Mixture")

    subjects = pd.DataFrame({
        "Subject": CHANNELS, "column_in_file": list(range(4, 12)), "model": SENSOR_MODELS,
        "manufacturer": "Figaro", "technology": "MOX", "heater_voltage_V": 5,
    }).set_index("Subject")

    molecules = molecules_from_cache(cache)
    used = set(stimuli["CID"].dropna().astype(int)) | set(mixtures["CID"].astype(int))
    assert set(molecules.index) == used, (set(molecules.index), used)

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    trials.to_csv(HERE / "trials.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
