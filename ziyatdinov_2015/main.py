#!/usr/bin/env python
"""Processing workflow for ziyatdinov_2015 (UCI #308, gas sensor array under flow modulation).

Regenerates every [processed] file in manifest.toml from the committed raw UCI zip and the
frozen PubChem lookups in cids_cache.json. Deterministic and offline. See STANDARDS.md §10.

Raw input: uci308_gas_sensor_array_under_flow_modulation.zip (exact UCI download), containing
  features.csv     58 samples x (7 attributes + 16 sensors x 27 features)
  rawdata.csv.gz   928 lines = 58 samples x 16 sensors; 9 attributes + dR_t1..dR_t7500
                   (25 Hz, 300 s; values are (R(t) - R0) / R0)
"""
import gzip
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci308_gas_sensor_array_under_flow_modulation.zip"
RAW_SHA256 = "7b062960dbef1a9e8aefc62bc7dbac09bdadb8cbb40793cf2b8e122da1862f90"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

FS_HZ = 25          # sampling rate stated by UCI
N_POINTS = 7500     # 300 s x 25 Hz
BIN = 25            # physiology_2: non-overlapping 1 s bins (25 points)
N_SENSORS = 16
N_CYCLES = 13
ATTRS = ["exp", "batch", "ace_conc", "eth_conc", "gas", "lab", "col"]
ANALYTE = {"ace": "acetone", "eth": "ethanol"}

# Sensor metadata. Not part of the UCI files. Transcribed from the authors' companion repository
# github.com/variani/pulmon (commit 365c19a2ec5ee83d198cdabf1bbc6aedf494bf36), file
# examples/R/03-group-sensors/03-group-sensors.md (sha256 748922af...c9e0), which prints the
# authors' data frame `pulmon.sensors` (dat/pulmon.sensors.RData):
#   columns R, ch, act, type, volt, Rload, class. R = sensor number used in the UCI files.
#   'act' equals 'ch' for every sensor and is not repeated here.
# The repository has no license file, so the RData file itself is not redistributed; only these
# 16 x 5 factual values are used.
PULMON_SENSORS = [  # (R, ch, type, volt, Rload, class)
    (1, 5, 10, 5.0, 21, "10_5"), (2, 2, 10, 5.0, 21, "10_5"), (3, 1, 2, 5.0, 21, "2_5"),
    (4, 10, 0, 5.0, 21, "0_5"), (5, 4, 10, 5.0, 21, "10_5"), (6, 14, 11, 5.0, 21, "11_5"),
    (7, 15, 10, 5.0, 21, "10_5"), (8, 12, 20, 5.0, 21, "20_5"), (9, 11, 10, 3.3, 82, "10_3.3"),
    (10, 13, 20, 3.3, 82, "20_3.3"), (11, 3, 2, 3.3, 82, "2_3.3"), (12, 8, 11, 3.3, 82, "11_3.3"),
    (13, 0, 10, 3.3, 82, "10_3.3"), (14, 6, 10, 3.3, 82, "10_3.3"), (15, 9, 10, 3.3, 82, "10_3.3"),
    (16, 7, 0, 3.3, 82, "0_3.3"),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_raw():
    assert sha256(RAW_ZIP) == RAW_SHA256, "raw zip sha256 mismatch"
    with zipfile.ZipFile(RAW_ZIP) as z:
        feats = pd.read_csv(io.BytesIO(z.read("features.csv")))
        with gzip.open(io.BytesIO(z.read("rawdata.csv.gz")), "rt", encoding="utf-8") as fh:
            raw = pd.read_csv(fh)
    return feats, raw


def fmt_scaled(n, scale):
    """Exact decimal string of the integer n * 10**-scale (no float rounding)."""
    sign = "-" if n < 0 else ""
    s = str(abs(int(n))).rjust(scale + 1, "0")
    ip, fp = s[:-scale], s[-scale:].rstrip("0")
    return f"{sign}{ip}.{fp}" if fp else f"{sign}{ip}"


def stimuli_tables(feats):
    """One stimulus per UCI gas class ('lab'); mixtures in long form."""
    cls = (feats[["lab", "ace_conc", "eth_conc", "gas", "col"]].drop_duplicates()
           .sort_values("lab").reset_index(drop=True))
    assert cls["lab"].is_unique, "a gas class has inconsistent attributes"
    cache = json.loads(CACHE.read_text())
    cid = {name: cache["lookups"][name]["cid"] for name in ANALYTE.values()}

    stim_rows, mix_rows = [], []
    for r in cls.itertuples(index=False):
        comps = [(a, c) for a, c in (("acetone", r.ace_conc), ("ethanol", r.eth_conc)) if c > 0]
        row = {"Stimulus": r.lab, "CID": None, "Mixture": None, "name": None,
               "concentration_pct_v_v": None, "solvent": "water", "volume_uL": 10,
               "acetone_pct_v_v": r.ace_conc, "ethanol_pct_v_v": r.eth_conc,
               "gas_class": r.gas, "is_blank": len(comps) == 0, "source_plot_color": r.col}
        if len(comps) == 0:   # 'air': 10 uL of water without analyte (UCI description)
            row["name"] = "air (water blank, no analyte)"
        elif len(comps) == 1:
            a, c = comps[0]
            row.update(CID=cid[a], name=a, concentration_pct_v_v=c)
        else:
            row.update(Mixture=r.lab, name=" + ".join(a for a, _ in comps))
            for a, c in comps:
                mix_rows.append({"Mixture": r.lab, "CID": cid[a], "concentration_pct_v_v": c,
                                 "solvent": "water", "name": a})
        stim_rows.append(row)
    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    mixtures = pd.DataFrame(mix_rows).sort_values(["Mixture", "CID"]).set_index("Mixture")
    mixtures["CID"] = mixtures["CID"].astype("Int64")
    return stimuli, mixtures, cache


def molecules_table(cache, cids):
    cids = sorted({int(c) for c in cids})
    df = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID").sort_index()
    return df[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]


def subjects_table():
    s = pd.DataFrame(PULMON_SENSORS, columns=["Subject", "board_channel", "type_code",
                                              "voltage_V", "load_resistor_unit_unstated",
                                              "conditioning_class"])
    s.insert(1, "manufacturer", "Figaro")
    s.insert(2, "technology", "MOX")
    # Inferred, not stated by the source (see manifest): the 5 type codes 0/2/10/11/20 are taken
    # as the last digits of the Figaro TGS26xx model number. UCI states only "5 different TGS
    # models from Figaro Inc." and "2 sensor operating temperatures".
    s.insert(3, "model_inferred", s["type_code"].map(lambda t: f"TGS26{t:02d}"))
    return s.set_index("Subject")


def samples_table(feats, raw):
    first = raw.drop_duplicates("sample")[["sample"] + ATTRS].reset_index(drop=True)
    # features.csv has no 'sample' column; its rows are in the same order and carry the same
    # attributes as the per-sample blocks of rawdata.csv.gz (asserted), keyed by unique 'exp'.
    assert first[ATTRS].equals(feats[ATTRS]), "features.csv and rawdata.csv.gz disagree"
    assert first["exp"].is_unique
    smp = first.rename(columns={"lab": "Stimulus", "gas": "gas_class"})
    smp = smp[["sample", "exp", "batch", "Stimulus", "gas_class"]]
    return smp.sort_values("sample").set_index("sample")


def features_table(feats, samples):
    exp2sample = dict(zip(samples["exp"], samples.index))
    rows = []
    kinds = [("max", None, "S{j}_max")] + \
            [("low_freq_magnitude", k, "S{j}_r%d_Alf" % k) for k in range(1, N_CYCLES + 1)] + \
            [("high_freq_amplitude", k, "S{j}_r%d_Ahf" % k) for k in range(1, N_CYCLES + 1)]
    vcols = [c for c in feats.columns if c not in ATTRS]
    x = feats[vcols].to_numpy(dtype=np.float64) * 1e5
    n = np.rint(x).astype(np.int64)            # every feature value has <= 5 decimals
    assert np.abs(x - n).max() < 1e-6, "feature value with more than 5 decimals"
    exact = pd.DataFrame([[fmt_scaled(v, 5) for v in row] for row in n], columns=vcols)
    for i, r in enumerate(feats[ATTRS].to_dict("records")):
        r.update(exact.iloc[i].to_dict())
        for j in range(1, N_SENSORS + 1):
            for kind, k, pat in kinds:
                col = pat.format(j=j)
                rows.append((r["lab"], exp2sample[r["exp"]], j, kind, k, r[col], col))
    df = pd.DataFrame(rows, columns=["Stimulus", "sample", "Subject", "feature",
                                     "respiration_cycle", "value_dR_over_R0", "raw_column"])
    df["respiration_cycle"] = df["respiration_cycle"].astype("Int64")
    assert len(df) == len(feats) * N_SENSORS * (1 + 2 * N_CYCLES)
    order = {"max": 0, "low_freq_magnitude": 1, "high_freq_amplitude": 2}
    df = df.assign(_o=df["feature"].map(order)).sort_values(
        ["sample", "Subject", "_o", "respiration_cycle"], na_position="first").drop(columns="_o")
    return df.set_index("Stimulus")


def timeseries_table(raw):
    """1 s non-overlapping bin means of (R-R0)/R0, computed exactly in decimal arithmetic."""
    tcols = [f"dR_t{m}" for m in range(1, N_POINTS + 1)]
    assert list(raw.columns[9:]) == tcols
    x = raw[tcols].to_numpy(dtype=np.float64) * 1e5
    n = np.rint(x).astype(np.int64)            # every source value has <= 5 decimals
    assert np.abs(x - n).max() < 1e-6, "source value with more than 5 decimals"
    nbins = N_POINTS // BIN
    s = n.reshape(len(raw), nbins, BIN).sum(axis=2)   # sum in units of 1e-5
    mean_e7 = s * (100 // BIN)                 # mean = s/25 * 1e-5 = 4*s * 1e-7 (exact)
    vals = [fmt_scaled(v, 7) for v in mean_e7.ravel()]
    df = pd.DataFrame({
        "Stimulus": np.repeat(raw["lab"].to_numpy(), nbins),
        "sample": np.repeat(raw["sample"].to_numpy(), nbins),
        "Subject": np.repeat(raw["sensor"].to_numpy(), nbins),
        "t_start_s": np.tile(np.arange(nbins), len(raw)),
        "dR_over_R0_mean_1s": vals,
    })
    return df.sort_values(["sample", "Subject", "t_start_s"]).set_index("Stimulus")


def main():
    feats, raw = read_raw()
    assert raw.shape == (58 * N_SENSORS, 9 + N_POINTS) and feats.shape == (58, 7 + 16 * 27)
    stimuli, mixtures, cache = stimuli_tables(feats)
    used = set(stimuli["CID"].dropna()) | set(mixtures["CID"].dropna())
    molecules = molecules_table(cache, used)
    subjects = subjects_table()
    samples = samples_table(feats, raw)
    phys1 = features_table(feats, samples)
    phys2 = timeseries_table(raw)

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    samples.to_csv(HERE / "samples.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
