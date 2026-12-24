#!/usr/bin/env python
"""Processing workflow for ulkcdi (ULKCDI/smell-datasets, University of Kentucky IBI Innovation Core).

Regenerates every [processed] file in manifest.toml from the committed raw tarball
(codeload.github.com snapshot of commit 371cbd367a4430def530a550f9d098f7f6a1863f), deterministically
and offline. No PubChem lookups: all stimuli are commercial beverages / ambient air (no molecules).

Raw layout inside the tarball (prefix smell-datasets-<sha>/raw_data/):
  fw_3_0_1/smell_annotator/*.csv  48 runs exported by smell.Annotator: comment lines
      '#csv_version', '#measurement,"<JSON>"', '#fan_level,<n>', '#baseLevel|<ts>,<66 values>',
      '#header:timestamp,ch1..ch64,humidity,temperature', then one row per sample (~2.4 s apart).
  fw_2_0_1/smell_sensor_usb/*.csv  9 runs: ',count,s_0..s_63,temperature,humidity', 120 samples
      each, no timestamps, no metadata.
"""
import csv
import hashlib
import io
import json
import re
import tarfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_TAR = HERE / "smell-datasets-371cbd3.tar.gz"
RAW_SHA256 = "b2d5f9d80416908230a769d6db36aadffa8282f8c40a205a9b6e7d858df24305"
PREFIX = "smell-datasets-371cbd367a4430def530a550f9d098f7f6a1863f/raw_data/"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
N_CH = 64

# Channels dropped as "not active" by the source's own parser (dataset_gen.py, channel_map entries
# equal to 999 in create_dataset). Recorded per subject, NOT applied: all 64 channels are kept.
SOURCE_PARSER_DROPPED = {1, 2, 15, 16, 17, 18, 19, 20, 21, 31, 32, 33, 34, 47, 48, 49, 50, 63, 64}

# Class codes from the repository README ("15 different smells"); the label of a fw_3_0_1 run is
# derived exactly as dataset_gen.py does: metadata name, '_' -> ' ', lowercase, digits removed, strip.
README_CLASSES = ["ambient air", "ambient room", "cocacola", "cocacola cold", "dasani water",
                  "dasani water cold", "motts applejuice", "motts applejuice cold", "pureleaf sweettea",
                  "pureleaf sweettea cold", "redbull", "redbull cold", "starbucks dark coffee cold",
                  "starbucks dark roast coffee", "starbucks dark roast coffee hot"]

# Curator annotation of each class (product named in the label; serving condition from the
# fw_3_0_1 README: round 1 "Beverages of room temperature (excluding coffee, which was measured
# hot)", round 2 "Beverages were refridgerated then measured at cool temperatures", ambient office
# air recorded in both rounds). fw_2_0_1 has no README text, so its two classes are unspecified.
STIM_INFO = {
    "ambient air": ("ambient office air", "ambient (round 2)"),
    "ambient room": ("ambient office air", "ambient (round 1)"),
    "cocacola": ("Coca-Cola soft drink", "room temperature"),
    "cocacola cold": ("Coca-Cola soft drink", "refrigerated"),
    "dasani water": ("Dasani bottled water", "room temperature"),
    "dasani water cold": ("Dasani bottled water", "refrigerated"),
    "motts applejuice": ("Mott's apple juice", "room temperature"),
    "motts applejuice cold": ("Mott's apple juice", "refrigerated"),
    "pureleaf sweettea": ("Pure Leaf sweet tea", "room temperature"),
    "pureleaf sweettea cold": ("Pure Leaf sweet tea", "refrigerated"),
    "redbull": ("Red Bull energy drink", "room temperature"),
    "redbull cold": ("Red Bull energy drink", "refrigerated"),
    "starbucks dark coffee cold": ("Starbucks dark roast coffee", "refrigerated"),
    # Single run 'Starbucks Dark Roast Coffee 4' (196 s, started 14:37 UTC in round 1): the label
    # lacks 'hot' but round 1 coffee was measured hot per the README. Kept as its own source class.
    "starbucks dark roast coffee": ("Starbucks dark roast coffee", "hot (inferred from round 1; label lacks 'hot')"),
    "starbucks dark roast coffee hot": ("Starbucks dark roast coffee", "hot"),
    "coffee hkrb": ("coffee (unspecified)", "unspecified"),
    "normal hkrb": ("'normal' (unspecified; likely ambient air, not stated)", "unspecified"),
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def source_label(name):
    """dataset_gen.py parse_raw_file label normalisation."""
    name = name.replace("_", " ").lower()
    name = "".join(ch for ch in name if not ch.isdigit())
    return name.strip()


def parse_fw3(relpath, text):
    lines = text.splitlines()
    meta = fan = base = header = None
    data = []
    for ln in lines:
        if ln.startswith("#measurement"):
            full = json.loads(next(csv.reader([ln]))[1])
            meta = full["data"]
        elif ln.startswith("#fan_level"):
            fan = int(ln.split(",")[1])
        elif ln.startswith("#baseLevel"):
            base = ln
        elif ln.startswith("#header:"):
            header = ln[len("#header:"):].split(",")
        elif ln.startswith("#"):
            continue
        elif ln.strip():
            data.append(ln)
    expected = ["timestamp"] + [f"ch{i}" for i in range(1, N_CH + 1)] + ["humidity", "temperature"]
    assert header == expected, relpath
    df = pd.read_csv(io.StringIO("\n".join(data)), header=None, names=header, dtype={"timestamp": str})
    # QC: the #baseLevel row is identical to the first sample (timestamp and all values) in every
    # run, so it carries no extra information and is not exported separately.
    btok = base.split(",")
    assert btok[0].split("|")[1] == data[0].split(",")[0] and btok[1:] == data[0].split(",")[1:], relpath
    ts = pd.to_datetime(df["timestamp"], utc=True)
    det = meta["device_info"]["detectors_info"]
    run = {
        "source_file": relpath,
        "firmware_dir": "fw_3_0_1",
        "measurement_name": meta["name"],
        "measurement_id": meta["id"],
        "measurement_type": meta["measurement_type"],
        "started_at": meta["started_at"],
        "stopped_at": meta["stopped_at"],
        "measurement_duration_s": meta["measurement_duration"],
        "measurement_size": meta["measurement_size"],
        "fan_state": meta["fan_state"],
        "fan_level": fan,
        "connection_type": meta["connection_type"],
        "substance_category": ";".join(str(s["substance_info"]["category"] or "") for s in meta["measurement_substance_info"]),
        "substance_name": ";".join(str(s["substance_info"]["name"] or "") for s in meta["measurement_substance_info"]),
        "device_type": f'{meta["device_info"]["device_type_info"]["name"]} {meta["device_info"]["device_type_info"]["version"]}',
        "device_serial": meta["device_info"]["serial_number"],
        "device_firmware_version": meta["device_info"]["device_firmware_info"]["version"],
        "detectors": ";".join(f'{d["detector_position"]}:{d["detector"]["detector_type"]["name"]}:'
                              f'batch{d["detector"]["batch_id"]}-slot{d["detector"]["slot_id"]}-id{d["detector"]["production_detector_id"]}'
                              for d in det),
        "app_version": full["appVersion"],
    }
    # The '#measurement' JSON also holds the operator's account name ('owner') and the device MAC
    # address; neither is exported to processed tables.
    samples = pd.DataFrame({
        "timestamp": df["timestamp"],
        "elapsed_s": ((ts - ts.iloc[0]).dt.total_seconds()).round(3),
        "temperature": df["temperature"],
        "humidity": df["humidity"],
    })
    values = df[[f"ch{i}" for i in range(1, N_CH + 1)]].to_numpy()
    return source_label(meta["name"]), run, samples, values


def parse_fw2(relpath, text):
    df = pd.read_csv(io.StringIO(text))
    expected = ["Unnamed: 0", "count"] + [f"s_{i}" for i in range(N_CH)] + ["temperature", "humidity"]
    assert list(df.columns) == expected, relpath
    assert (df["count"] == df["Unnamed: 0"]).all() and (df["count"] == range(len(df))).all(), relpath
    stem = Path(relpath).stem
    run = {"source_file": relpath, "firmware_dir": "fw_2_0_1", "measurement_name": stem}
    samples = pd.DataFrame({"timestamp": None, "elapsed_s": float("nan"),
                            "temperature": df["temperature"], "humidity": df["humidity"]})
    # s_k is taken as ch(k+1): same 64-channel device layout; per-channel value levels match the
    # fw_3_0_1 files channel for channel (see qc_report.json).
    values = df[[f"s_{i}" for i in range(N_CH)]].to_numpy()
    return source_label(stem), run, samples, values


def main():
    assert sha256(RAW_TAR) == RAW_SHA256, "raw tarball checksum mismatch"
    runs = []
    with tarfile.open(RAW_TAR, "r:gz") as tf:
        members = sorted(m.name for m in tf.getmembers() if m.isfile() and m.name.startswith(PREFIX)
                         and m.name.endswith(".csv"))
        for name in members:
            rel = name[len(PREFIX):]
            text = tf.extractfile(name).read().decode("utf-8")
            if rel.startswith("fw_3_0_1/"):
                runs.append(parse_fw3("raw_data/" + rel, text))
            elif rel.startswith("fw_2_0_1/"):
                runs.append(parse_fw2("raw_data/" + rel, text))
            else:
                raise ValueError(rel)
    # Run order: fw_3_0_1 by start time, then fw_2_0_1 by file name.
    runs.sort(key=lambda r: (r[1]["firmware_dir"] != "fw_3_0_1", r[1].get("started_at") or "", r[1]["source_file"]))

    labels = sorted({r[0] for r in runs})
    assert set(labels) == set(STIM_INFO), set(labels) ^ set(STIM_INFO)
    stim_id = {lab: lab.replace(" ", "_") for lab in labels}

    run_rows, env_rows, phys = [], [], []
    for k, (lab, run, samples, values) in enumerate(runs, start=1):
        n = len(samples)
        row = {"run": k, "Stimulus": stim_id[lab]}
        row.update(run)
        row["n_samples"] = n
        if run["firmware_dir"] == "fw_3_0_1":
            # Two collection rounds on 2023-03-31 (README): round 1 13:34-14:41 UTC, round 2 19:39-20:52 UTC.
            row["round"] = 1 if run["started_at"] < "2023-03-31T17:00" else 2
        run_rows.append(row)
        s = samples.copy()
        s.insert(0, "sample", range(1, n + 1))
        s.insert(0, "run", k)
        s.insert(0, "Stimulus", stim_id[lab])
        env_rows.append(s)
        p = pd.DataFrame({
            "Stimulus": stim_id[lab],
            "Subject": [c for _ in range(n) for c in range(1, N_CH + 1)],
            "run": k,
            "sample": [i for i in range(1, n + 1) for _ in range(N_CH)],
            "elapsed_s": [e for e in samples["elapsed_s"] for _ in range(N_CH)],
            "value": values.reshape(-1),
        })
        phys.append(p)

    runs_df = pd.DataFrame(run_rows).set_index("run")
    runs_df["round"] = runs_df["round"].astype("Int64")
    for c in ["measurement_id", "measurement_duration_s", "fan_state", "fan_level"]:
        runs_df[c] = runs_df[c].astype("Int64")
    env = pd.concat(env_rows, ignore_index=True).set_index("Stimulus")
    phys = pd.concat(phys, ignore_index=True).set_index("Stimulus")

    counts = runs_df.groupby("Stimulus").size()
    stimuli = pd.DataFrame([{
        "Stimulus": stim_id[lab],
        "name": lab,
        "product": STIM_INFO[lab][0],
        "serving_condition": STIM_INFO[lab][1],
        "substance_name": ";".join(sorted(set(runs_df.loc[runs_df["Stimulus"] == stim_id[lab], "substance_name"].dropna()))) or None,
        "source_class_code": README_CLASSES.index(lab) if lab in README_CLASSES else None,
        "firmware_dir": runs_df.loc[runs_df["Stimulus"] == stim_id[lab], "firmware_dir"].iloc[0],
        "n_runs": int(counts[stim_id[lab]]),
    } for lab in labels]).set_index("Stimulus")
    stimuli["source_class_code"] = stimuli["source_class_code"].astype("Int64")

    subjects = pd.DataFrame({
        "Subject": range(1, N_CH + 1),
        "channel": [f"ch{i}" for i in range(1, N_CH + 1)],
        "channel_fw2": [f"s_{i - 1}" for i in range(1, N_CH + 1)],
        "device": "Smell Inspector (Smart Nanotubes Technologies)",
        "technology": "not stated by source",
        "source_parser_active": [i not in SOURCE_PARSER_DROPPED for i in range(1, N_CH + 1)],
    }).set_index("Subject")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    runs_df.to_csv(HERE / "runs.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    env.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
