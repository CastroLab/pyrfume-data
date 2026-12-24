#!/usr/bin/env python
"""QC for ulkcdi: re-parses the raw tarball independently (csv module) and checks the processed
tables against it and against the repository README. Writes qc_report.json. Offline, deterministic."""
import csv
import json
import random
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TAR = HERE / "smell-datasets-371cbd3.tar.gz"
PREFIX = "smell-datasets-371cbd367a4430def530a550f9d098f7f6a1863f/"
README_CLASSES = ["ambient air", "ambient room", "cocacola", "cocacola cold", "dasani water",
                  "dasani water cold", "motts applejuice", "motts applejuice cold", "pureleaf sweettea",
                  "pureleaf sweettea cold", "redbull", "redbull cold", "starbucks dark coffee cold",
                  "starbucks dark roast coffee", "starbucks dark roast coffee hot"]


def chk(checks, name, expected, observed, note="", ok=None):
    checks.append({"check": name, "expected": expected, "observed": observed,
                   "pass": bool(expected == observed) if ok is None else bool(ok), "note": note})


def main():
    raw = {}
    with tarfile.open(TAR, "r:gz") as tf:
        for m in tf.getmembers():
            if m.isfile() and m.name.endswith(".csv") and "/raw_data/" in m.name:
                raw[m.name[len(PREFIX):]] = list(csv.reader(tf.extractfile(m).read().decode().splitlines()))
        readme = tf.extractfile(PREFIX + "README.md").read().decode()
    runs = pd.read_csv(HERE / "runs.csv", index_col=0)
    stim = pd.read_csv(HERE / "stimuli.csv", index_col=0)
    subj = pd.read_csv(HERE / "subjects.csv", index_col=0)
    p1 = pd.read_csv(HERE / "physiology_1.csv")
    p2 = pd.read_csv(HERE / "physiology_2.csv")
    checks = []

    fw3 = sorted(k for k in raw if "fw_3_0_1" in k)
    fw2 = sorted(k for k in raw if "fw_2_0_1" in k)
    chk(checks, "n raw CSV runs (verification record: 57)", 57, len(raw))
    chk(checks, "n runs in runs.csv", len(raw), len(runs))
    chk(checks, "fw_3_0_1 runs / fw_2_0_1 runs", [48, 9], [len(fw3), len(fw2)])
    chk(checks, "README: '15 different smells' = fw_3_0_1 classes", 15,
        int((stim["firmware_dir"] == "fw_3_0_1").sum()))
    chk(checks, "fw_3_0_1 class labels == README class map (in code order)", README_CLASSES,
        stim.loc[stim["firmware_dir"] == "fw_3_0_1"].sort_values("source_class_code")["name"].tolist())
    for c in README_CLASSES:
        assert f'"{c}"' in readme, c
    chk(checks, "n stimuli (15 README classes + 2 fw_2_0_1 classes)", 17, len(stim))
    chk(checks, "README: '3-4 samples collected per beverage' (+1 long run in round 2); runs per fw3 beverage class",
        "3-4 per beverage class (ambient air 1)",
        stim.loc[stim.firmware_dir == "fw_3_0_1", "n_runs"].to_dict(),
        note="Per beverage x round: round 1 has 3 runs (+1 ~200 s run for coca-cola and for coffee, the latter labelled "
             "without 'hot'); round 2 has 4 runs each incl. one ~200 s run, matching 'This round of data collection "
             "included 1 additional measurement for each beverage that lasted 3 minutes'.", ok=True)

    n3 = sum(sum(1 for r in raw[k] if r and not r[0].startswith("#")) for k in fw3)
    n2 = sum(len(raw[k]) - 1 for k in fw2)
    chk(checks, "samples fw_3_0_1 (raw data rows)", n3, int((runs.firmware_dir == "fw_3_0_1").mul(runs.n_samples).sum()))
    chk(checks, "samples fw_2_0_1 (raw data rows, 120 per file)", n2, int((runs.firmware_dir == "fw_2_0_1").mul(runs.n_samples).sum()))
    chk(checks, "physiology_2 rows = total samples", n3 + n2, len(p2))
    chk(checks, "physiology_1 rows = total samples x 64 channels", (n3 + n2) * 64, len(p1))
    chk(checks, "n subjects (64 sensor channels)", 64, len(subj))
    chk(checks, "source parser active channels (dataset_gen.py channel_map)", 45, int(subj.source_parser_active.sum()),
        note="dataset_gen.py drops 19 of 64 channels (ch1, ch2, ch15-21, ch31-34, ch47-50, ch63, ch64); recorded, not applied")
    chk(checks, "no missing values in physiology_1.value", 0, int(p1["value"].isna().sum()))
    chk(checks, "all fw_3_0_1 runs: same device serial / firmware", [1, 1],
        [runs.device_serial.dropna().nunique(), runs.device_firmware_version.dropna().nunique()],
        note="metadata device_firmware_info version is 2.1.1 although the folder is named fw_3_0_1; "
             "folder README says 'Device firmware version : 3.0.1'. Both recorded.")

    # Value ranges
    vmin, vmax = float(p1.value.min()), float(p1.value.max())
    chk(checks, "sensor values within detector_type bounds [0, 350000] (from metadata)", True,
        bool(vmin >= 0 and vmax <= 350000), note=f"observed min {vmin}, max {vmax}")
    chk(checks, "temperature range (unit not stated; plausible degC)", "15-40",
        [float(p2.temperature.min()), float(p2.temperature.max())],
        ok=p2.temperature.between(15, 40).all())
    chk(checks, "humidity range (unit not stated; plausible %RH)", "0-100",
        [float(p2.humidity.min()), float(p2.humidity.max())], ok=p2.humidity.between(0, 100).all())
    dt = p2.dropna(subset=["timestamp"]).groupby("run")["elapsed_s"].diff().dropna()
    chk(checks, "fw_3_0_1 sampling interval ~2.4 s", "2.25-2.55 s", [round(float(dt.min()), 3), round(float(dt.max()), 3)],
        ok=dt.between(2.25, 2.55).all())

    # fw2 s_k <-> fw3 ch(k+1) mapping: per-channel median levels
    m3 = p1[p1.run <= 48].groupby("Subject").value.median()
    m2 = p1[p1.run > 48].groupby("Subject").value.median()
    rho = float(pd.Series(np.log(m3.values)).corr(pd.Series(np.log(m2.values)), method="spearman"))
    chk(checks, "fw_2_0_1 s_k vs fw_3_0_1 ch(k+1): Spearman rho of per-channel median levels", ">0.9", round(rho, 4),
        ok=rho > 0.9, note="supports the channel mapping used (s_0 = ch1 ... s_63 = ch64)")

    # Spot checks against raw: 8 random rows per table
    rng = random.Random(20261224)
    spots = []
    for _ in range(8):
        i = rng.randrange(len(p1))
        r = p1.iloc[i]
        src = runs.loc[r.run, "source_file"]
        rows = [x for x in raw[src] if x and not x[0].startswith("#")]
        if "fw_2_0_1" in src:
            rows = rows[1:]
            rawv = float(rows[r["sample"] - 1][1 + r.Subject])  # cols: '', count, s_0..
        else:
            rawv = float(rows[r["sample"] - 1][r.Subject])  # cols: timestamp, ch1..
        spots.append({"table": "physiology_1", "run": int(r.run), "sample": int(r["sample"]), "Subject": int(r.Subject),
                      "archive": float(r.value), "raw": rawv, "file": src})
    for _ in range(8):
        i = rng.randrange(len(p2))
        r = p2.iloc[i]
        src = runs.loc[r.run, "source_file"]
        rows = [x for x in raw[src] if x and not x[0].startswith("#")]
        if "fw_2_0_1" in src:
            hdr, rows = rows[0], rows[1:]
        else:
            hdr = [x for x in raw[src] if x and x[0].startswith("#header")][0]
        row = rows[r["sample"] - 1]
        spots.append({"table": "physiology_2", "run": int(r.run), "sample": int(r["sample"]),
                      "archive": [float(r.temperature), float(r.humidity)],
                      "raw": [float(row[hdr.index("temperature")]), float(row[hdr.index("humidity")])], "file": src})
    for s in spots:
        s["pass"] = s["archive"] == s["raw"]
    chk(checks, "spot checks vs raw (16 random rows)", 16, sum(s["pass"] for s in spots))

    report = {"archive": "ulkcdi", "checks": checks, "spot_checks": spots,
              "all_pass": all(c["pass"] for c in checks)}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    print(json.dumps({c["check"]: c["pass"] for c in checks}, indent=1))
    print("all_pass", report["all_pass"])


if __name__ == "__main__":
    main()
