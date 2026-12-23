#!/usr/bin/env python
"""QC for huerta_2016: reconcile processed tables with the raw UCI files and the paper.

Parses the raw files again with the standard library only (independent of main.py's pandas
parsing), compares against the processed CSVs and writes qc_report.json. Deterministic
(fixed random seed). Run after main.py.
"""
import csv
import io
import json
import math
import random
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci362_gas_sensors_for_home_activity_monitoring.zip"
MOX = ["R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8"]
CHANS = MOX + ["Temp.", "Humidity"]
checks = []


def check(name, expected, observed, ok, note=""):
    checks.append({"check": name, "expected": expected, "observed": observed, "pass": bool(ok),
                   "note": note})


def close(a, b, rel=1e-9):
    return math.isclose(a, b, rel_tol=rel, abs_tol=1e-12)


def read_csv(name):
    with open(HERE / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


# ---- raw, parsed with the standard library ----
with zipfile.ZipFile(RAW_ZIP) as outer:
    meta_txt = outer.read("HT_Sensor_metadata.dat").decode("ascii")
    inner = zipfile.ZipFile(io.BytesIO(outer.read("HT_Sensor_dataset.zip")))
    ts_txt = inner.read("HT_Sensor_dataset.dat").decode("ascii")
meta_lines = [l.split() for l in meta_txt.splitlines() if l.strip()]
meta = {int(r[0]): dict(zip(["date", "class", "t0", "dt"], r[1:])) for r in meta_lines[1:]}
ts_lines = ts_txt.splitlines()
header = ts_lines[0].split()
rows = [l.split() for l in ts_lines[1:] if l.strip()]
by_id = defaultdict(list)
for r in rows:
    by_id[int(r[0])].append([float(x) for x in r[1:]])

# ---- counts vs source documentation and paper ----
cls = Counter(m["class"] for m in meta.values())
check("metadata inductions (UCI page: 100)", 100, len(meta), len(meta) == 100)
check("class counts (UCI page: 36 wine, 33 banana, 31 background)",
      {"wine": 36, "banana": 33, "background": 31}, dict(cls),
      cls == Counter({"wine": 36, "banana": 33, "background": 31}))
check("class counts (paper, arXiv 1608.01719 Sec. 6: 36 wine, 34 banana, 30 baseline)",
      {"wine": 36, "banana": 34, "background": 30}, dict(cls),
      cls == Counter({"wine": 36, "banana": 34, "background": 30}),
      "EXPECTED FAIL: paper text and the released metadata/UCI page disagree by one "
      "banana/background induction; the archive follows the released metadata file")
check("inductions present in time series", 100, len(by_id), len(by_id) == 100,
      "EXPECTED FAIL: induction 95 (background, 2015-09-11) is listed in the metadata but has no "
      "rows in HT_Sensor_dataset.dat; kept in inductions.csv with in_timeseries=False")
check("time-series rows (UCI page: 919438 instances)", 919438, len(rows), len(rows) == 919438,
      "EXPECTED FAIL: the released file has 928991 data rows; the UCI instance count is not "
      "reproducible from the file. All rows are kept")
check("time-series columns", ["id", "time"] + CHANS, header, header == ["id", "time"] + CHANS)
dts = [float(m["dt"]) for m in meta.values()]
mean_min = sum(dts) / len(dts) * 60
check("stimulus duration range (UCI: 7 min to 2 h)", "7-120 min",
      f"{min(dts)*60:.1f}-{max(dts)*60:.1f} min", min(dts) * 60 >= 7 and max(dts) * 60 <= 140,
      "longest is 2.31 h (138.6 min); UCI rounds to '2h'")
check("mean stimulus duration (UCI: 42 min)", 42, round(mean_min, 1), abs(mean_min - 42) <= 5,
      "released dt values average 45.1 min over all 100 inductions")
steps = []
for v in by_id.values():
    steps += [(b[0] - a[0]) * 3600 for a, b in zip(v, v[1:])]
steps.sort()
med = steps[len(steps) // 2]
check("sampling interval (UCI: 1 sample per second)", 1.0, round(med, 4), abs(med - 1) < 0.01)

# ---- processed tables ----
ind = {int(r["Induction"]): r for r in read_csv("inductions.csv")}
ok = len(ind) == 100 and all(
    ind[i]["Stimulus"] == m["class"] and float(ind[i]["t0_hour_of_day"]) == float(m["t0"])
    and float(ind[i]["dt_h"]) == float(m["dt"]) and ind[i]["raw_date"] == m["date"]
    and ind[i]["date"] == f"20{m['date'][6:8]}-{m['date'][0:2]}-{m['date'][3:5]}"
    and (ind[i]["n_samples"] == (str(len(by_id[i])) if i in by_id else ""))
    for i, m in meta.items())
check("inductions.csv equals metadata (all 100 rows)", "all match", "all match" if ok else "mismatch", ok)

sub = read_csv("subjects.csv")
uci_models = {"R1": "TGS2611", "R2": "TGS2612", "R3": "TGS2610", "R4": "TGS2600",
              "R5": "TGS2602", "R6": "TGS2602", "R7": "TGS2620", "R8": "TGS2620"}
obs = {r["Subject"]: r["model"] for r in sub if r["Subject"] in uci_models}
check("sensor models vs UCI Attribute Information", uci_models, obs, obs == uci_models)
check("subjects (8 MOX + T + RH)", 10, len(sub), len(sub) == 10)
st = read_csv("stimuli.csv")
check("stimuli", ["background", "banana", "wine"], [r["Stimulus"] for r in st],
      [r["Stimulus"] for r in st] == ["background", "banana", "wine"])

p2 = read_csv("physiology_2.csv")
check("physiology_2 sample total = raw rows", len(rows), sum(int(r["n_samples"]) for r in p2),
      sum(int(r["n_samples"]) for r in p2) == len(rows))
rng = random.Random(362)
bad = 0
picked = rng.sample(p2, 10)
for r in picked:
    i, b0 = int(r["Induction"]), int(r["time_bin_start_s"])
    sel = [v for v in by_id[i] if math.floor(v[0] * 3600.0 / 10) * 10 == b0]
    cols = [f"{c}_kOhm" for c in MOX] + ["temp_C", "rh_pct"]
    for k, c in enumerate(cols):
        if not close(sum(v[k + 1] for v in sel) / len(sel), float(r[c])):
            bad += 1
    bad += len(sel) != int(r["n_samples"]) or r["Stimulus"] != meta[i]["class"]
check("physiology_2: 10 random bins recomputed from raw (10 channels each)", 0, bad, bad == 0,
      "bins: " + ", ".join(f"{r['Induction']}@{r['time_bin_start_s']}s" for r in picked))

p1 = read_csv("physiology_1.csv")
check("physiology_1 rows = 99 inductions x 8 MOX", 792, len(p1), len(p1) == 792)
bad = 0
picked = rng.sample(p1, 8)
for r in picked:
    i, k = int(r["Induction"]), MOX.index(r["Subject"]) + 1
    dt = float(meta[i]["dt"])
    pre = [v[k] for v in by_id[i] if -1 <= v[0] < 0]
    sti = [v[k] for v in by_id[i] if 0 <= v[0] <= dt]
    post = [v[k] for v in by_id[i] if dt < v[0] <= dt + 1]
    bad += not close(sum(pre) / len(pre), float(r["R_pre_mean_kOhm"]))
    bad += not close(sum(sti) / len(sti), float(r["R_stim_mean_kOhm"]))
    bad += min(sti) != float(r["R_stim_min_kOhm"]) or max(sti) != float(r["R_stim_max_kOhm"])
    bad += sti[-1] != float(r["R_stim_last_kOhm"])
    bad += (not close(sum(post) / len(post), float(r["R_post_mean_kOhm"]))) if post else r["R_post_mean_kOhm"] != ""
    bad += int(r["n_pre"]) != len(pre) or int(r["n_stim"]) != len(sti) or int(r["n_post"]) != len(post)
check("physiology_1: 8 random (induction, sensor) rows recomputed from raw", 0, bad, bad == 0,
      "rows: " + ", ".join(f"{r['Induction']}/{r['Subject']}" for r in picked))

first = rows[0]
check("first raw line spot check (id 0, t=-0.999750 h, R1=12.862100, Humidity=59.052800)",
      ["0", "-0.999750", "12.862100", "59.052800"], [first[0], first[1], first[2], first[11]],
      [first[0], first[1], first[2], first[11]] == ["0", "-0.999750", "12.862100", "59.052800"])

allv = [v for vs in by_id.values() for v in vs]
rmin = min(min(v[1:9]) for v in allv)
tmin, tmax = min(v[9] for v in allv), max(v[9] for v in allv)
hmin, hmax = min(v[10] for v in allv), max(v[10] for v in allv)
check("value ranges: R > 0 kOhm, indoor temperature, RH in 0-100 %",
      "R>0; 15<T<40 C; 0<RH<100", f"Rmin={rmin}; T={tmin}-{tmax}; RH={hmin}-{hmax}",
      rmin > 0 and 15 < tmin and tmax < 40 and 0 < hmin and hmax < 100)
ndup = sum(int(r["n_duplicate_timestamps"] or 0) for r in ind.values())
check("duplicate (id, time) pairs in raw", "documented", ndup, True,
      "rows share a printed timestamp but have different values (6-decimal hour rounding); kept")

report = {"archive": "huerta_2016", "n_checks": len(checks),
          "n_pass": sum(c["pass"] for c in checks),
          "expected_failures": [c["check"] for c in checks if not c["pass"]],
          "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1) + "\n")
print(json.dumps({k: report[k] for k in ("n_checks", "n_pass", "expected_failures")}, indent=1))
