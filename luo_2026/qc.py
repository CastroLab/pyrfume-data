#!/usr/bin/env python
"""QC for luo_2026: reconcile the processed tables with the raw tarball and the source README.

Run after main.py (same LUO_2026_RAW_DIR). Writes qc_report.json. No paper is available (under
review), so counts are checked against the repository README (committed as source_README.md).
"""
import hashlib
import json
import random
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import main as M  # noqa: E402

checks = []


def check(name, expected, observed, note=""):
    checks.append({"check": name, "expected": expected, "observed": observed,
                   "pass": bool(expected == observed), "note": note})


def main():
    path, exact = M.fetch_tarball()
    check("tarball sha256 and size as recorded in manifest", True, exact)
    samples, digest = M.read_samples(path)
    check("txt content digest", M.TXT_TREE_SHA256, digest)

    # CSV copies (Chinese file names) are identical to the txt files.
    pat = re.compile(r"(SINGLE|MIXED)csv/(\d\d+)%米醋(\d\d+)%料酒(\d\d+)%酱油(\d+)号样本\.csv")
    n_csv, n_same, hdrs = 0, 0, set()
    with tarfile.open(path, "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            rel = m.name.split("/", 1)[1]
            mt = pat.fullmatch(rel)
            if not mt:
                continue
            n_csv += 1
            sub, a, b, c, n = mt.groups()
            assert int(a) % 10 == 0 and int(b) % 10 == 0 and int(c) % 10 == 0, rel
            key = (sub, f"{int(a) // 10}-{int(b) // 10}-{int(c) // 10}", int(n))
            lines = tf.extractfile(m).read().decode("utf-8-sig").strip().split("\n")
            hdrs.add(lines[0].strip())
            arr = np.array([[float(x) for x in ln.strip().split(",")] for ln in lines[1:]])
            if key in samples and arr.shape == (450, 9) and np.array_equal(arr[:, 1:], samples[key]) \
                    and np.array_equal(np.round(arr[:, 0], 1), M.TIME):
                n_same += 1
    check("n CSV files (SINGLEcsv + MIXEDcsv)", 9200, n_csv)
    check("CSV files identical to txt files (values and time)", 9200, n_same)
    check("CSV header = time + 8 sensors in README order",
          ["时间(s)," + ",".join(M.RAW_HEADERS)], sorted(hdrs))

    # Counts from the README.
    sub_n = {s: sum(1 for k in samples if k[0] == s) for s in ("SINGLE", "MIXED")}
    check("n samples total (README: 9200)", 9200, len(samples))
    check("n single-component samples (README: 1,550)", 1550, sub_n["SINGLE"])
    check("n mixture samples (README: 7,650)", 7650, sub_n["MIXED"])
    stim = pd.read_csv(HERE / "stimuli.csv", index_col="Stimulus")
    reps = {s: sum(1 for k in samples if k[1] == s) for s in stim.index}
    check("reps per single-component level (README: 50)", {"50": 31},
          {str(v): sum(1 for s in stim.index if stim.loc[s, "subset"] == "SINGLE" and reps[s] == v)
           for v in sorted({reps[s] for s in stim.index if stim.loc[s, "subset"] == "SINGLE"})})
    check("reps per mixture combination (README: 30)", {"30": 255},
          {str(v): sum(1 for s in stim.index if stim.loc[s, "subset"] == "MIXED" and reps[s] == v)
           for v in sorted({reps[s] for s in stim.index if stim.loc[s, "subset"] == "MIXED"})})
    single = stim[stim["n_condiments"] == 1]
    check("samples per condiment in SINGLE (README: 500 each)", {c: 500 for c in M.CONDIMENTS},
          {c: int(single.loc[single["name"] == c, "n_samples"].sum()) for c in M.CONDIMENTS})
    check("pure water samples (README: 50)", 50, int(stim.loc["0-0-0", "n_samples"]))
    allc = {f"{a}-{b}-{c}" for a in range(11) for b in range(11) for c in range(11) if a + b + c <= 10}
    check("stimuli = all 10%-step combinations with sum <= 100% (C(13,3) = 286)", sorted(allc, key=M.stim_sort_key),
          sorted(stim.index, key=M.stim_sort_key))
    check("mixture stimuli have >= 2 condiments (README: pure single excluded)", 255,
          int(((stim["subset"] == "MIXED") & (stim["n_condiments"] >= 2)).sum()))
    sub = pd.read_csv(HERE / "subjects.csv", index_col="Subject")
    check("sensor order (README)", M.SENSORS, list(sub["sensor_model"]))
    check("points per sample (README: 90 s x 5 Hz = 450)", 450, int(M.N_POINTS))

    # Processed tables.
    p1 = pd.read_csv(HERE / "physiology_1.csv", keep_default_na=False, dtype={"Stimulus": str})
    check("physiology_1 rows = 9200 samples x 8 sensors", 73600, len(p1))
    ds = pd.concat([pd.read_csv(HERE / f, dtype={"Stimulus": str}) for f in
                    ("physiology_2.csv", "physiology_3.csv", "physiology_4.csv")])
    check("physiology_2+3+4 rows = 9200 x 8", 73600, len(ds))
    check("physiology_1 sample_id unique per sensor", 73600, int(p1[["sample_id", "Subject"]].drop_duplicates().shape[0]))
    vmin = float(min(a.min() for a in samples.values()))
    vmax = float(max(a.max() for a in samples.values()))
    check("voltage range within 0-5 V", True, bool(0 < vmin and vmax < 5),
          f"observed min {vmin}, max {vmax}")
    check("delta_max_V >= 0 for all rows (max of exposure vs baseline mean)", True, bool((p1["delta_max_V"] >= 0).all()),
          f"n negative = {int((p1['delta_max_V'] < 0).sum())}; negative values are kept (sensor not responding / drift)")
    checks[-1]["pass"] = None  # informational only

    # Spot checks: 5 random rows of each table against the raw arrays (seeded).
    rng = random.Random(2026)
    spot = []
    for i in rng.sample(range(len(p1)), 5):
        r = p1.iloc[i]
        arr = samples[(r["subset"], r["Stimulus"], int(r["rep"]))][:, int(r["Subject"]) - 1]
        exp_b = float(arr[:150].mean())
        exp_max = float(arr[150:].max())
        ok = np.isclose(r["baseline_mean_V"], exp_b, rtol=0, atol=1e-12) and r["response_max_V"] == exp_max \
            and r["response_final_V"] == float(arr[-1])
        spot.append({"table": "physiology_1", "sample_id": r["sample_id"], "Subject": int(r["Subject"]),
                     "archive_response_max_V": float(r["response_max_V"]), "raw_max_t>30s": exp_max,
                     "archive_baseline_mean_V": float(r["baseline_mean_V"]), "raw_mean_t<=30s": exp_b,
                     "pass": bool(ok)})
    for i in rng.sample(range(len(ds)), 5):
        r = ds.iloc[i]
        arr = samples[(r["subset"], r["Stimulus"], int(r["rep"]))][:, int(r["Subject"]) - 1]
        t = rng.randrange(1, 91)
        spot.append({"table": "physiology_2-4", "sample_id": r["sample_id"], "Subject": int(r["Subject"]),
                     "t_s": t, "archive": float(r[f"V_t{t:03d}s"]), "raw_line": t * 5,
                     "raw": float(arr[t * 5 - 1]), "pass": bool(r[f"V_t{t:03d}s"] == arr[t * 5 - 1])})
    for s in rng.sample(list(stim.index), 5):
        a, b, c = (int(x) for x in s.split("-"))
        r = stim.loc[s]
        ok = [r["rice_vinegar_pct"], r["cooking_wine_pct"], r["soy_sauce_pct"]] == [10 * a, 10 * b, 10 * c]
        spot.append({"table": "stimuli", "Stimulus": s, "dir_name": s,
                     "pct": [int(r["rice_vinegar_pct"]), int(r["cooking_wine_pct"]), int(r["soy_sauce_pct"])],
                     "pass": bool(ok)})
    check("spot checks (15) pass", 15, sum(x["pass"] for x in spot))

    report = {"archive": "luo_2026", "checks": checks, "spot_checks": spot,
              "n_fail": sum(1 for c in checks if c["pass"] is False)}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({c["check"]: c["pass"] for c in checks}, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
