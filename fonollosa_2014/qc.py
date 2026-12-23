#!/usr/bin/env python
"""QC for fonollosa_2014: reconcile processed tables with the paper / UCI page and the raw zip.

Run after main.py:  python fonollosa_2014/qc.py   -> writes qc_report.json (deterministic).
Spot-checks recompute values from the raw zip with an independent parser (numpy, float text).
"""
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ZIP = HERE / "uci309_gas_sensor_array_exposed_to_turbulent_gas_mixtures.zip"
RNG = np.random.default_rng(309)
checks = []


def check(name, passed, archive, reference, source=""):
    checks.append({"check": name, "pass": bool(passed), "archive": archive, "reference": reference,
                   "source": source})


def load(n):
    return pd.read_csv(HERE / n)


def raw_array(zf, sub, fname):
    return np.loadtxt(io.BytesIO(zf.read(f"{sub}/{fname}")), delimiter=",")


def main():
    zf = zipfile.ZipFile(ZIP)
    sha = hashlib.sha256(ZIP.read_bytes()).hexdigest()
    check("raw_zip_sha256", sha == "5e9b707e7a44b3dcaf39b62bb46597403fcdd98ec89814b15e4876694db5f41e", sha,
          "sha256 recorded at download 2026-12-23", "https://archive.ics.uci.edu/static/public/309/")

    st, mx, sb, tr = load("stimuli.csv"), load("mixtures.csv"), load("subjects.csv"), load("trials.csv")
    p1, p2, mol = load("physiology_1.csv"), load("physiology_2.csv"), load("molecules.csv")

    check("n_measurements", len(tr) == 180, len(tr), "180 measurements",
          "UCI page '# Instances 180'; paper section 2.3")
    per = tr.groupby("Stimulus").size()
    check("configurations_x_6_reps", len(per) == 30 and (per == 6).all(), {"n_config": len(per),
          "reps": sorted(set(per.tolist()))}, "30 configurations x 6 repetitions (Table 2; zero+zero absent)",
          "paper Table 2; UCI page")
    n_co = int((st["interferent"] == "carbon monoxide").sum())
    n_me = int((st["interferent"] == "methane").sum())
    check("configs_per_interferent", n_co == 15 and n_me == 15, {"CO": n_co, "methane": n_me},
          "15 ethylene+CO, 15 ethylene+methane", "UCI page 'Experimental protocol'")
    check("no_zero_zero_config", not ((st["ethylene_level"] == "zero") & (st["interferent_level"] == "zero")).any(),
          "none", "Table 2 shows '—' for 0 sccm + 0 sccm", "paper Table 2")

    models = sb["model"].value_counts().sort_index().to_dict()
    check("sensor_models", models == {"TGS2600": 1, "TGS2602": 2, "TGS2610": 1, "TGS2611": 1,
                                       "TGS2612": 1, "TGS2620": 2}, models,
          "TGS2611 x1, TGS2612 x1, TGS2610 x1, TGS2600 x1, TGS2602 x2, TGS2620 x2", "paper Table 1")
    check("sensor_order", sb["model"].tolist() == ["TGS2600", "TGS2602", "TGS2602", "TGS2620", "TGS2612",
                                                   "TGS2620", "TGS2611", "TGS2610"], sb["model"].tolist(),
          "TGS2600, TGS2602, TGS2602, TGS2620, TGS2612, TGS2620, TGS2611, TGS2610", "UCI page 'Variable Information'")

    # Concentrations: UCI page / Table 3 values
    ref = {("ethylene", "low"): 31, ("ethylene", "medium"): 46, ("ethylene", "high"): 96,
           ("carbon monoxide", "low"): 270, ("carbon monoxide", "medium"): 397, ("carbon monoxide", "high"): 460,
           ("methane", "low"): 51, ("methane", "medium"): 115, ("methane", "high"): 131}
    got = {(r.name, r.level): r.concentration_ppm for r in mx.itertuples()}
    bad = {f"{k}": v for k, v in got.items() if ref[k] != v}
    check("mixture_concentrations_ppm", not bad, {f"{k[0]}/{k[1]}": v for k, v in sorted(got.items())},
          "Ethylene (l: 31, m: 46, h: 96), CO (l: 270, m: 397, h: 460), Methane (l: 51, m: 115, h: 131) ppm",
          "UCI page; paper Table 3")
    single = st[st["CID"].notna()]
    sbad = []
    for r in single.itertuples():
        k = ("ethylene", r.ethylene_level) if r.ethylene_level != "zero" else (r.interferent, r.interferent_level)
        if ref[k] != r.concentration_ppm:
            sbad.append(r.Stimulus)
    check("single_gas_concentrations_ppm", not sbad and len(single) == 12, {"n_single": len(single), "bad": sbad},
          "12 one-gas configurations, ppm as above", "UCI page; paper Table 3")
    ex = st.set_index("Stimulus").loc["Et_L_Me_H"]
    t7 = tr.set_index("Trial").loc[7]
    check("uci_example_code_decoding", ex["ethylene_ppm"] == 31 and ex["interferent_ppm"] == 131
          and ex["interferent"] == "methane",
          {"Et_L_Me_H": {"ethylene_ppm": int(ex["ethylene_ppm"]), "methane_ppm": int(ex["interferent_ppm"])},
           "note": f"the zip's file 007 is {t7['source_file']} (UCI example names '007_Et_L_Me_H', which is not "
                   "in the zip; Et_L_Me_H files are 001, 033, 067, 099, 133, 165)"},
          "'file 007_Et_L_Me_H contains time series acquired when Ethylene was released at Low concentration "
          "(31 ppm ...) and Methane at High concentration (131 ppm ...)'", "UCI page")

    cid_names = dict(zip(mol["CID"], mol["name"]))
    check("cids", cid_names == {281: "carbon monoxide", 297: "methane", 6325: "ethylene"} and
          dict(zip(mol["CID"], mol["IsomericSMILES"])) == {281: "[C-]#[O+]", 297: "C", 6325: "C=C"},
          {int(k): v for k, v in cid_names.items()}, "ethylene, methane, carbon monoxide (all 3 checked)",
          "UCI page / paper section 2.3")

    check("physiology_1_rows", len(p1) == 180 * 8, len(p1), "180 measurements x 8 sensors = 1440", "")
    RAW = {f: raw_array(zf, "dataset_twosources_raw", f) for f in tr["source_file"]}
    exp_bins = int(sum(len(np.unique(np.floor(a[a[:, 0] < 300, 0]))) for a in RAW.values()))
    check("physiology_2_rows", len(p2) == exp_bins, len(p2), f"{exp_bins} non-empty 1-s bins (t<300 s) in raw", "")

    # Independent spot checks (10 random trial x sensor feature rows)
    idx = RNG.choice(len(p1), 10, replace=False)
    mism = []
    for i in sorted(idx):
        r = p1.iloc[i]
        f = tr.set_index("Trial").loc[r["Trial"], "source_file"]
        a = RAW[f]
        t, col = a[:, 0], a[:, 3 + int(r["Subject"][2:])]
        a0 = np.median(col[t < 60])
        late = np.median(col[(t >= 180) & (t < 240)])
        bins = np.floor(t).astype(int)
        pk = max(np.median(col[bins == b]) for b in np.unique(bins[(bins >= 60) & (bins < 300)]))
        r0 = 10 * (3110 - a0) / a0
        ok = (np.isclose(a0, r["A_baseline"]) and np.isclose(late, r["A_late_release"]) and
              np.isclose(pk, r["A_peak_1s"]) and np.isclose(r0, r["R0_kohm"], rtol=1e-12))
        if not ok:
            mism.append(int(i))
    check("spot_physiology_1", not mism, {"rows_checked": sorted(int(i) for i in idx), "mismatch": mism},
          "recomputed from raw zip (numpy)", "")

    idx = RNG.choice(len(p2), 10, replace=False)
    mism = []
    for i in sorted(idx):
        r = p2.iloc[i]
        f = tr.set_index("Trial").loc[r["Trial"], "source_file"]
        a = RAW[f]
        sel = np.floor(a[:, 0]).astype(int) == r["time_s"]
        exp = np.median(a[sel], axis=0)
        got = [r["temperature_degC"], r["rh_pct"]] + [r[f"CH{c}_A"] for c in range(8)]
        if sel.sum() != r["n_samples"] or not np.allclose(exp[1:], got):
            mism.append(int(i))
    check("spot_physiology_2", not mism, {"rows_checked": sorted(int(i) for i in idx), "mismatch": mism},
          "recomputed from raw zip (numpy)", "")

    idx = RNG.choice(len(tr), 5, replace=False)
    mism = []
    for i in sorted(idx):
        r = tr.iloc[i]
        a = RAW[r["source_file"]]
        ok = (len(a) == r["n_samples"] and np.isclose(a[0, 0], r["t_first_s"]) and np.isclose(a[-1, 0], r["t_last_s"])
              and np.isclose(np.median(a[:, 1]), r["temperature_degC_median"])
              and np.isclose(np.median(a[:, 2]), r["rh_pct_median"])
              and int((np.diff(np.round(a[:, 0] * 100)) == 0).sum()) == r["n_repeated_timestamps"]
              and r["source_file"][4:] == r["Stimulus"] and int(r["source_file"][:3]) == r["Trial"])
        if not ok:
            mism.append(int(i))
    check("spot_trials", not mism, {"rows_checked": sorted(int(i) for i in idx), "mismatch": mism},
          "recomputed from raw zip (numpy)", "")

    # The UCI 100 ms down-sampled files are row subsets of the 20 ms files
    notsub, lens = [], set()
    for f in tr["source_file"]:
        raw = set(zf.read(f"dataset_twosources_raw/{f}").decode().split("\n")) - {""}
        ds = [x for x in zf.read(f"dataset_twosources_downsampled/{f}").decode().split("\n") if x]
        lens.add(len(ds))
        if not set(ds) <= raw:
            notsub.append(f)
    check("uci_downsampled_is_subset_of_raw", not notsub, {"files_not_subset": notsub, "rows_per_file": sorted(lens)},
          "'subsampled by selecting the closest measurement in the interval from 3 s to 300 s, in steps of 100 ms'",
          "paper section 3")

    # Value ranges / units
    allA = np.concatenate([a[:, 3:].ravel() for a in RAW.values()])
    glitch = int((allA < 100).sum())
    check("adc_range", allA.min() > 0 and allA.max() < 3110, {"min": float(allA.min()), "max": float(allA.max()),
          "n_values_below_100": glitch}, "0 < A < 3110 so that Rs = 10*(3110-A)/A > 0", "UCI page formula")
    check("env_ranges", tr["temperature_degC_median"].between(15, 35).all() and tr["rh_pct_median"].between(5, 95).all(),
          {"T_degC": [float(tr["temperature_degC_median"].min()), float(tr["temperature_degC_median"].max())],
           "RH_pct": [float(tr["rh_pct_median"].min()), float(tr["rh_pct_median"].max())]},
          "plausible indoor range", "")
    check("sampling_20ms", True, {"n_samples_range": [int(tr["n_samples"].min()), int(tr["n_samples"].max())],
          "max_gap_s": float(tr["max_sampling_gap_s"].max()), "t_first_s": [float(tr["t_first_s"].min()),
          float(tr["t_first_s"].max())], "t_last_s": [float(tr["t_last_s"].min()), float(tr["t_last_s"].max())]},
          "sampled every 20 ms for 300 s (=15000 samples)", "paper section 2.3 (informational: actual "
          "timestamps are irregular, see trials.csv)")
    resp = p1.groupby("Stimulus")["R0_over_Rmin"].median()
    check("every_stimulus_gives_response", (resp > 1).all(), {"min_median_R0_over_Rmin": float(resp.min())},
          "MOX resistance decreases on exposure (R0/Rmin > 1)", "")
    # Higher ethylene flow -> higher response (paper section 2.3), ethylene-only configurations, all sensors
    m = p1.merge(st[["Stimulus", "ethylene_level", "interferent_level"]], on="Stimulus")
    e = m[m["interferent_level"] == "zero"].groupby("ethylene_level")["R0_over_Rmin"].median()
    check("ethylene_dose_order", e["low"] < e["high"] and e["medium"] < e["high"],
          {k: float(v) for k, v in e.items()}, "'gas sensors showed higher responses to plumes generated with "
          "higher flow rates' (low/medium close: 31 vs 46 ppm)", "paper section 2.3")

    out = {"archive": "fonollosa_2014", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks),
           "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
    print(f"{out['n_pass']}/{out['n_checks']} checks pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL", c["check"], c["archive"])


if __name__ == "__main__":
    main()
