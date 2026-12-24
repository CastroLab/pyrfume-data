#!/usr/bin/env python
"""QC for zhao_2023: reconciles processed tables with the raw zip and the counts stated by UCI #1081.

Writes qc_report.json. Run after main.py. Deterministic (fixed random seed for spot checks).
"""
import json
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True  # keep the archive directory free of __pycache__
import main as M  # noqa: E402

HERE = Path(__file__).resolve().parent
# Curator reference structures for the CID spot check (canonical, non-stereo SMILES of the named VOCs).
EXPECTED_SMILES = {"ethanol": "CCO", "acetone": "CC(=O)C", "toluene": "CC1=CC=CC=C1",
                   "ethyl acetate": "CCOC(=O)C", "isopropanol": "CC(C)O", "hexane": "CCCCCC"}


def main():
    checks = []

    def check(name, expected, observed, ok=None, note=""):
        ok = (expected == observed) if ok is None else ok
        checks.append({"check": name, "expected": expected, "observed": observed, "pass": bool(ok), "note": note})

    stim = pd.read_csv(HERE / "stimuli.csv", index_col=0)
    subj = pd.read_csv(HERE / "subjects.csv", index_col=0)
    mol = pd.read_csv(HERE / "molecules.csv", index_col=0)
    p1 = pd.read_csv(HERE / "physiology_1.csv", dtype={"response": str}, keep_default_na=False)
    p2 = pd.read_csv(HERE / "physiology_2.csv")
    raw = M.read_raw()
    cache = json.loads((HERE / "cids_cache.json").read_text())

    check("n_samples (UCI: 'a total of 90 samples')", 90, int(p1["sample"].nunique()))
    check("n_gases (UCI: 6)", 6, int(stim["CID"].nunique()))
    check("n_molecules", 6, len(mol))
    check("n_stimuli = 6 gases x 3 concentrations (UCI)", 18, len(stim))
    check("concentrations ppb (UCI: 50, 100, 200)", [50, 100, 200], sorted(stim["concentration_ppb"].unique().tolist()))
    check("samples per stimulus (UCI: 'five samples were collected for each gas and concentration')",
          {int(s): 5 for s in stim.index}, {int(k): int(v) for k, v in p1.groupby("Stimulus")["sample"].nunique().items()})
    check("n_sensors (UCI: 10)", 10, len(subj))
    check("sensor order (UCI Variable Information)", M.SENSORS, subj["sensor_model"].tolist())
    check("n_rows physiology_1 = 90 x 10 x 900", 90 * 10 * 900, len(p1))
    check("n_rows physiology_2 = 90 x 10", 900, len(p2))
    check("time_s range 0..899 (900 points at 1 Hz = 5 min baseline + 10 min injection)", [0, 899],
          [int(p1["time_s"].min()), int(p1["time_s"].max())])
    check("phase counts per sample x sensor", {"baseline": 300, "injection": 600},
          {k: int(v) // 900 for k, v in p1["phase"].value_counts().sort_index().items()})
    check("no blank responses", 0, int((p1["response"] == "").sum()))
    # Verbatim reconstruction of the whole raw value matrix from physiology_1.
    rec = p1.sort_values(["sample", "Subject", "time_s"])["response"].to_numpy().reshape(90, 9000)
    check("physiology_1 reproduces every raw value verbatim (as strings)", True,
          bool((rec == raw.iloc[:, 2:].to_numpy()).all()))
    # Raw labels -> stimulus mapping, row by row.
    s_of = {(r.raw_gas_label, r.raw_concentration_label): int(i) for i, r in stim.iterrows()}
    samp_stim = p1.groupby("sample")["Stimulus"].first()
    check("every raw row's (gas, concentration) label maps to its Stimulus", True,
          all(s_of[(g, c)] == samp_stim[i + 1] for i, (g, c) in enumerate(zip(raw[0], raw[1]))))
    # Exact duplicates.
    S = raw.iloc[:, 2:].to_numpy()
    dup = [(i + 1, j + 1, s + 1) for i in range(90) for j in range(i + 1, 90) for s in range(10)
           if (S[i, 900 * s:900 * (s + 1)] == S[j, 900 * s:900 * (s + 1)]).all()]
    check("no duplicated sensor traces between samples", [], dup)

    # Value ranges per sensor (unit not stated by the source).
    f = S.astype(float).reshape(90, 10, 900)
    rng = {M.SENSORS[s]: [float(f[:, s].min()), float(f[:, s].max())] for s in range(10)}
    check("response values positive and < 5 (consistent with a 0-5 V circuit; unit not stated)", True,
          bool((f > 0).all() and (f < 5).all()), note=json.dumps(rng))
    # Injection onset: the largest mean |first difference| should fall after t = 300 s.
    dd = np.abs(np.diff(f, axis=2)).mean(axis=(0, 1))
    pk = int(np.argmax(dd)) + 1
    check("largest mean step change occurs after the stated baseline (t >= 300 s)", True, pk >= 300,
          note=f"argmax of mean |x[t]-x[t-1]| at t = {pk} s")
    # Response size: concentrations are below the sensors' detection limits (UCI), so responses are small
    # and of mixed sign. Informational: per-sensor mean (injection - baseline) and median z of the peak.
    resp = f[:, :, 300:].mean(axis=2) - f[:, :, :300].mean(axis=2)
    z = (f[:, :, 300:].max(axis=2) - f[:, :, :300].mean(axis=2)) / f[:, :, :300].std(axis=2, ddof=1)
    zmed = {M.SENSORS[s]: round(float(np.median(z[:, s])), 3) for s in range(10)}
    check("at least one sensor shows a clear injection response (median (injection_max - baseline_mean) / baseline_sd > 3)",
          True, max(zmed.values()) > 3,
          note=json.dumps({"mean_injection_minus_baseline": {M.SENSORS[s]: round(float(resp[:, s].mean()), 4) for s in range(10)},
                           "median_peak_z": zmed}))
    # physiology_2 recomputed independently from the raw values (5 random sample x sensor pairs).
    rnd = random.Random(1081)
    spots = []
    for _ in range(5):
        i, s = rnd.randrange(90), rnd.randrange(10)
        row = p2[(p2["sample"] == i + 1) & (p2["Subject"] == s + 1)].iloc[0]
        b = f[i, s, :300].mean()
        mx = f[i, s, 300:].max()
        spots.append({"sample": i + 1, "sensor": M.SENSORS[s], "raw_baseline_mean": b, "archive_baseline_mean": float(row["baseline_mean"]),
                      "raw_injection_max": mx, "archive_injection_max": float(row["injection_max"]),
                      "ok": bool(np.isclose(b, row["baseline_mean"], rtol=0, atol=1e-12) and np.isclose(mx, row["injection_max"], rtol=0, atol=1e-12))})
    check("5 random physiology_2 rows recomputed from raw", True, all(x["ok"] for x in spots), note=json.dumps(spots))
    # 5 random physiology_1 rows against the raw file column index.
    spots1 = []
    for _ in range(5):
        i, s, t = rnd.randrange(90), rnd.randrange(10), rnd.randrange(900)
        rv = raw.iat[i, 2 + 900 * s + t]
        av = p1[(p1["sample"] == i + 1) & (p1["Subject"] == s + 1) & (p1["time_s"] == t)]["response"].iloc[0]
        spots1.append({"raw_row": i + 1, "raw_col": 3 + 900 * s + t, "raw": rv, "archive": av, "ok": rv == av})
    check("5 random physiology_1 rows vs raw cell", True, all(x["ok"] for x in spots1), note=json.dumps(spots1))

    # CIDs: all six by structure, and the curator CAS cross-check recorded in the cache.
    cid_checks = {}
    for g, smi in EXPECTED_SMILES.items():
        cid = cache["lookups"][g]["cid"]
        cid_checks[g] = {"cid": cid, "smiles": mol.loc[cid, "IsomericSMILES"] if cid in mol.index else None,
                         "expected_smiles": smi, "cas_crosscheck_agrees": cache["cas_crosscheck"][g]["agrees"]}
    check("all 6 CIDs: PubChem SMILES equals curator SMILES and CAS cross-check agrees", True,
          all(v["smiles"] == v["expected_smiles"] and v["cas_crosscheck_agrees"] for v in cid_checks.values()),
          note=json.dumps(cid_checks))
    check("'hexane' (file label) and 'n-hexane' (UCI text) resolve to the same CID", True,
          cache["lookups"]["hexane"]["cid"] == cache["lookups"]["n-hexane"]["cid"] is not None)

    report = {"archive": "zhao_2023", "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True, default=float) + "\n")
    print(f"{report['n_pass']}/{report['n_checks']} checks pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c["check"], c["expected"], c["observed"])


if __name__ == "__main__":
    main()
