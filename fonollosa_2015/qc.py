#!/usr/bin/env python
"""QC for fonollosa_2015: reconcile processed tables with the UCI #322 description and the raw files.

Writes qc_report.json next to this file. Reads the processed CSVs and, independently of main.py's
integer arithmetic, re-parses the raw text files (float parsing, plain numpy means) for spot checks.
Raw zip location: $FONOLLOSA_2015_RAW_DIR (same as main.py). Deterministic (fixed RNG seed).
"""
import json
import os
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_DIR = Path(os.environ.get("FONOLLOSA_2015_RAW_DIR",
                              Path.home() / ".cache" / "pyrfume-data" / "fonollosa_2015"))
ZIP = RAW_DIR / "uci322_gas_sensor_array_under_dynamic_gas_mixtures.zip"
FILES = {"ethylene_co": "ethylene_CO.txt", "ethylene_methane": "ethylene_methane.txt"}
OTHER = {"ethylene_co": "co", "ethylene_methane": "methane"}
UCI = "https://archive.ics.uci.edu/dataset/322/gas+sensor+array+under+dynamic+gas+mixtures"
checks = []


def check(name, source_value, archive_value, passed, note=""):
    checks.append({"check": name, "source": source_value, "archive": archive_value,
                   "pass": bool(passed), "note": note})


def main():
    rd = lambda f, **k: pd.read_csv(HERE / f, **k)  # noqa: E731
    st, mx, mol, sub = rd("stimuli.csv"), rd("mixtures.csv"), rd("molecules.csv"), rd("subjects.csv")
    steps, p1, p2, ser = rd("steps.csv"), rd("physiology_1.csv"), rd("physiology_2.csv"), rd("series.csv")
    ser = ser.set_index("series")

    # ---- counts vs UCI page ----
    n_m = int(ser.loc["ethylene_methane", "n_samples"])
    check("instances (UCI '# Instances')", 4178504, n_m, n_m == 4178504,
          "UCI's instance count equals the ethylene_methane file; ethylene_CO.txt has "
          f"{int(ser.loc['ethylene_co', 'n_samples'])} samples (not stated by UCI)")
    check("files", "2 (ethylene_CO.txt, ethylene_methane.txt)", ser["file"].tolist(), len(ser) == 2)
    check("sensors (UCI: 16 sensors, 4 units each of TGS2600/2602/2610/2620)", 16, len(sub),
          len(sub) == 16 and sub["model"].value_counts().eq(4).all() and sub["model"].nunique() == 4)
    order = "TGS2602; TGS2602; TGS2600; TGS2600; TGS2610; TGS2610; TGS2620; TGS2620; " \
            "TGS2602; TGS2602; TGS2600; TGS2600; TGS2610; TGS2610; TGS2620; TGS2620"
    check("sensor order (UCI page)", order, "; ".join(sub["model"]), "; ".join(sub["model"]) == order)
    hours = (ser["t_last_s"] / 3600).round(2).to_dict()
    check("duration per series (UCI: 'about 12 hours')", "about 12 h", hours,
          all(11 <= h <= 13 for h in hours.values()))
    rng = {"ethylene": (st["concentration_ethylene_ppm"].max(), 20),
           "co": (st["concentration_co_ppm"].max(), 600), "methane": (st["concentration_methane_ppm"].max(), 300)}
    check("set point ranges (UCI: ethylene 0-20, CO 0-600, methane 0-300 ppm)",
          {k: f"0-{v[1]}" for k, v in rng.items()}, {k: f"0-{v[0]}" for k, v in rng.items()},
          all(0 < a <= b for a, b in rng.values()) and st.filter(like="concentration_").min().min() == 0)
    med = steps.groupby("series")["duration_s"].median().to_dict()
    check("step duration (UCI: transitions at random times in 80-120 s)", "80-120 s",
          {"median": med, "share_80_120": round(float(steps["duration_s"].between(80, 120).mean()), 3)},
          all(80 <= v <= 120 for v in med.values()),
          "steps are runs of constant set points of BOTH gases; each gas changes independently, so "
          "shorter steps occur when the two gases change at different times")
    # predefined pure-gas pattern at the beginning: same structure in both series
    pat = {s: g.sort_values("step").head(28) for s, g in steps.groupby("series")}
    pure = all(((g["ethylene_setpoint_ppm"] > 0) & (g[f"{OTHER[s]}_setpoint_ppm"] > 0)).sum() == 0
               for s, g in pat.items())
    same = (pat["ethylene_co"]["duration_s"].round(0).tolist() ==
            pat["ethylene_methane"]["duration_s"].round(0).tolist())
    check("predefined pure-gas pattern at the start (UCI)", "pure gases only",
          "first 28 steps: single gas or air, same timing in both series", pure and same)

    # transition types (UCI: increasing, decreasing or setting to zero one gas while the other is constant)
    kinds = set()
    for s, g in steps.groupby("series"):
        g = g.sort_values("step")
        e, o = g["ethylene_setpoint_ppm"].to_numpy(), g[f"{OTHER[s]}_setpoint_ppm"].to_numpy()
        for i in range(1, len(g)):
            for a, b, c in ((e, o, "ethylene"), (o, e, "other")):
                if a[i] != a[i - 1] and b[i] == b[i - 1]:
                    kind = "to_zero" if a[i] == 0 else ("up" if a[i] > a[i - 1] else "down")
                    kinds.add(f"{c}_{kind}_other_{'zero' if b[i] == 0 else 'fixed'}")
    check("all transition types present (UCI)", 12, len(kinds), len(kinds) == 12, sorted(kinds))

    # ---- internal consistency ----
    n_steps = len(steps)
    check("physiology_1 rows = steps x 16 sensors", n_steps * 16, len(p1), len(p1) == n_steps * 16)
    check("physiology_2 rows = number of 1 s bins", int(ser["n_bins_1hz"].sum()), len(p2),
          len(p2) == ser["n_bins_1hz"].sum())
    tot = steps.groupby("series")["n_samples"].sum()
    check("sum of step samples = file samples", ser["n_samples"].to_dict(), tot.to_dict(),
          (tot == ser["n_samples"]).all())
    tot2 = p2.groupby("series")["n_samples"].sum()
    check("sum of 1 s bin samples = file samples", ser["n_samples"].to_dict(), tot2.to_dict(),
          (tot2 == ser["n_samples"]).all())
    mix_ids = set(st["Mixture"].dropna())
    comp = mx.groupby("Mixture").size()
    check("every mixture has 2 components (ethylene + CO or methane)", 2, sorted(set(comp)),
          set(comp) == {2} and set(comp.index) == mix_ids)
    sti = st.set_index("Stimulus")
    colmap = {"ethylene": "concentration_ethylene_ppm", "carbon monoxide": "concentration_co_ppm",
              "methane": "concentration_methane_ppm"}
    ok = all(sti.loc[r.Mixture, colmap[r.name]] == r.concentration_ppm for r in mx.itertuples())
    check("mixture component concentrations = stimulus set points", True, ok, ok)
    no_co_methane = ((st["concentration_co_ppm"] > 0) & (st["concentration_methane_ppm"] > 0)).sum()
    check("no stimulus combines CO and methane", 0, int(no_co_methane), no_co_methane == 0)
    exp_cids = {6325: "C=C", 281: "[C-]#[O+]", 297: "C"}
    got = dict(zip(mol["CID"], mol["IsomericSMILES"]))
    check("CIDs and SMILES (ethylene 6325 C=C, carbon monoxide 281 [C-]#[O+], methane 297 C)",
          exp_cids, got, got == exp_cids)
    bad = sum(int((~np.isfinite(t.select_dtypes("number").to_numpy(dtype=float))).sum()) for t in (p1, p2, steps))
    blank = sum(int(t.isna().sum().sum()) for t in (p1, p2, steps))
    check("no missing or non-finite values in steps/measurement tables", 0, bad + blank, bad + blank == 0)

    # ---- spot checks against the raw text (independent float re-computation) ----
    rs = np.random.default_rng(20151)
    zf = zipfile.ZipFile(ZIP)
    spot = []
    for sid, member in FILES.items():
        with zf.open(member) as fh:
            raw = pd.read_csv(fh, sep=r"\s+", header=None, skiprows=1, dtype=np.float64).to_numpy()
        t = raw[:, 0]
        ss = steps[steps["series"] == sid].sort_values("step").reset_index(drop=True)
        offs = np.r_[0, np.cumsum(ss["n_samples"].to_numpy())]  # first sample index of each step
        for k in rs.choice(len(ss), 5, replace=False):
            r = ss.loc[k]
            i0 = int(offs[k])
            assert abs(t[i0] - r["t_start_s"]) < 1e-9
            i1 = i0 + int(r["n_samples"])
            seg = raw[i0:i1]
            assert np.all(seg[:, 2] == r["ethylene_setpoint_ppm"])
            assert np.all(seg[:, 1] == r[f"{OTHER[sid]}_setpoint_ppm"])
            j = int(rs.integers(16))
            f = p1[(p1["series"] == sid) & (p1["step"] == r["step"]) & (p1["Subject"] == f"CH{j}")].iloc[0]
            vals = seg[:, 3 + j]
            ts = seg[:, 0]
            exp = {"value_mean": vals.mean(), "value_min": vals.min(), "value_max": vals.max(),
                   "value_first_1s_mean": vals[ts < ts[0] + 1 - 1e-9].mean(),
                   "value_last_1s_mean": vals[ts > ts[-1] - 1 + 1e-9].mean()}
            d = max(abs(exp[c] - f[c]) for c in exp)
            spot.append({"table": "physiology_1", "series": sid, "step": int(r["step"]), "Subject": f"CH{j}",
                         "Stimulus": r["Stimulus"], "raw": {c: round(v, 6) for c, v in exp.items()},
                         "archive": {c: round(float(f[c]), 6) for c in exp}, "max_abs_diff": d, "pass": d < 1e-6})
        pp = p2[p2["series"] == sid].reset_index(drop=True)
        for k in rs.choice(len(pp), 5, replace=False):
            r = pp.loc[k]
            m = (t >= r["t_bin_start_s"] - 1e-9) & (t < r["t_bin_start_s"] + 1 - 1e-9)
            exp = raw[m, 3:].mean(axis=0)
            arch = r[[f"CH{j}" for j in range(16)]].to_numpy(dtype=float)
            d = float(np.abs(exp - arch).max())
            ok = d < 1e-6 and m.sum() == r["n_samples"] and raw[m][0, 2] == sti.loc[r["Stimulus"],
                                                                                   "concentration_ethylene_ppm"]
            spot.append({"table": "physiology_2", "series": sid, "t_bin_start_s": int(r["t_bin_start_s"]),
                         "Stimulus": r["Stimulus"], "raw_CH0": round(float(exp[0]), 6),
                         "archive_CH0": round(float(arch[0]), 6), "max_abs_diff": d, "pass": bool(ok)})
        del raw
    check("spot checks: 10 physiology_1 cells + 10 physiology_2 rows recomputed from raw text", 20,
          sum(s["pass"] for s in spot), all(s["pass"] for s in spot))
    # CH1 (TGS2602) in the ethylene_co series: non-positive for a large share of the run
    q = p2[p2["series"] == "ethylene_co"]["CH1"]
    check("documented anomaly: CH1 in ethylene_co mostly near zero", "not stated by source",
          {"share_bins_mean_le_0": round(float((q <= 0).mean()), 3), "median": float(q.median())}, True,
          "kept as released; flagged in manifest extra")

    rep = {"archive": "fonollosa_2015", "source": UCI,
           "paper_note": "Fonollosa et al. 2015 (Sens. Actuators B 215:618-629) is paywalled and could not be "
                         "accessed; counts are reconciled against the UCI #322 description and file headers.",
           "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks), "checks": checks,
           "spot_checks": spot}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, default=lambda o: o.item()
                                                    if hasattr(o, "item") else str(o)) + "\n")
    for c in checks:
        print("PASS" if c["pass"] else "FAIL", c["check"], "|", c["archive"])


if __name__ == "__main__":
    main()
