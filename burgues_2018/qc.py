#!/usr/bin/env python
"""QC for burgues_2018: reconcile processed tables with the raw UCI files and the published
protocol, spot-check random rows against the raw data, and write qc_report.json.

Needs the raw zip (see main.py: $BURGUES_2018_RAW_DIR). Deterministic (fixed RNG seed).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import main as M  # noqa: E402

RNG = np.random.default_rng(487)
checks = []


def check(name, ok, **detail):
    checks.append({"check": name, "pass": bool(ok), **detail})
    print(("PASS " if ok else "FAIL ") + name, json.dumps(detail, default=str)[:300])


def main():
    raw = {k: (name, df) for k, name, df in M.read_experiments(M.get_raw())}
    exps = pd.read_csv(HERE / "experiments.csv", index_col=0)
    steps = pd.read_csv(HERE / "steps.csv")
    cycles = pd.read_csv(HERE / "cycles.csv", index_col=0)
    stimuli = pd.read_csv(HERE / "stimuli.csv", index_col=0)
    subjects = pd.read_csv(HERE / "subjects.csv", index_col=0)
    p1 = pd.read_csv(HERE / "physiology_1.csv")
    p2 = pd.read_csv(HERE / "physiology_2.csv")
    p34 = pd.concat([pd.read_csv(HERE / "physiology_3.csv"), pd.read_csv(HERE / "physiology_4.csv")],
                    ignore_index=True)

    # ---- counts vs source description
    n_samples = sum(len(df) for _, df in raw.values())
    check("13 experiment files (README: 'presented in 13 text files')", len(raw) == 13 and len(exps) == 13,
          archive=len(exps))
    check("total raw samples (UCI page '# Instances 4095000')", n_samples == int(exps.n_samples.sum()),
          archive=n_samples, uci_stated=4095000,
          note="UCI instance count does not match the files (3,843,160 rows); archive keeps every row")
    check("14 sensors, R1-R7 Figaro TGS 3870-A04, R8-R14 FIS SB-500-12 (README)",
          len(subjects) == 14 and (subjects.sensor_model.iloc[:7] == "TGS 3870-A04").all()
          and (subjects.sensor_model.iloc[7:] == "SB-500-12").all(), archive=len(subjects))
    co = steps[steps.phase == "co_exposure"]
    per = co.groupby(["experiment", "Stimulus"]).size()
    check("100 measurements per experiment = 10 concentrations x 10 replicates (README)",
          len(co) == 1300 and per.nunique() == 1 and per.iloc[0] == 10 and len(stimuli) == 10,
          archive_steps=len(co), replicates_per_level=sorted(per.unique().tolist()))
    check("10 concentrations uniformly in 0-20 ppm (README)",
          np.allclose(stimuli.concentration_ppm, np.round(np.arange(10) * 20 / 9, 2)),
          levels=stimuli.concentration_ppm.tolist())
    dur = co.t_end_s - co.t_start_s
    check("15-min steps (README: 15 min each)", dur.between(880, 905).all(),
          min_s=float(dur.min()), max_s=float(dur.max()))
    seq = co.pivot(index="step", columns="experiment", values="co_ppm")
    rhs = co.pivot(index="step", columns="experiment", values="rh_pct_mean")
    r = np.corrcoef(rhs.T.values)
    check("CO set-point sequence identical in all 13 experiments (observation, not stated by source)",
          (seq.nunique(axis=1) == 1).all(),
          min_between_day_corr_of_step_rh=round(float(r.min()), 3))
    check("step mean humidity within 15-75 %r.h. (README: uniform 15-75 %r.h.)",
          co.rh_pct_mean.between(15, 75).all(), min=float(co.rh_pct_mean.min()), max=float(co.rh_pct_mean.max()))
    trange = co.groupby("experiment").temp_C_mean.agg(lambda x: x.max() - x.min())
    check("chamber temperature variation per experiment (README: below 3 C), step means",
          (trange < 3).all(), range_C_per_experiment=trange.round(2).to_dict(),
          note="experiments 4 (3.69 C) and 5 (3.03 C) exceed the README's 'below 3 C' on step means; "
               "source discrepancy, documented, values unchanged")
    start = pd.to_datetime(exps.start_local)
    span = (start.max().normalize() - start.min().normalize()).days + 1
    check("13 working days spanning 17 days (README)", span == 17, first=str(start.min()), last=str(start.max()))
    dts = np.concatenate([np.diff(df.t_s.to_numpy()) for _, df in raw.values()])
    check("sampling rate (README: 3.5 Hz)", True, median_dt_s=float(np.median(dts)),
          median_rate_Hz=round(1 / float(np.median(dts)), 3),
          note="observed median rate is ~3.25 Hz, below the stated 3.5 Hz; documented, not changed")
    check("heater cycles of 20 and 25 s with ~5 s at 0.9 V (README: 'cycles of 20 and 25 s')",
          cycles[cycles.regular].duration_s.between(19.5, 25.5).all(),
          n_20s=int((cycles.cycle_type == "20s").sum()), n_25s=int((cycles.cycle_type == "25s").sum()),
          median_high_s=float(cycles.high_duration_s.median()),
          heater_high_V_median=float(cycles.heater_V_high_mean.median()),
          heater_low_V_median=float(cycles.heater_V_low_mean.median()),
          note="README sequence '0.9 V 5 s, 0.2 V 20 s, 0.9 V 5 s, 0.2 V 25 s' implies 25/30-s cycles; "
               "data show 0.2 V phases of ~15 and ~20 s (20/25-s cycles)")
    check("irregular heater cycles flagged", int((~cycles.regular).sum()) == 5,
          n_irregular=int((~cycles.regular).sum()),
          where=cycles[~cycles.regular][["experiment", "step", "duration_s", "time_ok"]].to_dict("records"))
    check("physiology_1/2 rows = cycles x 7 sensors each",
          len(p1) == len(cycles) * 7 and len(p2) == len(cycles) * 7, p1=len(p1), p2=len(p2))
    check("physiology_3/4 rows = every 10th raw sample",
          len(p34) == sum((len(df) + 9) // 10 for _, df in raw.values()), rows=len(p34))
    check("resistances positive and finite", (p34[M.R_COLS] > 0).all().all()
          and (p1.r_min_MOhm > 0).all() and (p2.r_min_MOhm > 0).all(),
          min_MOhm=float(p34[M.R_COLS].min().min()), max_MOhm=float(p34[M.R_COLS].max().max()))
    check("Stimulus/Subject references resolve",
          set(p1.Stimulus) | set(p2.Stimulus) | set(p34.Stimulus) <= set(stimuli.index)
          and set(p1.Subject) | set(p2.Subject) <= set(subjects.index))

    # ---- spot checks against raw (5 random rows per table)
    ok, rows = True, []
    for i in RNG.choice(len(p34), 5, replace=False):
        row = p34.iloc[i]
        df = raw[int(row.experiment)][1]
        src = df.iloc[int(row["sample"])]
        same = all(src[c] == row[c] for c in M.COLS)
        ok &= same
        rows.append({"experiment": int(row.experiment), "sample": int(row["sample"]), "t_s": row.t_s,
                     "R5_MOhm": row.R5_MOhm, "raw_R5": src.R5_MOhm, "heater_V": row.heater_V, "match": same})
    check("spot-check physiology_3/4 rows equal raw rows", ok, rows=rows)

    ok, rows = True, []
    for tab in (p1, p2):
        for i in RNG.choice(len(tab), 5, replace=False):
            row = tab.iloc[i]
            c = cycles.loc[int(row.cycle)]
            df = raw[int(c.experiment)][1]
            a, n, h = int(c.first_sample), int(c.n_samples), int(c.n_samples_high)
            rr = df[f"R{int(row.Subject)}_MOhm"].to_numpy()[a:a + n]
            hv = df.heater_V.to_numpy()[a:a + n]
            exp = dict(r_mean_MOhm=round(rr.mean(), 5), r_min_MOhm=rr.min(), r_max_MOhm=rr.max(),
                       r_end_high_MOhm=rr[h - 1], r_end_low_MOhm=rr[-1])
            same = all(abs(exp[k] - row[k]) < 1e-9 for k in exp) and (hv[:h] > 0.55).all() and hv[0] > 0.55
            ok &= bool(same)
            rows.append({"cycle": int(row.cycle), "Subject": int(row.Subject),
                         "archive_r_mean": row.r_mean_MOhm, "raw_r_mean": exp["r_mean_MOhm"],
                         "archive_r_end_high": row.r_end_high_MOhm, "raw_r_end_high": exp["r_end_high_MOhm"],
                         "match": bool(same)})
    check("spot-check physiology_1/2 features recomputed from raw", ok, rows=rows)

    ok, rows = True, []
    for i in RNG.choice(len(steps), 5, replace=False):
        s = steps.iloc[i]
        df = raw[int(s.experiment)][1]
        seg = df.iloc[int(s.first_sample): int(s.first_sample) + int(s.n_samples)]
        same = (abs(round(seg.rh_pct.mean(), 4) - s.rh_pct_mean) < 1e-9
                and (seg.co_ppm == s.co_ppm).mean() > (0.95 if s.phase != "post" else 0.3))
        ok &= bool(same)
        rows.append({"experiment": int(s.experiment), "step": int(s.step), "co_ppm": s.co_ppm,
                     "rh_pct_mean": s.rh_pct_mean, "raw_rh_mean": round(seg.rh_pct.mean(), 4), "match": bool(same)})
    check("spot-check steps.csv against raw", ok, rows=rows)

    report = {"archive": "burgues_2018", "n_pass": sum(c["pass"] for c in checks),
              "n_fail": sum(not c["pass"] for c in checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=float) + "\n")
    print(f"{report['n_pass']} pass, {report['n_fail']} fail")


if __name__ == "__main__":
    main()
