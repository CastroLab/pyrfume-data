#!/usr/bin/env python
"""QC for frechter_2019 (STANDARDS §13). Writes qc_report.json. Not part of the main workflow.

Needs the physplitdata v1.2 zip (Zenodo 10.5281/zenodo.3235950) and ``rdata==0.11.2``, like
extract_physplitdata.py:  python -I qc_checks.py --zip /path/to/physplitdata-v1.2.zip

Checks
1. eLife Supplementary file 1 is reproduced exactly from physplitdata::smSpikes: for every
   cell x odour, max(freq) over the smoothed-PSTH windows centred at 0.80-2.15 s minus the mean of
   the windows centred at 0.25 and 0.30 s (500 ms windows, 50 ms steps), and the missing pattern
   matches (an odour is missing in supp1 iff the cell has no PSTH for it).
2. Per-trial spike counts recomputed from Spikes (the source of physiology_2.csv, when present)
   agree with smSpikes: for each cell x odour with a single presentation, the per-trial counts of
   the smSpikes 500 ms window centred at 0.80 s equal counts from Spikes in [550, 1050) ms -- a
   consistency check between the two physplitdata objects and of the trial ordering used here.
3. Counts, spot checks (random rows vs raw), value ranges, CID names.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import extract_physplitdata as ex  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", type=Path, required=True)
    args = ap.parse_args(argv)
    if ex.sha256(args.zip) != ex.ZIP_SHA256:
        sys.exit("sha256 mismatch")
    ex.patch_rdata()
    import zipfile
    with zipfile.ZipFile(args.zip) as zf:
        sm = ex.read_rda(zf, "smSpikes.rda", plain=("psth", "list"))["smSpikes"]
        spikes = ex.read_rda(zf, "Spikes.rda", keep_attrs_for=("spiketimes",))["Spikes"]
    rep = {}
    rng = np.random.default_rng(2019)

    # 1. supp1 reconstruction
    sup = pd.read_csv(HERE / "raw" / "elife-44590-supp1.csv").set_index("id")
    odours = [c for c in sup.columns if c not in ("group", "functional.cell.type")]
    n = exact = na_mismatch = 0
    for cell in sup.index:
        for o in odours:
            y = sup.loc[cell, o]
            have = cell in sm and o in sm[cell]
            if np.isnan(y):
                na_mismatch += have
                continue
            if not have:
                na_mismatch += 1
                continue
            f = np.asarray(sm[cell][o]["freq"], float)
            v = f[11:39].max() - f[0:2].mean()
            n += 1
            exact += abs(v - y) < 1e-9
    rep["supp1_reconstruction"] = {"n_values": n, "n_exact": int(exact), "na_pattern_mismatches": int(na_mismatch),
                                   "definition": "max smSpikes freq over windows centred 0.80-2.15 s (0.55-2.40 s) "
                                                 "minus mean of windows centred 0.25, 0.30 s (0-0.55 s)"}

    # 2. per-trial counts vs smSpikes window counts
    agree = total = 0
    mismatches = []
    for cell, entries in spikes.items():
        st = entries[0]
        oc = list(st["attrs"]["oddconf"]["odour"])
        reps = list(st["data"].values())
        for j, o in enumerate(oc):
            if oc.count(o) != 1 or o not in sm.get(cell, {}):
                continue
            ps = sm[cell][o]
            mids = np.round(np.asarray(ps["mids"], float), 3)
            k = int(np.where(mids == 0.8)[0][0])
            smc = np.asarray(ps["counts"])[:, k]
            mine = []
            for df in reps:
                df = df[(df["Wave"] == j) & df["Time"].notna()]
                t = df["Time"].to_numpy(float)
                mine.append(int(((t >= 550) & (t < 1050)).sum()))
            if len(mine) != len(smc):
                continue
            total += 1
            same = bool(np.array_equal(np.asarray(mine), smc.astype(int)))
            agree += same
            if not same:
                edge = [float(x) for df in reps for x in df[(df["Wave"] == j)]["Time"].dropna()
                        if abs(x - 550) < 1 or abs(x - 1050) < 1]
                mismatches.append({"cell": str(cell), "odour": str(o), "recount": mine,
                                   "smSpikes": smc.astype(int).tolist(), "spike_times_near_window_edges_ms": edge})
    rep["trial_counts_vs_smSpikes_550_1050ms"] = {"n_cell_odour": total, "n_identical": agree,
                                                  "mismatches": mismatches}

    # 3. tables
    p1 = pd.read_csv(HERE / "physiology_1.csv")
    has_p2 = (HERE / "physiology_2.csv").exists()  # absent when main.GPL_TRIALS is False
    p2 = pd.read_csv(HERE / "physiology_2.csv") if has_p2 else pd.DataFrame(
        columns=["Stimulus", "Subject", "presentation", "trial", "valve_dur_ms",
                 "spike_count_0_550ms", "spike_count_700_2200ms"])
    subj = pd.read_csv(HERE / "subjects.csv")
    stim = pd.read_csv(HERE / "stimuli.csv")
    mol = pd.read_csv(HERE / "molecules.csv")
    rep["counts"] = {
        "physiology_1_rows": len(p1), "physiology_1_cells": int(p1.Subject.nunique()),
        "physiology_1_stimuli": int(p1.Stimulus.nunique()),
        "physiology_2_rows": len(p2), "physiology_2_cells": int(p2.Subject.nunique()),
        "physiology_2_stimuli": int(p2.Stimulus.nunique()),
        "physiology_2_total_spikes_0_550ms": int(p2.spike_count_0_550ms.sum()),
        "physiology_2_total_spikes_700_2200ms": int(p2.spike_count_700_2200ms.sum()),
        "trials_per_cell_presentation": p2.groupby(["Subject", "presentation"]).size().value_counts().sort_index().to_dict(),
        "subjects": len(subj), "subjects_by_cell_class_supp1": subj.cell_class.value_counts().to_dict(),
        "stimuli": len(stim), "stimuli_with_cid": int(stim.CID.notna().sum()),
        "stimuli_by_type": stim.stimulus_type.value_counts().to_dict(), "molecules": len(mol),
        "paper": {"cells_in_physplitdata": 469, "spikes_in_physplitdata": 638602,
                  "core_odour_set": 36, "odours_in_supp1": 45, "max_odours_per_cell": 53, "trials_per_odour": 4},
    }
    # total spikes in Spikes (all times) for the 469/638602 claim
    # The paper's "638602 spikes" equals the number of rows in Spikes, which includes one
    # Time = NA placeholder row per (wave, trial) without spikes; real spike times are fewer.
    rep["counts"]["rows_in_Spikes_rda"] = sum(len(df) for e in spikes.values() for df in e[0]["data"].values())
    rep["counts"]["spike_times_in_Spikes_rda_non_na"] = sum(
        int(df["Time"].notna().sum()) for e in spikes.values() for df in e[0]["data"].values())

    # spot checks: physiology_1 vs supp1
    s1 = []
    for i in rng.choice(len(p1), 8, replace=False):
        r = p1.iloc[int(i)]
        s1.append({"Stimulus": r.Stimulus, "Subject": r.Subject, "table": float(r.peak_rate_minus_baseline_Hz),
                   "raw_supp1": float(sup.loc[r.Subject, r.Stimulus])})
    rep["spot_checks_physiology_1"] = s1
    # spot checks: physiology_2 vs recount from Spikes
    s2 = []
    for i in (rng.choice(len(p2), 8, replace=False) if has_p2 else []):
        r = p2.iloc[int(i)]
        st = spikes[r.Subject][0]
        df = list(st["data"].values())[int(r.trial) - 1]
        df = df[(df["Wave"] == r.presentation) & df["Time"].notna()]
        t = df["Time"].to_numpy(float)
        s2.append({"Stimulus": r.Stimulus, "Subject": r.Subject, "presentation": int(r.presentation),
                   "trial": int(r.trial), "table": [int(r.spike_count_0_550ms), int(r.spike_count_700_2200ms)],
                   "recount": [int(((t >= 0) & (t < 550)).sum()), int(((t >= 700) & (t < 2200)).sum())],
                   "odour_in_oddconf": str(st["attrs"]["oddconf"]["odour"].iloc[int(r.presentation)])})
    rep["spot_checks_physiology_2"] = s2
    rep["ranges"] = {
        "peak_rate_minus_baseline_Hz": [float(p1.peak_rate_minus_baseline_Hz.min()), float(p1.peak_rate_minus_baseline_Hz.max())],
    }
    if has_p2:
        rep["ranges"].update({
            "spike_count_0_550ms": [int(p2.spike_count_0_550ms.min()), int(p2.spike_count_0_550ms.max())],
            "spike_count_700_2200ms": [int(p2.spike_count_700_2200ms.min()), int(p2.spike_count_700_2200ms.max())],
            "valve_dur_ms": sorted(float(x) for x in p2.valve_dur_ms.unique()),
            "cells_by_valve_dur_ms": p2.groupby("valve_dur_ms").Subject.nunique().to_dict()})
    m = stim.dropna(subset=["CID"]).merge(mol, left_on="CID", right_on="CID", suffixes=("_source", "_pubchem"))
    rep["cid_name_checks"] = [{"Stimulus": r.Stimulus, "source_name": r.name_source, "CAS": r.CAS,
                               "CID": int(r.CID), "pubchem_name": r.name_pubchem, "IUPACName": r.IUPACName}
                              for r in m.itertuples()]
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=int) + "\n", encoding="utf-8")
    print(json.dumps({k: rep[k] for k in ("supp1_reconstruction", "trial_counts_vs_smSpikes_550_1050ms", "counts")}, indent=1, default=int))


if __name__ == "__main__":
    main()
