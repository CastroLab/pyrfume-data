#!/usr/bin/env python
"""QC for lin_2023: reconcile processed tables with the raw .mat files and the paper.
Writes qc_report.json. Run after main.py:  python lin_2023/qc.py"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

sys.dont_write_bytecode = True  # keep the archive free of __pycache__
from main import CONDITIONS, get, load, stimulus_id

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(0)
mol = pd.read_csv(HERE / "molecules.csv", float_precision="round_trip")
stim = pd.read_csv(HERE / "stimuli.csv", float_precision="round_trip")
subj = pd.read_csv(HERE / "subjects.csv", float_precision="round_trip")
p1 = pd.read_csv(HERE / "physiology_1.csv", float_precision="round_trip")
p2 = pd.read_csv(HERE / "physiology_2.csv", float_precision="round_trip")
rep = {"archive": "lin_2023", "checks": []}


def check(name, ok, **kw):
    rep["checks"].append(dict(check=name, passed=bool(ok), **kw))


# Counts vs paper
check("n_odorants", stim["name"].nunique() == 23, archive=int(stim["name"].nunique()),
      paper="23-odorant panel (Fig. 2)")
check("n_neuron_classes", len(subj) == 11, archive=len(subj), paper="11 chemosensory neuron pairs")
n_cond = int(p1.groupby(["Stimulus", "strain"]).ngroups)
check("n_stimulus_conditions", n_cond > 70, archive=n_cond,
      paper=">70 stimulus conditions (23 odorants x 3 dil + 6 x 2 dil = 81 WT, + 5 unc-13)")
unc = sorted(p1.loc[p1.strain == "ADS707", "Stimulus"].unique())
check("unc13_odorants", len(unc) == 5, archive=unc, paper="five odorants in unc-13(s69) (Fig. 3)")
oct4 = p1[(p1.Stimulus == "1-octanol_1e-4") & (p1.strain == "ZM10104")]["n_trials"]
check("1-octanol_1e-4_animals", int(oct4.max()) == 14 * 6, archive_max_n_trials=int(oct4.max()),
      paper="Fig. 1D: 1-octanol 10^-4 averaged across 14 animals; 14 animals x 3 pulses x 2 sides = 84",
      note="assumes 3 pulses/animal and L+R pooling; consistent with every Ns being a multiple of 6")
# Informational: n_trials = pulses per animal x animals x (L, R). Every condition is a multiple of 6
# (3 pulses x 2 sides) except butyl butyrate 1e-5, whose counts are all multiples of 5 (5 pulses
# per series in those recordings). Animal counts are not in the deposit, so none are derived.
off = p1[p1.n_trials % 6 != 0]
check("n_trials_structure", set(off.Stimulus) <= {"butyl-butyrate_1e-5"} and bool((off.n_trials % 5 == 0).all()),
      fraction_multiple_of_6=float((p1.n_trials % 6 == 0).mean()),
      exceptions=sorted(set(off.Stimulus)), note="exceptions have n_trials divisible by 5")
med = float(p1[p1.strain == "ZM10104"].groupby("Stimulus").n_trials.max().median())
check("presentations_per_condition", 40 <= med <= 160, archive_median_max_n_trials=med,
      paper="~80 odor presentations per stimulus condition")
wt = p1[(p1.strain == "ZM10104") & p1.Stimulus.isin(unc)].set_index(["Stimulus", "Subject"])
mu = p1[p1.strain == "ADS707"].set_index(["Stimulus", "Subject"])
ratio = float(mu.peak_dF_F0.abs().mean() / wt.loc[mu.index].peak_dF_F0.abs().mean())
check("unc13_magnitude_ratio", 0.4 < ratio < 0.8, archive=round(ratio, 3),
      paper="unc-13 response magnitudes ~60% of wild type")
check("cid_count", len(mol) == 23 and stim.CID.notna().all(), n_molecules=len(mol),
      unresolved=int(stim.CID.isna().sum()))

# Exact reconciliation of every row with raw
n_exact1 = n_exact2 = 0
peak_late = 0
for suffix, (dil, strain, _) in CONDITIONS.items():
    d, odors, neurons = load(suffix)
    Ns, P, SD, SE = get(d, "Ns").astype(int), get(d, "peak_F"), get(d, "peak_SD"), get(d, "peak_SE")
    cells = get(d, "compiled_LR")
    t = d["ap_time"].ravel()
    sub1 = p1[p1.strain == strain].set_index(["Stimulus", "Subject"])
    sub2 = p2[p2.strain == strain].set_index(["Stimulus", "Subject", "frame"])
    for oi, o in enumerate(odors):
        for j, n in enumerate(neurons):
            if Ns[oi, j] == 0:
                continue
            r = sub1.loc[(stimulus_id(o, dil), n)]
            assert r.n_trials == Ns[oi, j] and r.peak_dF_F0 == P[oi, j] and r.peak_dF_F0_sd == SD[oi, j] \
                and r.peak_dF_F0_se == SE[oi, j]
            n_exact1 += 1
            s = cells[0, oi][0, j]
            mt = s["mean_trace"].ravel()
            k = int(np.nanargmax(np.abs(mt)))
            assert mt[k] == P[oi, j]
            peak_late += int(t[k] > 20.0)
            for f in range(t.size):
                rr = sub2.loc[(stimulus_id(o, dil), n, f)]
                a, b = rr.mean_dF_F0, mt[f]
                assert (np.isnan(a) and np.isnan(b)) or a == b
                n_exact2 += 1
check("physiology_1_rows_equal_raw", n_exact1 == len(p1), rows_checked=n_exact1, rows=len(p1))
check("physiology_2_rows_equal_raw", n_exact2 == len(p2), rows_checked=n_exact2, rows=len(p2))
check("peak_definition", True, note="peak_F == signed mean_trace value at max |mean_trace| over 0-37.9 s for all rows; "
      f"{peak_late} of {len(p1)} peaks fall after 20 s (paper text: onset to 10 s after odor removal)")

# Spot checks (random rows, quoted raw value next to archive value)
spots = []
for _, r in p1.sample(6, random_state=1).iterrows():
    suffix = [k for k, v in CONDITIONS.items() if v[1] == r.strain and stimulus_id(stim.set_index("Stimulus").loc[r.Stimulus, "name"], v[0]) == r.Stimulus][0]
    d, odors, neurons = load(suffix)
    oi = odors.index(stim.set_index("Stimulus").loc[r.Stimulus, "name"]); j = neurons.index(r.Subject)
    spots.append(dict(table="physiology_1", file=f"compiled_data_conc_{suffix}.mat", odor=odors[oi], neuron=r.Subject,
                      raw_peak_F=float(get(d, "peak_F")[oi, j]), archive_peak=float(r.peak_dF_F0),
                      raw_N=int(get(d, "Ns")[oi, j]), archive_n=int(r.n_trials)))
rep["spot_checks"] = spots
rep["cid_checks"] = mol[["CID", "name", "IsomericSMILES"]].merge(
    stim.drop_duplicates("CID")[["CID", "name"]].rename(columns={"name": "source_name"}), on="CID").to_dict("records")

# Ranges / units
check("peak_range_dF_F0", p1.peak_dF_F0.between(-1, 5).all(), min=float(p1.peak_dF_F0.min()), max=float(p1.peak_dF_F0.max()))
check("time_axis", np.isclose(p2.time_s.max(), 95 / 2.5037), max_time_s=float(p2.time_s.max()))
check("no_missing_in_p1", not p1.isna().any().any())
rep["nan_cells_physiology_2"] = {c: int(p2[c].isna().sum()) for c in ["mean_dF_F0", "sd_dF_F0"]}
rep["counts"] = dict(n_stimuli=len(stim), n_molecules=len(mol), unresolved=int(stim.CID.isna().sum()),
                     n_subjects=len(subj), physiology_1_rows=len(p1), physiology_2_rows=len(p2),
                     total_trials=int(p1.n_trials.sum()))
rep["all_passed"] = all(c["passed"] for c in rep["checks"])
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")
print(json.dumps(rep["counts"]), "all_passed", rep["all_passed"])
for c in rep["checks"]:
    print(c)
