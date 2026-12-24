#!/usr/bin/env python
"""Processing workflow for lin_2023.

Lin et al. 2023, Sci Adv 9:eade1249. Calcium imaging (GCaMP6s, dF/F0) of the 11 amphid
chemosensory neuron classes of C. elegans to 23 odorants at 10^-4..10^-8 dilution, plus an
unc-13(s69) synaptic-transmission mutant at 10^-4 (5 odorants).

Inputs (committed, extracted unchanged from Zenodo 7563053 "CElegans Chemosensory Data.zip",
folder "Compiled Neural Data"): compiled_data_conc_{4,5,6,7,8,unc13}.mat.
Per the deposit readme: peak_F / peak_SD / peak_SE / Ns are odor x neuron matrices; untested
odors (only some were tested at 10^-7, 10^-8 and in unc-13) have 0 values, i.e. Ns == 0.
Those cells are dropped here (they are not measurements).
compiled_LR_ordered holds, per odor and neuron, every trial trace (all_traces, trials x 96
frames), mean_trace and std_trace. Entries beyond the 11 chemosensory neurons are excluded
per the readme ("traces excluded during manual proofreading").

No reprocessing is done: physiology_1 holds the deposited peak_F/SD/SE/Ns values and
physiology_2 the deposited mean_trace/std_trace, reshaped to long form.
Runs offline (molecules come from cids_cache.json, built by build_cids_cache.py).
"""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# file suffix -> (log10 dilution, strain, genotype). Strain/genotype per Materials and Methods.
CONDITIONS = {
    "4": (-4, "ZM10104", "wild type (aeaIs008; hpIs728)"),
    "5": (-5, "ZM10104", "wild type (aeaIs008; hpIs728)"),
    "6": (-6, "ZM10104", "wild type (aeaIs008; hpIs728)"),
    "7": (-7, "ZM10104", "wild type (aeaIs008; hpIs728)"),
    "8": (-8, "ZM10104", "wild type (aeaIs008; hpIs728)"),
    "unc13": (-4, "ADS707", "unc-13(s69) (aeaIs008; hpIs728; unc-13(s69))"),
}
N_NEURONS = 11


def get(d, prefix):
    """The per-file variable names carry a suffix (peak_F_5, Ns_unc13, ...)."""
    keys = [k for k in d if k.startswith(prefix)]
    assert len(keys) == 1, (prefix, keys)
    return d[keys[0]]


def slug(name):
    return re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")


def stimulus_id(odor, log10_dil):
    return f"{slug(odor)}_1e{log10_dil}"


def load(suffix):
    d = sio.loadmat(HERE / f"compiled_data_conc_{suffix}.mat")
    odors = [str(x[0]) for x in d["odor_list"].ravel()]
    neurons = [str(x[0]) for x in d["neuron_pairs"].ravel()]
    assert len(odors) == 23 and len(neurons) == N_NEURONS
    return d, odors, neurons


def main():
    cache = json.loads((HERE / "cids_cache.json").read_text())
    summary, traces, stim_rows = [], [], {}
    all_neurons = None
    for suffix, (log10_dil, strain, genotype) in CONDITIONS.items():
        d, odors, neurons = load(suffix)
        all_neurons = all_neurons or neurons
        assert neurons == all_neurons
        Ns = get(d, "Ns").astype(int)
        P, SD, SE = get(d, "peak_F"), get(d, "peak_SD"), get(d, "peak_SE")
        cells = get(d, "compiled_LR")
        t = d["ap_time"].ravel()  # seconds; frame 0 = first frame after odor onset (CTX_avg_traces.m)
        for oi, odor in enumerate(odors):
            if Ns[oi].sum() == 0:  # untested odor in this condition (readme: "untested odors have 0 values")
                continue
            sid = stimulus_id(odor, log10_dil)
            stim_rows[sid] = dict(Stimulus=sid, name=odor, dilution_log10=log10_dil,
                                  dilution_fold=10 ** (-log10_dil), solvent="ctx buffer")
            entry = cells[0, oi]
            for j, neuron in enumerate(neurons):
                s = entry[0, j]
                assert str(s["neuronpair"].ravel()[0]) == neuron
                n = int(Ns[oi, j])
                assert s["all_traces"].shape[0] == n
                if n == 0:
                    continue
                summary.append(dict(Stimulus=sid, Subject=neuron, strain=strain, genotype=genotype,
                                    peak_dF_F0=P[oi, j], peak_dF_F0_sd=SD[oi, j],
                                    peak_dF_F0_se=SE[oi, j], n_trials=n))
                mt, st = s["mean_trace"].ravel(), s["std_trace"].ravel()
                assert mt.size == st.size == t.size
                for k in range(t.size):
                    traces.append(dict(Stimulus=sid, Subject=neuron, strain=strain, frame=k,
                                       time_s=t[k], mean_dF_F0=mt[k], sd_dF_F0=st[k], n_trials=n))

    # Stimuli
    stimuli = pd.DataFrame(stim_rows.values())
    lookups = cache["lookups"]
    stimuli.insert(1, "CID", stimuli["name"].map(lambda n: lookups[n]["cid"]).astype("Int64"))
    stimuli = stimuli.sort_values(["name", "dilution_log10"], ascending=[True, False]).set_index("Stimulus")

    # Molecules (from frozen cache only)
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # Subjects: neuron classes (left/right members pooled by the source)
    subjects = pd.DataFrame({"Subject": all_neurons})
    subjects["species"] = "Caenorhabditis elegans"
    subjects["neuron_class"] = subjects["Subject"]
    subjects["description"] = "amphid chemosensory neuron pair; left and right neurons pooled"
    subjects = subjects.set_index("Subject").sort_index()

    order = {s: i for i, s in enumerate(stimuli.index)}
    phys1 = pd.DataFrame(summary)
    phys1["_o"] = phys1["Stimulus"].map(order)
    phys1 = phys1.sort_values(["_o", "strain", "Subject"]).drop(columns="_o").set_index("Stimulus")
    phys2 = pd.DataFrame(traces)
    phys2["_o"] = phys2["Stimulus"].map(order)
    phys2 = phys2.sort_values(["_o", "strain", "Subject", "frame"]).drop(columns="_o").set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
