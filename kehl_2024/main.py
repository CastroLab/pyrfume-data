#!/usr/bin/env python
"""Processing workflow for kehl_2024.

Kehl et al. (2024) Single-neuron representations of odours in the human brain. Nature.
Source: https://github.com/marcelkehl/HumanOdorRepresentations (MIT License, "codes and data").

Regenerates every [processed] file in manifest.toml from the committed raw .mat files.
Deterministic, offline. No stimulus is a resolvable molecule (Sniffin' Sticks pens named by
odour only), so there is no molecules.csv, no CID column and no PubChem lookup.

Raw -> processed:
  Fig-4-e-amygdala-corr-valence.mat  odor_info.names: the 16 stimulus names in column order
  odor_names.mat                     same 16 names (MATLAB string object); cross-checked in qc.py
  Fig-1-f-behavior.mat               27 sessions x 16 odours: % liked, % correctly identified
  participant_id.mat                 27 sessions -> participant number (17 participants)
  Fig-1-h-fraction-odor-...mat       27 sessions x 5 regions: fraction of odour-modulated units
                                     (NaN = no units); used only to map trial orders to sessions
  Fig-2-b-binned-<region>.mat        per unit: 128 trials, odour label, binned [0, 2 s] spiking
"""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io as sio

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Region files and the region_idx each file carries (checked below), names from the paper.
REGIONS = [
    ("PC", 1, "piriform cortex"),
    ("Am", 2, "amygdala"),
    ("EC", 3, "entorhinal cortex"),
    ("Hp", 4, "hippocampus"),
    ("PHC", 5, "parahippocampal cortex"),
]
BIN_MS = 2000  # binning_parameters.bin_width in every binned file (checked below)
PRODUCT = "Sniffin' Sticks Identification-16 pen (Burghart Messtechnik)"
NEUTRAL, LEATHER = 2, 17  # source odorID of the blank pen; archive-assigned ID for leather


def loadmat(name):
    return sio.loadmat(HERE / name, squeeze_me=True, struct_as_record=False)


def stimuli_table():
    names = [str(n) for n in loadmat("Fig-4-e-amygdala-corr-valence.mat")["odor_info"].names]
    assert len(names) == 16
    st = pd.DataFrame({"Stimulus": range(1, 17), "source_name": names})
    st["name"] = st["source_name"].str.lower()
    # Paper (Methods, "Odour stimuli and delivery protocol"): the leather pen of the
    # Identification-16 set was replaced by a blank odourless pen ("Neutral", column 2),
    # used as control in 26 of 27 recordings.
    st["odorless_control"] = st["source_name"].eq("Neutral")
    assert st.loc[st["odorless_control"], "Stimulus"].tolist() == [NEUTRAL]
    st["product"] = np.where(st["odorless_control"], "blank odourless pen (replaces the leather pen)", PRODUCT)
    st["source_odorID"] = st["Stimulus"]
    # Stimulus 17 (archive-assigned): the leather pen. The blank replaced the leather pen in
    # "26 of 27 recordings" (paper, Methods); the source code says the first session "had no
    # odorless control" (Fig_1_f, Fig_1_i). So in session 1 slot 2 (source odorID 2) held the
    # standard Identification-16 leather pen. The source keeps label 2 for it; see
    # relabel_session1() and source_odorID.
    leather = pd.DataFrame([{"Stimulus": LEATHER, "source_name": "", "name": "leather",
                             "odorless_control": False, "product": PRODUCT, "source_odorID": NEUTRAL}])
    st = pd.concat([st, leather], ignore_index=True)
    return st.set_index("Stimulus")[["name", "source_name", "product", "odorless_control", "source_odorID"]]


def behavior_table():
    m = loadmat("Fig-1-f-behavior.mat")
    liked, correct = m["stim_liked_percent"], m["stim_correct_percent"]
    assert liked.shape == correct.shape == (27, 16)
    pid = h5py.File(HERE / "participant_id.mat", "r")["participant_id"][()].ravel()
    assert len(pid) == 27 and np.all(pid == np.round(pid))
    rows = []
    for s in range(27):
        for o in range(16):
            rows.append({
                "Stimulus": o + 1,
                "Subject": f"P{int(pid[s]):02d}",
                "session": s + 1,
                "liked_pct_0_100": liked[s, o],
                "correct_identification_pct_0_100": correct[s, o],
            })
    df = pd.DataFrame(rows)
    # Session 1 had no odourless control (source code comment and paper): both values are NaN
    # for that cell, so the row carries no observation and is dropped.
    empty = df[["liked_pct_0_100", "correct_identification_pct_0_100"]].isna().all(axis=1)
    assert empty.sum() == 1 and df.loc[empty, ["Stimulus", "session"]].values.tolist() == [[2, 1]]
    df = df[~empty]
    return df.sort_values(["Stimulus", "session"]).set_index("Stimulus"), pid


def session_map(seq_counts):
    """Map each distinct trial order to its recording session (row of the Fig-1-h/Fig-1-f files).

    seq_counts: {seq_id: [n_units per region in REGIONS order]}. Fig-1-h gives, per session and
    region, the fraction of odour-modulated units (NaN when the session has no unit there). A
    session is a candidate for a trial order when its NaN pattern equals the order's empty regions
    and fraction x n_units is a whole number in every region. The assignment must be the one and
    only perfect matching (checked exhaustively), else the script stops.
    """
    frac = loadmat("Fig-1-h-fraction-odor-modulated-neurons.mat")["odor_modulated_cells_per_session"]
    assert frac.shape == (27, len(REGIONS)) and len(seq_counts) == 27
    seqs = sorted(seq_counts)
    cand = {}
    for q in seqs:
        n = np.array(seq_counts[q], dtype=float)
        ok = []
        for s in range(27):
            f = frac[s]
            if not np.array_equal(np.isnan(f), n == 0):
                continue
            k = f[n > 0] * n[n > 0]
            if np.all(np.abs(k - np.round(k)) < 1e-6):
                ok.append(s + 1)
        cand[q] = ok
    matchings = []

    def search(i, used, acc):
        if i == len(seqs):
            matchings.append(dict(acc))
            return
        for s in cand[seqs[i]]:
            if s not in used:
                acc[seqs[i]] = s
                search(i + 1, used | {s}, acc)
                del acc[seqs[i]]

    search(0, frozenset(), {})
    assert len(matchings) == 1, f"trial-order -> session map not unique ({len(matchings)} matchings)"
    return matchings[0], cand


def physiology_tables():
    units, phys = [], []
    raw_units = []
    for abbr, code, full in REGIONS:
        m = loadmat(f"Fig-2-b-binned-{abbr}.mat")
        bp = m["binned_site_info"].binning_parameters
        assert int(bp.bin_width) == BIN_MS and int(bp.start_time) == 1 and int(bp.end_time) == 2001
        ridx = np.atleast_1d(m["binned_site_info"].region_idx)
        assert set(ridx.tolist()) == {code}
        data, labels = m["binned_data"], m["binned_labels"].odorID
        assert len(data) == len(labels)
        for i, (d, lab) in enumerate(zip(data, labels)):
            d = np.atleast_1d(np.asarray(d, dtype=float))
            lab = np.array([int(x) for x in lab])
            assert d.shape == (128,) and lab.shape == (128,)
            # binned_data is the mean of a 1-ms 0/1 spike raster over the 2000-ms bin
            # (Neural Decoding Toolbox), so value * 2000 is the spike count; it must be integral.
            counts = d * BIN_MS
            assert np.all(np.abs(counts - np.round(counts)) < 1e-6)
            uid = f"{abbr}_{i + 1:04d}"
            raw_units.append((uid, abbr, code, full, i + 1, tuple(lab.tolist())))
            phys.append(pd.DataFrame({
                "Stimulus": lab,
                "Subject": uid,
                "trial": np.arange(1, 129),
                "spike_count_0_2s": np.round(counts).astype(int),
            }))
    # Units recorded in the same session share the same pseudorandom trial order; give each
    # distinct order a stable label (sorted order of the label tuples). The source does not link
    # these orders to the session numbers of behavior_1.csv, so they are kept separate.
    seqs = sorted({u[5] for u in raw_units})
    seq_id = {s: f"seq{k + 1:02d}" for k, s in enumerate(seqs)}
    counts = {q: [0] * len(REGIONS) for q in seq_id.values()}
    for _, _, code, _, _, lab in raw_units:
        counts[seq_id[lab]][code - 1] += 1
    # Link each trial order to its session with Fig-1-h (see session_map); the session number is
    # the row of Fig-1-f-behavior.mat / participant_id.mat, i.e. behavior_1.csv 'session'.
    seq_session, _ = session_map(counts)
    for uid, abbr, code, full, idx, lab in raw_units:
        units.append({"Subject": uid, "subject_type": "unit", "region": full, "region_abbr": abbr,
                      "source_region_idx": code, "source_unit_index": idx,
                      "trial_sequence_id": seq_id[lab], "session": seq_session[seq_id[lab]]})
    ph = pd.concat(phys, ignore_index=True)
    # Session 1 had no odourless control (paper: blank in 26 of 27 recordings; source code
    # comments), but the binned files label its slot-2 trials odorID 2 like every other session.
    # Relabel them as the leather pen (Stimulus 17), which the blank replaced in the other sessions.
    s1_units = {u[0] for u in raw_units if seq_session[seq_id[u[5]]] == 1}
    fix = ph["Subject"].isin(s1_units) & ph["Stimulus"].eq(NEUTRAL)
    assert fix.sum() == len(s1_units) * 8
    ph.loc[fix, "Stimulus"] = LEATHER
    # 8 presentation cycles of 16 trials, each cycle containing every stimulus once (checked in qc.py).
    ph["presentation_cycle"] = (ph["trial"] - 1) // 16 + 1
    # Fig. 1e legend: rating (like/dislike) during the first four cycles, identification after.
    ph["task_phase"] = np.where(ph["presentation_cycle"] <= 4, "rating", "identification")
    ph["firing_rate_Hz"] = ph["spike_count_0_2s"] / (BIN_MS / 1000)
    ph = ph[["Stimulus", "Subject", "trial", "presentation_cycle", "task_phase",
             "spike_count_0_2s", "firing_rate_Hz"]]
    ph = ph.sort_values(["Subject", "trial"]).set_index("Stimulus")
    return pd.DataFrame(units), ph


def main():
    stimuli = stimuli_table()
    behavior, pid = behavior_table()
    units, physiology = physiology_tables()
    # Participant of each unit via its session; same session order assumption as behavior_1.csv.
    units["participant"] = [f"P{int(pid[s - 1]):02d}" for s in units["session"]]
    participants = pd.DataFrame({"Subject": sorted(behavior["Subject"].unique()), "subject_type": "participant"})
    subjects = pd.concat([participants, units], ignore_index=True)
    for c in ["source_region_idx", "source_unit_index", "session"]:
        subjects[c] = subjects[c].astype("Int64")
    subjects = subjects.set_index("Subject")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    physiology.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
