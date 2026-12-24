#!/usr/bin/env python
"""Processing workflow for moss_2026 (DANDI:001170, mesoscope 2P imaging of mouse OB glomeruli).

Regenerates every [processed] file in manifest.toml, deterministically and offline, from:
  * extracted/<session>/{trials.csv, rois.csv, windows.npy, session.json}
      written by extract.py, which streams only the trials table, ROI masks and ROI fluorescence
      traces from the 12 remote NWB files (≈ 370 GB, listed with sha256 in [raw]; never downloaded);
  * cids_cache.json (frozen PubChem lookups, offline bulk resolver).
See STANDARDS.md §10 and the module docstring of extract.py for window definitions.

Response definitions (all from the lab-pipeline ROI fluorescence, arbitrary units "au"; the NWB
traces are not dF/F and in some sessions have near-zero/negative offsets, so ratios are not formed):
  baseline_F_au : mean F in the 5 s before the presentation (before odor A for sequential pairs)
  on_dF_au      : mean F during the presentation [onset, offset) minus baseline_F_au
  off_dF_au     : mean F in the 5 s after offset minus baseline_F_au; blank when another odor
                  starts within those 5 s (first odor of a pair) or the window leaves the recording
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXTRACTED = HERE / "extracted"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

SESSIONS = ["sub-124_ses-3", "sub-125_ses-1", "sub-126_ses-1", "sub-134_ses-6", "sub-1716_ses-1",
            "sub-134_ses-22", "sub-141_ses-1", "sub-141_ses-5", "sub-141_ses-8", "sub-148_ses-2",
            "sub-148_ses-3", "sub-149_ses-1"]
RANDOM = SESSIONS[:5]
BLOCK = SESSIONS[5:]
# Per-trial tables, split to stay < 50 MB per file (STANDARDS §11).
PER_TRIAL_FILES = {
    "physiology_1.csv": BLOCK,
    "physiology_2.csv": RANDOM,
}
# Dataset labels of Moss et al. 2026 Table 1, matched by ROI count in the catalystneuro conversion
# docs (data_organization.md, "Sessions"). Table 1 lists the 318-ROI dataset under "mouse 4"; the
# lab's records (and the NWB subject id) put it under mouse 148.
TABLE1 = {"sub-126_ses-1": "m7 session 1", "sub-134_ses-6": "m8 session 1", "sub-134_ses-22": "m1 session 1",
          "sub-141_ses-1": "m2 session 1", "sub-141_ses-5": "m2 session 2", "sub-141_ses-8": "m2 session 3",
          "sub-148_ses-2": "m3 session 1", "sub-148_ses-3": "m4 session 2", "sub-149_ses-1": "m4 session 1"}
OFF_S, BASELINE_S = 5.0, 5.0

# Odorant labels as recorded in the NWB trials table (lab database odor.OdorConfig, lower-cased by
# the conversion). Pirhayati et al. 2024 (J Neurosci) Methods list the same 11 odorants. Moss et
# al. 2026 Methods name three of them differently; recorded here, not used for CID mapping.
MOSS2026_METHODS_NAME = {
    "1,4-cineole": "cineole (key resources: Sigma C80601)",
    "2-ethylphenol": "2-ethylpyrazine (key resources: Sigma E85007)",
    "anisaldehyde": "isoamyl acetate (key resources: Sigma W205508)",
}
CONTROL = "mineral oil"  # recorded as "Empty" in OdorConfig; the solvent control of the random protocol


def session_parts(name):
    sub, ses = name.split("_")
    return sub.replace("sub-", ""), ses.replace("ses-", "")


def load_session(name):
    d = EXTRACTED / name
    info = json.loads((d / "session.json").read_text())
    trials = pd.read_csv(d / "trials.csv")
    rois = pd.read_csv(d / "rois.csv")
    w = np.load(d / "windows.npy").astype(np.float64)  # (presentations, rois, [baseline, on, off])
    stim = trials[trials["is_stimulus"]].reset_index(drop=True)
    if w.shape != (len(stim), len(rois), 3):
        raise SystemExit(f"{name}: windows.npy shape {w.shape} does not match trials/rois")
    animal, ses = session_parts(name)
    rois["Subject"] = [f"{animal}_{ses}_{f}_{r:03d}" for f, r in zip(rois["fov"], rois["roi_id"])]

    # Window coverage: all windows must lie inside the imaging period (identical for all FOVs).
    lo = max(v[0] for v in info["frame_time_range_s"].values())
    hi = min(v[1] for v in info["frame_time_range_s"].values())
    base_ok = (stim["bout_start"] - BASELINE_S >= lo).values
    on_ok = (stim["stop_time"] <= hi).values & base_ok
    off_ok = on_ok & stim["off_window_clean"].astype(bool).values & (stim["stop_time"] + OFF_S <= hi).values

    base = w[:, :, 0]
    on = w[:, :, 1] - base
    off = w[:, :, 2] - base
    off[~off_ok] = np.nan

    # condition and pair partner (block protocol: sequential pairs A -> B)
    cond, partner = [], []
    for r in stim.itertuples():
        if name in RANDOM:
            cond.append("random"); partner.append("")
        elif r.bout_size == 1:
            cond.append("solitary"); partner.append("")
        else:
            mates = stim[(stim["bout"] == r.bout) & (stim["id"] != r.id)]["odorant"].tolist()
            cond.append("pair_first" if r.bout_position == 1 else "pair_second"); partner.append(mates[0])
    stim["condition"], stim["pair_partner"] = cond, partner

    n_p, n_r = len(stim), len(rois)
    long = pd.DataFrame({
        "Stimulus": np.repeat(stim["odorant"].values, n_r),
        "Subject": np.tile(rois["Subject"].values, n_p),
        "trial": np.repeat(stim["id"].values, n_r),
        "condition": np.repeat(stim["condition"].values, n_r),
        "pair_partner": np.repeat(stim["pair_partner"].values, n_r),
        "config_concentration": np.repeat(stim["concentration"].values, n_r),
        "baseline_F_au": base.astype(np.float32).ravel(),
        "on_dF_au": on.astype(np.float32).ravel(),
        "off_dF_au": off.astype(np.float32).ravel(),
    })
    long = long[np.repeat(on_ok, n_r)].reset_index(drop=True)
    dropped = int((~on_ok).sum())
    return info, rois, long, dropped


def molecules_and_stimuli(odorants):
    cache = json.loads(CACHE.read_text())
    rows = []
    for o in sorted(odorants):
        if o == CONTROL:
            rows.append(dict(Stimulus=o, CID=None, name=o, concentration_pct_v_v=None, solvent="",
                             name_in_moss2026_methods="mineral oil", note="solvent control; random protocol only"))
            continue
        lk = cache["lookups"][o]
        rows.append(dict(Stimulus=o, CID=lk["cid"], name=o, concentration_pct_v_v=10.0, solvent="mineral oil",
                         name_in_moss2026_methods=MOSS2026_METHODS_NAME.get(o, o),
                         note=("label conflict between sources, see manifest extra" if o in MOSS2026_METHODS_NAME
                               else "")))
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    props = cache["properties"]
    cids = sorted(int(c) for c in stimuli["CID"].dropna())
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    return molecules, stimuli


def main():
    subj_rows, per_session, notes = [], {}, {}
    for name in SESSIONS:
        info, rois, long, dropped = load_session(name)
        animal, ses = session_parts(name)
        sub = info["subject"]
        age_days = int(info["age_iso"].split("P")[1].split("D")[0]) if info.get("age_iso") else None
        for r in rois.itertuples():
            subj_rows.append(dict(
                Subject=r.Subject, animal_id=animal, session=ses, dandi_session=name,
                protocol="random" if name in RANDOM else "block", fov=r.fov, roi_id=r.roi_id,
                centroid_x_px=r.centroid_x_px, centroid_y_px=r.centroid_y_px, n_pixels=r.n_pixels,
                species=sub["species"], sex=sub["sex"], age_days=age_days, genotype=sub.get("genotype", ""),
                region="olfactory bulb, dorsal surface", cell_type="glomerulus (mitral/tufted cell dendrites)",
                moss2026_table1_dataset=TABLE1.get(name, ""), dandi_asset_id=info["asset_id"]))
        per_session[name] = long
        notes[name] = dropped

    subjects = pd.DataFrame(subj_rows).set_index("Subject")
    all_long = pd.concat([per_session[s] for s in SESSIONS], ignore_index=True)
    molecules, stimuli = molecules_and_stimuli(all_long["Stimulus"].unique())

    # Per-trial tables. Random-protocol files drop the constant condition/pair_partner columns.
    for fname, sessions in PER_TRIAL_FILES.items():
        df = pd.concat([per_session[s] for s in sessions], ignore_index=True)
        if all(s in RANDOM for s in sessions):
            df = df.drop(columns=["condition", "pair_partner"])
        df = df.drop(columns=["config_concentration"]).set_index("Stimulus")
        df.to_csv(HERE / fname, **CSV_KW)

    # Trial means per glomerulus x stimulus x condition (x pair partner).
    keys = ["Subject", "Stimulus", "condition", "pair_partner"]
    num = ["baseline_F_au", "on_dF_au", "off_dF_au"]
    g = all_long.astype({c: np.float64 for c in num}).groupby(keys, sort=False)
    means = g.agg(n_trials=("on_dF_au", "count"), mean_baseline_F_au=("baseline_F_au", "mean"),
                  mean_on_dF_au=("on_dF_au", "mean"), n_trials_off=("off_dF_au", "count"),
                  mean_off_dF_au=("off_dF_au", "mean"),
                  config_concentration=("config_concentration", "first")).reset_index()
    if (g["config_concentration"].nunique() > 1).any():
        raise SystemExit("config_concentration not constant within session x stimulus")
    means = means[["Stimulus"] + [k for k in keys if k != "Stimulus"] +
                  ["n_trials", "mean_baseline_F_au", "mean_on_dF_au", "n_trials_off", "mean_off_dF_au",
                   "config_concentration"]].set_index("Stimulus")
    means.to_csv(HERE / "physiology_3.csv", **CSV_KW)

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    for s, n in notes.items():
        if n:
            print(f"{s}: {n} presentation(s) dropped (window outside the imaging period)")


if __name__ == "__main__":
    main()
