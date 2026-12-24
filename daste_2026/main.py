#!/usr/bin/env python
"""Processing workflow for daste_2026 (DANDI:000785, Fleischmann lab).

Two-photon calcium imaging (jGCaMP7f) of piriform cortex (PCx) neurons in head-fixed mice, with
PCx neurons retrogradely labelled (tdTomato) by projection target: olfactory bulb (OB) or medial
prefrontal cortex (mPFC); one target per animal. Sessions: passive odor "identity" and
"concentration" panels, and the passive day + Go/NoGo task days of two Go/NoGo cohorts.

Regenerates every [processed] file listed in manifest.toml from the NWB files listed under [raw].
The NWB files (6.4 GB in total) are remote (DANDI). They are read from $DASTE_2026_NWB_DIR
(default ~/.cache/pyrfume/daste_2026, laid out as on DANDI: sub-<id>/<file>.nwb); missing files are
downloaded from DANDI and their sha256 verified against the manifest. Present files are checked by
size (set DASTE_2026_VERIFY=1 to also verify the sha256 of present files).
Deterministic; runs offline once the NWB files and cids_cache.json are present. STANDARDS.md §10.

Response definition (one scalar per ROI x trial; no frame-level data are exported)
-------------------------------------------------------------------------------
F = suite2p raw green-channel fluorescence of the ROI (processing/ophys/Fluorescence), without
neuropil subtraction (the authors' config/preprocess.yml uses k_neu = 0). Each NWB trial is a
fixed block of `frames_per_trial` frames per plane; `stim_onset_frame` (trials table) is the frame
index of odor onset within the block. With dt = the plane's frame interval:
    n2 = round(2 s / dt), n5 = round(5 s / dt)
    F0           = mean F over frames [onset - n2, onset)              (2 s pre-odor baseline)
    dF/F (0-2 s) = (mean F over frames [onset, onset + n2) - F0) / F0  (odor on for 2 s)
    dF/F (0-5 s) = (mean F over frames [onset, onset + n5) - F0) / F0
The 0-2 s and 0-5 s windows are the authors' stated windows for passive data ("we typically take
the average ... between 0-2 seconds or 0-5 seconds after stimulus onset", process-passive-dataset
notebook in the authors' repository). dF/F is blank when F0 <= 0 (a few suite2p traces dip below 0).
Values are stored as float32 (the precision of the source traces).

ROI selection follows the authors' loader (src/nwb_processor.py, compute_dFF0): suite2p iscell
ROIs only, and planes that contain no tagged (red) cell are skipped ("a plane w/o any red cell
tends to have issues, such as duplicated planes").
"""
import hashlib
import json
import os
import re
import sys
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import toml

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
NWB_DIR = Path(os.environ.get("DASTE_2026_NWB_DIR", "~/.cache/pyrfume/daste_2026")).expanduser()
VERIFY_PRESENT = os.environ.get("DASTE_2026_VERIFY", "0") == "1"
PUBCHEM_SNAPSHOT = "2026-12-23"  # date the PubChem FTP bulk files used for cids_cache.json were fetched

# Output tables (see manifest.toml [processed])
TRIAL_TABLES = {
    ("identity_dataset", "passive"): "physiology_1.csv",
    ("concentration_dataset", "passive"): "physiology_2.csv",
    ("GNG_2021_dataset", "passive"): "physiology_3.csv",
    ("GNG_2023b_dataset", "passive"): "physiology_3.csv",
    ("GNG_2021_dataset", "go_nogo"): "physiology_4.csv",
    ("GNG_2023b_dataset", "go_nogo"): "physiology_5.csv",
}
MEANS_TABLE = "physiology_6.csv"


def s(x):
    return x.decode("utf-8") if isinstance(x, bytes) else x


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


# --------------------------------------------------------------------------- raw files
def raw_files():
    man = toml.load(HERE / "manifest.toml")
    return {k: v for k, v in man["raw"].items() if k.endswith(".nwb")}


def ensure_nwb(key, meta):
    path = NWB_DIR / key
    if path.exists() and path.stat().st_size == meta["size_bytes"]:
        if VERIFY_PRESENT and sha256(path) != meta["sha256"]:
            raise RuntimeError(f"sha256 mismatch for present file {path}")
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    print(f"downloading {key} ({meta['size_bytes'] / 1e6:.0f} MB)", file=sys.stderr)
    with urllib.request.urlopen(meta["url"]) as r, open(tmp, "wb") as out:
        for chunk in iter(lambda: r.read(1 << 22), b""):
            out.write(chunk)
    if sha256(tmp) != meta["sha256"]:
        tmp.unlink()
        raise RuntimeError(f"sha256 mismatch after download: {key}")
    tmp.replace(path)
    return path


# --------------------------------------------------------------------------- NWB readers
def ragged(f, name):
    """Return list of per-row arrays for a ragged VectorData column `name` (+ `name`_index)."""
    data, idx = f[name][()], f[name + "_index"][()]
    starts = np.concatenate([[0], idx[:-1]])
    return [data[a:b] for a, b in zip(starts, idx)]


def odor_table(f):
    ot = f["acquisition/odor_table"]
    n = len(ot["id"])
    cols = ["raw_id", "stim_id", "stim_name", "chemical_IUPAC", "chemical_SMILES", "pubchem_cid",
            "chemical_concentration", "chemical_concentration_unit", "chemical_dilution_type",
            "chemical_solvent", "chemical_provider"]
    df = pd.DataFrame({c: [s(x) for x in ot[c][()]] for c in cols})
    df["stim_types"] = ["|".join(s(x) for x in v) for v in ragged(ot, "stim_types")]
    df["raw_id"] = df["raw_id"].astype(str)
    assert len(df) == n and df["raw_id"].is_unique
    return df


def session_info(f, key):
    lm = dict(f["general/lab_metadata"].attrs)
    desc = s(f["session_description"][()])
    m = re.search(r"_day(\d+)$", desc)
    return dict(
        nwb_file=key,
        animal_id=s(f["general/subject/subject_id"][()]),
        session_id=re.search(r"_ses-([0-9T]+)_", key).group(1),
        experiment=lm["experiment_name"],
        task=lm["experiment_task"],
        gng_day=int(m.group(1)) if m else None,
        labelled_projection=lm["projection_area"],
        region=lm["recording_area"],
        sex=s(f["general/subject/sex"][()]),
        genotype=s(f["general/subject/genotype"][()]),
        indicator=s(f["general/optophysiology/ImagingPlane/indicator"][()]),
    )


def trial_table(f, info):
    tr = f["intervals/trials"]
    t = pd.DataFrame({
        "trial": tr["id"][()].astype(int),
        "odor_raw_id": [str(s(x)) for x in tr["odor_raw_id"][()]],
        "is_bad_trial": tr["is_bad_trial"][()].astype(bool),
        "stim_onset_frame": tr["stim_onset_frame"][()].astype(int),
        "start_time": tr["start_time"][()],
        "stop_time": tr["stop_time"][()],
    })
    assert (t["trial"].to_numpy() == np.arange(len(t))).all()
    if info["task"] == "passive":
        # The authors' loader takes the passive odor identity from stimulus/presentation/odor;
        # check that trials.odor_raw_id agrees with it for every trial.
        od = f["stimulus/presentation/odor"]
        d, ts = od["data"][()], od["timestamps"][()]
        for row in t.itertuples():
            u = np.unique(d[(ts >= row.start_time) & (ts <= row.stop_time)])
            assert len(u) == 1 and str(int(u[0])) == row.odor_raw_id, (info["nwb_file"], row.trial)
    else:
        t["trial_type"] = [s(x) for x in tr["trial_type"][()]]
        t["outcome"] = [s(x) for x in tr["outcome"][()]]
        t["has_reward"] = tr["has_reward"][()].astype(bool)
        onset = tr["stim_onset"][()]
        licks = ragged(tr, "lick_onset")  # seconds from trial start
        first, n5 = [], []
        for o, lk in zip(onset, licks):
            after = lk[lk >= o] - o
            first.append(after.min() if len(after) else np.nan)
            n5.append(int(((lk >= o) & (lk < o + 5.0)).sum()))
        t["first_lick_latency_s"] = first
        t["n_licks_0_5s"] = n5
    return t


def roi_responses(f, trials, info):
    """Per-plane ROI x trial responses. Returns (subjects rows, response arrays)."""
    ps = f["processing/ophys/ImageSegmentation/PlaneSegmentation"]
    iscell = ps["iscell"][()][:, 0] > 0
    plane_of = ps["plane"][()]
    plane_roi = ps["plane_roi_index"][()]
    red = ps["is_redcell_finalized"][()].astype(bool)
    proj = np.array([s(x) for x in ps["projection_area"][()]])
    prob = ps["prob_is_cell_suite2p"][()]
    has_muse = "subject_global_roi_muse" in ps
    if has_muse:
        muse = ps["subject_global_roi_muse"][()]
        muse_n = ps["num_sessions_persisted_muse"][()]
    red_planes = set(f["processing/cell_tag/is_redcell/plane"][()].tolist())
    n_trials = len(trials)
    onset = trials["stim_onset_frame"].to_numpy()
    subj, out = [], []
    fl = f["processing/ophys/Fluorescence"]
    planes = sorted(fl.keys(), key=lambda p: int(p.split("_")[1]))
    offset = 0
    for i, pname in enumerate(planes):
        F = fl[pname]["data"][()].astype(np.float64)  # frames x ROIs
        ts = fl[pname]["timestamps"][()]
        n_roi = F.shape[1]
        sl = slice(offset, offset + n_roi)
        offset += n_roi
        assert (plane_of[sl] == i).all() and (plane_roi[sl] == np.arange(n_roi)).all()
        if i not in red_planes:
            continue  # authors' rule: skip planes without any tagged cell
        assert F.shape[0] % n_trials == 0
        fpt = F.shape[0] // n_trials
        blocks = F.reshape(n_trials, fpt, n_roi)
        tsb = ts.reshape(n_trials, fpt)
        dt = float(np.median(np.diff(tsb, axis=1)))
        # each frame block must lie within its trial (+- one frame)
        assert (tsb[:, 0] >= trials["start_time"].to_numpy() - dt).all()
        assert (tsb[:, -1] <= trials["stop_time"].to_numpy() + dt).all()
        n2, n5 = int(round(2.0 / dt)), int(round(5.0 / dt))
        assert (onset - n2 >= 0).all() and (onset + n5 <= fpt).all()
        keep = np.where(iscell[sl])[0]
        r2 = np.empty((n_trials, len(keep)))
        r5 = np.empty((n_trials, len(keep)))
        for k in range(n_trials):
            b = blocks[k][:, keep]
            o = onset[k]
            f0 = b[o - n2:o].mean(axis=0)
            with np.errstate(divide="ignore", invalid="ignore"):
                r2[k] = np.where(f0 > 0, (b[o:o + n2].mean(axis=0) - f0) / f0, np.nan)
                r5[k] = np.where(f0 > 0, (b[o:o + n5].mean(axis=0) - f0) / f0, np.nan)
        for j, roi in enumerate(keep):
            g = sl.start + roi
            sid = f"{info['animal_id']}_{info['session_id'][:8]}_p{i}_r{roi:04d}"
            subj.append(dict(
                Subject=sid, **info, plane=i, plane_roi_index=int(roi), roi_table_index=int(g),
                is_projection_labelled=bool(red[g]), projection=proj[g],
                prob_is_cell_suite2p=float(prob[g]),
                muse_cell_id=int(muse[g]) if has_muse and muse[g] >= 0 else None,
                muse_sessions_persisted=int(muse_n[g]) if has_muse and muse_n[g] >= 0 else None,
                frame_interval_s=round(dt, 6), frames_per_trial=fpt, n_frames_2s=n2, n_frames_5s=n5,
            ))
        out.append((r2.astype(np.float32), r5.astype(np.float32)))
    r2 = np.concatenate([a for a, _ in out], axis=1)
    r5 = np.concatenate([b for _, b in out], axis=1)
    return subj, r2, r5


# --------------------------------------------------------------------------- stimuli / CIDs
def load_cache():
    return json.loads(CACHE.read_text()) if CACHE.exists() else None


def build_cache(odors):
    """Resolve each molecule with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

    Identifier looked up: the IUPAC name given in the NWB odor_table (it carries the stereo
    descriptor, e.g. (E)-beta-ionone). Accepted only if the lookup is unique AND equals the
    pubchem_cid stated in the same odor_table row; otherwise the CID stays null.
    The SMILES given in the odor_table is also resolved and recorded for transparency.
    """
    sys.path.insert(0, str(HERE.parent / "tools"))
    from pubchem_bulk import cids_to_properties, resolve

    mols = odors.drop_duplicates("chemical_IUPAC")
    hits = resolve(names=list(mols["chemical_IUPAC"]), smiles=list(mols["chemical_SMILES"]))
    lookups = {}
    for m in mols.itertuples():
        h = hits.get(m.chemical_IUPAC, {})
        cands = sorted(h.get("cids") or [])
        src = int(m.pubchem_cid)
        cid = cands[0] if len(cands) == 1 and cands[0] == src else None
        lookups[m.chemical_IUPAC] = dict(
            cid=cid, via="name", candidates=cands, source_cid=src,
            source_smiles=m.chemical_SMILES,
            smiles_candidates=sorted(hits.get(m.chemical_SMILES, {}).get("cids") or []),
        )
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    props = cids_to_properties(cids)
    cache = dict(resolver="pubchem_bulk", pubchem_snapshot=PUBCHEM_SNAPSHOT,
                 lookups=dict(sorted(lookups.items())),
                 properties={str(c): props[c] for c in cids})
    CACHE.write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    return cache


def build_stimuli(odor_rows):
    """One stimulus per (molecule, concentration); controls (mineral oil, air) by name."""
    o = odor_rows.copy()
    o["is_control"] = o["stim_types"].str.split("|").str[0].eq("control")
    od = o[~o["is_control"]]
    assert set(od["chemical_concentration_unit"]) == {"%"}
    assert set(od["chemical_dilution_type"]) == {"volume/volume"}
    cache = load_cache()
    if cache is None or any(n not in cache["lookups"] for n in od["chemical_IUPAC"].unique()):
        cache = build_cache(od)
    cidmap = {k: v["cid"] for k, v in cache["lookups"].items()}
    o["CID"] = o["chemical_IUPAC"].map(cidmap).where(~o["is_control"])
    o["key"] = np.where(o["is_control"], "control|" + o["stim_name"].str.lower(),
                        o["chemical_IUPAC"] + "|" + o["chemical_concentration"].astype(str))
    rows = []
    for key, g in o.groupby("key", sort=True):
        r = g.iloc[0]
        ctrl = bool(r["is_control"])
        pname = None if ctrl else cache["properties"][str(int(r["CID"]))]["name"]
        rows.append(dict(
            key=key,
            CID=None if ctrl else int(r["CID"]),
            name=r["stim_name"].lower() if ctrl else pname,
            stim_type="control" if ctrl else "odor",
            # NWB odor_table says unit "%" (v/v), but the values look like v/v fractions: the same lab/panel/animals in
            # Srinivasan et al. 2023 PLoS Biol Methods are 1% / 0.1%, i.e. 100x these values (beta-ionone 0.1 is the
            # exception). Kept verbatim under a neutral name rather than converted; see manifest extra.
            concentration_as_released=None if ctrl else float(r["chemical_concentration"]),
            concentration_unit_as_released=None if ctrl else r["chemical_concentration_unit"],
            solvent=None if ctrl else r["chemical_solvent"].lower(),
            provider=None if ctrl else r["chemical_provider"],
            source_names="|".join(sorted(set(g["stim_name"]))),
            source_iupac=None if ctrl else r["chemical_IUPAC"],
            source_smiles=None if ctrl else r["chemical_SMILES"],
            source_pubchem_cid=None if ctrl else int(r["pubchem_cid"]),
        ))
    st = pd.DataFrame(rows)
    # deterministic IDs: odors sorted by name then concentration, then controls
    st = st.sort_values(["stim_type", "name", "concentration_as_released"], ascending=[False, True, True])
    st.insert(0, "Stimulus", np.arange(1, len(st) + 1))
    keymap = dict(zip(st["key"], st["Stimulus"]))
    st = st.drop(columns="key").set_index("Stimulus")
    for c in ["CID", "source_pubchem_cid"]:
        st[c] = st[c].astype("Int64")
    return st, keymap, cache


def stim_key(row):
    if row["stim_types"].split("|")[0] == "control":
        return "control|" + row["stim_name"].lower()
    return row["chemical_IUPAC"] + "|" + str(row["chemical_concentration"])


def cs_label(stim_types):
    """GNG odor_table stim_types: [odor|control, CS+1/CS-1/.../US1/US2, pre-task/during-task]."""
    p = stim_types.split("|")
    return p[1] if len(p) > 1 else p[0]


# --------------------------------------------------------------------------- main
def main():
    files = raw_files()
    sessions, all_odor_rows = [], []
    for key, meta in sorted(files.items()):
        path = ensure_nwb(key, meta)
        with h5py.File(path, "r") as f:
            info = session_info(f, key)
            assert info["experiment"] != "fast_hz_sniff_trig_dataset"
            ot = odor_table(f)
            trials = trial_table(f, info)
            subj, r2, r5 = roi_responses(f, trials, info)
        ot["nwb_file"] = key
        all_odor_rows.append(ot)
        sessions.append((info, ot, trials, subj, r2, r5))
        print(f"{key}: {len(subj)} ROIs x {len(trials)} trials", file=sys.stderr)

    stimuli, keymap, cache = build_stimuli(pd.concat(all_odor_rows, ignore_index=True))

    # molecules.csv from the frozen cache only
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    subjects, per_table, means = [], {}, []
    for info, ot, trials, subj, r2, r5 in sessions:
        ot = ot.set_index("raw_id")
        tr = trials.copy()
        tr["Stimulus"] = [keymap[stim_key(ot.loc[r])] for r in tr["odor_raw_id"]]
        if info["experiment"].startswith("GNG"):
            tr["cs_label"] = [cs_label(ot.loc[r, "stim_types"]) for r in tr["odor_raw_id"]]
        n_roi = len(subj)
        sids = [x["Subject"] for x in subj]
        long = pd.DataFrame({
            "Stimulus": np.repeat(tr["Stimulus"].to_numpy(), n_roi),
            "Subject": np.tile(sids, len(tr)),
            "trial": np.repeat(tr["trial"].to_numpy(), n_roi),
            "is_bad_trial": np.repeat(tr["is_bad_trial"].to_numpy(), n_roi),
            "response_dF_F_0_2s": r2.reshape(-1),
            "response_dF_F_0_5s": r5.reshape(-1),
        })
        extra = [c for c in ["cs_label", "trial_type", "outcome", "has_reward",
                             "first_lick_latency_s", "n_licks_0_5s"] if c in tr]
        for c in extra:
            long[c] = np.repeat(tr[c].to_numpy(), n_roi)
        per_table.setdefault(TRIAL_TABLES[(info["experiment"], info["task"])], []).append(long)
        subjects.extend(subj)
        # trial means over good (not is_bad_trial) trials with a finite response
        good = long[~long["is_bad_trial"] & long["response_dF_F_0_2s"].notna()]
        g = good.groupby(["Stimulus", "Subject"], sort=False)
        m = pd.DataFrame({
            "n_trials": g.size(),
            "response_dF_F_0_2s_mean": g["response_dF_F_0_2s"].mean().astype(np.float32),
            "response_dF_F_0_2s_sd": g["response_dF_F_0_2s"].std(ddof=1).astype(np.float32),
            "response_dF_F_0_5s_mean": g["response_dF_F_0_5s"].mean().astype(np.float32),
        }).reset_index()
        means.append(m)

    subjects = pd.DataFrame(subjects).set_index("Subject").sort_index()
    for c in ["gng_day", "muse_cell_id", "muse_sessions_persisted"]:
        subjects[c] = subjects[c].astype("Int64")
    assert subjects.index.is_unique

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    for name, parts in sorted(per_table.items()):
        df = pd.concat(parts, ignore_index=True).sort_values(["Subject", "trial"], kind="mergesort")
        if "first_lick_latency_s" in df:
            df["first_lick_latency_s"] = df["first_lick_latency_s"].astype(np.float32)
        df.set_index("Stimulus").to_csv(HERE / name, **CSV_KW)
    means = (pd.concat(means, ignore_index=True)
             .sort_values(["Subject", "Stimulus"], kind="mergesort").set_index("Stimulus"))
    means.to_csv(HERE / MEANS_TABLE, **CSV_KW)


if __name__ == "__main__":
    main()
