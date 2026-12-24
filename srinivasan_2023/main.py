#!/usr/bin/env python
"""Processing workflow for srinivasan_2023.

Srinivasan S, Daste S, Modi MN, Turner GC, Fleischmann A, Navlakha S (2023).
Effects of stochastic coding on olfactory discrimination in flies and mice. PLoS Biol 21(10):e3002206.
Mouse data: DANDI:000167 version 0.230720.2001 (two-photon imaging of mouse piriform cortex, 5 mice).

Regenerates every [processed] file in manifest.toml:
  stimuli.csv, molecules.csv, subjects.csv, physiology_1.csv (per trial), physiology_2.csv (trial means).

Raw NWB files (171-249 MB each) are not committed. They are read from RAW_DIR
(env SRINIVASAN_2023_RAW_DIR, default ~/.cache/pyrfume-data/srinivasan_2023), downloaded from
DANDI only if absent, and always checked against the DANDI sha256 digest.
Deterministic; runs offline once the NWB files and cids_cache.json are present. See STANDARDS.md §10.
"""
import hashlib
import json
import os
import sys
import urllib.request
from pathlib import Path
from statistics import NormalDist

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW_DIR = Path(os.environ.get("SRINIVASAN_2023_RAW_DIR",
                              Path.home() / ".cache" / "pyrfume-data" / "srinivasan_2023"))

# DANDI:000167 version 0.230720.2001; sha256 = DANDI asset digest "dandi:sha2-256" (also verified locally).
NWB = {
    "164": ("sub-164_ses-20200124T161514_image+ophys.nwb", "3b16b193-7afa-4479-ad5d-cfb09f5f6776",
            "a0a6f5aa059e55047f096ad20711bde800632bee1b56c07962c2c022d6dac4b0", 201350180),
    "163": ("sub-163_ses-20200212T160655_ophys.nwb", "911f25fb-7412-439f-b091-b4ba756e9195",
            "ef6b2d414d1e3c1bae79d05c7731fa35c143fbae330bf67d883ecfe4f0f3cd62", 248655220),
    "7": ("sub-7_ses-20200213T113524_ophys.nwb", "4b934f5d-bb2c-425e-ac99-bb40f22302ae",
          "23a95fa4a1fed7031e760b7c06d0ee4e4cc7bfffaf80324c37a5e2456f9c9280", 190534208),
    "8": ("sub-8_ses-20200204T180138_ophys.nwb", "1b2bcf21-fd7a-4ca0-a784-380fdfd9c92e",
          "e0517caca3365944a3f64bcac6a11627a1e82b6f6b38bfdf9355bc80235cc861", 171656536),
    "9": ("sub-9_ses-20200204T154200_ophys.nwb", "e9af3a68-517d-46f9-8c88-241c33a9e417",
          "5aa707130866d502fdb8f8e3017d999042cff98f731769cd97bceff882dad5b5", 205601976),
}
S1_DATA = HERE / "raw" / "pbio.3002206.s002.xlsx"  # S1 Data (CC-BY), sheet fig1d: mouse 164 per-trial counts
S1_DATA_SHA256 = "eefc8aa6d5b33c8f49384ebfb6dd8d741974af1dadf7a9b6c5f0ac87beeb017d"

# --- Analysis parameters (paper Methods + authors' code simon_data_analysis.R, figshare 23994708) ---
K_NEU = 0.7            # "Neuropil signal was subtracted by a coefficient of 0.7"
FRAMES_PER_TRIAL = 136  # 30 s trial at 4.513 Hz (3 planes imaged together)
BASE = slice(0, 44)     # R: back.frames <- 1:(odor.onset-1), odor.onset = floor(10 s * 4.513 Hz) = 45
ODOR = slice(44, 56)    # R: odor.frames <- odor.onset-1 + 1:ceiling(4.513*(1 + 1 + 0.5)) = 12 frames
Z01 = NormalDist().inv_cdf(0.99)   # paper: p = 0.01 -> 2.33 SD above background mean
Z05 = NormalDist().inv_cdf(0.95)   # authors' code default alpha = 0.05

# --- Odor identities ---
# The NWB files store odor identity only as an integer channel 1-10. Odor names are not in the NWB, DANDI
# metadata or the showcase notebook. Paper Methods list odor panel 1 (8 odorants, v/v in mineral oil) and
# panel 2; S1 Data names the 10 stimuli of mouse 164 (panel 1 + Air + Mineral Oil). The channel -> name
# assignment for mouse 164 below is the unique minimum-cost assignment that reproduces the S1 Data fig1d
# per-trial reliable/unreliable responsive-cell counts from the NWB (verify_164_mapping asserts it on
# every run). It equals the Methods listing order with mineral oil = 1 (the showcase notebook: "odor = 1
# is a control") and air = 10. For mice 163, 7, 8, 9 the panel used is not stated; their stimuli are kept
# as unresolved per-mouse channels.
PANEL1 = {  # channel: (name as in paper Methods, concentration % v/v in mineral oil, S1 Data label)
    1: ("mineral oil", None, "Mineral Oil"),
    2: ("benzyl isothiocyanate", 10, "benzyl isothiocyanate"),
    3: ("cinnamaldehyde", 10, "cinnamaldehyde"),
    4: ("(R)-(-)-Carvone", 10, "(R)-(-)-Carvone"),
    5: ("Dihydrojasmone", 10, "Dihydrojasmone"),
    6: ("Ethylene brassylate", 100, "Ethylene brassylate"),
    7: ("Ethyl decanoate", 50, "Ethyl decanoate"),
    8: ("Galaxolide", 50, "Galaxolide"),
    9: ("Isoamyl phenylacetate", 10, "Isoamyl phenylacetate"),
    10: ("air", None, "Air"),
}
CONTROLS = {1, 10}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_nwb(mouse):
    fname, asset, digest, size = NWB[mouse]
    path = RAW_DIR / fname
    if not path.exists():
        RAW_DIR.mkdir(parents=True, exist_ok=True)
        url = f"https://api.dandiarchive.org/api/assets/{asset}/download/"
        print(f"downloading {fname} from {url}", file=sys.stderr)
        tmp = path.with_suffix(".part")
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(path)
    assert path.stat().st_size == size, f"{fname}: size mismatch"
    assert sha256(path) == digest, f"{fname}: sha256 mismatch"
    return path


def read_session(mouse):
    """Return per-session arrays: S (trials x frames x cells, F - 0.7 Fneu), odor per trial, ROI metadata."""
    with h5py.File(fetch_nwb(mouse), "r") as f:
        ps = f["processing/ophys/ImageSegmentation/PlaneSegmentation"]
        roi_ids = ps["id"][:]
        iscell = ps["iscell"][:]
        F, N, plane, tss = [], [], [], []
        for p in range(3):
            fl = f[f"processing/ophys/Fluorescence/Plane_{p}"]
            F.append(fl["data"][:].astype(np.float64))
            N.append(f[f"processing/ophys/Neuropil/Plane_{p}/data"][:].astype(np.float64))
            plane += [p] * fl["data"].shape[1]
            # planes are scanned in sequence: plane p frame k is at t0 + k*dt + p*dt/3 (dt = 0.2216 s)
            tss.append(f[f"processing/ophys/Fluorescence/Plane_{p}/timestamps"][:])
        F, N, plane = np.concatenate(F, 1), np.concatenate(N, 1), np.array(plane)
        assert F.shape[1] == len(roi_ids) == len(iscell)
        start = f["intervals/trials/start_time"][:]
        stop = f["intervals/trials/stop_time"][:]
        od = f["stimulus/presentation/odor/data"][:]
        ots = f["stimulus/presentation/odor/timestamps"][:]
        subj = {k: f[f"general/subject/{k}"][()].decode() for k in ("subject_id", "sex", "age", "genotype", "species")}
        loc = f["general/optophysiology/ImagingPlane/location"][()].decode()
        indicator = f["general/optophysiology/ImagingPlane/indicator"][()].decode()
    assert subj["subject_id"] == mouse and len(start) == 80
    # odor channel per trial: the stimulus series is a step function holding the channel id; it must be
    # constant within each trial (same check as the showcase notebook's utils.extract_odor)
    odor = []
    for a, b in zip(start, stop):
        v = np.unique(od[(ots >= a) & (ots < b)])
        assert len(v) == 1, "trial with more than one odor"
        odor.append(int(v[0]))
    odor = np.array(odor)
    assert sorted(np.bincount(odor)[1:].tolist()) == [8] * 10, "expected 10 odors x 8 trials"
    # frames -> trials: the imaging series holds exactly 136 frames per 30 s trial, consecutive in time.
    # Frame 136*i is at trial i's start (+ p*dt/3 for plane p); the 136th frame of plane 2 falls ~0.06 s
    # after the nominal 30 s stop, so frames are assigned by position, checked against the timestamps.
    S = F - K_NEU * N
    assert S.shape[0] == 80 * FRAMES_PER_TRIAL
    for p, t in enumerate(tss):
        first = t[::FRAMES_PER_TRIAL]
        assert np.all(np.abs(first - start - p * 0.2216 / 3) < 0.01), "trial/frame misalignment"
        assert np.all(np.diff(t.reshape(80, FRAMES_PER_TRIAL), axis=1) < 0.23)
    trials = S.reshape(80, FRAMES_PER_TRIAL, S.shape[1])
    keep = iscell[:, 0] == 1  # Suite2p 'iscell' curation used by the paper (cell counts match Table E)
    rois = pd.DataFrame({"roi_id": roi_ids, "plane": plane, "iscell_prob": iscell[:, 1]})[keep]
    return dict(S=trials[:, :, keep], odor=odor, start=start, rois=rois.reset_index(drop=True),
                subj=subj, location=loc, indicator=indicator)


def trial_stats(S):
    base = S[:, BASE, :]
    bm, bsd = base.mean(1), base.std(1, ddof=1)
    om = S[:, ODOR, :].mean(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        dff = np.where(bm > 0, (om - bm) / bm, np.nan)  # undefined for non-positive baseline -> blank
        z = (om - bm) / bsd
    return bm, bsd, om, dff, z


def nanmean0(x):
    """Column mean over finite values; NaN where a column has none."""
    n = np.isfinite(x).sum(0)
    tot = np.where(np.isfinite(x), x, 0).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, tot / n, np.nan)


def verify_164_mapping(sess):
    """Assert that channel->name for mouse 164 is the unique optimum reproducing S1 Data fig1d."""
    from scipy.optimize import linear_sum_assignment
    assert sha256(S1_DATA) == S1_DATA_SHA256
    pub = pd.read_excel(S1_DATA, sheet_name="fig1d", index_col=0)
    ncell = sess["S"].shape[2]
    assert ncell == 285  # paper: 285 PCx cells in mouse 164
    pub_counts = {}
    for label, row in pub.iterrows():
        name, _ = label.rsplit(".", 1)
        pub_counts.setdefault(name, []).append([row["rel."] * ncell / 100, row["unrel."] * ncell / 100])
    labels = sorted(pub_counts)
    P = np.rint(np.array([pub_counts[n] for n in labels]))  # 10 odors x 8 trials x (rel, unrel)
    _, _, _, _, z = trial_stats(sess["S"])
    sig = z > Z05  # authors' code (simFunctions) uses alpha = 0.05
    M = []
    for ch in range(1, 11):
        t = np.where(sess["odor"] == ch)[0]
        rel = sig[t].sum(0) > len(t) / 2  # reliable: responsive in more than half of the trials
        M.append([[(sig[i] & rel).sum(), (sig[i] & ~rel).sum()] for i in t])
    cost = np.abs(np.array(M)[:, None] - P[None]).sum((2, 3))
    r, c = linear_sum_assignment(cost)
    found = {int(ch) + 1: labels[j] for ch, j in zip(r, c)}
    assert found == {ch: v[2] for ch, v in PANEL1.items()}, found
    best = cost[r, c].sum()
    for ch, j in zip(r, c):  # every single swap away from the optimum must cost more
        alt = cost.astype(float).copy()
        alt[ch, j] = np.inf
        r2, c2 = linear_sum_assignment(alt)
        assert alt[r2, c2].sum() > best
    return int(best)


def main():
    sessions = {m: read_session(m) for m in NWB}
    map_cost = verify_164_mapping(sessions["164"])
    print(f"mouse 164 channel->odor assignment verified (S1 Data fig1d L1 cost {map_cost})", file=sys.stderr)

    # 1. Stimuli
    rows = []
    for m in NWB:
        for ch in range(1, 11):
            if m == "164":
                name, conc, _ = PANEL1[ch]
                rows.append(dict(Stimulus=f"m164_ch{ch:02d}", name=name, source_odor_id=ch,
                                 concentration_pct_v_v=conc,
                                 # ethylene brassylate was used neat (100%), air has no solvent
                                 solvent="mineral oil" if ch == 1 or (conc is not None and conc < 100) else "",
                                 control=ch in CONTROLS, mouse=m,
                                 identity_basis="inferred from S1 Data fig1d (see manifest extra)"))
            else:
                rows.append(dict(Stimulus=f"m{m}_ch{ch:02d}", name="", source_odor_id=ch,
                                 concentration_pct_v_v=None, solvent="", control=None, mouse=m,
                                 identity_basis="not released (panel 1 or 2 of the paper; unknown)"))
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    molecular = [n for ch, (n, _, _) in PANEL1.items() if ch not in CONTROLS]
    cache = json.loads(CACHE.read_text())
    lk = cache["lookups"]
    missing = [n for n in molecular if n not in lk]
    assert not missing, f"identifiers missing from cids_cache.json: {missing}"
    stimuli.insert(0, "CID", stimuli["name"].map(lambda n: lk[n]["cid"] if n in lk else None).astype("Int64"))
    stimuli["concentration_pct_v_v"] = stimuli["concentration_pct_v_v"].astype("Int64")
    stimuli["control"] = stimuli["control"].astype("boolean")

    # 2. Molecules (from the frozen bulk-resolver cache only)
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # 3. Subjects (one per curated ROI) and measurements
    subj_rows, p1, p2 = [], [], []
    for m, s in sessions.items():
        bm, bsd, om, dff, z = trial_stats(s["S"])
        ncell = s["S"].shape[2]
        sid = [f"m{m}_roi{r:04d}" for r in s["rois"]["roi_id"]]
        for k, r in s["rois"].iterrows():
            subj_rows.append(dict(Subject=sid[k], animal_id=m, roi_id=int(r.roi_id), plane=int(r.plane),
                                  suite2p_probcell=float(r.iscell_prob), region="piriform cortex",
                                  nwb_location=s["location"], indicator=s["indicator"],
                                  species=s["subj"]["species"], sex=s["subj"]["sex"], age=s["subj"]["age"],
                                  genotype=s["subj"]["genotype"]))
        rep = np.zeros(80, int)
        for i in range(80):
            rep[i] = (s["odor"][:i + 1] == s["odor"][i]).sum()  # repeat number of that odor, in time order
        stim = np.array([f"m{m}_ch{o:02d}" for o in s["odor"]])
        p1.append(pd.DataFrame({
            "Stimulus": np.repeat(stim, ncell), "Subject": np.tile(sid, 80),
            "trial": np.repeat(rep, ncell), "session_trial": np.repeat(np.arange(1, 81), ncell),
            "baseline_Fcorr_au": bm.ravel(), "baseline_sd_Fcorr_au": bsd.ravel(),
            "odor_Fcorr_au": om.ravel(), "response_dF_F": dff.ravel(), "response_z": z.ravel()}))
        for ch in range(1, 11):
            t = s["odor"] == ch
            p2.append(pd.DataFrame({
                "Stimulus": f"m{m}_ch{ch:02d}", "Subject": sid, "n_trials": int(t.sum()),
                "mean_response_dF_F": nanmean0(dff[t]),
                "n_trials_dF_F_defined": np.isfinite(dff[t]).sum(0),
                "mean_response_z": z[t].mean(0),
                "n_responsive_z2p326": (z[t] > Z01).sum(0),
                "n_responsive_z1p645": (z[t] > Z05).sum(0)}))
    subjects = pd.DataFrame(subj_rows).set_index("Subject")
    physio1 = pd.concat(p1).sort_values(["Stimulus", "Subject", "trial"]).set_index("Stimulus")
    physio2 = pd.concat(p2).sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    physio1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    physio2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
