#!/usr/bin/env python
"""Processing workflow for churgin_2023.

Churgin MA, Lavrentovich D, Smith MA, Gao R, Boyden ES, de Bivort BL. A neural correlate of
individual odor preference in Drosophila. eLife 12:RP90511 (2023 reviewed preprint; VOR 2025).
Data: Zenodo 14252278 (CC-BY-4.0).

Regenerates every [processed] file in manifest.toml from the committed raw intermediates
(raw/recordings.csv, raw/glomerulus_timecourses.csv.gz), which extract_zenodo.py pulls from the
Zenodo zip. Deterministic and offline (CIDs and PubChem properties are frozen in cids_cache.json,
built with tools/pubchem_bulk.py). See STANDARDS.md §10.

Response measure (the authors' own, plotRandomSubsetPNandORN.m / evaluate_allData.m):
  peak_dF_F = max over imaging volumes 6-9 of [dF/F(v) - median dF/F over volumes 1-5]
  Volumes are acquired at 0.833 Hz (1.2 s per volume; t = 1.2 ... 24 s in the source files) and
  odor is delivered 6-9.6 s into each recording (paper Methods).

main.py also reproduces the authors' exported peak matrices (raw/gh146rawdata.csv,
raw/orcorawdata.csv) from the raw time courses and fails if they do not match.
"""
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

BASELINE_VOLS = slice(0, 5)  # MATLAB 1:5
ODOR_VOLS = slice(5, 9)      # MATLAB 6:9 ("odortimes")

# Odor panel in grnResponse row order: odorNames{1..13} in
# OLOI_experiments/ORNvsPN_analysis_ALLDATA/plotRandomSubsetPNandORN.m (lines ~654-666).
# CAS numbers and suppliers from the paper's Methods ("Odor delivery").
ODORS = [
    # (index, name in source, CAS as printed in paper, supplier)
    (1, "air", None, None),
    (2, "3-octanol", "589-98-0", "MilliporeSigma"),
    (3, "1-hexanol", "111-27-34", "MilliporeSigma"),
    (4, "ethyl lactate", "97-64-3", "MilliporeSigma"),
    (5, "citronella", None, "Aura Cacia citronella java essential oil (191112)"),
    (6, "2-heptanone", "110-43-0", "MilliporeSigma"),
    (7, "1-pentanol", "71-41-0", "MilliporeSigma"),
    (8, "ethanol", None, "Decon Labs 200 proof ethanol (V1001)"),
    (9, "geranyl acetate", "105-87-3", "MilliporeSigma"),
    (10, "hexyl acetate", "142-92-7", "MilliporeSigma"),
    (11, "4-methylcyclohexanol", "589-91-3", "MilliporeSigma"),
    (12, "pentyl acetate", "628-63-7", "MilliporeSigma"),
    (13, "1-butanol", "71-36-3", "MilliporeSigma"),
]
# Correction: the paper prints the 1-hexanol CAS as "111-27-34", which is not a valid CAS number
# (check digit fails); 1-hexanol is CAS 111-27-3. The corrected CAS is used for the lookup and the
# name "1-hexanol" independently resolves to the same CID (see cids_cache.json).
CAS_FIX = {"111-27-34": "111-27-3"}

OCT, MCH, AIR = 2, 11, 1
# Glomeruli retained in the authors' final ORN and PN analyses (fracIn filter + manual removal of
# "D"); plot_individual_fly_data.py: gnames = ['DC2', 'DL5', 'DM1', 'DM2', 'DM3'].
PAPER_GLOMS = ["DC2", "DL5", "DM1", "DM2", "DM3"]


def matlab_prctile(x, p):
    """MATLAB R2018a prctile for one vector: NaNs removed, midpoint plotting positions."""
    x = np.sort(x[np.isfinite(x)])
    n = len(x)
    if n == 0:
        return np.nan
    q = np.concatenate([[0.0], 100.0 * (np.arange(n) + 0.5) / n, [100.0]])
    v = np.concatenate([[x[0]], x, [x[-1]]])
    return float(np.interp(p, q, v))


def nanmean(a):
    a = a[np.isfinite(a)]
    return float(a.mean()) if len(a) else np.nan


def peak_responses(tc):
    """One peak dF/F per recording x cluster x odor, exactly as the authors compute it."""
    v = tc[[f"v{k:02d}" for k in range(1, 21)]].to_numpy(dtype=float)
    base = np.nanmedian(v[:, BASELINE_VOLS], axis=1)
    win = v[:, ODOR_VOLS] - base[:, None]
    with np.errstate(all="ignore"):
        peak = np.where(np.isfinite(win).any(axis=1), np.nanmax(np.where(np.isfinite(win), win, -np.inf), axis=1), np.nan)
    out = tc[["cell_type", "recording", "cluster", "label", "odor_index"]].copy()
    out["peak_dF_F"] = peak
    return out


def glom_by_odor_matrix(peaks, recs, glom_names):
    """The authors' responsesGlomByOdor: rows (glomerulus k, odor o) -> k*13+o, cols = recordings
    in MATLAB dir() order. Where two clusters in a recording share a label the last one wins
    (the MATLAB loop overwrites)."""
    col = {r: i for i, r in enumerate(recs)}
    gi = {g: i for i, g in enumerate(glom_names)}
    m = np.full((len(glom_names) * 13, len(recs)), np.nan)
    for row in peaks.sort_values(["recording", "cluster", "odor_index"]).itertuples():
        m[gi[row.label] * 13 + row.odor_index - 1, col[row.recording]] = row.peak_dF_F
    return m


def authors_pn_replacements(m):
    """Boolean mask of PN matrix entries the authors replaced by an across-fly mean before analysis
    (evaluate_allData.m / plotRandomSubsetPNandORN.m, "blank odors (when solenoids failed)"), and
    the matrix after replacement. Transcribed line by line; indices are MATLAB 1-based in comments."""
    m = m.copy()
    mask = np.zeros(m.shape, dtype=bool)
    n_g = m.shape[0] // 13
    early = np.arange(0, 88)  # recordings 1:88 ("all flies before fly 23", hard coded by authors)
    late = np.arange(88, m.shape[1])
    for odor, thresh in zip([2, 6, 9, 10, 12], [0.3, 100, 100, 0.3, 0.3]):
        rows = np.arange(odor - 1, m.shape[0], 13)
        p75 = np.array([matlab_prctile(m[rows, c], 75) for c in range(m.shape[1])])
        to_blank = set(np.where(p75 <= thresh)[0])
        for j in range(n_g):
            r = j * 13 + odor - 1
            fill = sorted(to_blank & set(early[np.isfinite(m[r, early])]))
            mu = nanmean(m[r, late])
            if np.isfinite(mu) and fill:
                m[r, fill] = mu
                mask[r, fill] = True
    # "remove MCH for flies on 181108": recordings 89:100 replaced by the mean of [1:89 101:end]
    for j in range(n_g):
        r = j * 13 + MCH - 1
        fill = [c for c in range(88, 100) if np.isfinite(m[r, c])]
        others = np.r_[0:89, 100:m.shape[1]]
        mu = nanmean(m[r, others])
        if np.isfinite(mu) and fill:
            m[r, fill] = mu
            mask[r, fill] = True
    return mask, m


def check_against_authors(m, glom_names, csv_name):
    """Compare our matrix (restricted to the paper's 5 glomeruli) with the authors' export."""
    rows = [glom_names.index(g) * 13 + o for g in PAPER_GLOMS for o in range(13)]
    ours = m[rows, :].T
    theirs = pd.read_csv(RAW / csv_name, header=None, float_precision="round_trip").to_numpy(dtype=float)
    if ours.shape != theirs.shape:
        raise AssertionError(f"{csv_name}: shape {ours.shape} vs authors {theirs.shape}")
    same_nan = np.array_equal(np.isnan(ours), np.isnan(theirs))
    diff = np.nanmax(np.abs(ours - theirs))
    if not same_nan or diff > 1e-9:
        raise AssertionError(f"{csv_name}: NaN pattern equal={same_nan}, max abs diff={diff}")
    return int(np.isfinite(theirs).sum()), float(diff)


def subject_id(cell_type, recording):
    date, fly = recording.split("_")[:2]
    return f"{cell_type}_{date}_fly{int(fly[3:]):02d}"


def main():
    cache = json.loads((HERE / "cids_cache.json").read_text())
    # float_precision="round_trip": parse the repr()-written floats exactly (pandas' default
    # parser can be off by one ulp)
    recs = pd.read_csv(RAW / "recordings.csv", dtype={"recording": str}, float_precision="round_trip")
    with gzip.open(RAW / "glomerulus_timecourses.csv.gz", "rt") as fh:
        tc = pd.read_csv(fh, dtype={"recording": str, "label": str}, float_precision="round_trip")
    glom_names = pd.read_csv(RAW / "glomerulus_list.csv").sort_values("index")["glomerulus"].tolist()

    # ---- stimuli / molecules ------------------------------------------------------------------
    stim = []
    for idx, name, cas, supplier in ODORS:
        cas_q = CAS_FIX.get(cas, cas)
        cid = None
        if cas_q is not None:
            cid = cache["lookups"][cas_q]["cid"]
        elif name in cache["lookups"]:
            cid = cache["lookups"][name]["cid"]
        if cid is not None and name in cache["lookups"] and cache["lookups"][name]["cid"] not in (None, cid):
            raise AssertionError(f"name and CAS disagree for {name}")
        stim.append({"Stimulus": idx, "CID": cid, "name": name, "CAS": cas_q, "raw_CAS": cas,
                     "source": supplier})
    stimuli = pd.DataFrame(stim).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    stimuli["is_control"] = stimuli["name"].eq("air")
    stimuli["delivery"] = np.where(
        stimuli["is_control"], "carbon-filtered air (blank)",
        "headspace of 5 ml neat odorant in a 40 ml vial, diluted in carbon-filtered air")
    # Paper: "variably (10-25%) saturated airstream", dilution adjusted week by week; the
    # per-fly/per-week dilution is not in the released files, so only the range is given.
    stimuli["dilution_pct_saturated_vapor_min"] = np.where(stimuli["is_control"], np.nan, 10.0)
    stimuli["dilution_pct_saturated_vapor_max"] = np.where(stimuli["is_control"], np.nan, 25.0)
    stimuli["solvent"] = np.where(stimuli["is_control"], "", "none")

    props = cache["properties"]
    cids = sorted(int(c) for c in stimuli["CID"].dropna())
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---- peaks per recording x cluster x odor -------------------------------------------------
    peaks = peak_responses(tc)
    recs = recs.sort_values(["cell_type", "recording"]).reset_index(drop=True)
    flags = []
    qc = {}
    for ct, csv_name in [("PN", "gh146rawdata.csv"), ("ORN", "orcorawdata.csv")]:
        order = sorted(recs.loc[recs.cell_type == ct, "recording"])  # == MATLAB dir() (ASCII) order
        p = peaks[peaks.cell_type == ct]
        m = glom_by_odor_matrix(p, order, glom_names)
        if ct == "PN":
            mask, m_rep = authors_pn_replacements(m)
        else:
            mask, m_rep = np.zeros(m.shape, dtype=bool), m
        qc[ct] = check_against_authors(m_rep, glom_names, csv_name)
        # map the mask back to (recording, label, odor); for duplicated labels the flag applies to
        # the cluster the authors used (the last one), see glom_by_odor_matrix
        rr, cc = np.where(mask)
        for r, c in zip(rr, cc):
            flags.append((ct, order[c], glom_names[r // 13], r % 13 + 1))
    flagged = pd.DataFrame(flags, columns=["cell_type", "recording", "label", "odor_index"])
    flagged["replaced_by_authors"] = True

    last_cluster = peaks.groupby(["cell_type", "recording", "label"])["cluster"].transform("max")
    peaks["authors_used_cluster"] = peaks["cluster"].eq(last_cluster)
    peaks = peaks.merge(flagged, on=["cell_type", "recording", "label", "odor_index"], how="left")
    peaks["replaced_by_authors"] = peaks["replaced_by_authors"].eq(True) & peaks["authors_used_cluster"]

    # ---- subjects (flies) ---------------------------------------------------------------------
    recs["Subject"] = [subject_id(c, r) for c, r in zip(recs.cell_type, recs.recording)]
    recs["lobe"] = recs.recording.str.split("_").str[2].map({"l": "left", "r": "right"})
    recs["trial"] = recs.recording.str.split("_").str[3].astype(int)
    recs["date"] = recs.recording.str.split("_").str[0]
    beh = recs.groupby("Subject")[["occ", "preocc", "assay"]].nunique()
    if (beh > 1).any().any():
        raise AssertionError("behaviour differs between recordings of one fly:\n" + str(beh[(beh > 1).any(axis=1)]))
    genotype = {"ORN": "Orco-GAL4 > UAS-GCaMP6m (isokh11 background)",
                "PN": "GH146-GAL4 > UAS-GCaMP6m (isokh11 background)"}
    subjects = (recs.groupby("Subject")
                .agg(cell_type=("cell_type", "first"), behavior_assay=("assay", "first"),
                     imaging_date_yymmdd=("date", "first"), n_recordings=("recording", "size"),
                     n_left_lobe_recordings=("lobe", lambda s: int((s == "left").sum())),
                     n_right_lobe_recordings=("lobe", lambda s: int((s == "right").sum())))
                .sort_index())
    subjects.insert(1, "neurons_imaged", subjects["cell_type"].map(
        {"ORN": "olfactory receptor neuron axons", "PN": "projection neuron dendrites"}))
    subjects.insert(2, "genotype", subjects["cell_type"].map(genotype))
    subjects["species"] = "Drosophila melanogaster"
    subjects["sex"] = "female"
    subjects["age_days_post_eclosion"] = "7-15"
    subjects["region"] = "antennal lobe"

    # ---- physiology_1: per recording (lobe x panel delivery) x glomerulus cluster x odor -------
    rec_info = recs.set_index(["cell_type", "recording"])[["Subject", "lobe", "trial"]]
    phys = peaks.join(rec_info, on=["cell_type", "recording"])
    phys = phys.rename(columns={"odor_index": "Stimulus", "label": "glomerulus"})
    phys["in_paper_glomerulus_set"] = phys["glomerulus"].isin(PAPER_GLOMS)
    phys = phys[["Stimulus", "Subject", "recording", "lobe", "trial", "glomerulus", "cluster",
                 "peak_dF_F", "replaced_by_authors", "authors_used_cluster", "in_paper_glomerulus_set"]]
    phys = phys.sort_values(["Subject", "recording", "glomerulus", "cluster", "Stimulus"]).set_index("Stimulus")

    # ---- behavior_1: one preference score per fly ---------------------------------------------
    b = recs.groupby("Subject")[["assay", "occ", "preocc", "behavior_file"]].first().sort_index()
    behavior = pd.DataFrame({
        "StimulusA": OCT,
        "StimulusB": np.where(b["assay"].eq("OCT-MCH"), MCH, AIR),
        "Subject": b.index,
        "assay": b["assay"].values,
        # occ / preocc: fraction of time on the tunnel's reference side during the 3-min odor
        # period / the 3-min pre-odor period (paper Methods). The release does not name the
        # reference side (see manifest extra).
        "reference_side_occupancy_odor_fraction": b["occ"].values,
        "reference_side_occupancy_preodor_fraction": b["preocc"].values,
        "preference_score": (b["occ"] - b["preocc"]).values,  # authors' score: occ - preocc
        "source_file": b["behavior_file"].values,
    }).set_index("StimulusA")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    print("reproduced authors' matrices (finite entries, max abs diff):", qc)
    print("rows: physiology_1", len(phys), "behavior_1", len(behavior), "subjects", len(subjects))


if __name__ == "__main__":
    main()
