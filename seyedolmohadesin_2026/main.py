#!/usr/bin/env python
"""Processing workflow for seyedolmohadesin_2026 (DANDI:000981).

Seyedolmohadesin et al. 2026, Curr Biol, "Whole-brain chemosensory responses of both C. elegans
sexes". NeuroPAL-identified whole-brain GCaMP6s imaging (head neurons) of hermaphrodites and males
presented with 10 stimuli (8 chemosensory cues + buffer-switch control + fluorescein flow check),
each 15 s, in a random permutation repeated 3 times per animal.

Inputs (all committed, see manifest [raw]):
  nwb_sessions.csv, nwb_window_means.csv.gz  -- produced by extract_nwb.py, which streams only the
      ActivityTraces / StimulusInfo / NeuroPAL tables from the 47 remote NWB files (82 GB, not
      downloaded). Window definitions follow the authors' code; see extract_nwb.py.
  cids_cache.json  -- frozen offline PubChem (bulk FTP) lookups; no network needed.

Outputs: molecules.csv, stimuli.csv, subjects.csv, physiology_1.csv (per presentation),
physiology_2.csv (mean over the 3 presentations). Deterministic and offline.
"""
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
MOL_COLS = ["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]

# Stimuli, keyed by the label used in the NWB StimulusInfo log. Identity, concentration and solvent
# from the paper (main text + STAR Methods "Reagents and Stimulus Preparation"). CTX buffer =
# 5 mM KH2PO4/K2HPO4 pH 6, 1 mM CaCl2, 1 mM MgSO4, 50 mM NaCl. `lookup` is the identifier as written
# in the source that is resolved through cids_cache.json (None = no single-molecule identity).
STIMULI = {
    "1uM ascr#3": dict(lookup="ascr#3", name="ascr#3", concentration_M=1e-6, solvent="ctx buffer",
                       modality="pheromone", volatile=False),
    "e-2 IAA": dict(lookup="isoamyl alcohol", name="isoamyl alcohol", dilution_v_v=1e-2,
                    solvent="ctx buffer", modality="olfactory", volatile=True),
    "e-6 IAA": dict(lookup="isoamyl alcohol", name="isoamyl alcohol", dilution_v_v=1e-6,
                    solvent="ctx buffer", modality="olfactory", volatile=True),
    "100mM NaCl": dict(lookup="NaCl", name="NaCl", concentration_M=0.1, solvent="ctx buffer",
                       modality="gustatory", volatile=False),
    "450mM NaCl": dict(lookup="NaCl", name="NaCl", concentration_M=0.45, solvent="ctx buffer",
                       modality="gustatory", volatile=False),
    "800mM Sorbitol": dict(lookup="sorbitol", name="sorbitol", concentration_M=0.8, solvent="ctx buffer",
                           modality="osmotic", volatile=False),
    # CuSO4 did not dissolve in CTX; dissolved in deionised water containing 50 mM NaCl (paper).
    "10mM CuSO4": dict(lookup="CuSO4", name="CuSO4", concentration_M=0.01,
                       solvent="water with 50 mM nacl", modality="toxic", volatile=False),
    # Fluorescein (10 uM) is the authors' flow/seal check delivered once per cycle, not a cue.
    "Fluorescein": dict(lookup="fluorescein", name="fluorescein", concentration_M=1e-5,
                        solvent="ctx buffer", modality="flow_check_dye", volatile=False),
    # Food: OP50 grown overnight in LB and resuspended in CTX one day before (no single CID).
    "OP50": dict(lookup=None, name="E. coli OP50 resuspended in CTX buffer", solvent="ctx buffer",
                 modality="food", volatile=False),
    # Buffer-to-buffer switch through a stimulus channel (artifact control; no CID).
    "Control": dict(lookup=None, name="CTX buffer (buffer-to-buffer switch control)", solvent="ctx buffer",
                    modality="control", volatile=False),
}

# Neuron classes whose members carry a D/V position letter before the optional L/R side letter.
DV_CLASSES = {"CEM", "CEP", "IL1", "IL2", "OLQ", "RMD", "RME", "SAA", "SAB", "SIA", "SIB",
              "SMB", "SMD", "URA", "URY"}


def neuron_class(name, all_names):
    """Strip side letters: L/R when both members of the pair exist in the data, then D/V for
    the 4-/6-fold classes in DV_CLASSES (e.g. IL2DL -> IL2, RMEV -> RME, AVL -> AVL, RID -> RID)."""
    base = name
    if name[-1] in "LR" and {name[:-1] + "L", name[:-1] + "R"} <= all_names:
        base = name[:-1]
    if base[-1] in "DV" and base[:-1] in DV_CLASSES:
        base = base[:-1]
    return base


def load_cache():
    return json.loads((HERE / "cids_cache.json").read_text())


def dff(F, F0):
    """mean(F)/F0 - 1 == mean((F - F0)/F0) over the same frames. Blank when F0 <= 0 or missing:
    the authors substituted F0 = 0.001 for F0 == 0 and later removed the resulting extreme values
    with a 5*IQR outlier rule; we leave those presentations blank instead (see manifest extra)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        out = F / F0 - 1.0
    return out.where(F0 > 0)


def main():
    cache = load_cache()
    if not (HERE / "nwb_sessions.csv").exists() or not (HERE / "nwb_window_means.csv.gz").exists():
        # Intermediates are committed; regenerate only if absent. This streams byte ranges of the
        # remote NWB files (no full download), so the full-file sha256 cannot be verified here;
        # extract_nwb.py records the DANDI sha256 digest of every asset in nwb_sessions.csv.
        import extract_nwb
        extract_nwb.main()
    sessions = pd.read_csv(HERE / "nwb_sessions.csv")
    with gzip.open(HERE / "nwb_window_means.csv.gz", "rt", encoding="utf-8") as fh:
        win = pd.read_csv(fh)

    # --- Exclusions --------------------------------------------------------------------------
    # DANDI:000981 v0.260910.1747: sub-20220403-h3 and sub-20220403-m3 contain byte-identical
    # ActivityTraces tables (382 rows: 187 hermaphrodite-like + 195 rows including male-specific
    # CEM/MCM neurons, every neuron name twice), while their StimulusInfo logs differ. Which rows
    # belong to which animal is not stated in the files, so both sessions are excluded rather than
    # guessed. Detected generically: any sessions sharing an activity sha256 are dropped.
    dup = sessions[sessions.duplicated("activity_sha256", keep=False)]
    excluded = sorted(dup["nwb_identifier"])
    assert excluded == ["20220403_h3", "20220403_m3"], excluded
    sessions = sessions[~sessions["nwb_identifier"].isin(excluded)]
    win = win[win["nwb_identifier"].isin(sessions["nwb_identifier"])].copy()

    # --- Subjects: one per identified neuron per animal --------------------------------------
    sex_map = {"Adult hermaphrodite.": "hermaphrodite", "Adult male.": "male"}
    sessions = sessions.assign(
        sex=sessions["subject_description"].str.replace(" []", "", regex=False).map(sex_map),
        dandi_subject=sessions["dandi_path"].str.split("/").str[0],
    )
    assert sessions["sex"].notna().all()
    # NWB identifiers encode sex as _h<n> / _m<n>; must agree with the subject description.
    assert (sessions["nwb_identifier"].str.split("_").str[1].str[0] == sessions["sex"].str[0]).all()
    s_idx = sessions.set_index("nwb_identifier")
    win["Subject"] = win["nwb_identifier"] + "_" + win["neuron"]
    assert not win.duplicated(["Subject", "presentation"]).any()

    all_names = set(win["neuron"])
    subj = win.drop_duplicates("Subject")[["Subject", "nwb_identifier", "trace_row", "neuron",
                                            "neuron_group"]].copy()
    subj["neuron_class"] = subj["neuron"].map(lambda n: neuron_class(n, all_names))
    npal = {k: set(v.split("|")) for k, v in s_idx["neuropal_id_labels"].items()}
    subj["in_neuropal_segmentation"] = [n in npal[a] for a, n in zip(subj["nwb_identifier"], subj["neuron"])]
    subj["dandi_subject"] = subj["nwb_identifier"].map(s_idx["dandi_subject"])
    subj["sex"] = subj["nwb_identifier"].map(s_idx["sex"])
    subj["growth_stage"] = subj["nwb_identifier"].map(s_idx["growth_stage"]).str.lower()
    subj["cultivation_temp_C"] = subj["nwb_identifier"].map(s_idx["cultivation_temp_C"])
    subj["strain"] = "OH16230"  # paper STAR Methods (NWB strain field is empty)
    subj = (subj.rename(columns={"nwb_identifier": "animal", "trace_row": "nwb_trace_row"})
            [["Subject", "animal", "dandi_subject", "sex", "growth_stage", "strain", "cultivation_temp_C",
              "neuron", "neuron_class", "neuron_group", "in_neuropal_segmentation", "nwb_trace_row"]]
            .sort_values("Subject").set_index("Subject"))

    # --- Stimuli / molecules -----------------------------------------------------------------
    labels = sorted(set(win["stimulus_label"]))
    assert set(labels) == set(STIMULI), labels
    lookups = cache["lookups"]
    rows = []
    for lab in labels:
        m = STIMULI[lab]
        cid = lookups[m["lookup"]]["cid"] if m["lookup"] else None
        rows.append(dict(Stimulus=lab, CID=cid, name=m["name"], concentration_M=m.get("concentration_M"),
                         dilution_v_v=m.get("dilution_v_v"), solvent=m["solvent"], modality=m["modality"],
                         volatile=m["volatile"], source_label=lab))
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()[MOL_COLS]

    # --- Measurements ------------------------------------------------------------------------
    win["cycle"] = (win["presentation"] - 1) // 10 + 1
    win["order_in_cycle"] = (win["presentation"] - 1) % 10 + 1
    p1 = pd.DataFrame({
        "Stimulus": win["stimulus_label"], "Subject": win["Subject"],
        "presentation": win["presentation"], "cycle": win["cycle"], "order_in_cycle": win["order_in_cycle"],
        "onset_frame": win["onset_frame"],
        "F0_onset_au": win["F0_on"],
        "dF_F0_before_mean_neg15_0s": dff(win["F_before"], win["F0_on"]),
        "dF_F0_during_mean_0_15s": dff(win["F_during"], win["F0_on"]),
        "dF_F0_after_mean_15_30s": dff(win["F_after"], win["F0_on"]),
        "F0_offset_au": win["F0_off"],
        "dF_F0_offset_mean_15_30s": dff(win["F_after"], win["F0_off"]),
    })
    p1 = p1.sort_values(["Stimulus", "Subject", "presentation"]).set_index("Stimulus")

    g = p1.reset_index().groupby(["Stimulus", "Subject"], sort=True)
    p2 = pd.DataFrame({
        "n_presentations": g["presentation"].count(),
        "dF_F0_during_mean_0_15s": g["dF_F0_during_mean_0_15s"].mean(),
        "n_valid_during": g["dF_F0_during_mean_0_15s"].count(),
        "dF_F0_offset_mean_15_30s": g["dF_F0_offset_mean_15_30s"].mean(),
        "n_valid_offset": g["dF_F0_offset_mean_15_30s"].count(),
    }).reset_index().set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subj.to_csv(HERE / "subjects.csv", **CSV_KW)
    p1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    p2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
