#!/usr/bin/env python
"""Processing workflow for jesgarzewsky_2026 (Zenodo 17672579; Jesgarzewsky, Bierling & Croy,
"Decoding odor responses: universal patterns and individual signatures in psychophysiology using
nonlinear models", Chem Senses 2026, doi:10.1093/chemse/bjag009).

Regenerates every [processed] file in manifest.toml from the committed Zenodo zip
(nonlinear_analysis.zip) and cids_cache.json. Deterministic and offline.

Extra dependency: pyarrow (justified: the released trial table is an Apache Arrow IPC/Feather file,
data/physio_data_wide_6sec.arrow, which pandas reads only through pyarrow).

Source design (paper §2 + Zenodo description):
- 66 participants were tested; 57 passed the inclusion criterion (Sniffin' Sticks identification
  score > 11). The arrow file holds 46 participants (after the authors' trial/participant outlier
  exclusion); the authors' compute-models.R further keeps only identification_score > 11, giving
  the paper's N = 41. We keep all 46 and flag the criterion in subjects.csv.
- 6 odorants (paper Table 1), presented by olfactometer, 2 blocks of 3; each odorant x 8 rated
  properties x 2 repetitions = 96 trials per participant. Each trial: one VAS rating + 15 s of
  respiration, ECG (heart rate), EMG corrugator and EMG zygomaticus.
- The release does NOT contain the raw VAS ratings. It contains MR1/MR2/MR3, the varimax EFA
  factor scores named "valence", "temperature", "intensity" in the paper. In the file these are
  constant within participant x odorant x test_half, so they are archived once per such cell
  (behavior_1.csv), with the number of trials in the cell.
- Physiology: per trial, the first 6 s after odor onset sampled at 5 Hz (ts0.2 .. ts6), after the
  authors' preprocessing (filtering, baseline correction, downsampling, and division by each
  participant's SD of each signal: paper §2.3.2.1). Values are therefore in participant-SD units.
  The ECG/"heart rate" columns are before the respiration correction that compute-models.R applies.
"""
import io
import json
import re
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
ZIP = HERE / "nonlinear_analysis.zip"
ARROW = "nonlinear_analysis/data/physio_data_wide_6sec.arrow"
DEMO = "nonlinear_analysis/data/demographics.csv"

# Paper Table 1: short name (as in the data) -> (trivial name, CAS, dilution, solvent).
# "Concentrations are expressed as volume/volume ratios (odorant:solvent)"; solvent dipropylene glycol.
ODORANTS = {
    "amycap": ("amyl caproate", "540-07-8", "undiluted"),
    "maltol": ("maltol", "118-71-8", "1:10"),
    "benzyl": ("benzyl acetate", "140-11-4", "1:10"),
    "decan": ("4-decanolide", "706-14-9", "1:1"),
    "carvon": ("(R)-(-)-carvone", "6485-40-1", "1:1"),
    "tolyl": ("p-tolyl acetate", "140-39-6", "1:10"),
}
SIGNALS = {"RSP": "respiration_sd_units", "ECG": "heart_rate_sd_units",
           "EMG_cor": "emg_corrugator_sd_units", "EMG_zyg": "emg_zygomaticus_sd_units"}
FACTORS = {"MR1": "valence_factor_score", "MR2": "temperature_factor_score", "MR3": "intensity_factor_score"}


def load():
    with zipfile.ZipFile(ZIP) as z:
        trials = pd.read_feather(io.BytesIO(z.read(ARROW)))
        demo = pd.read_csv(io.BytesIO(z.read(DEMO)))
    trials["participant"] = trials["participant"].astype(str)
    trials["Condition"] = trials["Condition"].astype(str)
    trials["test_half"] = trials["test_half"].astype(str)
    return trials, demo


def molecules_and_stimuli():
    cache = json.loads((HERE / "cids_cache.json").read_text())
    rows, cids = [], set()
    for stim, (name, cas, dil) in ODORANTS.items():
        cid = cache["lookups"][cas]["cid"]
        rows.append({"Stimulus": stim, "CID": cid, "name": name, "CAS": cas,
                     "dilution_v_v_odorant_to_solvent": dil, "solvent": "dipropylene glycol"})
        if cid is not None:
            cids.add(cid)
    stimuli = pd.DataFrame(rows).set_index("Stimulus").sort_index()
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    props = [cache["properties"][str(c)] for c in sorted(cids)]
    molecules = pd.DataFrame(props)[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    return molecules.set_index("CID").sort_index(), stimuli


def subjects(demo, trials):
    s = demo.rename(columns={"participant": "Subject", "age": "age_years",
                             "identification_score": "sniffin_sticks_identification_score"})
    s["sex"] = s["sex"].str.lower()
    s["sniffin_sticks_identification_score"] = s["sniffin_sticks_identification_score"].astype("Int64")
    # Paper inclusion criterion: identification score > 11 (one participant has no score -> blank)
    score = s["sniffin_sticks_identification_score"]
    s["meets_identification_criterion"] = (score > 11).astype("boolean").mask(score.isna())
    s["in_trial_data"] = s["Subject"].isin(set(trials["participant"]))
    return s.set_index("Subject").sort_index()


def behavior(trials):
    keys = ["Condition", "participant", "test_half"]
    g = trials.groupby(keys, observed=True)
    # verify the factor scores are constant within each cell before collapsing
    assert (g[list(FACTORS)].nunique() == 1).all().all()
    b = g[list(FACTORS)].first().join(g.size().rename("n_trials")).reset_index()
    b = b.rename(columns={"Condition": "Stimulus", "participant": "Subject", **FACTORS})
    return b.sort_values(["Stimulus", "Subject", "test_half"]).set_index("Stimulus")


def physiology(trials):
    ts_cols = [c for c in trials.columns if "_ts" in c]
    long = trials.melt(id_vars=["Condition", "participant", "Label", "item_order", "test_half"],
                       value_vars=ts_cols, var_name="col", value_name="value")
    parts = long["col"].str.extract(r"^(?P<signal>.+)_ts(?P<t>[0-9.]+)$")
    assert parts.notna().all().all()
    long["signal"] = parts["signal"].map(SIGNALS)
    assert long["signal"].notna().all()
    long["time_s"] = parts["t"].astype(float)
    p = long.pivot_table(index=["Condition", "participant", "Label", "item_order", "test_half", "time_s"],
                         columns="signal", values="value", aggfunc="first", observed=True).reset_index()
    p.columns.name = None
    p = p.rename(columns={"Condition": "Stimulus", "participant": "Subject", "Label": "trial"})
    p["run"] = p["trial"].str.extract(r"^run(\d+)_")[0].astype(int)
    p = p[["Stimulus", "Subject", "trial", "run", "item_order", "test_half", "time_s", *SIGNALS.values()]]
    p = p.sort_values(["Subject", "item_order", "trial", "time_s"])
    return p.set_index("Stimulus")


def main():
    trials, demo = load()
    molecules, stimuli = molecules_and_stimuli()
    assert set(trials["Condition"]) == set(stimuli.index)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects(demo, trials).to_csv(HERE / "subjects.csv", **CSV_KW)
    behavior(trials).to_csv(HERE / "behavior_1.csv", **CSV_KW)
    physiology(trials).to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
