#!/usr/bin/env python
"""Processing workflow for perszyk_2023.

Perszyk EE et al. (2023) Odour-imagery ability is linked to food craving, intake, and adiposity
change in humans. Nature Metabolism. Data: OpenNeuro ds004327 v1.0.3 (CC0), participants.tsv.

Only the odour psychophysics columns of participants.tsv are processed (per-participant rose and
cookie detection thresholds and mean pre/post-scan intensity, familiarity, liking, edibility).
fMRI, sniff traces and the non-odour variables (body measures, internal state, questionnaires,
food craving/intake) are not processed. The raw participants.tsv with every column is committed.

Deterministic; offline given cids_cache.json (built by build_cids_cache.py).
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Dataset README ("Apparatus and Setup"): odours from International Flavors and Fragrances,
# diluted in food-grade propylene glycol.
STIMULI = [
    {"Stimulus": "rose", "lookup": "phenylethyl alcohol", "name": "phenylethyl alcohol white extra",
     "supplier": "International Flavors and Fragrances", "supplier_id": "001059147",
     "solvent": "propylene glycol"},
    {"Stimulus": "cookie", "lookup": None, "name": "cookie dough",
     "supplier": "International Flavors and Fragrances", "supplier_id": "10610208",
     "solvent": "propylene glycol"},
]

# participants.tsv column suffix -> behavior column (units from participants.json)
MEASURES = {
    "odor_threshold": "threshold_bottle_1_16",       # 2AFC staircase, 16-step dilution series (bottle number)
    "odor_intensity": "intensity_log10_gLMS",        # mean of pre/post-scan gLMS ratings, log10
    "odor_familiarity": "familiarity_0_1",           # mean of pre/post-scan VAS, fraction of scale
    "odor_liking": "liking_LHS_neg100_pos100",       # mean of pre/post-scan Labeled Hedonic Scale
    "odor_edibility": "edibility_0_1",               # mean of pre/post-scan VAS, fraction of scale
}

# Dataset README "NOT ANALYZED": authors' exclusions (sub-2505 is listed there but is not in the dataset).
EXCLUSIONS = {
    "sub-2484": "excluded entirely by the authors: odour thresholds not obtainable (detection accuracy below 50% chance)",
    "sub-2509": "excluded entirely by the authors: odour thresholds not obtainable (detection accuracy below 50% chance)",
    "sub-1681": "excluded by the authors from food intake analyses only",
    "sub-2507": "excluded by the authors from adiposity change analyses only",
}


def main():
    cache = json.loads((HERE / "cids_cache.json").read_text())
    p = pd.read_csv(HERE / "participants.tsv", sep="\t", keep_default_na=False, na_values=["n/a"])
    assert p["participant_id"].is_unique

    st = pd.DataFrame(STIMULI)
    st["CID"] = [cache["lookups"][x]["cid"] if isinstance(x, str) else None for x in st["lookup"]]
    st["CID"] = st["CID"].astype("Int64")
    stimuli = st.set_index("Stimulus")[["CID", "name", "supplier", "supplier_id", "solvent"]]

    cids = sorted(int(c) for c in stimuli["CID"].dropna())
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids])
    molecules = molecules[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]].set_index("CID")

    rows = []
    for odor in ["rose", "cookie"]:
        cols = {f"{odor}_{k}": v for k, v in MEASURES.items()}
        d = p[["participant_id"] + list(cols)].rename(columns=cols).rename(columns={"participant_id": "Subject"})
        d.insert(0, "Stimulus", odor)
        rows.append(d)
    behavior = pd.concat(rows, ignore_index=True).sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    subjects = p[["participant_id", "age", "sex", "handedness"]].rename(columns={"participant_id": "Subject"})
    subjects = subjects.rename(columns={"age": "age_years"})
    subjects["authors_exclusion"] = subjects["Subject"].map(EXCLUSIONS)
    subjects = subjects.sort_values("Subject").set_index("Subject")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
