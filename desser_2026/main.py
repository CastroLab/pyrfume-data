#!/usr/bin/env python
"""Processing workflow for desser_2026 (Zenodo 25430123; Desser, Mastinu, Warr, Haehner & Hummel,
"Functional Connectivity During Perception of Taste-Associated Food Odors: A Multi-Cohort fMRI Study",
data and code, Revision 1).

Regenerates every [processed] file in manifest.toml from the committed Zenodo zip
odor_connectivity_R1.zip. Deterministic, offline; no molecules (odor names only; composition not
stated in the release).

Release design (README.md, summary_rerun.md, revision/ratings/analyze_ratings.py inside the zip):
- 6 odors: caramel, marshmallow (designed 'sweet'), grapefruit, quinine (designed 'sour'), lavender,
  linen (non-food). 'linen' is labelled 'lilen' in connectivity files (CONN condition name).
- Cohort 1 (recruited 2023, sub-02..sub-48): 47 women, all 6 odors. Cohort 2 (2025, sub-1001..1040):
  40 (20 M / 20 F), the 4 food odors only.
- Ratings (revision/ratings/ratings_per_participant.csv): per odor taste association
  (sweet/sour/bitter/salty/none), pleasantness -5..+5, intensity 0-10, edibility 0-10; Cohort 2
  values are from the scanner session. -> behavior_1.csv (long: participant x odor).
- Imaging: group-mean bivariate Fisher-z ROI-to-ROI connectivity (40 ROIs, 780 edges) per odor
  (connectivity_matrices/mean_Z_<odor>.csv). -> physiology_1.csv (long: odor x ROI pair, upper
  triangle). Second-level statistics (T / pFDR matrices) are not converted (derived statistics; they
  stay in the committed zip).
"""
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
ZIP = HERE / "odor_connectivity_R1.zip"
ROOT = "odor_connectivity_R1/"
ODORS = ["caramel", "marshmallow", "grapefruit", "quinine", "lavender", "linen"]
DESIGN = {"caramel": "sweet", "marshmallow": "sweet", "grapefruit": "sour", "quinine": "sour",
          "lavender": "non-food", "linen": "non-food"}
CONN_NAME = {o: ("lilen" if o == "linen" else o) for o in ODORS}


def read(z, name, **kw):
    return pd.read_csv(io.BytesIO(z.read(ROOT + name)), **kw)


def main():
    with zipfile.ZipFile(ZIP) as z:
        ratings = read(z, "revision/ratings/ratings_per_participant.csv")
        cov = read(z, "covariates.csv")
        # roi_legend.csv has unquoted commas inside conn_name (e.g. 'Parahippocampal Gyrus, anterior
        # division'): split each line on the first two commas only.
        lines = z.read(ROOT + "roi_legend.csv").decode("utf-8").splitlines()
        assert lines[0] == "index,short_label,conn_name"
        roi = pd.DataFrame([ln.split(",", 2) for ln in lines[1:] if ln], columns=["index", "short_label", "conn_name"])
        assert roi["index"].astype(int).tolist() == list(range(1, 41))
        mats = {o: read(z, f"connectivity_matrices/mean_Z_{CONN_NAME[o]}.csv", index_col=0) for o in ODORS}

    st = pd.DataFrame({"Stimulus": ODORS, "name": ODORS, "designed_taste_category": [DESIGN[o] for o in ODORS],
                       "connectivity_label": [CONN_NAME[o] for o in ODORS],
                       "stimulus_type": "food / non-food odor (named; composition not stated in the release)"})
    st.set_index("Stimulus").to_csv(HERE / "stimuli.csv", **CSV_KW)

    assert cov.participant_id.is_unique and set(cov.participant_id) == set(ratings.participant_id)
    sj = cov[["participant_id", "cohort", "sex", "age"]].rename(columns={"participant_id": "Subject", "age": "age_years"})
    sj["sex"] = sj["sex"].map({"F": "female", "M": "male"})
    assert sj["sex"].notna().all()
    sj["cohort"] = sj["cohort"].map({2023: "cohort_1_2023", 2025: "cohort_2_2025"})
    sj.sort_values("Subject").set_index("Subject").to_csv(HERE / "subjects.csv", **CSV_KW)

    rows = []
    for _, r in ratings.iterrows():
        for o in ODORS:
            vals = [r[f"{o}_{m}"] for m in ("association", "pleasantness", "intensity", "edibility")]
            if all(pd.isna(v) for v in vals):
                continue  # odor not presented to this participant (Cohort 2: lavender, linen)
            rows.append({"Stimulus": o, "Subject": r.participant_id, "taste_association": vals[0],
                         "pleasantness_neg5_pos5": vals[1], "intensity_0_10": vals[2], "edibility_0_10": vals[3]})
    b = pd.DataFrame(rows)
    # kept as float: three ratings are half points in the source (sub-1017 marshmallow 4.5 / 6.5,
    # sub-1004 quinine 2.5)
    assert b.pleasantness_neg5_pos5.dropna().between(-5, 5).all()
    assert b.intensity_0_10.dropna().between(0, 10).all() and b.edibility_0_10.dropna().between(0, 10).all()
    b["Stimulus"] = pd.Categorical(b["Stimulus"], ODORS)
    b = b.sort_values(["Subject", "Stimulus"]).astype({"Stimulus": str})
    b.set_index("Stimulus").to_csv(HERE / "behavior_1.csv", **CSV_KW)

    labels = roi["short_label"].tolist()
    full = dict(zip(roi.short_label, roi.conn_name))
    prow = []
    for o in ODORS:
        m = mats[o]
        assert list(m.index) == labels and list(m.columns) == labels
        v = m.to_numpy(dtype=float)
        assert np.isnan(np.diag(v)).all() and np.allclose(v, v.T, equal_nan=True)
        for i in range(len(labels)):
            for j in range(i + 1, len(labels)):
                prow.append({"Stimulus": o, "roi_a": labels[i], "roi_b": labels[j], "mean_fisher_z": v[i, j]})
    p = pd.DataFrame(prow)
    p["roi_a_name"] = p.roi_a.map(full)
    p["roi_b_name"] = p.roi_b.map(full)
    p.set_index("Stimulus").to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
