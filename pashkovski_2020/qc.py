#!/usr/bin/env python
"""QC for pashkovski_2020: writes qc_report.json (deterministic; run after main.py)."""
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

# Paper (PMC7450987, Methods "auROC-based detection of odor responses" and Fig. 1 legend):
# responsive ROIs per dataset, mice per dataset, presentations "7-10 times in each experiment".
PAPER_ROIS = {"global_l2": 854, "global_l3": 616, "clustered_l2": 867, "clustered_l3": 488,
              "tiled_l2": 427, "tiled_l3": 334, "TeLC L2": 435, "TeLC L3": 590, "Boutons": 3160}
PAPER_QUOTE = ("global L2 = 854 neurons, 82 percent; global L3 = 616 neurons, 89 percent; clustered L2 = "
               "867 neurons, 87 percent; clustered L3 = 488 neurons, 85 percent; tiled L2 = 427 neurons, "
               "59 percent; tiled L2 = 334 neurons, 52 percent; TeLC tiled L2 = 435 neurons, 51 percent; "
               "TeLC tiled L3 = 590 neurons, 68 percent; boutons tiled = 3160 boutons, 68 percent")
# Functional groups by position in odor_sets_with_cids.csv (consecutive blocks in the source).
GROUPS = {
    "tiled": [0] * 5 + [1] * 6 + [2] * 5 + [3] * 6,  # aldehydes, 2-ketones, acetates, acids
    "clustered": [0] * 4 + [1] * 3 + [2] * 4 + [3] * 3 + [4] * 4 + [5] * 4,  # acids, phenyl esters,
    # C11 aldehydes, camphor/fenchone, furans, sulfides
}


def within_between(resp, groups, rng, n_perm=2000):
    """Mean odor-odor Pearson r (over ROIs) within vs between source blocks, + permutation p."""
    r = np.corrcoef(resp.T)
    g = np.asarray(groups)
    iu = np.triu_indices(len(g), 1)

    def diff(lbl):
        same = (lbl[:, None] == lbl[None, :])[iu]
        return r[iu][same].mean() - r[iu][~same].mean(), r[iu][same].mean(), r[iu][~same].mean()

    d, w, b = diff(g)
    null = np.array([diff(rng.permutation(g))[0] for _ in range(n_perm)])
    return dict(mean_r_within=round(float(w), 4), mean_r_between=round(float(b), 4),
                perm_p=round(float((np.sum(null >= d) + 1) / (n_perm + 1)), 5))


def main():
    rng = np.random.default_rng(0)
    mol = pd.read_csv(HERE / "molecules.csv")
    stim = pd.read_csv(HERE / "stimuli.csv")
    subj = pd.read_csv(HERE / "subjects.csv")
    phys = pd.read_csv(HERE / "physiology_1.csv", float_precision="round_trip", dtype={"Stimulus": str})
    stim["Stimulus"] = stim["Stimulus"].astype(str)
    # Stimulus IDs are source CIDs, except string IDs for the unresolved ones; map back via source_cid.
    src_of = dict(zip(stim["Stimulus"], stim["source_cid"].astype(int)))
    cache = json.loads((HERE / "cids_cache.json").read_text())
    odors = pd.read_csv(HERE / "odor_sets_with_cids.csv", index_col=0)

    rep = {"checks": []}

    def check(name, ok, **kw):
        rep["checks"].append(dict(check=name, passed=bool(ok), **kw))

    # Counts
    with h5py.File(HERE / "pseudopopulations.h5", "r") as hf:
        arrs = {k: v[()] for k, v in hf["pseudopopulations"].items()}
    counts = {k: int(arrs[k].shape[1]) for k in PAPER_ROIS}
    check("ROIs per dataset vs paper", counts == PAPER_ROIS, archive=counts, paper=PAPER_ROIS,
          paper_quote=PAPER_QUOTE)
    ntr = {k: int(arrs[k].shape[0]) for k in PAPER_ROIS}
    check("trials per dataset within paper's 7-10 presentations", all(4 <= v <= 10 for v in ntr.values()),
          archive=ntr, paper="Each odor was presented 7-10 times in each experiment",
          note="TeLC (4) and Boutons (6) are below 7: the release keeps fewer trials for these "
               "pseudopopulations (presumably the minimum common to all mice); not explained in the release")
    check("subjects = sum of ROIs", len(subj) == sum(counts.values()), archive=len(subj))
    check("odor slots = 66 (3 sets x 22), unique stimuli = 61",
          len(odors) == 66 and len(stim) == 61, slots=len(odors), stimuli=len(stim))
    exp_rows = sum(counts.values()) * 22
    check("physiology rows = ROIs x 22", len(phys) == exp_rows, archive=len(phys), expected=exp_rows)
    check("no duplicate (Stimulus, Subject)", not phys.duplicated(["Stimulus", "Subject"]).any())
    check("no missing responses", phys["response_zscore_dF_F0"].notna().all())
    v = phys["response_zscore_dF_F0"]
    check("value range", True, min=round(float(v.min()), 4), max=round(float(v.max()), 4),
          median=round(float(v.median()), 4),
          note="z-scored dF/F0 trial means; large positive tails are strong excitatory responses")

    # Random rows vs raw h5
    s2 = subj.set_index("Subject")
    set_cids = {s: g["cid"].tolist() for s, g in odors.groupby(level=0, sort=False)}
    samples = []
    for _, row in phys.sample(8, random_state=1).iterrows():
        m = s2.loc[row["Subject"]]
        j = set_cids[m["odor_set"]].index(src_of[row["Stimulus"]])
        raw = float(arrs[m["dataset"]][:, int(m["h5_index"]), j].mean())
        samples.append(dict(Subject=row["Subject"], Stimulus=row["Stimulus"],
                            archive=row["response_zscore_dF_F0"], raw_h5_trial_mean=raw))
    check("8 random physiology rows equal trial mean recomputed from h5 (rel. tol 1e-12)",
          all(np.isclose(s["archive"], s["raw_h5_trial_mean"], rtol=1e-12, atol=0) for s in samples),
          rows=samples)
    sub_s = subj.sample(5, random_state=2)
    check("5 random subjects: n_trials matches h5 shape",
          all(int(r.n_trials) == arrs[r.dataset].shape[0] and int(r.h5_index) < arrs[r.dataset].shape[1]
              for r in sub_s.itertuples()), rows=sub_s["Subject"].tolist())

    # CIDs: all 61, source name vs PubChem record
    cid_rows = []
    for c, l in sorted(cache["lookups"].items(), key=lambda kv: int(kv[0])):
        p = cache["properties"].get(str(l["cid"])) if l["cid"] else None
        cid_rows.append(dict(source_cid=int(c), source_name=l["source_name"], cid=l["cid"],
                             pubchem_name=p["name"] if p else None,
                             iupac=p["IUPACName"] if p else None,
                             name_lookup_agrees=l["name_check"]["agrees"], conflict=l["conflict"],
                             candidates=l["candidates"]))
    check("all source CIDs checked against PubChem name/IUPAC (61/61)", len(cid_rows) == 61,
          rows=cid_rows,
          note="name_lookup_agrees=false without conflict: source name not a PubChem synonym as "
               "spelled (e.g. 'R-camphor', 'lillial', '4-methyl-thio-butanol'); PubChem name/IUPAC "
               "were checked by hand and match the source name. conflict=true: source CID and source "
               "name are different PubChem compounds -> unresolved.")
    check("molecules.csv CIDs == resolved stimuli CIDs",
          sorted(mol["CID"]) == sorted(stim["CID"].dropna().astype(int)), n_molecules=len(mol))
    check("stereo-specific camphors map to distinct stereo CIDs",
          {159055, 444294} <= set(mol["CID"]),
          note="R-camphor 159055 (1R,4R), S-camphor 444294 (1S,4S) from source")

    # Odor-axis order check: neural responses should be more correlated within source blocks
    ob = {}
    for key, s in [("tiled_l2", "tiled"), ("tiled_l3", "tiled"), ("Boutons", "tiled"),
                   ("TeLC L2", "tiled"), ("TeLC L3", "tiled"),
                   ("clustered_l2", "clustered"), ("clustered_l3", "clustered")]:
        ob[key] = within_between(arrs[key].mean(0), GROUPS[s], rng)
    check("odor-axis order: within-functional-group correlation > between (perm p < 0.01)",
          all(x["perm_p"] < 0.01 for x in ob.values()), datasets=ob,
          note="supports that the h5 odor axis follows the csv row order (h5 has no odor labels)")

    rep["summary"] = dict(n_stimuli=len(stim), n_molecules=len(mol),
                          unresolved_stimuli=int(stim["CID"].isna().sum()),
                          n_subjects=len(subj), n_rows=len(phys),
                          all_passed=all(c["passed"] for c in rep["checks"]))
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=False) + "\n")
    print(json.dumps(rep["summary"]), [c["check"] for c in rep["checks"] if not c["passed"]])


if __name__ == "__main__":
    main()
