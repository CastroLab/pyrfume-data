#!/usr/bin/env python
"""Processing workflow for pashkovski_2020.

Pashkovski SL et al. (2020) Structure and flexibility in cortical representations of odour space.
Nature 583:253-258. Data: Zenodo 10.5281/zenodo.7754362 (CC-BY-4.0); odor table from
github.com/dattalab/cortical-representations-odour-space (MIT).

Raw -> processed, deterministic, offline (molecules.csv is built from cids_cache.json only).
See STANDARDS.md §10.

pseudopopulations.h5 holds, per dataset key, an array of shape (trials, ROIs, 22 odors):
responses of all auROC-responsive neurons/boutons pooled across mice ("pseudopopulations").
The odor axis follows the row order of odor_sets_with_cids.csv for the dataset's odor set
(this is how the authors' notebook aligns neural data with chemistry). The per-ROI mouse
identity is not part of the release.
"""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

H5 = HERE / "pseudopopulations.h5"
H5_SHA256 = "2bbfc79030099178cbc9d9b13bb4ecd8adf8ad2276ac5be9f512b1339b115a08"
ODORS_CSV = HERE / "odor_sets_with_cids.csv"
ODORS_SHA256 = "8185dca7484b3df4a77ad5334efd3346ac536e9c3860ac25ec09bf1544e67dc0"

# h5 key -> subject metadata. Odor set, layer and ROI type from the paper (Methods, "auROC-based
# detection of odor responses", and the authors' scatter_dist(), which pairs Boutons/TeLC with the
# tiled set). Boutons are OB mitral/tufted-cell axon boutons imaged in PCx layer 1a.
DATASETS = {
    "global_l2": dict(prefix="global_l2", odor_set="global", region="piriform cortex", layer="L2",
                      roi_type="soma", manipulation="none"),
    "global_l3": dict(prefix="global_l3", odor_set="global", region="piriform cortex", layer="L3",
                      roi_type="soma", manipulation="none"),
    "clustered_l2": dict(prefix="clustered_l2", odor_set="clustered", region="piriform cortex",
                         layer="L2", roi_type="soma", manipulation="none"),
    "clustered_l3": dict(prefix="clustered_l3", odor_set="clustered", region="piriform cortex",
                         layer="L3", roi_type="soma", manipulation="none"),
    "tiled_l2": dict(prefix="tiled_l2", odor_set="tiled", region="piriform cortex", layer="L2",
                     roi_type="soma", manipulation="none"),
    "tiled_l3": dict(prefix="tiled_l3", odor_set="tiled", region="piriform cortex", layer="L3",
                     roi_type="soma", manipulation="none"),
    "TeLC L2": dict(prefix="telc_l2", odor_set="tiled", region="piriform cortex", layer="L2",
                    roi_type="soma", manipulation="TeLC"),
    "TeLC L3": dict(prefix="telc_l3", odor_set="tiled", region="piriform cortex", layer="L3",
                    roi_type="soma", manipulation="TeLC"),
    "Boutons": dict(prefix="boutons", odor_set="tiled", region="olfactory bulb", layer="L1a",
                    roi_type="axon bouton", manipulation="none"),
}
# Excluded on purpose: "Model" (1 x 72914 x 22) is a simulated random-network PCx population
# (paper Methods, "Feed-forward network model"), not a measurement. It stays in the raw h5.
EXCLUDED = {"Model"}

# Odor delivery (paper Methods, "Odor delivery"): monomolecular odors diluted in dipropylene glycol
# by vapour pressure to a nominal 500 ppm headspace, diluted 1:5 by carrier air -> 100 ppm at port.
CONC_PPM = 100
SOLVENT = "dipropylene glycol"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    assert sha256(H5) == H5_SHA256, "pseudopopulations.h5 checksum mismatch"
    assert sha256(ODORS_CSV) == ODORS_SHA256, "odor_sets_with_cids.csv checksum mismatch"
    cache = json.loads(CACHE.read_text())

    odors = pd.read_csv(ODORS_CSV, index_col=0)
    odors.index.name = "odor_set"
    odors = odors.reset_index()
    odors["cid"] = odors["cid"].astype(int)
    set_cids = {s: g["cid"].tolist() for s, g in odors.groupby("odor_set", sort=False)}
    assert all(len(v) == 22 for v in set_cids.values())

    # 1. Stimuli: one per molecule; Stimulus = the source's CID (its only odor ID). CID is the
    #    resolved PubChem CID from cids_cache.json: null where the source CID and the source name
    #    point to different PubChem compounds (62842 "linalool", 98781 "allyl-sulfide"), see
    #    build_cids_cache.py. source_cid keeps the authors' value.
    stim = (odors.groupby("cid", sort=True)
            .agg(name=("odor", "first"),
                 odor_sets=("odor_set", lambda s: ";".join(sorted(s))))
            .rename_axis("Stimulus"))
    lookups = cache["lookups"]
    stim.insert(0, "CID", pd.array([lookups[str(c)]["cid"] for c in stim.index], dtype="Int64"))
    stim.insert(1, "source_cid", stim.index)
    # Unresolved stimuli get string IDs so nobody joins them on Stimulus as if it were a CID: the
    # source CIDs 62842/98781 belong to other compounds than the names say (second-reader nit).
    sid = {c: (str(c) if lookups[str(c)]["cid"] is not None
               else f"src{c}_{stim.loc[c, 'name']}") for c in stim.index}
    stim.index = pd.Index([sid[c] for c in stim.index], name="Stimulus")
    stim["concentration_ppm_vapor"] = CONC_PPM
    stim["solvent"] = SOLVENT

    # 2. Molecules, from the frozen bulk-resolver properties only.
    props = cache["properties"]
    mol = pd.DataFrame([props[str(c)] for c in sorted(stim["CID"].dropna().astype(int))])
    mol = mol[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]].set_index("CID")

    # 3. Subjects (ROIs) and trial-averaged responses.
    subj_rows, phys = [], []
    with h5py.File(H5, "r") as hf:
        grp = hf["pseudopopulations"]
        assert set(grp.keys()) == set(DATASETS) | EXCLUDED, sorted(grp.keys())
        for key, meta in DATASETS.items():
            arr = grp[key][()]  # trials x ROIs x odors
            n_trials, n_roi, n_odor = arr.shape
            assert n_odor == 22 and np.isfinite(arr).all()
            mean = arr.mean(axis=0)  # ROIs x odors, float64
            ids = [f"{meta['prefix']}_{i:04d}" for i in range(n_roi)]
            for i, s in enumerate(ids):
                subj_rows.append(dict(Subject=s, dataset=key, odor_set=meta["odor_set"],
                                      region=meta["region"], layer=meta["layer"],
                                      roi_type=meta["roi_type"],
                                      manipulation=meta["manipulation"],
                                      species="Mus musculus", n_trials=n_trials, h5_index=i))
            cids = set_cids[meta["odor_set"]]
            phys.append(pd.DataFrame({
                "Stimulus": np.tile([sid[c] for c in cids], n_roi),
                "Subject": np.repeat(ids, n_odor),
                "response_zscore_dF_F0": mean.reshape(-1),
            }))
    subjects = pd.DataFrame(subj_rows).set_index("Subject")
    physiology = pd.concat(phys, ignore_index=True).set_index("Stimulus")

    mol.to_csv(HERE / "molecules.csv", **CSV_KW)
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    physiology.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
