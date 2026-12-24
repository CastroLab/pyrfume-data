#!/usr/bin/env python
"""Processing workflow for yang_2026 (OdorNet v1.0.0, Zenodo 10.5281/zenodo.19838456, CC-BY-4.0).

Outputs (see manifest.toml):
  molecules.csv     from cids_cache.json alone (offline; built by build_cids_cache.py)
  stimuli.csv       8,892 OdorNet molecules (standardized SMILES) -> CID, split
  behavior_1.csv    OdorNet's 12 SEA category labels per molecule (wide, True/False/blank)
  behavior_2.csv    per-source-record provenance: which pyrfume archive each record came from
  descriptor_mapping.csv  OdorNet's descriptor -> category mapping (expert + AI strong/weak)

Only OdorNet's own contribution is ingested. The verbatim source descriptors
(Original_Labels / Pre_Processed_Labels / Processed_Labels) and source names in
source_records.csv are deliberately NOT copied (several sources are restricted compilations);
the Zenodo zip holding them is a remote raw file, used here only for the SMILES and Source
columns of source_records.csv.
"""
import hashlib
import io
import json
import os
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

ZIP_URL = "https://zenodo.org/api/records/19838456/files/OdorNet_v1.0.0.zip/content"
ZIP_SHA256 = "56b71debe259001bfbc0f54ddeabe88dae347f319a4f3758318423c4c993e4a4"
# Remote raw file location: outside the archive so it is never committed.
ZIP_PATH = Path(os.environ.get("ODORNET_ZIP", Path.home() / ".cache" / "pyrfume-data" / "yang_2026" / "OdorNet_v1.0.0.zip"))

# The Zenodo CSVs spell one column 'pungent&disagreetable'; OdorNet's GitHub release and its
# README use 'pungent&disagreeable' (same values, verified in QC). Use the corrected spelling.
RENAME = {"pungent&disagreetable": "pungent&disagreeable"}
LABELS = ["animalic&ambery", "sweety&gourmand", "floral", "fruity&vegetable", "pungent&disagreeable",
          "green&herbal", "nutty", "woody&mossy", "resinous&balsamic", "cooked", "odorless", "spice"]

# Source values in source_records.csv are pyrfume archive names. Source IDs and names from
# OdorNet docs/source_catalog.md (committed as github_source_catalog.md), matched by record counts.
SOURCES = {
    "sharma_2021b": ("OlfactionBase", "OlfactionBase", "10.1021/acs.jcim.0c01288"),
    "goodscents": ("TGSC", "The Good Scents Company", ""),
    "sharma_2021a": ("SMILES_to_smell", "SMILES to Smell", "10.1021/acs.jcim.0c01288"),
    "leffingwell": ("Leffingwell", "Leffingwell Odor Database", ""),
    "arctander_1960": ("arctander", "Arctander's dataset", ""),
    "ifra_2019": ("IFRA", "International Fragrance Association", ""),
    "aromadb": ("aromadb", "AromaDB", "10.3389/fpls.2018.01081"),
    "flavornet": ("flavornet", "Flavornet", "10.1016/S0167-4501(98)80029-0"),
    "flavordb": ("flavordb", "FlavorDB", "10.1093/nar/gkx957"),
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_zip():
    if not ZIP_PATH.exists():
        ZIP_PATH.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(ZIP_URL, ZIP_PATH)
    got = sha256(ZIP_PATH)
    if got != ZIP_SHA256:
        raise SystemExit(f"{ZIP_PATH}: sha256 {got} != {ZIP_SHA256}")
    return ZIP_PATH


def main():
    cache = json.loads(CACHE.read_text())
    zf = zipfile.ZipFile(get_zip())
    pre = "OdorNet_v1.0.0/data/"

    # 1. Labels: committed train/test split files (union = full_dataset.csv, checked below)
    tr = pd.read_csv(HERE / "dataset_train_aligned.csv").assign(split="train")
    te = pd.read_csv(HERE / "dataset_test_aligned.csv").assign(split="test")
    full_z = pd.read_csv(io.BytesIO(zf.read(pre + "processed/full_dataset.csv")))
    full_z = full_z.drop(columns="Source").rename(columns=RENAME)
    lab = pd.concat([tr, te]).rename(columns=RENAME)
    assert list(lab.columns) == ["SMILES"] + LABELS + ["split"]
    assert lab["SMILES"].is_unique and len(lab) == len(full_z) == 8892
    # Stimulus IDs: 1..8892 in the row order of the Zenodo full_dataset.csv
    order = {s: i for i, s in enumerate(full_z["SMILES"], start=1)}
    lab["Stimulus"] = lab["SMILES"].map(order)
    assert lab["Stimulus"].notna().all()
    lab = lab.set_index("Stimulus").sort_index()
    fz = full_z.set_index(full_z["SMILES"].map(order))[LABELS]
    assert ((lab[LABELS] == fz) | (lab[LABELS].isna() & fz.isna())).all().all(), "split files != full_dataset"

    # 2. Provenance records: only SMILES + Source (no source descriptors, names or SMILES text)
    rec = pd.read_csv(io.BytesIO(zf.read(pre + "provenance/source_records.csv")), encoding="utf-8-sig",
                      usecols=["SMILES", "Source"])
    assert len(rec) == 23247 and set(rec["Source"]) == set(SOURCES)
    rec.insert(0, "Stimulus", rec["SMILES"].map(order))
    assert rec["Stimulus"].notna().all()
    rec["record"] = range(1, len(rec) + 1)  # 1-based row in source_records.csv (keeps repeated records apart)
    rec["source_archive"] = rec["Source"]
    rec["odornet_source_id"] = rec["Source"].map(lambda s: SOURCES[s][0])
    rec["source_name"] = rec["Source"].map(lambda s: SOURCES[s][1])
    prov = rec[["Stimulus", "record", "source_archive", "odornet_source_id", "source_name"]].set_index("Stimulus")
    n_src = rec.groupby("Stimulus")["Source"].agg(lambda s: ";".join(sorted(set(s))))

    # 3. Stimuli -> CID (cache lookups by OdorNet standardized SMILES)
    stim = lab[["SMILES", "split"]].copy()
    stim.insert(0, "CID", stim["SMILES"].map(lambda s: cache["lookups"][s]["cid"]).astype("Int64"))
    stim["n_cid_candidates"] = stim["SMILES"].map(lambda s: len(cache["lookups"][s]["candidates"]))
    stim["n_source_records"] = rec.groupby("Stimulus").size()
    stim["source_archives"] = n_src

    # 4. Molecules (from cache only)
    cids = sorted(set(int(c) for c in stim["CID"].dropna()))
    mol = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID").sort_index()
    mol = mol[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # 5. Labels table: booleans, blank = unresolved (as released)
    beh = lab[LABELS].astype("boolean")

    # 6. Descriptor -> category mapping (OdorNet SEA metadata)
    rows = []
    expert = json.loads((HERE / "final_specialist_label_mapping.json").read_text())
    for cat, terms in expert.items():
        for t in terms:
            rows.append({"descriptor": t, "category": RENAME.get(cat, cat), "layer": "expert", "strength": ""})
    ai = json.loads((HERE / "olfactory_classification_strong_weak.json").read_text())
    for key, terms in ai.items():
        if key == "not any type":
            cat, strength = "", "not_any_type"
        elif key.endswith("_weak"):
            cat, strength = key[:-5], "weak"
        else:
            cat, strength = key, "strong"
        for t in terms:
            rows.append({"descriptor": t, "category": RENAME.get(cat, cat), "layer": "ai_vote", "strength": strength})
    dm = pd.DataFrame(rows)
    # final_specialist_label_mapping.json lists 'gardenia' and 'lily' twice under 'floral'
    # (190 list entries = the "190 descriptor-category relations" of docs/reviewer_revision.md,
    # 188 distinct). Exact repeats carry no information: keep one row each.
    dups = dm[dm.duplicated()]
    assert sorted(dups["descriptor"]) == ["gardenia", "lily"], dups
    dm = dm.drop_duplicates()
    dm = dm.sort_values(["layer", "category", "strength", "descriptor"]).set_index("descriptor")

    mol.to_csv(HERE / "molecules.csv", **CSV_KW)
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    beh.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    prov.to_csv(HERE / "behavior_2.csv", **CSV_KW)
    dm.to_csv(HERE / "descriptor_mapping.csv", **CSV_KW)
    print(f"stimuli {len(stim)}, CIDs {stim.CID.notna().sum()} ({len(mol)} unique), unresolved {stim.CID.isna().sum()}; "
          f"provenance rows {len(prov)}; mapping rows {len(dm)}")


if __name__ == "__main__":
    main()
