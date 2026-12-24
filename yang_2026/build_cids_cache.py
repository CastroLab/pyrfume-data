#!/usr/bin/env python
"""Build cids_cache.json for yang_2026 with the offline PubChem resolver (tools/pubchem_bulk.py).

One resolve() call (all OdorNet standardized SMILES -> standard InChIKey -> CID) and one
cids_to_properties() call. A SMILES whose InChIKey matches more than one CID is left null
(STANDARDS §5: never choose among candidates). Run from the repository root:
    PUBCHEM_BULK_DIR=~/pubchem python yang_2026/build_cids_cache.py
"""
import json
import os
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

smiles = pd.concat([pd.read_csv(HERE / f, usecols=["SMILES"]) for f in
                    ("dataset_train_aligned.csv", "dataset_test_aligned.csv")])["SMILES"].tolist()
assert len(smiles) == len(set(smiles)) == 8892
hits = resolve(smiles=smiles)
lookups = {}
for s in sorted(smiles):
    h = hits.get(s, {"cids": [], "via": "smiles_unparseable"})
    c = h["cids"]
    lookups[s] = {"cid": c[0] if len(c) == 1 else None, "via": "smiles", "candidates": c,
                  "inchikey": h.get("inchikey")}
cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
props = cids_to_properties(cids)
snap = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser().joinpath("snapshot_date").read_text().strip()[:10]
out = {"resolver": "pubchem_bulk", "pubchem_snapshot": snap, "lookups": lookups,
       "properties": {str(c): props[c] for c in cids if c in props}}
(HERE / "cids_cache.json").write_text(json.dumps(out, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
print(len(lookups), "lookups;", len(cids), "unique CIDs;", sum(v["cid"] is None for v in lookups.values()), "null")
