#!/usr/bin/env python
"""Build cids_cache.json for adak_2020 with the offline PubChem bulk resolver.

One resolve() call (source names + SMILES transcribed from the source formulas) and one
cids_to_properties() call. Run from the repo root:
    PUBCHEM_BULK_DIR=/home/user/pubchem python adak_2020/build_cids_cache.py
A lookup is resolved only if it has exactly one candidate; otherwise cid is null.
"""
import datetime as dt
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
from pubchem_bulk import BULK_DIR, cids_to_properties, resolve  # noqa: E402
from main import ALCOHOLS  # noqa: E402

names = [a for a, _, _ in ALCOHOLS]
smiles = [s for _, _, s in ALCOHOLS]
hits = resolve(names=names, smiles=smiles)

lookups = {}
for q in names + smiles:
    h = hits[q]
    via = "smiles" if q in smiles else "name"
    entry = {"cid": h["cids"][0] if len(h["cids"]) == 1 else None, "via": via, "candidates": h["cids"]}
    if "inchikey" in h:
        entry["inchikey"] = h["inchikey"]
    if q == "1-isobutanol":
        entry["note"] = ("name-only cross-check, overridden: the sole synonym match 131751222 is an unrelated "
                         "glycoside (spurious PubChem synonym); CID taken from the paper's formula "
                         "(CH3)2CHCH2OH -> CC(C)CO -> 6560. See main.py NAME_CONFLICTS_ACCEPTED.")
    lookups[q] = entry

cids = sorted({e["cid"] for q, e in lookups.items() if q in smiles and e["cid"] is not None})
props = cids_to_properties(cids)

snap = dt.datetime.fromtimestamp(
    os.path.getmtime(os.path.join(BULK_DIR, "CID-SMILES.gz")), dt.timezone.utc).date().isoformat()
cache = {
    "resolver": "pubchem_bulk",
    "pubchem_snapshot": snap,
    "lookups": dict(sorted(lookups.items())),
    "properties": {str(c): props[c] for c in cids},
}
(HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
print(json.dumps(cache, indent=1))
