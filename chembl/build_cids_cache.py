#!/usr/bin/env python
"""Build cids_cache.json for chembl with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

Run once (needs $PUBCHEM_BULK_DIR with the md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=~/pubchem python chembl/build_cids_cache.py

Identifier: the ChEMBL standard InChIKey (molecule_structures.standard_inchi_key) of each parent
molecule (activity.parent_molecule_chembl_id) that appears in the activities. One `resolve` call
for all InChIKeys, one `cids_to_properties` call for all candidate CIDs. A key with exactly one
PubChem CID is resolved; a key with 0 or >1 CIDs stays null (STANDARDS §5, never pick a CID).
"""
import glob
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used


def load(prefix, key):
    return [r for f in sorted(glob.glob(str(HERE / "raw" / f"{prefix}_*.json")))
            for r in json.loads(Path(f).read_text())[key]]


def main():
    acts = load("activities", "activities")
    mols = {m["molecule_chembl_id"]: m for m in load("molecules", "molecules")}
    parents = sorted({a["parent_molecule_chembl_id"] for a in acts})
    keys = sorted({(mols[p].get("molecule_structures") or {}).get("standard_inchi_key")
                   for p in parents} - {None})
    hits = resolve(inchikeys=keys)
    cand = sorted({c for h in hits.values() for c in h["cids"]})
    props = cids_to_properties(cand)
    lookups = {}
    for k in keys:
        h = hits.get(k, {"cids": []})
        lookups[k] = {"cid": h["cids"][0] if len(h["cids"]) == 1 else None,
                      "via": "inchikey", "candidates": h["cids"]}
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT,
             "lookups": dict(sorted(lookups.items())),
             "properties": {str(c): props[c] for c in sorted(props)}}
    (HERE / "cids_cache.json").write_text(
        json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    n = sum(v["cid"] is not None for v in lookups.values())
    print(f"{len(keys)} InChIKeys, {n} resolved, "
          f"{sum(len(v['candidates']) > 1 for v in lookups.values())} ambiguous")


if __name__ == "__main__":
    main()
