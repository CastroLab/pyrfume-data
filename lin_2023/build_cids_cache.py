#!/usr/bin/env python
"""Build cids_cache.json for lin_2023 with the offline PubChem bulk resolver.

Identifiers are the odorant names exactly as given in `odor_list` of the deposited
compiled_data_conc_*.mat files (the source gives no CAS/SMILES). Each name is matched
exactly (case-insensitive) against PubChem filtered synonyms. A name with more than one
matching CID would be stored with cid = null (never hand-picked); all 23 matched exactly one.

Run once from the repository root with PUBCHEM_BULK_DIR set:
    python lin_2023/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

import scipy.io as sio

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import BULK_DIR, cids_to_properties, resolve  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR


def odor_names():
    names = []
    for f in sorted(HERE.glob("compiled_data_conc_*.mat")):
        lst = [str(x[0]) for x in sio.loadmat(f)["odor_list"].ravel()]
        if names and lst != names:
            raise SystemExit(f"odor_list differs in {f.name}")
        names = lst
    return names


def main():
    names = odor_names()
    hits = resolve(names=names)
    lookups = {}
    for n in names:
        h = hits[n]
        cid = h["best"] if (h["cids"] and not h["ambiguous"]) else None
        lookups[n] = {"cid": cid, "via": "name", "candidates": h["cids"]}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "bulk_dir_files": ["CID-Synonym-filtered.gz", "CID-SMILES.gz", "CID-IUPAC.gz", "CID-Mass.gz"],
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(c): props[c] for c in cids if c in props},
    }
    missing = [c for c in cids if c not in props]
    if missing:
        raise SystemExit(f"no properties for CIDs {missing} in {BULK_DIR}")
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(f"{len(names)} names, {len(cids)} CIDs resolved")


if __name__ == "__main__":
    main()
