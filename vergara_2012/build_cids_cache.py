#!/usr/bin/env python
"""Build cids_cache.json for vergara_2012 with the offline PubChem bulk resolver.

The source (UCI #224/#270 descriptions) identifies the six analytes by name only. Names are
resolved against PubChem filtered synonyms; a CID is accepted only if the name lookup is
unambiguous (exactly one CID). CAS numbers are *curator-supplied* cross-checks (not in the
source) and are recorded under "cas_crosscheck"; they never select a CID, they only confirm it.

Usage: PUBCHEM_BULK_DIR=~/pubchem python vergara_2012/build_cids_cache.py
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

# Source names (UCI class codes 1-6) -> curator CAS used only as a cross-check.
NAMES = {
    "Ethanol": "64-17-5",
    "Ethylene": "74-85-1",
    "Ammonia": "7664-41-7",
    "Acetaldehyde": "75-07-0",
    "Acetone": "67-64-1",
    "Toluene": "108-88-3",
}
SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR


def main():
    hits = resolve(names=list(NAMES), cas=list(NAMES.values()))
    lookups, crosscheck = {}, {}
    for name, cas in NAMES.items():
        h = hits[name]
        cid = h["cids"][0] if len(h["cids"]) == 1 else None
        lookups[name] = {"cid": cid, "via": "name", "candidates": h["cids"]}
        c = hits[cas]["cids"]
        crosscheck[name] = {"cas": cas, "candidates": c, "agrees": cid is not None and c == [cid]}
        if not crosscheck[name]["agrees"]:
            print(f"WARNING: CAS cross-check disagrees for {name}: name->{h['cids']} cas->{c}")
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": lookups,
        "cas_crosscheck": crosscheck,
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(cache, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
