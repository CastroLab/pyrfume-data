#!/usr/bin/env python
"""Build cids_cache.json for luo_2026 with the offline PubChem bulk resolver.

The only single-molecule stimulus in this dataset is the 0% reference sample, which the source
README calls "pure water" ("A shared 0% concentration sample is represented by pure water").
The three condiments (rice vinegar, cooking wine, soy sauce) are natural products without a CID and
are not looked up. "water" is resolved by name; a CID is accepted only if the lookup is unambiguous.
The CAS number 7732-18-5 is curator-supplied (not in the source) and only cross-checks the name hit.

Usage: PUBCHEM_BULK_DIR=~/pubchem python luo_2026/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

NAMES = {"water": "7732-18-5"}  # source name -> curator CAS (cross-check only)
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
