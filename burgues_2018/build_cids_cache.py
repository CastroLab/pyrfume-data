#!/usr/bin/env python
"""Build cids_cache.json for burgues_2018 with the offline PubChem bulk resolver.

The source (UCI #487 description/README) names the single analyte "carbon monoxide (CO)". The name
is resolved against PubChem filtered synonyms; the CID is accepted only if the lookup is
unambiguous (exactly one CID). The CAS number 630-08-0 is *curator-supplied* (not in the source)
and recorded under "cas_crosscheck"; it never selects a CID, it only confirms it.

Usage: PUBCHEM_BULK_DIR=~/pubchem python burgues_2018/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

NAMES = {"carbon monoxide": "630-08-0"}  # source name -> curator CAS (cross-check only)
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
