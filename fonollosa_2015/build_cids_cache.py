#!/usr/bin/env python
"""Build cids_cache.json for fonollosa_2015 with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files, see tools/pubchem_bulk.py):
    PUBCHEM_BULK_DIR=~/pubchem python fonollosa_2015/build_cids_cache.py
main.py then runs offline from the cache.

The source (UCI #322 page and file headers) identifies the three analytes by name only:
"Ethylene", "Methane", "CO" (written out as carbon monoxide on the page: "Ethylene and CO in air").
A CID is accepted only if the exact-synonym name lookup returns exactly one CID. CAS numbers are
NOT in the source; they are looked up here only as an independent cross-check, and a CID is set to
null if the CAS lookup disagrees. Never hand-pick a CID (STANDARDS.md §5).
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

# name as used by the source -> CAS used only for the cross-check (not from the source)
ANALYTES = {"ethylene": "74-85-1", "carbon monoxide": "630-08-0", "methane": "74-82-8"}
SNAPSHOT = os.environ.get("PUBCHEM_SNAPSHOT", "2026-12-23")  # date the bulk files were downloaded


def main():
    hits = resolve(names=list(ANALYTES), cas=list(ANALYTES.values()))
    lookups = {}
    for name, cas in ANALYTES.items():
        h, hc = hits[name], hits[cas]
        cid = h["best"] if (h["cids"] and not h["ambiguous"]) else None
        if cid is not None and hc["cids"] and cid not in hc["cids"]:
            cid = None  # cross-check failed: leave unresolved
        lookups[name] = {"cid": cid, "via": "name", "candidates": h["cids"],
                         "crosscheck_cas": cas, "crosscheck_cas_candidates": hc["cids"]}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(cids)
    out = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT, "lookups": lookups,
           "properties": {str(c): props[c] for c in cids}}
    (HERE / "cids_cache.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
