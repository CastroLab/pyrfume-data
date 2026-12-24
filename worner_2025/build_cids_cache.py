#!/usr/bin/env python
"""Build cids_cache.json for worner_2025 with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

The source (Woerner et al. 2025, Sci Data, Methods "Preparation of the sample concentrations") names the
three analytes: "diacetyl (Butane-2,3-dione ...)", "2-phenylethanol" and "ethanol". The source gives no
CAS numbers or structures. A CID is accepted only if the name lookup is unambiguous (exactly one CID);
for diacetyl the source's second name "Butane-2,3-dione" must resolve to the same single CID.
CAS numbers below are *curator-supplied* cross-checks (not in the source): they never select a CID,
they only confirm it, and the result is recorded under "cas_crosscheck".

Usage: PUBCHEM_BULK_DIR=~/pubchem python worner_2025/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

# Source name -> (second source name or None, curator CAS cross-check)
NAMES = {
    "diacetyl": ("Butane-2,3-dione", "431-03-8"),
    "2-phenylethanol": (None, "60-12-8"),
    "ethanol": (None, "64-17-5"),
}
SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR


def main():
    names = list(NAMES) + [v[0] for v in NAMES.values() if v[0]]
    hits = resolve(names=names, cas=[v[1] for v in NAMES.values()])
    lookups, crosscheck = {}, {}
    for name, (alt, cas) in NAMES.items():
        cands = hits[name]["cids"]
        cid = cands[0] if len(cands) == 1 else None
        if alt is not None:
            alt_c = hits[alt]["cids"]
            lookups[alt] = {"cid": alt_c[0] if len(alt_c) == 1 else None, "via": "name", "candidates": alt_c}
            if alt_c != [cid]:
                print(f"WARNING: second source name {alt} disagrees: {alt_c} vs {cands}; leaving {name} null")
                cid = None
        lookups[name] = {"cid": cid, "via": "name", "candidates": cands}
        c = hits[cas]["cids"]
        crosscheck[name] = {"cas": cas, "candidates": c, "agrees": cid is not None and c == [cid]}
        if not crosscheck[name]["agrees"]:
            print(f"WARNING: CAS cross-check disagrees for {name}: name->{cands} cas->{c}")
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
