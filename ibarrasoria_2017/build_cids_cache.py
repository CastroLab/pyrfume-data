#!/usr/bin/env python
"""Build cids_cache.json for ibarrasoria_2017 with the offline PubChem bulk resolver.

The paper names four odorants (Methods, "Odor-exposure in vivo"): heptanal, (R)-carvone,
eugenol and acetophenone. The source gives names only (no CAS/SMILES). Each name is looked up
against PubChem's filtered synonyms. A name that matches exactly one CID is accepted.
A name that matches several CIDs is accepted only if exactly one of them is also matched by
the CAS number, which serves as a second identifier. The CAS numbers are curator-supplied
(standard registry numbers for these compounds), not printed in the source. Otherwise the CID is null.

Run from the repo root:  PUBCHEM_BULK_DIR=~/pubchem python ibarrasoria_2017/build_cids_cache.py
Needs tools/pubchem_bulk.py and its bulk files. main.py never calls this; it reads the cache only.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR

# source name -> curator-supplied CAS used only to disambiguate a multi-CID name match
ODORANTS = {
    "heptanal": "111-71-7",
    "(R)-carvone": "6485-40-1",
    "eugenol": "97-53-0",
    "acetophenone": "98-86-2",
}


def main():
    hits = pubchem_bulk.resolve(names=list(ODORANTS), cas=list(ODORANTS.values()))
    lookups = {}
    for name, cas in ODORANTS.items():
        n = hits.get(name, {"cids": []})
        c = hits.get(cas, {"cids": []})
        cands = n["cids"]
        if len(cands) == 1:
            cid, via = cands[0], "name"
        else:
            both = sorted(set(cands) & set(c["cids"]))
            cid, via = (both[0], "name+cas") if len(both) == 1 else (None, "name")
        lookups[name] = {"cid": cid, "via": via, "candidates": cands,
                         "cas_checked": cas, "cas_candidates": c["cids"]}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = pubchem_bulk.cids_to_properties(cids)
    snap = SNAPSHOT
    out = {"resolver": "pubchem_bulk", "pubchem_snapshot": snap, "lookups": lookups,
           "properties": {str(c): props[c] for c in cids}}
    (HERE / "cids_cache.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
