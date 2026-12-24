#!/usr/bin/env python
"""Build cids_cache.json for floreshorgue_2022 with the offline PubChem bulk resolver.

The paper names three odorants (Methods, "Chemicals" / "Odorant exposure"): acetophenone
(Sigma-Aldrich 42163), ethyl isobutyrate (Sigma-Aldrich W242802) and lyral (gift from Firmenich).
The source gives names and catalogue numbers only (no CAS/SMILES). Each name is looked up against
PubChem's filtered synonyms. A name that matches exactly one CID is accepted, and the CAS number
is checked as a second identifier: the lookup is accepted only if the CAS lookup gives the same
single CID (or contains the name's CID when the name matches one CID). A name with several CIDs
is accepted only if exactly one of them is also matched by the CAS number. Otherwise the CID is null.
The CAS numbers are curator-supplied (the registry numbers of these Sigma catalogue items /
Lyral's INCI identity), not printed in the source.

Run from the repo root:  PUBCHEM_BULK_DIR=~/pubchem python floreshorgue_2022/build_cids_cache.py
Needs tools/pubchem_bulk.py and its bulk files. main.py never calls this; it reads the cache only.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR

# source name -> curator-supplied CAS (second identifier)
ODORANTS = {
    "acetophenone": "98-86-2",
    "lyral": "31906-04-4",
    "ethyl isobutyrate": "97-62-1",
}


def main():
    hits = pubchem_bulk.resolve(names=list(ODORANTS), cas=list(ODORANTS.values()))
    lookups = {}
    for name, cas in ODORANTS.items():
        cands = hits.get(name, {"cids": []})["cids"]
        cas_c = hits.get(cas, {"cids": []})["cids"]
        if len(cands) == 1 and (not cas_c or cands[0] in cas_c):
            cid, via = cands[0], "name+cas" if cas_c else "name"
        else:
            both = sorted(set(cands) & set(cas_c))
            cid, via = (both[0], "name+cas") if len(both) == 1 else (None, "name")
        lookups[name] = {"cid": cid, "via": via, "candidates": cands,
                         "cas_checked": cas, "cas_candidates": cas_c}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = pubchem_bulk.cids_to_properties(cids)
    out = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT, "lookups": lookups,
           "properties": {str(c): props[c] for c in cids}}
    (HERE / "cids_cache.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
