#!/usr/bin/env python
"""Build cids_cache.json for oliferenko_2013 with the offline PubChem bulk resolver.

Run from the repository root:  python oliferenko_2013/build_cids_cache.py
Needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files (see tools/pubchem_bulk.py).
The source gives compound names only (no CAS/SMILES), so lookups are exact, case-insensitive
matches of the printed name against PubChem filtered synonyms. A name matching more than one CID
is left unresolved (cid null, candidates recorded); nothing is hand-picked.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))

from pubchem_bulk import cids_to_properties, resolve  # noqa: E402
from main import lookup_key, parse_tables  # noqa: E402

PUBCHEM_SNAPSHOT = sys.argv[1] if len(sys.argv) > 1 else None


def main():
    train, _, _ = parse_tables()
    printed = sorted({t["name"] for t in train})
    hits = resolve(names=sorted({lookup_key(n) for n in printed}))
    lookups = {}
    for n in printed:
        q = lookup_key(n)
        h = hits[q]
        cid = h["best"] if h["cids"] and not h["ambiguous"] else None
        entry = {"cid": cid, "via": "name", "candidates": h["cids"]}
        if q != n:
            entry["query"] = q  # corrected lookup key, see LOOKUP_NAME_FIXES in main.py
        lookups[n] = entry
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    props = cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True,
                                                     ensure_ascii=False) + "\n")
    print(f"{len(printed)} names, {len(cids)} resolved")


if __name__ == "__main__":
    main()
