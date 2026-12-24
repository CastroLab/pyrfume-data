#!/usr/bin/env python
"""Build cids_cache.json for cook_2014 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once (needs $PUBCHEM_BULK_DIR with the md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python cook_2014/build_cids_cache.py
main.py then builds molecules.csv from the cache alone (no network).

The only stimulus is "n-butanol" (the paper names it so, and the IDES SK5 n-butanol kit; no CAS or
SMILES is given). Rule (STANDARDS.md §5): exact PubChem synonym match; a unique hit is accepted,
anything else stays null. Never guess.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

NAMES = ["n-butanol"]


def main():
    hits = pubchem_bulk.resolve(names=NAMES)  # ONE batched resolve call
    lookups, chosen = {}, set()
    for n in NAMES:
        h = hits.get(n, {"cids": []})
        cid = h["cids"][0] if len(h["cids"]) == 1 else None
        lookups[n] = {"cid": cid, "via": "name", "candidates": h["cids"],
                      "note": "" if cid else ("ambiguous" if h["cids"] else "not found")}
        if cid is not None:
            chosen.add(cid)
    props = pubchem_bulk.cids_to_properties(sorted(chosen))  # ONE properties call
    snapshot = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "snapshot_date"
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot.read_text().strip()[:10],
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(k): props[k] for k in sorted(chosen)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
