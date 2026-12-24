#!/usr/bin/env python
"""Build cids_cache.json for this archive with the offline PubChem resolver (tools/pubchem_bulk.py).

Run from the repository root with PUBCHEM_BULK_DIR set:  python <archive>/build_cids_cache.py
Identifiers are the compound names exactly as given by the source. Ambiguous or failed lookups
are stored with cid = null (never hand-picked).
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

NAMES = ["phenylethyl alcohol", "guaiacol", "indole"]


def main():
    hits = pubchem_bulk.resolve(names=NAMES)
    lookups = {}
    for n in NAMES:
        h = hits[n]
        lookups[n] = {"cid": h["best"] if not h["ambiguous"] else None, "via": "name", "candidates": h["cids"]}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = pubchem_bulk.cids_to_properties(cids)
    snap = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser().joinpath("snapshot_date").read_text().strip()[:10]
    out = {"resolver": "pubchem_bulk", "pubchem_snapshot": snap, "lookups": lookups,
           "properties": {str(c): {k: props[c][k] for k in ("CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name")} for c in cids}}
    (HERE / "cids_cache.json").write_text(json.dumps(out, indent=1, sort_keys=True, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
