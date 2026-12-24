#!/usr/bin/env python
"""Build cids_cache.json for vergara_2013 with the offline PubChem bulk resolver.

Run once (not part of main.py). Needs tools/pubchem_bulk.py and $PUBCHEM_BULK_DIR.
Identifiers are the analyte names given by the source (UCI #251 folder / file names; "CO" is
looked up as "carbon monoxide", the UCI page's own spelling). The source gives no CAS, SMILES
or InChIKey, so a name that matches more than one CID cannot be disambiguated from the source
and is stored with cid = null (STANDARDS.md §5: never pick a CID).
"""
import datetime as dt
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

NAMES = ["acetaldehyde", "acetone", "ammonia", "benzene", "butanol", "carbon monoxide",
         "ethylene", "methane", "methanol", "toluene"]


def snapshot_date():
    bulk = Path(os.path.expanduser(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")))
    m = (bulk / "CID-Synonym-filtered.gz").stat().st_mtime
    return dt.datetime.fromtimestamp(m, dt.timezone.utc).date().isoformat()


def main():
    hits = pubchem_bulk.resolve(names=NAMES)
    lookups = {}
    for n in NAMES:
        h = hits[n]
        cid = h["cids"][0] if len(h["cids"]) == 1 else None
        lookups[n] = {"cid": cid, "via": "name", "candidates": h["cids"]}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = pubchem_bulk.cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot_date(),
        "lookups": lookups,
        "properties": {str(c): {k: props[c][k] for k in
                                ["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]}
                       for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
