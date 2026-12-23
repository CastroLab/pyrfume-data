#!/usr/bin/env python
"""Build cids_cache.json for fonollosa_2016 with the offline PubChem bulk resolver.

The source (UCI #361 and the paper) identifies the four analytes by name only. Each name is
resolved by exact PubChem synonym match. A name is accepted only if it matches exactly one CID;
otherwise cid is null (never hand-picked). CAS numbers are NOT given by the source; they are added
here only as an independent cross-check (recorded under "crosscheck_cas") and never decide a CID.

Run once (needs $PUBCHEM_BULK_DIR with the bulk files):  python build_cids_cache.py
"""
import datetime
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import BULK_DIR, cids_to_properties, resolve  # noqa: E402

NAMES = ["ethanol", "methane", "carbon monoxide", "ethylene"]
CROSSCHECK_CAS = {"ethanol": "64-17-5", "methane": "74-82-8", "carbon monoxide": "630-08-0",
                  "ethylene": "74-85-1"}


def snapshot_date():
    ts = os.path.getmtime(os.path.join(BULK_DIR, "CID-Synonym-filtered.gz"))
    return datetime.datetime.fromtimestamp(ts, datetime.timezone.utc).date().isoformat()


def main():
    hits = resolve(names=NAMES, cas=list(CROSSCHECK_CAS.values()))
    lookups = {}
    for n in NAMES:
        h = hits[n]
        cid = h["cids"][0] if len(h["cids"]) == 1 else None
        cas = CROSSCHECK_CAS[n]
        lookups[n] = {"cid": cid, "via": "name", "candidates": h["cids"],
                      "crosscheck_cas": cas, "crosscheck_cas_candidates": hits[cas]["cids"],
                      "crosscheck_agrees": cid is not None and hits[cas]["cids"] == [cid]}
    cids = sorted(v["cid"] for v in lookups.values() if v["cid"] is not None)
    props = cids_to_properties(cids)
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": snapshot_date(),
             "lookups": lookups, "properties": {str(c): props[c] for c in cids}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
