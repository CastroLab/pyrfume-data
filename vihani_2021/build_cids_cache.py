#!/usr/bin/env python
"""Build cids_cache.json for vihani_2021 (run once; main.py then runs offline).

The source gives a PubChem CID for every odorant (raw/filename_cid.csv), so no name/CAS
lookup is needed: each CID is recorded with via="source_cid" and its properties are read from
the PubChem FTP bulk files with tools/pubchem_bulk.py (one cids_to_properties call).
Usage: PUBCHEM_BULK_DIR=~/pubchem python build_cids_cache.py
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem bulk files used


def main():
    fc = pd.read_csv(HERE / "raw" / "filename_cid.csv")
    cids = sorted(set(int(c) for c in fc["cid"]))
    props = cids_to_properties(cids)
    missing = [c for c in cids if c not in props]
    if missing:
        print("CIDs absent from PubChem bulk files:", missing)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": {str(c): {"cid": c if c in props else None, "via": "source_cid", "candidates": [c]}
                    for c in cids},
        "properties": {str(c): props[c] for c in cids if c in props},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(f"{len(cids)} CIDs, {len(props)} with properties")


if __name__ == "__main__":
    main()
