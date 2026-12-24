#!/usr/bin/env python
"""Build cids_cache.json for satarifard_2026 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once, after main.py has downloaded the raw files (needs $PUBCHEM_BULK_DIR with the
md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python satarifard_2026/build_cids_cache.py RAW_DIR
main.py then builds molecules.csv from the cache alone (no network, no resolver).

The source defines every mixture by PubChem CIDs only (no names, CAS or SMILES), so each CID is
taken as given (via "source_cid") if it exists in the PubChem snapshot; otherwise it stays null.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402
from main import read_test_mixtures, read_validation_mixtures  # noqa: E402


def main():
    raw = Path(sys.argv[1])
    comps = read_test_mixtures(raw / "Test_set_Mixure_Definitions.csv")
    comps += read_validation_mixtures(raw / "Mixure_Definitions_Validation_set.csv")
    src = sorted({c for _, c in comps})
    props = pubchem_bulk.cids_to_properties(src)  # ONE properties call
    lookups = {str(c): {"cid": c if c in props else None, "via": "source_cid", "candidates": [c] if c in props else [],
                        "note": "" if c in props else "CID not in PubChem snapshot"} for c in src}
    snapshot = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "snapshot_date"
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot.read_text().strip()[:10],
        "lookups": lookups,
        "properties": {str(c): props[c] for c in src if c in props},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(len(src), "CIDs;", sum(v["cid"] is None for v in lookups.values()), "not in PubChem")


if __name__ == "__main__":
    main()
