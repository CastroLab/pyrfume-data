#!/usr/bin/env python3
"""Build cids_cache.json for concha_2019 with the offline PubChem bulk resolver.

The paper gives one odorant: "amyl acetate (CAS 628-63-7; >=99% Sigma Aldrich, W504009)".
The CAS number is the primary identifier; the name is a second identifier used only to
confirm it. Mineral oil (solvent/control) is a petroleum mixture and is not resolved.

Run once (needs $PUBCHEM_BULK_DIR); main.py then runs offline from the cache.
    PUBCHEM_BULK_DIR=/home/user/pubchem python3 build_cids_cache.py
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

CAS = "628-63-7"
NAME = "amyl acetate"


def main():
    hits = resolve(names=[NAME], cas=[CAS])
    cas_hit, name_hit = hits[CAS], hits[NAME]
    lookups = {
        CAS: {"cid": None, "via": "cas", "candidates": cas_hit["cids"]},
        NAME: {"cid": None, "via": "name", "candidates": name_hit["cids"]},
    }
    # Accept the CAS hit only if it is unambiguous; the name lookup is recorded as confirmation.
    if len(cas_hit["cids"]) == 1:
        lookups[CAS]["cid"] = cas_hit["cids"][0]
    if len(name_hit["cids"]) == 1:
        lookups[NAME]["cid"] = name_hit["cids"][0]
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(cids)
    snapshot = None
    md5 = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "CID-SMILES.gz"
    if md5.exists():
        import datetime
        snapshot = datetime.date.fromtimestamp(md5.stat().st_mtime).isoformat()
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(cache, indent=1))


if __name__ == "__main__":
    main()
