#!/usr/bin/env python
"""Build cids_cache.json for baiocchi_2020 with the offline PubChem bulk resolver.

Run from the repository root with PUBCHEM_BULK_DIR set:
    python baiocchi_2020/build_cids_cache.py

The only stimulus is prenol. The paper (Materials and Methods) gives:
"Prenol (3-methyl-2-buten-1-ol) was obtained from Acros Organics (LOT A0360271, CAS 556-82-1)".
The CAS is the primary identifier; both names must agree with it (STANDARDS §5), otherwise null.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used
CAS = "556-82-1"
NAMES = ["prenol", "3-methyl-2-buten-1-ol"]


def main():
    hits = pubchem_bulk.resolve(names=NAMES, cas=[CAS])
    lookups = {}
    cas_hit = hits[CAS]
    cid = cas_hit["best"] if not cas_hit["ambiguous"] else None
    # Ambiguity rule: a unique CAS hit is accepted only if every name hit contains that CID.
    for n in NAMES:
        if cid is not None and cid not in hits[n]["cids"]:
            cid = None
    lookups[CAS] = {"cid": cid, "via": "cas", "candidates": cas_hit["cids"]}
    for n in NAMES:
        lookups[n] = {"cid": cid if cid in hits[n]["cids"] else None, "via": "name",
                      "candidates": hits[n]["cids"]}
    props = pubchem_bulk.cids_to_properties([cid]) if cid else {}
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": lookups,
        "properties": {str(k): v for k, v in props.items()},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(cache, indent=1))


if __name__ == "__main__":
    main()
