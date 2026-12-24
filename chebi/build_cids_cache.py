#!/usr/bin/env python
"""Build cids_cache.json for the chebi archive with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files, see tools/pubchem_bulk.py):
    PUBCHEM_BULK_DIR=~/pubchem python chebi/build_cids_cache.py   (from the repo root)

For every stimulus (ChEBI entity with an included olfaction-related role, see main.py) the
ChEBI InChIKey and every ChEBI CAS cross-reference are looked up in ONE resolve() call; the
candidate CIDs' properties are fetched in ONE cids_to_properties() call. main.choose_cid
decides each CID from this cache alone (InChIKey first; CAS only to break InChIKey ties).
Names are never used.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402
import main as M  # noqa: E402

SNAPSHOT = "2026-12-23"  # date the PubChem FTP bulk files in $PUBCHEM_BULK_DIR were downloaded


def main():
    terms = M.parse_obo(M.EXTRACT)
    stim = sorted({e for e, _ in M.role_rows(terms)}, key=M.chebi_num)
    keys = sorted({terms[e]["inchikey"] for e in stim if terms[e]["inchikey"]})
    cas = sorted({c for e in stim for c in terms[e]["cas"]})
    res = resolve(cas=cas, inchikeys=keys)
    lookups = {}
    for k in keys:
        r = res[k]
        lookups[f"inchikey:{k}"] = {"cid": r["best"] if not r["ambiguous"] else None,
                                    "via": "inchikey", "candidates": r["cids"]}
    for c in cas:
        r = res[c]
        lookups[f"cas:{c}"] = {"cid": r["best"] if not r["ambiguous"] else None,
                               "via": "cas", "candidates": r["cids"]}
    # properties only for CIDs main.choose_cid can select (InChIKey candidates)
    cand = sorted({c for k in keys for c in lookups[f"inchikey:{k}"]["candidates"]})
    props = cids_to_properties(cand)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(k): props[k] for k in sorted(props)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True,
                                                     ensure_ascii=False) + "\n")
    print(f"stimuli={len(stim)} inchikeys={len(keys)} cas={len(cas)} props={len(props)}")


if __name__ == "__main__":
    main()
