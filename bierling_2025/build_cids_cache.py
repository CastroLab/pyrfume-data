#!/usr/bin/env python
"""Build cids_cache.json for bierling_2025 with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files, see tools/pubchem_bulk.py):
    PUBCHEM_BULK_DIR=~/pubchem python bierling_2025/build_cids_cache.py

For every odorant in odors.xlsx the source gives three identifiers: a PubChem CID, a CAS
number, a SMILES string, a common name and an IUPAC name. All are looked up and frozen here;
main.py decides the CID from this cache alone (STANDARDS.md §5, rules in main.choose_cid).
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

SNAPSHOT = "2026-12-23"  # date the PubChem FTP bulk files in $PUBCHEM_BULK_DIR were downloaded


def main():
    odors = pd.read_excel(HERE / "odors.xlsx", dtype=str)
    odors = odors.apply(lambda s: s.str.strip())
    odors = odors.drop_duplicates("molcode")
    cas = sorted(odors["cas"].unique())
    smiles = sorted(odors["SMILES"].unique())
    names = sorted(set(odors["name"]) | set(odors["IUPAC names"]))
    src_cids = sorted({int(c) for c in odors["cid"]})

    res = resolve(names=names, cas=cas, smiles=smiles)
    lookups = {}
    for c in cas:
        r = res[c]
        lookups[c] = {"cid": r["best"] if not r["ambiguous"] else None, "via": "cas",
                      "candidates": r["cids"]}
    norm = {" ".join(k.lower().split()): v for k, v in res.items()}
    for n in names:  # resolve() keys case-variant names by one spelling only
        r = res.get(n) or norm[" ".join(n.lower().split())]
        lookups[f"name:{n}"] = {"cid": r["best"] if not r["ambiguous"] else None, "via": "name",
                                "candidates": r["cids"]}
    for s in smiles:
        r = res[s]
        lookups[s] = {"cid": r["best"] if not r["ambiguous"] else None, "via": "smiles",
                      "candidates": r["cids"], "inchikey": r.get("inchikey")}

    cand = set(src_cids)
    for v in lookups.values():
        cand.update(v["candidates"])
    props = cids_to_properties(sorted(cand))
    for c in src_cids:
        ok = c in props
        lookups[f"CID:{c}"] = {"cid": c if ok else None, "via": "source_cid",
                               "candidates": [c] if ok else []}

    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(k): props[k] for k in sorted(props)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True,
                                                     ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
