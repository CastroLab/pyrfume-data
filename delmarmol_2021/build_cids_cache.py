#!/usr/bin/env python
"""Build cids_cache.json for delmarmol_2021 with the offline PubChem bulk resolver.

Run once (from the repo root, PUBCHEM_BULK_DIR set):  python delmarmol_2021/build_cids_cache.py

Identifiers: the CAS numbers printed in Supplementary Table 1 (primary) and the printed ligand
names (cross-check only). One `resolve` call and one `cids_to_properties` call (STANDARDS §5).

Rule per CAS: exactly one CID for the CAS synonym -> that CID. Several CIDs -> keep the single
CID that the printed name also matches; otherwise null (never pick one).
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))

import main  # noqa: E402  (parses the SI PDF)
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR

# Printed names that are not PubChem synonyms as written; the alternative query is only a
# cross-check of the CAS lookup, never used on its own to assign a CID.
NAME_QUERY = {
    "L-glutamic acid monosodium salt monohydrate (MSG)": "monosodium glutamate monohydrate",
    "(±)-geosmin": "geosmin",
}


def main_():
    panels = main.split_panels(main.pdf_pages())
    ligands = main.canonical_ligands(panels)
    cas = [c for _, c in ligands]
    names = [NAME_QUERY.get(n, n) for n, _ in ligands]
    hits = resolve(names=names, cas=cas)

    lookups, all_cids = {}, set()
    for (name, c), q in zip(ligands, names):
        hc, hn = hits[c], hits[q]
        all_cids.update(hc["cids"])
        all_cids.update(hn["cids"])
        if len(hc["cids"]) == 1:
            cid, how = hc["cids"][0], "cas"
        else:
            both = sorted(set(hc["cids"]) & set(hn["cids"]))
            cid, how = (both[0], "cas+name") if len(both) == 1 else (None, "cas")
        lookups[c] = {"cid": cid, "via": how, "candidates": hc["cids"], "printed_name": name}
        lookups[name] = {"cid": None, "via": "name", "candidates": hn["cids"], "query": q,
                         "note": "cross-check only; CID taken from the CAS lookup"}
    props = cids_to_properties(sorted(all_cids))
    used = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT,
             "lookups": dict(sorted(lookups.items())),
             "properties": {str(c): props[c] for c in used},
             "candidate_properties": {str(c): props[c] for c in sorted(all_cids) if c in props and c not in used}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, ensure_ascii=False, sort_keys=True) + "\n")


if __name__ == "__main__":
    main_()
