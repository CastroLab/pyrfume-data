#!/usr/bin/env python
"""Build cids_cache.json for jesgarzewsky_2026 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once (needs $PUBCHEM_BULK_DIR with the md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python jesgarzewsky_2026/build_cids_cache.py
main.py then builds molecules.csv from the cache alone (no network).

Identifiers are the paper's Table 1 (Jesgarzewsky et al. 2026, Chem Senses, doi:10.1093/chemse/bjag009):
CAS number and trivial name for each of the 6 odorants. Rule (STANDARDS.md §5): the CAS lookup must
give exactly one CID, or exactly one CID shared with the name lookup (the name confirms the CAS);
otherwise the CID is null. Never guess.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

# (CAS, trivial name) exactly as in Table 1 of the paper
ODORANTS = [
    ("540-07-8", "amyl caproate"),
    ("118-71-8", "maltol"),
    ("140-11-4", "benzyl acetate"),
    ("706-14-9", "4-decanolide"),
    ("6485-40-1", "(R)-(-)-carvone"),
    ("140-39-6", "p-tolyl acetate"),
]


def main():
    hits = pubchem_bulk.resolve(names=[n for _, n in ODORANTS], cas=[c for c, _ in ODORANTS])  # ONE call
    lookups, chosen = {}, set()
    for cas, name in ODORANTS:
        c_cas = hits.get(cas, {"cids": []})["cids"]
        c_name = hits.get(name, {"cids": []})["cids"]
        both = sorted(set(c_cas) & set(c_name))
        if len(c_cas) == 1:
            cid, note = c_cas[0], "unique CAS hit" + ("; name agrees" if c_cas[0] in c_name else "; name lookup does not contain it")
        elif len(both) == 1:
            cid, note = both[0], "CAS ambiguous; unique CID shared with name lookup"
        else:
            cid, note = None, "ambiguous or not found"
        lookups[cas] = {"cid": cid, "via": "cas", "candidates": c_cas, "name": name,
                        "name_candidates": c_name, "note": note}
        if cid is not None:
            chosen.add(cid)
    props = pubchem_bulk.cids_to_properties(sorted(chosen))  # ONE properties call
    snapshot = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "snapshot_date"
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot.read_text().strip()[:10],
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(k): props[k] for k in sorted(chosen)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
