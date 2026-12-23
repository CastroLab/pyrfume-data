#!/usr/bin/env python
"""Build cids_cache.json for ziyatdinov_2015 with the offline PubChem bulk resolver.

Run from the repository root (needs PubChem FTP bulk files in $PUBCHEM_BULK_DIR):
    python ziyatdinov_2015/build_cids_cache.py

The source (UCI #308) names its two analytes only by name ("acetone", "ethanol"; columns
ace_conc / eth_conc, gas classes 'acetone' / 'ethanol'). The CAS numbers and SMILES below are
NOT given by the source: they are the textbook identifiers of the same compounds and are used
only as an independent cross-check. The CID is accepted only if the name lookup is unambiguous
(exactly one CID) and the CAS and SMILES lookups agree with it; otherwise it is null.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used

# source name -> (cross-check CAS, cross-check SMILES); see module docstring
ANALYTES = {
    "acetone": ("67-64-1", "CC(C)=O"),
    "ethanol": ("64-17-5", "CCO"),
}


def main():
    names = list(ANALYTES)
    cas = [v[0] for v in ANALYTES.values()]
    smiles = [v[1] for v in ANALYTES.values()]
    hits = resolve(names=names, cas=cas, smiles=smiles)  # one batched call

    lookups = {}
    for name, (c, s) in ANALYTES.items():
        hn, hc, hs = hits[name], hits[c], hits[s]
        ok = (len(hn["cids"]) == 1 and hc["cids"][:1] == hn["cids"] and len(hc["cids"]) == 1
              and hs["cids"][:1] == hn["cids"] and len(hs["cids"]) == 1)
        lookups[name] = {
            "cid": hn["cids"][0] if ok else None,
            "via": "name",
            "candidates": hn["cids"],
            "crosscheck": {"cas": {"query": c, "candidates": hc["cids"]},
                           "smiles": {"query": s, "inchikey": hs.get("inchikey"),
                                      "candidates": hs["cids"]}},
        }
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    props = cids_to_properties(cids)  # one batched call
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
