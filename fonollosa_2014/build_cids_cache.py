#!/usr/bin/env python
"""Build cids_cache.json for fonollosa_2014 with the offline PubChem bulk resolver.

Run once from the repository root (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python fonollosa_2014/build_cids_cache.py

The source names three gases ("Ethylene", "Methane", "Carbon Monoxide"; UCI page and paper). They are
looked up by name (PubChem synonyms). A name is accepted only if it maps to exactly one CID.
CAS numbers and SMILES are NOT in the source; they were added by the archive author and are used
only as an independent cross-check (all three identifier types must agree), never to pick a CID.
main.py builds molecules.csv from this cache alone.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

NAMES = ["Ethylene", "Methane", "Carbon Monoxide"]  # as written in the source
CROSS = {  # author-added cross-check identifiers (not from the source)
    "Ethylene": {"cas": "74-85-1", "smiles": "C=C"},
    "Methane": {"cas": "74-82-8", "smiles": "C"},
    "Carbon Monoxide": {"cas": "630-08-0", "smiles": "[C-]#[O+]"},
}
SNAPSHOT = "2026-12-23"  # download date of the PubChem bulk files in $PUBCHEM_BULK_DIR


def main():
    cas = [CROSS[n]["cas"] for n in NAMES]
    smi = [CROSS[n]["smiles"] for n in NAMES]
    hits = pubchem_bulk.resolve(names=NAMES, cas=cas, smiles=smi)
    lookups = {}
    for n in NAMES:
        h = hits[n]
        hc, hs = hits[CROSS[n]["cas"]], hits[CROSS[n]["smiles"]]
        ok = (len(h["cids"]) == 1 and hc["cids"] == h["cids"] and hs["cids"] == h["cids"])
        lookups[n] = {"cid": h["cids"][0] if ok else None, "via": "name", "candidates": h["cids"],
                      "crosscheck": {"cas": CROSS[n]["cas"], "cas_candidates": hc["cids"],
                                     "smiles": CROSS[n]["smiles"], "smiles_candidates": hs["cids"],
                                     "agree": ok}}
    cids = sorted(v["cid"] for v in lookups.values() if v["cid"])
    props = pubchem_bulk.cids_to_properties(cids)
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT,
             "bulk_dir_files": sorted(f for f in os.listdir(pubchem_bulk.BULK_DIR) if f.endswith(".gz")),
             "lookups": lookups,
             "properties": {str(c): props[c] for c in cids}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
