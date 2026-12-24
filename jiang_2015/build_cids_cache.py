#!/usr/bin/env python
"""Build cids_cache.json for jiang_2015 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once (needs $PUBCHEM_BULK_DIR with the md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=~/pubchem python jiang_2015/build_cids_cache.py
main.py then runs offline from the frozen cache.

Source identifiers: Jiang et al. 2015 (Nat Neurosci, doi 10.1038/nn.4104, Results/Methods) and the
GEO GSE59324 sample titles name the two odorants only by name (no CAS, SMILES or structure in text):
- "acetophenone"
- "2,5-dihydro-2,4,5-trimethylthiazoline"  (paper text: "2,5-dihydro-2,4,5-trimethylthiazoline (TMT)";
  GEO titles say "TMT"). The en dashes of the PMC text are normalised to hyphens.
A CID is kept only if the name lookup returns exactly one candidate; otherwise it is null.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

# Bulk files (CID-*.gz) downloaded from ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/ on this date
PUBCHEM_SNAPSHOT = "2026-12-23"
NAMES = ["acetophenone", "2,5-dihydro-2,4,5-trimethylthiazoline"]


def main():
    hits = pubchem_bulk.resolve(names=NAMES)
    lookups = {}
    for name in NAMES:
        cands = sorted(hits[name]["cids"])
        rec = {"cid": None, "via": "name", "candidates": cands}
        if len(cands) == 1:
            rec["cid"] = cands[0]
            rec["note"] = "unique exact name match"
        else:
            rec["note"] = "no unique name match; left unresolved"
        lookups[name] = rec
    used = sorted({r["cid"] for r in lookups.values() if r["cid"]})
    props = pubchem_bulk.cids_to_properties(used)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in used},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(cache, indent=1))


if __name__ == "__main__":
    main()
