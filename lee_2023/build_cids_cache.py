#!/usr/bin/env python
"""Build cids_cache.json for lee_2023 with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files and tools/pubchem_bulk.py):
    PUBCHEM_BULK_DIR=~/pubchem python lee_2023/build_cids_cache.py

Identifiers used, all as given in the source:
- SMILES from Data_S7.csv (RedJade code -> SMILES, 209 of the 400 validation odorants; the
  remaining structures were withheld by the authors, see manifest extra).
- SMILES from Data_S2.csv (20 common odorants of the panel screening pretest); the SampleName in
  the same file is looked up as a second identifier and used only to break an InChIKey tie.

SMILES are converted to standard InChIKeys with RDKit and matched exactly against PubChem
CID-InChI-Key. A lookup with more than one candidate is kept only if a second source identifier
(the S2 name) selects exactly one of them; otherwise cid is null. No CID is chosen by hand.
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files


def main():
    s7 = pd.read_csv(HERE / "Data_S7.csv", dtype=str)
    s2 = pd.read_csv(HERE / "Data_S2.csv", dtype=str)[["SMILES", "SampleName"]].drop_duplicates()
    smiles = sorted(set(s7["SMILES"].str.strip()) | set(s2["SMILES"].str.strip()))
    names = sorted(set(s2["SampleName"].str.strip()))
    s2_name = dict(zip(s2["SMILES"].str.strip(), s2["SampleName"].str.strip()))

    hits = pubchem_bulk.resolve(names=names, smiles=smiles)
    lookups = {}
    for smi in smiles:
        h = hits.get(smi, {"cids": [], "via": "smiles_unparseable"})
        cands = list(h["cids"])
        cid = cands[0] if len(cands) == 1 else None
        rec = {"cid": cid, "via": "smiles", "candidates": cands}
        if "inchikey" in h:
            rec["inchikey"] = h["inchikey"]
        if len(cands) > 1 and smi in s2_name:
            name_cands = hits.get(s2_name[smi], {}).get("cids", [])
            both = sorted(set(cands) & set(name_cands))
            rec["second_identifier"] = {"name": s2_name[smi], "candidates": name_cands}
            if len(both) == 1:
                rec["cid"] = both[0]
                rec["via"] = "smiles+name"
        if h.get("via") == "smiles_unparseable":
            rec["note"] = "RDKit could not parse the source SMILES"
        lookups[smi] = rec
    # Names are recorded for transparency (second identifier only, never a primary lookup).
    name_lookups = {n: {"candidates": hits.get(n, {}).get("cids", [])} for n in names}

    cids = sorted({r["cid"] for r in lookups.values() if r["cid"] is not None})
    props = pubchem_bulk.cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "name_lookups_second_identifier": name_lookups,
        "properties": {str(c): props[c] for c in cids if c in props},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    n_ok = sum(r["cid"] is not None for r in lookups.values())
    print(f"{len(smiles)} SMILES, {n_ok} resolved, {len(cids)} unique CIDs, {len(props)} with properties")


if __name__ == "__main__":
    main()
