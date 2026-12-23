#!/usr/bin/env python
"""Build cids_cache.json for shukla_2023 (iOBPdb) with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files and RDKit):
    PUBCHEM_BULK_DIR=~/pubchem python shukla_2023/build_cids_cache.py

It looks up every CAS number and every SMILES given in Compound_info.csv in ONE `resolve` call,
then fetches properties of every candidate CID in ONE `cids_to_properties` call. For each
candidate CID it also records the InChIKey computed (RDKit) from PubChem's SMILES, so that
main.py can check CAS hits against the source SMILES without RDKit or network.

No CID is chosen here: lookups record all candidates; main.py applies the documented rule.
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

sys.path.insert(0, str(HERE))
from main import clean_cas  # noqa: E402  (same CAS normalisation as the workflow)

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used


def main():
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")

    info = pd.read_csv(HERE / "raw" / "Compound_info.csv", dtype=str, keep_default_na=False)
    cas = sorted({c for c in (clean_cas(x) for x in info["CAS-number"]) if c})
    smiles = sorted({s.strip() for s in info["Smiles"] if s.strip()})

    hits = resolve(cas=cas, smiles=smiles)

    cand = set()
    for h in hits.values():
        cand.update(h["cids"])
    props = cids_to_properties(sorted(cand))

    def key(smi):
        m = Chem.MolFromSmiles(smi)
        return Chem.MolToInchiKey(m) if m is not None else None

    cid_key = {str(c): key(p["IsomericSMILES"]) for c, p in props.items()}

    lookups = {}
    for c in cas:
        h = hits.get(c, {"cids": []})
        lookups[c] = {
            "cid": h["cids"][0] if len(h["cids"]) == 1 else None,
            "via": "cas",
            "candidates": h["cids"],
            "candidate_inchikeys": {str(x): cid_key.get(str(x)) for x in h["cids"]},
        }
    for s in smiles:
        h = hits.get(s, {"cids": []})
        lookups[s] = {
            "cid": h["cids"][0] if len(h["cids"]) == 1 else None,
            "via": "smiles",
            "inchikey": h.get("inchikey"),
            "candidates": h["cids"],
        }

    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(c): props[c] for c in sorted(props)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
