#!/usr/bin/env python
"""Build cids_cache.json for hou_2026 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once (needs $PUBCHEM_BULK_DIR with the md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python hou_2026/build_cids_cache.py
main.py then builds molecules.csv from the cache alone (no network).

Resolution rule (STANDARDS.md §5, never guess):
  1. CAS (exact PubChem synonym match). Unique hit -> accepted, if its structure agrees with the
     source SMILES (InChIKey connectivity block, first 14 characters); disagreement -> null.
  2. CAS ambiguous -> the single CAS candidate that is also an exact hit for the source compound
     name and agrees with the source SMILES connectivity (the name can carry stereo, e.g. "(E)-",
     that the source SMILES lacks); else the single CAS candidate that is also a hit for the source
     SMILES (SMILES -> InChIKey exact match). Either way a second source identifier confirms it; else null.
  3. CAS not found -> source SMILES (InChIKey exact match), if unique; else null.
  Every lookup and its candidates are recorded.
"""
import json
import os
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")


def conn_block(smiles):
    m = Chem.MolFromSmiles(str(smiles))
    return Chem.MolToInchiKey(m)[:14] if m is not None else None


def main():
    raw = pd.read_csv(HERE / "raw" / "Table_S2_external_validation.csv", encoding="utf-8-sig")
    cas = [c.strip() for c in raw["CAS_number"]]
    smi = [s.strip() for s in raw["Canonical_SMILES"]]
    names = [n.strip() for n in raw["Compound_name"]]
    hits = pubchem_bulk.resolve(names=names, cas=cas, smiles=smi)  # ONE batched resolve call

    # all candidate CIDs, for structure cross-checks, in ONE properties call
    cand = sorted({c for h in hits.values() for c in h["cids"]})
    props = pubchem_bulk.cids_to_properties(cand)

    lookups, chosen = {}, set()
    for c, s, n in zip(cas, smi, names):
        hc, hs = hits.get(c, {"cids": []}), hits.get(s, {"cids": []})
        hn = hits.get(n, {"cids": []})
        src_block = conn_block(s)
        cid, via, note = None, None, ""
        if len(hc["cids"]) == 1:
            k = hc["cids"][0]
            if k in props and conn_block(props[k]["IsomericSMILES"]) == src_block:
                cid, via = k, "cas"
            else:
                via, note = "cas", "CAS hit disagrees with source SMILES structure; left unresolved"
        elif len(hc["cids"]) > 1:
            by_name = [k for k in sorted(set(hc["cids"]) & set(hn["cids"]))
                       if k in props and conn_block(props[k]["IsomericSMILES"]) == src_block]
            both = sorted(set(hc["cids"]) & set(hs["cids"]))
            if len(by_name) == 1:
                cid, via, note = by_name[0], "cas+name", "CAS ambiguous; confirmed by source name (structure agrees with source SMILES)"
            elif len(both) == 1:
                cid, via, note = both[0], "cas+smiles", "CAS ambiguous; confirmed by source SMILES"
            else:
                via, note = "cas", "CAS ambiguous and not disambiguated by source SMILES"
        elif len(hs["cids"]) == 1:
            cid, via, note = hs["cids"][0], "smiles", "CAS not found in PubChem synonyms"
        else:
            via, note = "smiles", "CAS not found; SMILES lookup " + ("ambiguous" if hs["cids"] else "failed")
        lookups[c] = {"cid": cid, "via": via, "candidates": hc["cids"],
                      "smiles": s, "smiles_candidates": hs["cids"], "note": note}
        if cid is not None:
            chosen.add(cid)

    snapshot = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "snapshot_date"
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot.read_text().strip()[:10],
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(k): props[k] for k in sorted(chosen)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    n_ok = sum(v["cid"] is not None for v in lookups.values())
    print(f"{n_ok}/{len(lookups)} resolved")


if __name__ == "__main__":
    main()
