#!/usr/bin/env python
"""Build cids_cache.json for fryer_2024 with the offline PubChem bulk resolver.

Run from the repository root with PUBCHEM_BULK_DIR set:
    python fryer_2024/build_cids_cache.py

Identifiers come from S1 Table (CAS registry number + common name used in the study).
Rule (STANDARDS §5): the CAS is the primary identifier.
  - CAS matches exactly one CID                      -> that CID.
  - CAS matches several CIDs                         -> accepted only if exactly one of them is also
                                                        matched by the S1 Table name; else null.
  - CAS matches nothing                              -> null (unresolved; the name alone is not used).
Cross-check with the name: when the S1 Table name matches PubChem CIDs and the CAS CID is not
among them, the CAS CID is kept only if its parent structure (largest fragment, stereo removed)
equals that of one of the name CIDs (salt / stereo-unspecified forms of the same compound, e.g.
agmatine sulfate). Otherwise the CAS and the name name different compounds, and the CID is null
(e.g. S1 Table lists L-Mimosine with CAS 16409-43-1, which PubChem gives as rose oxide).
Water (no CAS) is not a molecule stimulus here.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
import pubchem_bulk  # noqa: E402
from rdkit import Chem  # noqa: E402
from main import parse_s1  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used


def parent(smiles):
    """Largest fragment, canonical SMILES without stereo: compares constitution only."""
    m = Chem.MolFromSmiles(smiles)
    frags = sorted(Chem.GetMolFrags(m, asMols=True), key=lambda f: f.GetNumHeavyAtoms(), reverse=True)
    return Chem.MolToSmiles(frags[0], isomericSmiles=False)


def main():
    s1 = parse_s1()
    s1 = s1[s1["CAS"].notna()]
    cas_list = sorted(set(s1["CAS"]))
    names = sorted(set(s1["name"]))
    hits = pubchem_bulk.resolve(names=names, cas=cas_list)
    lookups = {}
    for cas in cas_list:
        cands = hits[cas]["cids"]
        src_names = sorted(s1.loc[s1["CAS"] == cas, "name"])
        name_cands = sorted({c for n in src_names for c in hits[n]["cids"]})
        if len(cands) == 1:
            cid, via = cands[0], "cas"
        elif len(cands) > 1:
            both = sorted(set(cands) & set(name_cands))
            cid, via = (both[0], "cas+name") if len(both) == 1 else (None, "cas")
        else:
            cid, via = None, "cas"
        lookups[cas] = {"cid": cid, "via": via, "candidates": cands,
                        "names": src_names, "name_candidates": name_cands}
    allc = sorted({c for v in lookups.values() for c in v["candidates"] + v["name_candidates"]})
    props = pubchem_bulk.cids_to_properties(allc)
    for cas, v in lookups.items():
        cid, nc = v["cid"], v["name_candidates"]
        if cid is None or not nc or cid in nc:
            continue
        same = any(parent(props[cid]["IsomericSMILES"]) == parent(props[c]["IsomericSMILES"]) for c in nc)
        v["name_check"] = "same_parent_structure" if same else "conflict"
        if not same:
            v["cid"] = None
        print("REVIEW", cas, v)
    for cas, v in lookups.items():
        if v["cid"] is None:
            print("UNRESOLVED", cas, v)
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": lookups,
        "properties": {str(k): props[k] for k in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(f"{len(cas_list)} CAS, {len(cids)} CIDs, {sum(v['cid'] is None for v in lookups.values())} unresolved")


if __name__ == "__main__":
    main()
