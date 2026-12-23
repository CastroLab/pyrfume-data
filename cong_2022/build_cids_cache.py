#!/usr/bin/env python
"""Build cids_cache.json for cong_2022 with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

The source identifies every odorant by its PubChem CID (SI2 sheet C "PubChem CID"; SI2 sheet A and
SI3 sheet C use the CID as the odorant key). STANDARDS §5: the source CID is taken as given
(via = "source_cid") if PubChem has that record; it is never replaced. As a QC cross-check the
CAS number and SMILES the source lists (SI2 sheet C) are resolved too, and their candidate CIDs
are recorded under "cas_candidates" / "smiles_candidates" with a per-odorant agreement flag.
Source CIDs whose sheet-C name names another compound were reviewed by hand (main.py
CID_NAME_CONFLICT_CONFIRMED / CID_REJECTED): kept when a second source identifier confirms them,
else set null.
13 CIDs used in SI2 sheet A have no row in sheet C (no name/CAS/SMILES): source CID only.

Needs the SI files downloaded by main.py ($CONG_2022_DIR). One resolve() and one
cids_to_properties() call (both file-locked and slow; shared between agents).

Run:  PUBCHEM_BULK_DIR=/home/user/pubchem python3 cong_2022/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

sys.path.insert(0, str(HERE))
import main as M  # noqa: E402

PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files


def main():
    raw = M.fetch_raw()
    od = M.read_odorants(raw["oc1c01495_si_002.xlsx"])
    train, _ = M.read_training(raw["oc1c01495_si_002.xlsx"])
    test, panel = M.read_test(raw["oc1c01495_si_003.xlsx"])
    cids = sorted(set(od["CID"]) | set(train["CID"]) | set(panel["CID"]))

    cas = sorted({c for c in od["CAS"] if c})
    smiles = sorted({s for s in od["source_smiles"] if s})
    res = resolve(cas=cas, smiles=smiles)  # the single resolve call for this archive
    props = cids_to_properties(cids)       # the single properties call for this archive
    props = {c: v for c, v in props.items() if c not in M.CID_REJECTED}

    by_cid = {int(r.CID): r for r in od.itertuples()}
    lookups = {}
    for c in cids:
        r = by_cid.get(c)
        ent = {"cid": c if c in props else None, "via": "source_cid", "candidates": [c]}
        if r is not None:
            ent["source_name"] = r.name
            if r.CAS:
                ent["cas"] = r.CAS
                ent["cas_candidates"] = res.get(r.CAS, {}).get("cids", [])
            if r.source_smiles:
                ent["smiles"] = r.source_smiles
                ent["smiles_candidates"] = res.get(r.source_smiles, {}).get("cids", [])
            checks = [c in ent[k] for k in ("cas_candidates", "smiles_candidates") if ent.get(k)]
            ent["crosscheck"] = ("agree" if checks and all(checks) else
                                 "partial" if any(checks) else
                                 "no_hit" if not any(ent.get(k) for k in ("cas_candidates", "smiles_candidates"))
                                 else "disagree")
        else:
            ent["crosscheck"] = "no_source_identifier"
        if c not in props:
            ent["note"] = "source CID not found in PubChem bulk files"
        if c in M.CID_REJECTED:  # reviewed conflict, see main.py
            ent["cid"] = None
            ent["note"] = M.CID_REJECTED[c]
        elif c in M.CID_NAME_CONFLICT_CONFIRMED:
            ent["note"] = M.CID_NAME_CONFLICT_CONFIRMED[c]
        lookups[str(c)] = ent

    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": PUBCHEM_SNAPSHOT,
             "lookups": lookups,
             "properties": {str(c): props[c] for c in sorted(props)}}
    M.CACHE.write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    from collections import Counter
    print(len(cids), "CIDs;", len(props), "with properties;",
          Counter(e["crosscheck"] for e in lookups.values()))


if __name__ == "__main__":
    main()
