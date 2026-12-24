#!/usr/bin/env python
"""Build cids_cache.json for pashkovski_2020 with the offline PubChem bulk resolver.

The source (odor_sets_with_cids.csv from the authors' code repository) gives a PubChem CID for
every odorant, so the primary lookup is `via = "source_cid"`. As an independent check, every
odor name from the source is also resolved against PubChem synonyms (hyphens in the source
names are word separators, e.g. "4-methyl-thio-butanol"; we try the name as given and with
hyphens between alphabetic words replaced by spaces). The name check is recorded under
`name_check`.

Rule (STANDARDS.md §5, never guess): if the source name matches PubChem synonyms but none of
the matched CIDs is the source CID, the source's two identifiers conflict and the stimulus is
left unresolved (cid = null, both candidates recorded). A name with no synonym hit cannot confirm
or contradict the source CID, which is then kept (each such case was checked by hand against
the PubChem record's name/IUPAC name; see qc_report.json).

Run once (needs $PUBCHEM_BULK_DIR with the bulk files; ~minutes):
    PUBCHEM_BULK_DIR=~/pubchem python build_cids_cache.py
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files


def name_variants(name):
    v = [name]
    # "methyl-2-furoate" -> "methyl 2-furoate"; "ethyl acetate" stays; keep locants attached
    alt = re.sub(r"(?<=[a-zA-Z])-(?=[a-zA-Z])", " ", name)
    alt = re.sub(r"(?<=[a-zA-Z])-(?=\d)", " ", alt)
    if alt != name:
        v.append(alt)
    alt2 = alt.replace(" ", "")  # "4-methyl thio butanol" -> "4-methylthiobutanol"
    if alt2 not in v:
        v.append(alt2)
    return v


def main():
    src = pd.read_csv(HERE / "odor_sets_with_cids.csv", index_col=0)
    odors = src[["cid", "odor"]].drop_duplicates().sort_values("cid")
    assert odors["cid"].is_unique, "a CID maps to two different names in the source"
    cids = sorted(int(c) for c in odors["cid"])

    variants = {o: name_variants(o) for o in odors["odor"]}
    hits = resolve(names=sorted({x for v in variants.values() for x in v}))
    props = cids_to_properties(cids)
    # properties are only kept for CIDs that end up used (no unused CIDs, STANDARDS §5)

    lookups = {}
    for cid, odor in zip(odors["cid"].astype(int), odors["odor"]):
        checks = {x: hits.get(x, {}).get("cids", []) for x in variants[odor]}
        matched = sorted({c for cs in checks.values() for c in cs})
        conflict = bool(matched) and cid not in matched
        ok = cid in props and not conflict
        lookups[str(cid)] = {
            "cid": cid if ok else None,
            "via": "source_cid",
            "candidates": sorted({cid} | set(matched)) if conflict else ([cid] if cid in props else []),
            "conflict": conflict,
            "source_name": odor,
            "name_check": {
                "queries": checks,
                "agrees": cid in matched,
            },
        }
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in sorted(props)
                       if lookups[str(c)]["cid"] is not None},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    bad = [k for k, v in lookups.items() if not v["name_check"]["agrees"]]
    conf = [k for k, v in lookups.items() if v["conflict"]]
    print(f"{len(lookups)} source CIDs, {len(props)} with PubChem properties; "
          f"name check without agreement for {len(bad)}: {bad}; conflicts (unresolved): {conf}")


if __name__ == "__main__":
    main()
