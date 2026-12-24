#!/usr/bin/env python
"""Build cids_cache.json for zhao_2023 with the offline PubChem bulk resolver.

The source (UCI #1081 gsalc.csv gas labels, and the UCI page "Class Labels" text) identifies the six
analytes by name only. Each gas label from gsalc.csv is resolved against PubChem filtered synonyms;
a CID is accepted only if the lookup is unambiguous (exactly one CID). The file label "hexane" is
written "n-hexane" on the UCI page; both spellings are looked up and must agree. CAS numbers are
*curator-supplied* cross-checks (not in the source), recorded under "cas_crosscheck"; they never
select a CID, they only confirm it.

Usage: PUBCHEM_BULK_DIR=~/pubchem python zhao_2023/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

# gsalc.csv gas label -> curator CAS used only as a cross-check.
NAMES = {
    "ethanol": "64-17-5",
    "acetone": "67-64-1",
    "toluene": "108-88-3",
    "ethyl acetate": "141-78-6",
    "isopropanol": "67-63-0",
    "hexane": "110-54-3",
}
# Alternative spelling used on the UCI page (Class Labels: "... isopropanol, and n-hexane").
ALIASES = {"hexane": "n-hexane"}
SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR


def main():
    hits = resolve(names=list(NAMES) + list(ALIASES.values()), cas=list(NAMES.values()))
    lookups, crosscheck = {}, {}
    for name, cas in NAMES.items():
        h = hits[name]
        cid = h["cids"][0] if len(h["cids"]) == 1 else None
        lookups[name] = {"cid": cid, "via": "name", "candidates": h["cids"]}
        if name in ALIASES:
            alias = ALIASES[name]
            a = hits[alias]["cids"]
            lookups[alias] = {"cid": a[0] if len(a) == 1 else None, "via": "name", "candidates": a}
            if lookups[alias]["cid"] != cid:
                print(f"WARNING: {name!r} and {alias!r} disagree: {h['cids']} vs {a}; leaving unresolved")
                lookups[name]["cid"] = None
                cid = None
        c = hits[cas]["cids"]
        crosscheck[name] = {"cas": cas, "candidates": c, "agrees": cid is not None and c == [cid]}
        if not crosscheck[name]["agrees"]:
            print(f"WARNING: CAS cross-check disagrees for {name}: name->{h['cids']} cas->{c}")
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": lookups,
        "cas_crosscheck": crosscheck,
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(cache, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
