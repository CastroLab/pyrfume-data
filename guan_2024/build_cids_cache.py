#!/usr/bin/env python
"""Build cids_cache.json for guan_2024 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once, after main.py has downloaded the raw file (needs $PUBCHEM_BULK_DIR with the md5-verified
PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python guan_2024/build_cids_cache.py "RAW_DIR/Datasets S1-S7.xlsx"
main.py then builds molecules.csv from the cache alone (no network, no resolver).

Identifiers given by the source (Datasets S1): a CAS number and a name per odorant. Rule (STANDARDS §5,
CAS preferred): the CAS number is looked up as an exact PubChem synonym (one batched resolve call).
A single CAS hit is accepted. Several CAS hits are resolved only if exactly one of them is also an
exact synonym match of the name (or of the common name in brackets); otherwise unresolved. Never guess.
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
import pubchem_bulk  # noqa: E402
from main import GROUP_TO_S1, MALTOL, UNRESOLVED_GROUPS, load  # noqa: E402


# Source CAS contradicts the source name: left unresolved (STANDARDS §5, never guess).
CONFLICTS = {
    "99-83-2": "CAS 99-83-2 is alpha-phellandrene (CID 7460) but the name is (R/S)-beta-phellandrene "
               "(CID 11142 by name/CAS 555-10-2): conflict, unresolved",
    "5989-27-5": "CAS 5989-27-5 is (R)-(+)-limonene (CID 440917) but the name is '(R/S)-limonene, sum of "
                 "isomers' (racemate: CID 22311, CAS 138-86-3): stereo conflict, unresolved",
}


def name_variants(n):
    out = {n}
    out |= set(re.findall(r"\(([^()]*[a-zA-Z]{3,}[^()]*)\)\s*(?:,\s*sum of isomers)?$", n))  # bracketed common name
    out.add(re.sub(r",\s*sum of isomers$", "", n))
    return {v.strip() for v in out if v.strip()}


def main():
    s1, s2, s3, s4, _ = load(sys.argv[1])
    used = sorted({GROUP_TO_S1.get(g, g) for g in set(s4["group"]) - UNRESOLVED_GROUPS} | {MALTOL})
    cas = {n: s1[n][0] for n in used}
    names = {n: name_variants(n) for n in used}
    all_names = sorted({v for vs in names.values() for v in vs})
    hits = pubchem_bulk.resolve(names=all_names, cas=sorted(set(cas.values())))  # ONE batched call
    norm = {pubchem_bulk._norm_name(k): v for k, v in hits.items()}
    lookups, chosen = {}, set()
    for n in used:
        c = cas[n]
        cas_c = sorted(norm.get(pubchem_bulk._norm_name(c), hits.get(c, {"cids": []}))["cids"])
        name_c = sorted({x for v in names[n] for x in norm.get(pubchem_bulk._norm_name(v), {"cids": []})["cids"]})
        if c in CONFLICTS:
            cid, note = None, CONFLICTS[c]
        elif len(cas_c) == 1:
            cid, note = cas_c[0], "CAS: single PubChem match" + (" (name agrees)" if cas_c[0] in name_c else
                                                                   (" (name has no match)" if not name_c else
                                                                    " (name points elsewhere)"))
        elif len(cas_c) > 1 and len(set(cas_c) & set(name_c)) == 1:
            cid, note = (set(cas_c) & set(name_c)).pop(), "CAS ambiguous; the one CAS candidate the name confirms"
        elif not cas_c and len(name_c) == 1:
            cid, note = name_c[0], "CAS has no PubChem match; single exact name match"
        else:
            cid, note = None, "unresolved (no unique CAS/name match)"
        lookups[c] = {"cid": cid, "via": "cas", "name": n, "cas_candidates": cas_c, "name_candidates": name_c,
                      "note": note}
        if cid is not None:
            chosen.add(cid)
    props = pubchem_bulk.cids_to_properties(sorted(chosen))  # ONE properties call
    for v in lookups.values():
        if v["cid"] is not None and v["cid"] not in props:
            v["note"] += "; CID missing from properties -> unresolved"
            v["cid"] = None
    snap = (Path(pubchem_bulk.BULK_DIR) / "snapshot_date").read_text().strip()[:10] \
        if hasattr(pubchem_bulk, "BULK_DIR") else None
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": snap or "2026-12-23", "lookups": lookups,
             "properties": {str(k): props[k] for k in sorted(props)}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    from collections import Counter
    print(Counter(v["note"] for v in lookups.values()))
    for k, v in lookups.items():
        if v["cid"] is None or "agrees" not in v["note"]:
            print(k, v)


if __name__ == "__main__":
    main()
