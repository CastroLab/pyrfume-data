#!/usr/bin/env python
"""Build cids_cache.json for sagar_2023 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once, after main.py has downloaded the raw files (needs $PUBCHEM_BULK_DIR with the
md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python sagar_2023/build_cids_cache.py RAW_DIR/odor_names.xlsx
main.py then builds molecules.csv from the cache alone (no network, no resolver).

Identifiers given by the source (Data/Behavioral/odor_names.xlsx, sheets S1-S3): a PubChem CID
and an odour name per stimulus. Rule (STANDARDS.md §5):
  * the name is looked up as an exact PubChem synonym (one batched resolve call);
  * the source CID is accepted when the name lookup confirms it (the CID is among the name's
    candidates), or when the name has no PubChem synonym match and the CID exists in PubChem;
  * if the name resolves only to other CIDs, the stimulus stays unresolved (cid null). Never guess.
"""
import json
import os
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402


def source_identifiers(xlsx):
    rows = {}
    for sheet, df in pd.read_excel(xlsx, sheet_name=None).items():
        df = df.rename(columns={"CID_NEMO": "CID"})
        for cid, name in zip(df["CID"], df["Odor"]):
            rows.setdefault(int(cid), set()).add(str(name).strip())
    return rows


def main():
    src = source_identifiers(sys.argv[1])
    names = sorted({n for ns in src.values() for n in ns})
    hits = pubchem_bulk.resolve(names=names)  # ONE batched resolve call
    # resolve() matches case-insensitively and returns one key per normalised name
    hits = {pubchem_bulk._norm_name(k): v for k, v in hits.items()}
    hits = {n: hits[pubchem_bulk._norm_name(n)] for n in names}
    cand = sorted({c for n in names for c in hits[n]["cids"]} | set(src))
    props = pubchem_bulk.cids_to_properties(cand)  # ONE properties call
    lookups, chosen = {}, set()
    for scid, ns in sorted(src.items()):
        name_cands = sorted({c for n in ns for c in hits[n]["cids"]})
        exists = scid in props
        if exists and scid in name_cands:
            cid, note = scid, "source CID confirmed by exact name match"
        elif exists and not name_cands:
            cid, note = scid, "name has no exact PubChem synonym match; source CID exists in PubChem"
        elif not exists:
            cid, note = None, "source CID not in PubChem snapshot"
        else:
            cid, note = None, "name resolves only to other CIDs: conflict, unresolved"
        lookups[str(scid)] = {"cid": cid, "via": "source_cid", "names": sorted(ns),
                              "candidates": name_cands, "note": note}
        if cid is not None:
            chosen.add(cid)
    snapshot = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "snapshot_date"
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot.read_text().strip()[:10],
        "lookups": lookups,
        "properties": {str(k): props[k] for k in sorted(chosen)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    from collections import Counter
    print(Counter(v["note"] for v in lookups.values()))
    for k, v in lookups.items():
        if v["cid"] is None or "confirmed" not in v["note"]:
            print(k, v)


if __name__ == "__main__":
    main()
