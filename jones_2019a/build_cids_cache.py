#!/usr/bin/env python
"""Build cids_cache.json for jones_2019a with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

Identifiers given by the source: odorant names (all), parenthetical synonyms inside some names,
and CAS numbers for 86 odorants + 2 essential oils (OdorantDilutionGuide.xlsx; 20171018_Odorant_list-cdm.xlsx
column 'Actual'). No SMILES/InChIKey are given.

Decision rule per odorant (STANDARDS §5: prefer CAS; never choose among candidates):
  * cas_cids  = synonym hits of the source CAS.
  * name_cids = union of the synonym hits of every spelling in main.query_names() (source name,
    the source's own parenthetical synonyms, spelling fixes). Spellings that disagree make the
    lookup ambiguous (e.g. 'Dihydro Myrcenol' -> 87671 but 'dihydromyrcenol' -> 29096).
  * CAS gives exactly one CID:
        - no name hit, or a name hit with the same connectivity (InChIKey first block)  -> CAS CID
        - name hits only with a different connectivity                                 -> null (conflict)
  * CAS gives several CIDs: accept the single one also hit by the name, else null.
  * no CAS (or CAS without hits): accept the name CID if exactly one. If several, they all share
    one connectivity, the source name carries a chirality descriptor ((+), (-), (R), (S), D-, L-)
    and exactly one candidate is stereo-defined (has '@' in its SMILES) -> that one (the
    descriptor is the second source identifier). Otherwise null.
  * A chirality descriptor in the source name with a stereo-undefined CID -> null.
Mixture CAS numbers (essential oils) are never looked up; mixtures/controls get no CID (main.py).

Run (from the repository root):
    PUBCHEM_BULK_DIR=/home/user/pubchem python3 jones_2019a/build_cids_cache.py --raw-dir DIR
"""
import argparse
import json
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402
import main as M  # noqa: E402

import pandas as pd  # noqa: E402

CHIRAL_RE = re.compile(r"^\((?:\+|-|R|S)\)|^\((?:R|S)\)-\([+-]\)|^[DL]-")
PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR


def norm(x):
    return " ".join(str(x).strip().lower().split())


def connectivity(smiles):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles)
    return Chem.MolToInchiKey(m).split("-")[0] if m is not None else None


def main():
    ap = argparse.ArgumentParser()
    default = Path(os.environ.get("PYRFUME_BUILD_DIR", Path.home() / ".cache" / "pyrfume-data")) / HERE.name / "raw"
    ap.add_argument("--raw-dir", type=Path, default=default, help="raw files, as main.py (outside the repo)")
    args = ap.parse_args()
    paths = M.fetch_raw(args.raw_dir.expanduser().resolve())
    edger = pd.read_csv(paths["EdgeROutput_AllConditions.csv"])
    inter = pd.read_csv(paths["AllInteractionData.csv"])
    stim = sorted({M.clean_name(s) for s in set(edger["Odorant"]) | set(inter["Odorant"])})
    odorants = [s for s in stim if s not in M.CONTROLS and s not in M.MIXTURES]
    cas = {k: v for k, v in M.odorant_cas(paths).items() if v not in M.MIXTURE_CAS}

    queries = {s: M.query_names(s) for s in odorants}
    all_names = sorted({q for qs in queries.values() for q in qs})
    all_cas = sorted({cas[s] for s in odorants if s in cas})
    res = resolve(names=all_names, cas=all_cas)  # the single resolve call for this archive
    res = {norm(k): v for k, v in res.items()}

    pending = {}
    for s in odorants:
        hit_by = {q: res.get(norm(q), {}).get("cids", []) for q in queries[s]}
        hit_by = {q: h for q, h in hit_by.items() if h}
        name_cids = sorted({x for h in hit_by.values() for x in h})
        name_q = " | ".join(f"{q} -> {h}" for q, h in hit_by.items()) or None
        c = cas.get(s)
        cas_cids = res.get(norm(c), {}).get("cids", []) if c else []
        pending[s] = dict(names_tried=queries[s], name_query=name_q, name_candidates=name_cids,
                          cas=c, cas_candidates=cas_cids)

    all_cids = sorted({x for p in pending.values() for x in p["name_candidates"] + p["cas_candidates"]})
    props_all = cids_to_properties(all_cids)  # the single properties call for this archive
    props_all = {int(k): v for k, v in props_all.items()}
    smiles = {k: v["IsomericSMILES"] for k, v in props_all.items() if v.get("IsomericSMILES")}
    conn = {k: connectivity(v) for k, v in smiles.items()}

    lookups = {}
    for s, p in pending.items():
        ncids, ccids = p["name_candidates"], p["cas_candidates"]
        cid, via, note = None, None, ""
        if len(ccids) == 1:
            c0 = ccids[0]
            same = [x for x in ncids if conn.get(x) == conn.get(c0)]
            if not ncids or same:
                cid, via = c0, "cas"
                if ncids and c0 not in ncids:
                    note = f"name '{p['name_query']}' gives {ncids}; CAS gives {c0} (same connectivity); CAS used"
                elif ncids:
                    via = "cas+name"
                other = [x for x in ncids if conn.get(x) != conn.get(c0)]
                if other:
                    note = (f"CAS gives {c0}; name spellings also hit {other} (different structure): "
                            f"{p['name_query']}; CAS and the agreeing spelling used")
            else:
                note = (f"conflict: CAS {p['cas']} gives {c0} but name '{p['name_query']}' gives {ncids} "
                        "(different structure); unresolved")
        elif len(ccids) > 1:
            both = sorted(set(ccids) & set(ncids))
            if len(both) == 1:
                cid, via = both[0], "cas+name"
                note = f"CAS {p['cas']} ambiguous {ccids}; name '{p['name_query']}' selects {both[0]}"
            else:
                note = f"CAS {p['cas']} ambiguous {ccids}; name hits {ncids}; unresolved"
        else:
            if p["cas"]:
                note = f"CAS {p['cas']} not found in PubChem synonyms; "
            chiral = bool(CHIRAL_RE.search(s))
            stereo = [x for x in ncids if "@" in smiles.get(x, "")]
            if len(ncids) == 1:
                cid, via = ncids[0], "name"
            elif (len(ncids) > 1 and chiral and len(stereo) == 1
                  and len({conn.get(x) for x in ncids}) == 1 and None not in {conn.get(x) for x in ncids}):
                cid, via = stereo[0], "name+stereo_descriptor"
                note = f"name hits {ncids} ({p['name_query']}) share one structure; source descriptor selects stereo-defined {cid}"
            elif len(ncids) > 1:
                note += f"name ambiguous {ncids} ({p['name_query']}); unresolved"
            else:
                note += "no PubChem synonym match; unresolved"
            if cid and chiral and "@" not in smiles.get(cid, ""):
                note = f"source name has a chirality descriptor but {cid} is stereo-undefined; unresolved"
                cid, via = None, None
        lookups[s] = {"cid": cid, "via": via, "candidates": sorted(set(ncids) | set(ccids)), **p}
        if note:
            lookups[s]["note"] = note.strip("; ")

    used = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    properties = {str(c): props_all[c] for c in used}
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": PUBCHEM_SNAPSHOT,
             "lookups": dict(sorted(lookups.items())), "properties": properties}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    n = sum(1 for v in lookups.values() if v["cid"])
    print(f"{len(lookups)} odorants, {n} resolved, {len(used)} unique CIDs")


if __name__ == "__main__":
    main()
