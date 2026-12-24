#!/usr/bin/env python
"""Build cids_cache.json for si_2019 with the offline PubChem bulk resolver.

Run from the repository root:  PUBCHEM_BULK_DIR=~/pubchem python si_2019/build_cids_cache.py
Lookup policy (STANDARDS.md §5): CAS from the paper's Key Resources Table first; if the CAS
matches several CIDs, the source name must select exactly one of them; if the CAS matches
nothing, the source name is used only when it matches exactly one CID. Never hand-pick.
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))

from pubchem_bulk import cids_to_properties, resolve  # noqa: E402
from main import ODORANTS  # noqa: E402

CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")
PUBCHEM_SNAPSHOT = "2026-12-23"

# Corrected CAS numbers (see main.ODORANTS) need independent confirmation from the paper's own
# name for the odorant. The paper names "(1R)-(-)-myrtenal". In PubChem the synonym
# "(1R)-(-)-Myrtenal" is (mis)attached to the stereo-unspecified record (CID 61130, whose synonyms
# also include "(+)-Myrtenal", "(1S)-Myrtenal" and "(+/-)-MYRTENAL"), so the full name cannot
# discriminate. The rotation sign "(-)-myrtenal" plus the (1R) descriptor in the IUPAC name are
# used instead; the corrected CAS is accepted only if all three agree on one CID.
CORRECTED_CAS_CONFIRM = {"18486-69-6": {"names": ["(-)-myrtenal"], "iupac_prefix": "(1R"}}  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR


def cas_valid(cas):
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    return sum(int(d) * (i + 1) for i, d in enumerate(reversed(body))) % 10 == check


def main():
    cas_list = [o[2] for o in ODORANTS]
    name_list = sorted({o[0] for o in ODORANTS} | {o[1] for o in ODORANTS})
    fallback_cas = sorted({k for o in ODORANTS for k in o[3][1:] if CAS_RE.match(k)})
    confirm_names = sorted({x for v in CORRECTED_CAS_CONFIRM.values() for x in v["names"]})
    hits = resolve(names=name_list + confirm_names, cas=cas_list + fallback_cas)
    norm = {" ".join(str(q).strip().lower().split()): v for q, v in hits.items()}

    def get(q):  # resolve() keys results by one original spelling per case-normalised query
        return (hits.get(q) or norm[" ".join(q.strip().lower().split())])["cids"]

    lookups = {}
    for src_name, paper_name, cas, keys in ODORANTS:
        c = get(cas)
        n = sorted(set(get(src_name)) | set(get(paper_name)))
        entry = {"candidates": c, "via": "cas", "cas_check_digit_valid": cas_valid(cas)}
        if len(c) == 1:
            entry["cid"] = c[0]
        elif len(c) > 1:
            pick = [x for x in c if x in n]
            entry["cid"] = pick[0] if len(pick) == 1 else None
            entry["via"] = "cas+name"
            entry["confirming_name_candidates"] = n
        else:
            entry["cid"] = None
        lookups[cas] = entry
        for k in keys[1:]:  # fallbacks named explicitly in main.ODORANTS
            nk = get(k)
            if CAS_RE.match(k):
                # corrected CAS: valid check digit, single CID, confirmed by a name taken from
                # the paper (CORRECTED_CAS_CONFIRM) and by the stereodescriptor the paper states.
                conf = CORRECTED_CAS_CONFIRM[k]
                cn = sorted({x for nm in conf["names"] for x in get(nm)})
                ok = cas_valid(k) and len(nk) == 1 and nk[0] in cn
                if ok:
                    iupac = cids_to_properties(nk)[nk[0]]["IUPACName"]
                    ok = iupac.startswith(conf["iupac_prefix"])
                lookups[k] = {"cid": nk[0] if ok else None, "via": "cas_corrected+name", "candidates": nk,
                              "cas_check_digit_valid": cas_valid(k), "confirming_names": conf["names"],
                              "confirming_name_candidates": cn, "required_iupac_prefix": conf["iupac_prefix"]}
            else:
                lookups[k] = {"cid": nk[0] if len(nk) == 1 else None, "via": "name", "candidates": nk}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(cids)
    out = {"resolver": "pubchem_bulk", "pubchem_snapshot": PUBCHEM_SNAPSHOT,
           "lookups": dict(sorted(lookups.items())),
           "properties": {str(c): props[c] for c in cids}}
    (HERE / "cids_cache.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
    for k, v in sorted(lookups.items()):
        print(k, v)


if __name__ == "__main__":
    main()
