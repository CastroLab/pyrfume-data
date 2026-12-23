#!/usr/bin/env python
"""Build cids_cache.json for munch_2016 (DoOR 2.0) with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=~/pubchem python build_cids_cache.py
main.py then runs offline from the cache.

Identifiers come from DoOR's odor.csv: InChIKey (DoOR's primary key), CAS and DoOR's own CID.
Resolution policy (STANDARDS.md §5: never guess; a lookup is confirmed only by a second source
identifier). K = PubChem CIDs with DoOR's exact InChIKey, c = the CID of DoOR's CAS (if unique),
n = the CID of DoOR's name (if unique), S = DoOR's own CID. skeleton = first InChIKey block
(constitution); a key is stereo-unspecified when its second block is UHFFFAOYSA.
  1. InChIKey candidate x: K[0] if |K| == 1; if |K| > 1, the single member of K equal to S, c or n.
  2. x found and c absent or c == x                 -> x
  3. x found and c != x (InChIKey and CAS disagree):
       n == x -> x;  n == c -> c                     (two source identifiers agree)
       same skeleton, same charge layer, and exactly one of x / c is stereo-unspecified
                                                     -> the stereo-unspecified one (the constitution
                                                        is confirmed by both, the stereo is not)
       otherwise                                     -> null
  4. no x: c with c == n, c == S or skeleton(c) == skeleton(InChIKey) -> c (via "cas");
     no CAS hit at all and skeleton(S) == skeleton(InChIKey)         -> S (via "source_cid");
     otherwise null.
DoOR's InChIKeys are not reliable for stereochemistry (e.g. its "oleic acid" key is elaidic acid,
"E2-hexenyl acetate" is the 2Z isomer), hence the CAS/name cross-check above.
Every overridden or conflicting case is recorded in the lookup's "note".
DoOR's own CID is never used on its own: v2.0.1 carries CIDs that disagree with its InChIKey
(e.g. 3-carene 443156 vs 26049), which upstream later corrected.
"""
import io
import json
import sys
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

ZIP = HERE / "DoOR.data-v2.0.1.zip"
PREFIX = "Dahaniel-DoOR.data-eea72d6/data/"
SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used


def read_odor():
    with zipfile.ZipFile(ZIP) as z:
        txt = z.read(PREFIX + "odor.csv").decode("utf-8")
    odor = pd.read_csv(io.StringIO(txt), sep=";", dtype=str, keep_default_na=False, na_values=["NA"])
    return odor[~odor["InChIKey"].isin(["SFR", "solvent"])]  # pseudo-stimuli, no structure


def skeleton(key):
    return key.split("-")[0] if key else None


def smiles_key(smi):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smi) if smi else None
    return Chem.MolToInchiKey(m) if m is not None else None


def uniq(lst):
    return lst[0] if len(lst) == 1 else None


def stereo_free(key):
    return key is not None and key.split("-")[1] == "UHFFFAOYSA"


def decide(ik, K, C, N, S, keyof):
    """Return (cid, via, note) following the policy in the module docstring."""
    c, n = uniq(C), uniq(N)
    x = None
    if len(K) == 1:
        x = K[0]
    elif len(K) > 1:
        conf = {k for k in K if k in (S, c, n)}
        x = conf.pop() if len(conf) == 1 else None
    multi = f"InChIKey matches {len(K)} CIDs; " if len(K) > 1 else ""
    if x is not None:
        if c is None or c == x:
            return x, "inchikey", (multi + "confirmed by DoOR CID/CAS/name") if multi else ""
        if n == x:
            return x, "inchikey", f"{multi}CAS maps to CID {c}; name confirms InChIKey CID"
        if n == c:
            return c, "cas", f"{multi}InChIKey maps to CID {x}; CAS and name agree on CID {c}"
        kx, kc = keyof.get(x), keyof.get(c)
        if kx and kc and kx.split("-")[0] == kc.split("-")[0] and kx[-1] == kc[-1] \
                and stereo_free(kx) != stereo_free(kc):
            y = x if stereo_free(kx) else c
            return y, ("inchikey" if y == x else "cas"), \
                f"{multi}InChIKey CID {x} and CAS CID {c} differ only in stereo; stereo-unspecified CID {y} used"
        return None, "inchikey", f"{multi}conflict: InChIKey CID {x} vs CAS CID {c} (name: {N})"
    if K:
        if c is not None and c == n:
            return c, "cas", f"{multi}none confirmed; CAS and name agree on CID {c}"
        return None, "inchikey", f"{multi}{K}; no unique confirmation (CAS {C}, name {N}, DoOR CID {S})"
    if c is not None:
        if c in (n, S) or skeleton(keyof.get(c)) == skeleton(ik):
            return c, "cas", "InChIKey not in PubChem; CAS confirmed by DoOR CID, name or skeleton"
        return None, "cas", f"InChIKey not in PubChem; CAS CID {c} unconfirmed"
    if not C and S is not None and skeleton(keyof.get(S)) == skeleton(ik):
        return S, "source_cid", "InChIKey and CAS not in PubChem; DoOR CID matches InChIKey skeleton"
    return None, "inchikey", f"no PubChem match for InChIKey, CAS or confirmed DoOR CID (CAS {C}, name {N})"


def main():
    odor = read_odor()
    rows = []
    for _, r in odor.iterrows():
        cas = r["CAS"].strip() if isinstance(r["CAS"], str) and r["CAS"].strip() else None
        name = r["Name"].strip() if isinstance(r["Name"], str) and r["Name"].strip() else None
        src = int(r["CID"]) if isinstance(r["CID"], str) and r["CID"].strip().isdigit() else None
        rows.append((r["InChIKey"].strip(), cas, name, src))
    # one resolve batch and one properties batch for every identifier
    hits = resolve(names=sorted({n for _, _, n, _ in rows if n}),
                   cas=sorted({c for _, c, _, _ in rows if c}),
                   inchikeys=[k for k, _, _, _ in rows])
    # names and CAS share the synonym table; key the hits per kind via the normalised query
    norm = {" ".join(str(q).strip().lower().split()): v for q, v in hits.items()}

    def get(q):  # resolve() keys results by one original spelling per normalised query
        if not q:
            return []
        v = hits.get(q) or norm.get(" ".join(q.strip().lower().split()), {})
        return v.get("cids", [])
    allc = set()
    for k, c, n, s in rows:
        allc |= set(get(k)) | set(get(c)) | set(get(n)) | ({s} if s else set())
    props = cids_to_properties(allc)
    keyof = {cid: smiles_key(p["IsomericSMILES"]) for cid, p in props.items()}
    lookups = {}
    for k, c, n, s in rows:
        K, C, N = get(k), get(c), get(n)
        S = s if s in props else None
        cid, via, note = decide(k, K, C, N, S, keyof)
        if cid is not None and cid not in props:  # a CID without bulk properties cannot be used
            cid, note = None, f"CID {cid} has no PubChem properties"
        lookups[k] = {"cid": cid, "via": via, "candidates": K, "cas": c, "cas_candidates": C,
                      "name": n, "name_candidates": N, "source_cid": s, "note": note}
    used = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT,
             "lookups": dict(sorted(lookups.items())),
             "properties": {str(c): props[c] for c in used}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    nres = sum(v["cid"] is not None for v in lookups.values())
    print(f"{len(lookups)} odorants, {nres} resolved, {len(lookups) - nres} unresolved")

if __name__ == "__main__":
    main()
