#!/usr/bin/env python
"""Processing workflow for <surname_year>.

Regenerates every [processed] file in manifest.toml from the [raw] files.
Deterministic; runs offline once cids_cache.json is complete. See STANDARDS.md §10.
"""
import hashlib
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_cache():
    return json.loads(CACHE.read_text()) if CACHE.exists() else {}


def save_cache(cache):
    CACHE.write_text(json.dumps(dict(sorted(cache.items())), indent=1, sort_keys=True) + "\n")


def resolve_cids(identifiers):
    """Map source identifiers (CAS preferred, else SMILES/name) to PubChem CIDs.

    Uses cids_cache.json first; only unknown identifiers hit PubChem. Ambiguous or failed
    lookups are stored as null and stay unresolved. Never hand-pick a CID.
    """
    cache = load_cache()
    todo = [i for i in identifiers if i not in cache]
    if todo:
        import pyrfume  # network only when the cache is incomplete
        found = pyrfume.get_cids(todo)
        for i in todo:
            cid = found.get(i)
            cache[i] = int(cid) if isinstance(cid, (int, float)) and cid > 0 else None
        save_cache(cache)
    return {i: cache[i] for i in identifiers}


def molecules_table(cids):
    """Build molecules.csv in the standard schema. Cached to avoid repeated PubChem calls."""
    path = HERE / "molecules.csv"
    cids = sorted(set(int(c) for c in cids))
    if path.exists():
        old = pd.read_csv(path, index_col="CID")
        if sorted(old.index) == cids:
            return old
    import pyrfume
    info = pyrfume.from_cids(cids)
    df = pd.DataFrame(info).set_index("CID").sort_index()
    return df[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]


def main():
    raw = pd.read_csv(HERE / "raw_table.csv")

    # 1. Stimuli: one row per stimulus with source identifier, CID, concentration, solvent
    ids = raw["CAS"].astype(str).str.strip().unique().tolist()
    cid_map = resolve_cids(ids)
    stimuli = (raw[["Stimulus", "CAS", "name"]].drop_duplicates("Stimulus").set_index("Stimulus").sort_index())
    stimuli.insert(0, "CID", stimuli["CAS"].map(cid_map).astype("Int64"))

    # 2. Molecules
    molecules = molecules_table(stimuli["CID"].dropna())

    # 3. Measurements, long form, units in column names
    behavior = raw[["Stimulus", "Subject", "rating"]].rename(columns={"rating": "intensity_0_100"})
    behavior = behavior.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    # 4. Subjects (only what the source released; never infer identifying data)
    subjects = pd.DataFrame({"Subject": sorted(raw["Subject"].unique())}).set_index("Subject")

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
