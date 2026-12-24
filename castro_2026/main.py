#!/usr/bin/env python
"""Processing workflow for castro_2026 (LINK-ONLY archive, STANDARDS.md §12.2).

Castro JB, Burton SD, Hallkaj J, Wachowiak M (2026). Odor representations are structured by
heterogeneous tuning and concentration-dependence of functionally distinct olfactory sensory
neuron subpopulations. bioRxiv, doi:10.64898/2026.10.27.762248.

Source data: WachowiakLab/OdorMapping2-Concentrations, data/full_datasets/{low,high}_all_subjects.csv
(376 glomeruli x 59 odorants, OSN-terminal GCaMP imaging of the dorsal olfactory bulb, 4 mice,
'low' and 'high' (25x 'low') concentration regimes). The repository carries no license, so this
archive commits only code and metadata; the tables below are built locally:

    stimuli.csv       118 stimuli = 59 odorants x {low, high}; CID, source odor code, regime, fold
    molecules.csv     PubChem molecules (from cids_cache.json, no network)
    subjects.csv      376 glomeruli: mouse, source glomerulus index, x/y centroid (um)
    physiology_1.csv  long form Stimulus, Subject, response_dF_F (44,368 rows)

Usage
    python main.py                 # link-only mode: download raw files (sha256-verified) and build
                                   # the tables in $PYRFUME_BUILD_DIR/castro_2026
                                   # (default ~/.cache/pyrfume-data/castro_2026), never in the repo
    python main.py --out DIR       # same, into DIR (raw files go to DIR/raw/)
    python main.py --in-place      # committed-archive mode: raw files to ./raw/, tables to ./
                                   # Refused while manifest.toml says license_class = "link_only".
                                   # See README.md "Converting to a committed open archive".

Deterministic: two runs give byte-identical outputs. Offline once the raw files are present and
cids_cache.json is complete. If an identifier is missing from the cache it is looked up with the
offline PubChem bulk resolver (tools/pubchem_bulk.py, $PUBCHEM_BULK_DIR); no PubChem REST calls.
"""
import argparse
import hashlib
import json
import os
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd
import toml

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.name
CACHE = HERE / "cids_cache.json"
MANIFEST = HERE / "manifest.toml"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_LOW = "raw/low_all_subjects.csv"
RAW_HIGH = "raw/high_all_subjects.csv"
# Concentration regimes. Source: preprint abstract ("'low' and 'high', differing by 25-fold from
# each other") and the repo's labels "'low' (1x)" / "'high' (25x)" (notebooks/figures.py).
# Absolute concentrations are not in the repository; see manifest extra.
REGIMES = {"low": (RAW_LOW, 1.0), "high": (RAW_HIGH, 25.0)}
META_COLS = ["gloms", "subject", "x-Pos", "y-Pos"]
N_GLOMS, N_ODORANTS, N_MICE = 376, 59, 4

# Lookups returned by the resolver that are rejected (cid set to null), with the reason.
# Rejecting only ever makes a stimulus unresolved; no CID is ever substituted by hand.
REJECT = {
    "2-acetyl-3,(5 or 6)-dimethylpyrazine": (
        "the only exact synonym match, CID 3085845, is the N-acylpyrazinium cation "
        "1-(3,5-dimethylpyrazin-1-ium-1-yl)ethanone, not the neutral C-acetyl pyrazine; the source "
        "name also denotes a mixture of the 3,5- and 3,6-dimethyl isomers, so no single CID applies"),
}


# ----------------------------------------------------------------------------------------------
# raw files
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(manifest, base):
    """Download every [raw] entry into base/<name> if absent; always verify size and sha256."""
    paths = {}
    for name, ent in manifest["raw"].items():
        dest = base / name
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            tmp = dest.with_suffix(dest.suffix + ".part")
            print(f"downloading {ent['url']}", file=sys.stderr)
            with urllib.request.urlopen(ent["url"], timeout=120) as r, open(tmp, "wb") as fh:
                fh.write(r.read())
            tmp.replace(dest)
        size, digest = dest.stat().st_size, sha256(dest)
        if size != ent["size_bytes"] or digest != ent["sha256"]:
            raise SystemExit(f"{dest}: size/sha256 mismatch (got {size}, {digest}); delete it and re-run")
        paths[name] = dest
    return paths


def read_matrix(path):
    """Read one source matrix and check the layout the source README documents."""
    df = pd.read_csv(path)
    assert list(df.columns[:4]) == META_COLS, df.columns[:4]
    assert df.shape == (N_GLOMS, 4 + N_ODORANTS), df.shape
    assert df["gloms"].is_unique and sorted(df["subject"].unique()) == list(range(1, N_MICE + 1))
    vals = df.iloc[:, 4:]
    assert vals.notna().all().all() and (vals >= 0).all().all()
    return df


# ----------------------------------------------------------------------------------------------
# CIDs (STANDARDS §5)
def split_header(col):
    """'C7 propionic acid' -> ('C7', 'propionic acid'): Wachowiak odor code, then the name."""
    m = re.fullmatch(r"([A-Z]\d+) (.+)", col)
    assert m, col
    return m.group(1), m.group(2).strip()


def load_cache():
    return json.loads(CACHE.read_text()) if CACHE.exists() else {}


def ensure_cache(names):
    """Make sure every source name has a frozen lookup and every CID its properties.

    Lookups are by exact name (the source gives no CAS). A lookup is accepted only when exactly
    one CID matches and it is not listed in REJECT; otherwise cid is null (unresolved).
    """
    cache = load_cache()
    lookups = cache.get("lookups", {})
    props = cache.get("properties", {})
    todo = [n for n in names if n not in lookups]
    if todo:
        sys.path.insert(0, str(HERE.parent / "tools"))
        import pubchem_bulk  # offline resolver; reads $PUBCHEM_BULK_DIR
        hits = pubchem_bulk.resolve(names=todo)
        for n in todo:
            cands = hits.get(n, {}).get("cids", [])
            ent = {"cid": cands[0] if len(cands) == 1 else None, "via": "name", "candidates": cands}
            if n in REJECT:
                ent["cid"], ent["rejected"] = None, REJECT[n]
            lookups[n] = ent
    want = sorted({e["cid"] for n, e in lookups.items() if n in names and e["cid"]})
    missing = [c for c in want if str(c) not in props]
    if missing:
        sys.path.insert(0, str(HERE.parent / "tools"))
        import pubchem_bulk
        for c, rec in pubchem_bulk.cids_to_properties(missing).items():
            props[str(c)] = rec
    if todo or missing:
        cache = {
            "resolver": "pubchem_bulk",
            "pubchem_snapshot": cache.get("pubchem_snapshot", "2026-12-23"),
            "lookups": dict(sorted(lookups.items())),
            "properties": {k: props[k] for k in sorted(props, key=int)},
        }
        CACHE.write_text(json.dumps(cache, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return {n: lookups[n]["cid"] for n in names}, props


# ----------------------------------------------------------------------------------------------
def build(out, raw_base):
    manifest = toml.load(MANIFEST)
    raw = fetch_raw(manifest, raw_base)
    mats = {reg: read_matrix(raw[fname]) for reg, (fname, _) in REGIMES.items()}
    low, high = mats["low"], mats["high"]
    # Source README: "Glomerular identity and odor indexing is identical for the two datasets."
    assert list(low.columns) == list(high.columns)
    assert low[META_COLS].equals(high[META_COLS])

    odor_cols = list(low.columns[4:])
    parsed = [split_header(c) for c in odor_cols]
    codes = [p[0] for p in parsed]
    assert len(set(codes)) == N_ODORANTS
    names = [p[1] for p in parsed]
    cid_of, props = ensure_cache(names)

    # stimuli.csv: one row per odorant x regime, in source column order, low first
    rows = []
    for reg, (_, fold) in REGIMES.items():
        for col, (code, name) in zip(odor_cols, parsed):
            rows.append({"Stimulus": f"{code}_{reg}", "CID": cid_of[name], "name": name,
                         "source_id": code, "concentration_regime": reg,
                         "concentration_rel_low_fold": fold, "raw_column": col})
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # molecules.csv: only CIDs actually used
    used = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    molecules = pd.DataFrame([props[str(c)] for c in used])
    molecules = molecules[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    molecules = molecules.set_index("CID").sort_index()

    # subjects.csv: subject = glomerulus (ROI). 'gloms' is the source's 0-based index, unique
    # across mice; 'subject' is the source's mouse number 1-4. Positions are the source's micron
    # centroids, zero at the midline (source README).
    subj_id = "m" + low["subject"].astype(str) + "_g" + low["gloms"].astype(str).str.zfill(3)
    subjects = pd.DataFrame({
        "Subject": subj_id,
        "mouse": low["subject"].astype(int),
        "glomerulus_index": low["gloms"].astype(int),
        "x_pos_um": low["x-Pos"],
        "y_pos_um": low["y-Pos"],
    }).set_index("Subject").sort_index()

    # physiology_1.csv: long form, one row per glomerulus x stimulus. Values are the released
    # response amplitudes (dF/F, "delta F, after manual segmentation" per the source README);
    # 0 is kept as released (the source's code for no supra-threshold response), never as missing.
    parts = []
    for reg in REGIMES:
        m = mats[reg]
        wide = m[odor_cols].copy()
        wide.columns = [f"{c}_{reg}" for c in codes]
        wide.index = subj_id
        long = wide.stack().rename("response_dF_F").rename_axis(["Subject", "Stimulus"]).reset_index()
        parts.append(long)
    phys = pd.concat(parts, ignore_index=True)
    order = {s: i for i, s in enumerate(stimuli.index)}
    phys["_o"] = phys["Stimulus"].map(order)
    phys = phys.sort_values(["_o", "Subject"], kind="mergesort").drop(columns="_o")
    phys = phys[["Stimulus", "Subject", "response_dF_F"]].set_index("Stimulus")
    assert len(phys) == N_GLOMS * N_ODORANTS * len(REGIMES)
    # every (stimulus, subject) pair appears exactly once
    assert not phys.reset_index().duplicated(["Stimulus", "Subject"]).any()

    out.mkdir(parents=True, exist_ok=True)
    molecules.to_csv(out / "molecules.csv", **CSV_KW)
    stimuli.to_csv(out / "stimuli.csv", **CSV_KW)
    subjects.to_csv(out / "subjects.csv", **CSV_KW)
    phys.to_csv(out / "physiology_1.csv", **CSV_KW)
    n_unres = int(stimuli["CID"].isna().sum())
    print(f"{out}: {len(stimuli)} stimuli ({n_unres} unresolved), {len(molecules)} molecules, "
          f"{len(subjects)} subjects, {len(phys)} physiology_1 rows", file=sys.stderr)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--out", type=Path, help="output directory (link-only mode)")
    g.add_argument("--in-place", action="store_true",
                   help="write raw/ and the tables into the archive directory (committed-archive mode)")
    a = ap.parse_args(argv)
    if a.in_place:
        cls = toml.load(MANIFEST)["source"]["license_class"]
        if cls == "link_only":
            raise SystemExit("manifest.toml says license_class = 'link_only': the data may not be "
                             "committed. Update the license fields first (README.md, conversion).")
        out = HERE
    else:
        default = Path(os.environ.get("PYRFUME_BUILD_DIR", Path.home() / ".cache" / "pyrfume-data"))
        out = (a.out or default / ARCHIVE).expanduser().resolve()
        if out == HERE:
            raise SystemExit("use --in-place to write into the archive directory")
    build(out, out)


if __name__ == "__main__":
    main()
