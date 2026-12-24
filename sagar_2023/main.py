#!/usr/bin/env python
"""Workflow for sagar_2023 (link-only archive, STANDARDS.md §12.2).

Sagar V, Shanahan LK, Zelano CM, Gottfried JA, Kahnt T (2023). High-precision mapping reveals the
structure of odor coding in the human brain. Nat Neurosci 26:1595-1602, doi 10.1038/s41593-023-01414-4.
Three subjects each rated 160 monomolecular odorants (195 distinct molecules overall) on 18
perceptual descriptors (ratings normalised to [-1, 1], averaged over trials) and detection.

The GitHub repository has no licence (and the Zenodo raw data are restricted), so pyrfume-data
commits only this code and cids_cache.json. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads Data/Behavioral/odor_names.xlsx and Data/supporting_files/NEMO_s0*/behav_ratings_NEMO0*.mat
from viveksgr/NEMO_scripts at commit 6c4169b (sha256-checked) and writes molecules.csv,
stimuli.csv, subjects.csv, behavior_1.csv and behavior_2.csv to DIR (default
~/.pyrfume-link-only/sagar_2023, or $PYRFUME_LINK_ONLY_DIR/sagar_2023). molecules.csv comes from
cids_cache.json alone (offline; see build_cids_cache.py). Deterministic. The built tables are for
your own use; do not commit or redistribute them.
"""

# ---------------------------------------------------------------------------
# Link-only plumbing (STANDARDS.md §12.2): [raw] files are downloaded from the commit-pinned
# source URLs in manifest.toml, verified (sha256 + size) and processed into --out, which must
# lie outside the repository. Nothing the source owns is committed.
# ---------------------------------------------------------------------------
import argparse
import hashlib
import os
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.name
CSV_KW = dict(lineterminator="\n", encoding="utf-8")


def read_manifest():
    try:
        import tomllib

        with open(HERE / "manifest.toml", "rb") as fh:
            return tomllib.load(fh)
    except ImportError:  # Python < 3.11
        import toml

        return toml.load(HERE / "manifest.toml")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(raw_dir):
    """Download every [raw] entry (if absent) and verify sha256 + size. Returns name -> path."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, ent in read_manifest()["raw"].items():
        path = raw_dir / name
        if not path.exists():
            print(f"downloading {ent['url']}", file=sys.stderr)
            tmp = path.with_suffix(path.suffix + ".part")
            with urllib.request.urlopen(ent["url"], timeout=300) as r, open(tmp, "wb") as fh:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    fh.write(chunk)
            tmp.replace(path)
        size, digest = path.stat().st_size, sha256(path)
        if size != ent["size_bytes"] or digest != ent["sha256"]:
            raise SystemExit(f"{path}: size {size} / sha256 {digest} do not match manifest.toml "
                             f"({ent['size_bytes']} / {ent['sha256']}); delete it and re-run")
        paths[name] = path
    return paths


def parse_args():
    default = Path(os.environ.get("PYRFUME_LINK_ONLY_DIR", Path.home() / ".pyrfume-link-only")) / ARCHIVE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=default,
                    help=f"directory for the built tables (default: {default}); must be outside the repo")
    ap.add_argument("--raw-dir", type=Path, default=None, help="download cache (default: OUT/raw)")
    args = ap.parse_args()
    args.out = args.out.resolve()
    if args.out == HERE or HERE in args.out.parents:
        raise SystemExit("--out must be outside the archive directory: link-only data are never committed")
    args.raw_dir = (args.raw_dir or args.out / "raw").resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    return args


def write_csv(df, out, name, index=True):
    df.to_csv(out / name, index=index, **CSV_KW)
    print(f"wrote {out / name} ({len(df)} rows)", file=sys.stderr)

import json

import numpy as np
import pandas as pd
import scipy.io

CACHE = HERE / "cids_cache.json"
SUBJECTS = ["S1", "S2", "S3"]
# S1's descriptor labels differ in wording from S2/S3's for three of the 15 shared descriptors
# (paper: 15 common descriptors + 3 subject-specific = 18 of 21). Harmonised; raw label kept.
DESCRIPTOR_FIX = {"flowery": "floral", "bakery-like": "bakery", "spicey": "spicy"}


def load_behav(path):
    b = scipy.io.loadmat(path, squeeze_me=True, struct_as_record=False)["behav"]
    out = {"cid": np.asarray(b.cid).astype(int), "ratings": np.asarray(b.ratings, dtype=float),
           "percepts": [str(p).strip() for p in np.atleast_1d(b.percepts)],
           "detect": np.asarray(b.detect, dtype=float)}
    out["rt_detect"] = np.asarray(b.rt_detect, dtype=float) if "rt_detect" in b._fieldnames else None
    return out


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    cache = json.loads(CACHE.read_text(encoding="utf-8"))
    names = pd.read_excel(raw["odor_names.xlsx"], sheet_name=None)

    stim_rows, b1, b2 = [], [], []
    for i, subj in enumerate(SUBJECTS, start=1):
        sheet = names[subj].rename(columns={"CID_NEMO": "CID"})
        beh = load_behav(raw[f"behav_ratings_NEMO0{i}.mat"])
        # Row order of the .mat struct and of the sheet are the same list of source CIDs.
        assert (sheet["CID"].astype(int).values == beh["cid"]).all() and len(sheet) == 160
        conc = sheet["Concentration"] if "Concentration" in sheet else pd.Series([np.nan] * len(sheet))
        sid = [f"{subj.lower()}_cid{c}" for c in beh["cid"]]
        for s, c, n, k in zip(sid, beh["cid"], sheet["Odor"], conc):
            lk = cache["lookups"][str(c)]
            stim_rows.append(dict(Stimulus=s, CID=lk["cid"], name=str(n).strip(), source_cid=int(c),
                                  subject_set=subj, concentration_unspecified_unit=k))
        assert beh["ratings"].shape == (160, len(beh["percepts"])) == (160, 18)
        for j, p in enumerate(beh["percepts"]):
            d = p.lower()
            b1.append(pd.DataFrame({"Stimulus": sid, "Subject": subj, "descriptor": DESCRIPTOR_FIX.get(d, d),
                                    "raw_descriptor": p, "rating_neg1_pos1": beh["ratings"][:, j]}))
        b2.append(pd.DataFrame({"Stimulus": sid, "Subject": subj, "detect_score": beh["detect"],
                                "rt_detect_ms": beh["rt_detect"] if beh["rt_detect"] is not None else np.nan}))

    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus").sort_index()
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    assert stimuli.index.is_unique

    props = cache["properties"]
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    b1 = pd.concat(b1, ignore_index=True)
    b1 = b1.dropna(subset=["rating_neg1_pos1"])
    assert b1["rating_neg1_pos1"].between(-1, 1).all()
    b1 = b1.sort_values(["Stimulus", "Subject", "descriptor"], kind="stable").set_index("Stimulus")
    b2 = pd.concat(b2, ignore_index=True).sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")
    # behav.detect is not a strict proportion: values are multiples of 1/30 (S1) or 1/27 (S2, S3)
    # and 6 S3 values exceed 1 (max 36/27), so it is kept as released under a neutral name.
    assert (b2["detect_score"] >= 0).all()

    descr = b1.groupby("Subject")["descriptor"].apply(lambda s: ";".join(sorted(set(s))))
    subjects = pd.DataFrame({"Subject": SUBJECTS, "descriptors_rated": [descr[s] for s in SUBJECTS],
                             "n_stimuli": 160}).set_index("Subject")

    write_csv(molecules, args.out, "molecules.csv")
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b1, args.out, "behavior_1.csv")
    write_csv(b2, args.out, "behavior_2.csv")


if __name__ == "__main__":
    main()
