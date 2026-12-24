#!/usr/bin/env python
"""Workflow for satarifard_2026 (link-only archive, STANDARDS.md §12.2).

Satarifard V et al., DREAM Olfactory Mixtures Prediction Consortium, ... Mainland JD, Meyer P (2026).
A semantic-based community model for high-fidelity tuning of olfactory mixture distances.
PNAS, doi 10.1073/pnas.2611057123 (preprint: bioRxiv 10.64898/2025.12.13.694160).
Only the data new to this release are built: the challenge's hidden TEST set (46 mixture pairs,
triangle-test discrimination counts) and the newly collected VALIDATION set (16 subjects rate
the perceptual distance of 52 mixture pairs twice). The training set re-distributes snitz_2013,
bushdid_2014 and ravia_2020, which pyrfume already holds, and is not used.

The GitHub repository has no licence, so pyrfume-data commits only this code and
cids_cache.json. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads the Test_Dataset/ and Validation_Dataset/ CSVs from
Satarifard/DREAM-olfactory-mixtures-prediction-challenge at commit d429494 (sha256-checked)
and writes molecules.csv, mixtures.csv, stimuli.csv, subjects.csv, behavior_1.csv and
behavior_2.csv to DIR (default ~/.pyrfume-link-only/satarifard_2026, or
$PYRFUME_LINK_ONLY_DIR/satarifard_2026). molecules.csv comes from cids_cache.json alone
(offline; see build_cids_cache.py). Deterministic. The built tables are for your own use; do not
commit or redistribute them.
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

import csv
import json

import pandas as pd

CACHE = HERE / "cids_cache.json"


def _cid(x):
    x = str(x).strip()
    return int(float(x)) if x else None  # pandas wrote some CIDs as floats ("6654.0")


def read_test_mixtures(path):
    """Test_set_Mixure_Definitions.csv: 'Mixture Label' then 10 unnamed CID columns. -> [(mixture, cid)]"""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh))
    assert rows[0][0] == "Mixture Label"
    return [(f"test_{r[0].strip()}", _cid(c)) for r in rows[1:] for c in r[1:] if c.strip()]


def read_validation_mixtures(path):
    """Mixure_Definitions_Validation_set.csv: index, 'Mixture Label', CID, CID.1 ... -> [(mixture, cid)]"""
    df = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    cols = [c for c in df.columns if c.startswith("CID")]
    return [(f"val_{r['Mixture Label'].strip()}", _cid(r[c])) for _, r in df.iterrows() for c in cols if r[c].strip()]


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    cache = json.loads(CACHE.read_text(encoding="utf-8"))

    # --- mixtures (long form, CIDs exactly as given; no concentrations in the source) ---------
    comps = read_test_mixtures(raw["Test_set_Mixure_Definitions.csv"])
    comps += read_validation_mixtures(raw["Mixure_Definitions_Validation_set.csv"])
    mixtures = pd.DataFrame(comps, columns=["Mixture", "source_cid"])
    assert not mixtures.duplicated().any()
    mixtures["CID"] = mixtures["source_cid"].map(lambda c: cache["lookups"][str(c)]["cid"]).astype("Int64")
    mixtures = mixtures[["Mixture", "CID", "source_cid"]]
    if (mixtures["CID"] == mixtures["source_cid"]).all():
        mixtures = mixtures.drop(columns="source_cid")
    mixtures = mixtures.sort_values(["Mixture", "CID"], kind="stable").set_index("Mixture")
    defined = set(mixtures.index)

    # --- behavior_1: test set, triangle discrimination per mixture pair -----------------------
    dist = pd.read_csv(raw["Test_set_mixturedist.csv"], dtype=str, encoding="utf-8-sig").apply(lambda s: s.str.strip())
    tri = pd.read_csv(raw["Test_set_Split_half_triangle_metrics_stats.csv"], dtype=str, encoding="utf-8-sig")
    tri["pair_id"] = tri["pair_1"].str.split(" ").str[0].str.lower()
    dist["pair_id"] = dist["Dataset"].str.lower()
    b1 = tri.merge(dist, on="pair_id", how="left", validate="one_to_one")
    # Test-set pairs: A = 'Mixture 1', B = 'Mixture 2' of Test_set_mixturedist.csv. The two
    # triangle-test pairs with no row there (mrm16, mrm17) have no released composition: their
    # stimuli are '<pair>_mixA' / '<pair>_mixB' with no Mixture.
    has = b1["Dataset"].notna()
    b1["StimulusA"] = ("test_" + b1["Mixture 1"]).where(has, "test_" + b1["pair_id"] + "_mixA")
    b1["StimulusB"] = ("test_" + b1["Mixture 2"]).where(has, "test_" + b1["pair_id"] + "_mixB")
    num = lambda s: pd.to_numeric(s)  # noqa: E731
    out1 = pd.DataFrame({
        "StimulusA": b1["StimulusA"], "StimulusB": b1["StimulusB"], "pair_id": b1["pair_id"],
        "source": b1["source"],
        "n_trials": num(b1["total_trials"]).astype(int), "n_correct": num(b1["total_right"]).astype(int),
        "fraction_correct": num(b1["fraction_right"]),
        "n_trials_test": num(b1["total_trials_test"]).astype(int), "n_correct_test": num(b1["total_right_test"]).astype(int),
        "n_trials_retest": num(b1["total_trials_retest"]).astype(int), "n_correct_retest": num(b1["total_right_retest"]).astype(int),
        "challenge_ground_truth": num(b1["Experimental values"]),
    })
    # Experimental values (challenge ground truth) = fraction of correct triangle responses.
    gt = out1["challenge_ground_truth"].notna()
    assert ((out1.loc[gt, "challenge_ground_truth"] - out1.loc[gt, "n_correct"] / out1.loc[gt, "n_trials"]).abs() < 1e-6).all()
    assert (out1["n_trials"] == out1["n_trials_test"] + out1["n_trials_retest"]).all()
    assert len(out1) == 48 and gt.sum() == 46 and len(dist) == 46
    out1 = out1.sort_values("pair_id", kind="stable").set_index("StimulusA")

    # --- behavior_2: validation set, per-subject distance ratings -----------------------------
    v = pd.read_csv(raw["Dream_validation_TestRetest.csv"], dtype=str, encoding="utf-8-sig").apply(lambda s: s.str.strip())
    out2 = pd.DataFrame({
        "StimulusA": "val_" + v["Mixture 1"], "StimulusB": "val_" + v["Mixture 2"], "Subject": v["Subject Code"],
        "rep": v["Rep"].astype(int), "distance_1_100": v["Distance"].astype(int),
    })
    assert len(out2) == 1664 and out2["distance_1_100"].between(1, 100).all()
    out2 = out2.sort_values(["Subject", "rep", "StimulusA", "StimulusB"], kind="stable").set_index("StimulusA")

    # --- stimuli -------------------------------------------------------------------------------
    used = sorted(set(out1.index) | set(out1["StimulusB"]) | set(out2.index) | set(out2["StimulusB"]) | defined)
    stimuli = pd.DataFrame({"Stimulus": used})
    stimuli["Mixture"] = stimuli["Stimulus"].where(stimuli["Stimulus"].isin(defined))
    stimuli["dataset"] = stimuli["Stimulus"].str.split("_").str[0].map({"test": "test", "val": "validation"})
    stimuli["source_label"] = stimuli["Stimulus"].str.split("_", n=1).str[1]
    stimuli["n_components"] = stimuli["Mixture"].map(mixtures.groupby(level=0).size()).astype("Int64")
    stimuli = stimuli.set_index("Stimulus")

    cids = sorted(int(c) for c in mixtures["CID"].dropna().unique())
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    subjects = out2.groupby("Subject").size().rename("n_ratings").to_frame().sort_index()

    write_csv(molecules, args.out, "molecules.csv")
    write_csv(mixtures, args.out, "mixtures.csv")
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(out1, args.out, "behavior_1.csv")
    write_csv(out2, args.out, "behavior_2.csv")


if __name__ == "__main__":
    main()
