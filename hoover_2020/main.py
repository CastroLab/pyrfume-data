#!/usr/bin/env python
"""Workflow for hoover_2020 (link-only archive, STANDARDS.md §12.2).

Hoover KC et al. (2020) Field-testing olfactory ability to understand human olfactory ecology.
Am J Hum Biol 32(5):e23411, doi 10.1002/ajhb.23411. Five Sniffin' Sticks identification pens
(peppermint, orange, rose, fish, garlic), free description + 22-term forced choice, tested at
three London field locations (29 participants) or in two lab conditions (30 participants).

The data are CC BY-NC-ND 4.0 (no derivatives), so pyrfume-data commits only this code. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads the anonymised trial tables from GitHub kchoover14/smelling-in-the-wild at commit
b7c3443 (sha256-checked) and writes stimuli.csv, subjects.csv and behavior_1.csv to DIR
(default ~/.pyrfume-link-only/hoover_2020, or $PYRFUME_LINK_ONLY_DIR/hoover_2020).
Deterministic. The built tables are for your own use under the source licence; do not commit
or redistribute them.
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

import pandas as pd

# The five pens (paper §2.1: "four of the original five-item test odors: peppermint, orange,
# rose, and fish (Mueller & Renner, 2006). Leather was replaced by garlic").
STIMULI = ["fish", "garlic", "orange", "peppermint", "rose"]
LOCATION_TYPE = {  # paper §3.2 and README
    "Tate": "field: low-odour control (area by the Tate Turbine Hall)",
    "Southwark": "field: traffic pollution (Southwark Bridge pedestrian area)",
    "Borough": "field: food market (Borough Market)",
    "Clean": "lab: low-odour control condition",
    "Smelly": "lab: high-odour (food-rich) experimental condition",
}


def strip(df):
    return df.apply(lambda s: s.str.strip() if s.dtype == object or str(s.dtype) == "str" else s)


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    free = strip(pd.read_csv(raw["revised-data-free.csv"], dtype=str, keep_default_na=False))
    forced = strip(pd.read_csv(raw["revised-data-forced.csv"], dtype=str, keep_default_na=False))
    # One forced choice (F_15, Tate, trial 2) is recorded as the string "NA": missing, not a card term.
    forced["Forced"] = forced["Forced"].replace("NA", "")
    lookup = strip(pd.read_csv(raw["lookup-free-codes-final.csv"], dtype=str, keep_default_na=False))
    cain = []
    for sheet, prefix in [("field", "F_"), ("lab", "L_")]:
        c = pd.read_excel(raw["data-cain.xlsx"], sheet_name=sheet, dtype=str).fillna("")
        long = []
        for t in range(1, 6):
            long.append(pd.DataFrame({"UID": prefix + c["Ind"].str.strip(), "Location": c["Location"].str.strip(),
                                      "Trial": str(t), "Odor_cain": c[f"Odor{t}"].str.strip(),
                                      "Free_cain": c[f"Free{t}"].str.strip(), "Cain": c[f"Cain{t}"].str.strip()}))
        cain.append(pd.concat(long))
    cain = pd.concat(cain, ignore_index=True)

    key = ["UID", "Study", "Location", "Trial"]
    df = free.merge(forced[key + ["Odor", "Forced", "Sex", "Age"]], on=key, how="outer",
                    suffixes=("", "_forced"), validate="one_to_one")
    assert (df["Odor"] == df["Odor_forced"]).all() and (df["Sex"] == df["Sex_forced"]).all()
    df = df.merge(cain, on=["UID", "Location", "Trial"], how="left", validate="one_to_one")
    assert (df["Odor"] == df["Odor_cain"]).all(), "trial order differs between data-cain.xlsx and revised-data-free.csv"
    df = df.merge(lookup[["Free", "Odor", "Code"]], on=["Free", "Odor"], how="left", validate="many_to_one")
    assert set(df["Odor"]) == set(STIMULI) and len(df) == 735

    stimuli = pd.DataFrame({
        "Stimulus": STIMULI,
        "name": STIMULI,
        "stimulus_type": "Sniffin' Sticks identification pen",
        "correct_forced_choice_label": STIMULI,
    }).set_index("Stimulus")

    subjects = (df[["UID", "Study", "Sex", "Age"]].drop_duplicates()
                .rename(columns={"UID": "Subject", "Study": "study", "Sex": "sex", "Age": "age_group"}))
    subjects["study"] = subjects["study"].str.lower()
    subjects["sex"] = subjects["sex"].str.lower()
    subjects = subjects.set_index("Subject").sort_index()
    assert subjects.index.is_unique and len(subjects) == 59

    b = pd.DataFrame({
        "Stimulus": df["Odor"],
        "Subject": df["UID"],
        "study": df["Study"].str.lower(),
        "location": df["Location"],
        "location_type": df["Location"].map(LOCATION_TYPE),
        "trial": df["Trial"].astype(int),
        # Free description as recorded; "" in the source means no answer.
        "free_response": df["Free"],
        # Cain (1979) 4-level coding of the free response by the authors (data-cain.xlsx).
        "free_cain_code": df["Cain"],
        # Semantic category of the free response from lookup-free-codes-final.csv ("+" joins codes).
        "free_semantic_code": df["Code"],
        # Chosen term from the 22-term prompt card; spelling kept as recorded (e.g. "orance").
        "forced_choice": df["Forced"],
        # Authors' rule (revised-script-forced.R l.14: grepl(Odor, Forced)): correct if the chosen
        # term contains the odour name, so "roses" counts for rose; blank if no choice recorded.
        "forced_correct": pd.Series([o in f for o, f in zip(df["Odor"], df["Forced"])],
                                    index=df.index).where(df["Forced"] != ""),
    })
    b["forced_correct"] = b["forced_correct"].astype("boolean")
    b = b.sort_values(["Stimulus", "Subject", "location", "trial"], kind="stable").set_index("Stimulus")

    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b, args.out, "behavior_1.csv")


if __name__ == "__main__":
    main()
