#!/usr/bin/env python
"""Workflow for kumar_2021 (link-only archive, STANDARDS.md §12.2).

Kumar R, Singh M, ... Parma V, Ohla K, ... Kaur R (2021). Leveraging machine learning and
self-administered tests to predict COVID-19: an olfactory and gustatory dysfunction assessment
through crowd-sourced data in India. medRxiv, doi 10.1101/2021.10.20.21265247.
Home self-test: participants rated the smell of 7 household items (one per category), a nasal
irritant, 4 tastants and an oral irritant on 0-100 sliders.

The GitHub repository has no licence, so pyrfume-data commits only this code. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads data/covid19_online_survey_data.csv from riteshcanfly/homeTestSmellTaste-analysis at
commit e0d5d96 (sha256-checked) and writes stimuli.csv, subjects.csv and behavior_1.csv to DIR
(default ~/.pyrfume-link-only/kumar_2021, or $PYRFUME_LINK_ONLY_DIR/kumar_2021). Deterministic.
The built tables are for your own use; do not commit or redistribute them.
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

# Rating columns -> (modality, category as worded in appendix/Quessionare.pdf). The released file
# gives only the category, not which item of the category each participant used.
RATINGS = {
    "Scented_detergents": ("smell", "scented cosmetics or detergents"),
    "Spices_Herbs1": ("smell", "spices, herbs or food ingredients 1"),
    "Spices_Herbs2": ("smell", "spices, herbs or food ingredients 2"),
    "Spice_Mixtures": ("smell", "spice mixtures"),
    "Fruits_Vegetables": ("smell", "fruits, fruit juice or vegetables"),
    "Dairy": ("smell", "dairy items"),
    "Other": ("smell", "other items"),
    "Nasal_irritant": ("nasal_irritation", "nasal irritant (cooling, tickling, stinging or burning)"),
    "Sweet": ("taste", "sweet tastant"),
    "Salty": ("taste", "salty tastant"),
    "Sour": ("taste", "sour tastant"),
    "Bitter": ("taste", "bitter tastant (tea leaves)"),
    "Taste_irritant": ("oral_irritation", "oral irritant (cooling, tickling, stinging or burning)"),
}
# One-hot groups that are mutually exclusive in the source (each row has exactly one 1).
ONE_HOT = {
    "smoker": {"No_smoke": "no", "Prefer_not_to_say_smoke": "prefer not to say",
               "Yes_current_smoker": "current smoker", "Yes_former smoker": "former smoker"},
    "smell_change_14d": {"No_change_smell": "no change", "slight_change": "slight change",
                         "moderate_smell_change": "moderate change", "smell_complete_loss": "complete loss"},
    "contacts": {"contacts_none": "none", "contact_less_5": "<5", "contact_5_10": "5-10",
                 "contact_11_20": "11-20", "contact_21_50": "21-50", "contact_greater_50": ">50"},
}
# Multi-select 0/1 columns, kept as booleans under their lower-cased source names (two source typos
# fixed in the name only; Dry_mouth and dry_mouth_com are both kept as released, meaning unclear).
FLAGS = {c: c.lower() for c in [
    "Seasonal_allergies", "Diabetes", "Obesity", "Chronic_sinus_problems", "High_blood_pressure",
    "Head_trauma", "Dry_mouth", "Heart_disease", "Lung_disease", "Neurological_disease", "Fever",
    "Changes_in_food_flavor", "Changes_in_smell", "Changes_in_taste", "Headache", "Fatigue", "Body_aches",
    "Nausea", "No_symptoms", "Runny_nose", "Cough_with_mucus", "Dry_cough", "Sore_throat",
    "Skin_sensitivity", "Abdominal_pain", "Chest_tightness", "Diarrhea", "Loss_of_appetite",
    "dry_mouth_com", "difficult_breathing", "change_in_bitter", "change_in_sweet", "change_in_sour", "change_in_salt"]}
FLAGS.update({"no_comorbity": "comorbidity_none", "Other_comorbity": "comorbidity_other",
              "no_chnage_in_taste": "no_change_in_taste"})


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    d = pd.read_csv(raw["covid19_online_survey_data.csv"], index_col=0)
    assert d["id"].is_unique and len(d) == 239

    # Missing ratings were mean-imputed in the released file: every non-integer value of a rating
    # column is one and the same column mean (e.g. 63.26104417670682 for Scented_detergents). Sliders
    # give integers, so non-integer values are treated as missing and dropped (STANDARDS §8).
    b, n_imputed = [], {}
    for col in RATINGS:
        v = d[col]
        imputed = (v % 1) != 0
        assert v[imputed].nunique() <= 1, col
        n_imputed[col] = int(imputed.sum())
        keep = d[~imputed]
        b.append(pd.DataFrame({"Stimulus": col, "Subject": keep["id"].values,
                               "intensity_0_100": keep[col].astype(int).values}))
    b = pd.concat(b, ignore_index=True).sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")

    stimuli = pd.DataFrame(
        [dict(Stimulus=c, name=desc, modality=m, stimulus_type="household_item_category",
              n_mean_imputed_dropped=n_imputed[c]) for c, (m, desc) in RATINGS.items()]
    ).sort_values("Stimulus").set_index("Stimulus")

    s = pd.DataFrame({"Subject": d["id"], "age": d["age"].astype(int),
                      "sex": d["Female"].map({1.0: "female", 0.0: "male"}),
                      "covid_diagnosis": d["Diagnosed"]})
    for name, cols in ONE_HOT.items():
        sub = d[list(cols)]
        assert (sub.sum(axis=1) == 1).all(), name
        s[name] = sub.idxmax(axis=1).map(cols)
    for src, dst in FLAGS.items():
        assert set(d[src].unique()) <= {0, 1}, src
        s[dst] = d[src].astype(int).astype(bool)
    subjects = s.set_index("Subject").sort_index()
    assert set(b["Subject"]) <= set(subjects.index)

    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b, args.out, "behavior_1.csv")


if __name__ == "__main__":
    main()
