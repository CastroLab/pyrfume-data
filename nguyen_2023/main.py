#!/usr/bin/env python
"""Workflow for nguyen_2023 (link-only archive, STANDARDS.md §12.2).

GCCR004 chemosensory home test (Nguyen et al. 2023, Chem Senses, doi 10.1093/chemse/bjad020).
The data are CC BY-NC-ND 4.0 (no derivatives), so pyrfume-data commits only this code. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads data/raw_data_edit.csv from GitHub GCCR/GCCR004 at commit 56b26b0 (sha256-checked) and
writes stimuli.csv, subjects.csv, behavior_1.csv and behavior_2.csv to DIR (default
~/.pyrfume-link-only/nguyen_2023, or $PYRFUME_LINK_ONLY_DIR/nguyen_2023). Deterministic and
byte-identical across runs. The built tables are for your own use under the source licence;
do not commit or redistribute them.

Privacy: the source file holds user IDs, zip codes, cities/areas, other-study IDs, free-text
answers and exact illness dates. None of these is written out (see PRIVATE_DROPPED).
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

# --- columns ---------------------------------------------------------------
# Dropped for privacy (brief + STANDARDS §9): direct identifiers, location below country level,
# every free-text field, exact dates of illness/diagnosis, and the time of day of each session.
PRIVATE_DROPPED = [
    "user_id", "id_from_other_study", "zipcode", "area",  # identifiers / city / zip
    "covid_other", "symptoms_other", "symptom_order", "medication", "conditions_other", "share",
    "smell_other_6m", "taste_other_6m", "oral_other_6m", "smell_other_today", "taste_other_today",
    "oral_other_today",  # free text
    "ri_date", "covid_date", "non_covid_date", "covid_onset_date", "ri_onset_date",  # exact dates
    "session_date", "survey_date",  # replaced by session_date_iso (date only, no time of day)
]

# Home-test items. Category prompts and taste instructions are from data/Hometest_QuestionLayout_Overview.xlsx.
SMELL_CATEGORIES = {  # source column prefix -> (modality, category description)
    "smell_cosmetics": ("smell", "scented cosmetics or detergents"),
    "smell_spice": ("smell", "spices, herbs or food ingredients"),
    "smell_fruit": ("smell", "fruits, fruit juice or vegetables"),
    "smell_other": ("smell", "other items"),
    "nasalirritation": ("nasal_irritation", "nasal irritant (cooling, tickling, burning or stinging)"),
    "oralirritation": ("oral_irritation", "oral irritant (cooling, tickling, burning or stinging)"),
}
TASTE_ITEMS = {  # source column -> (stimulus id, item as instructed in the survey)
    "sweet_intensity": ("taste_sweet:sugar or sweetener", "sugar or sweetener"),
    "salty_intensity": ("taste_salty:salt", "salt"),
    "sour_intensity": ("taste_sour:vinegar or lemon/lime juice", "vinegar or lemon/lime juice"),
    "bitter_intensity": ("taste_bitter:coffee or tea leaves", "coffee or tea leaves"),
}
SELF_RATINGS = {  # source column -> (question, scale anchors 0 / 100)
    "rating_smell_6m": ("last 6 months: typical sense of smell", "no sense", "excellent"),
    "rating_blockage_6m": ("last 6 months: average nasal blockage", "not blocked at all", "completely blocked"),
    "rating_taste_6m": ("last 6 months: typical sense of taste", "no sense", "excellent"),
    "rating_oral_6m": ("last 6 months: sensitivity to other mouth sensations", "not sensitive at all", "very sensitive"),
    "rating_smell_today": ("today: sense of smell", "no sense", "excellent"),
    "rating_blockage_today": ("today: nasal blockage", "not blocked at all", "completely blocked"),
    "rating_taste_today": ("today: overall sense of taste", "no sense", "excellent"),
    "rating_oral_today": ("today: sensitivity to other mouth sensations (burning, cooling, tingling)",
                          "not sensitive at all", "very sensitive"),
}
# Excel turned the social-contact bins "5-10" and "11-20" into dates ("05. Okt" = 5 October,
# "20-Nov" = 20 November); the survey's choices are <5, 5-10, 11-20, 21-50, >50, none.
SOCIALCONTACT_FIX = {"05. Okt": "5-10", "20-Nov": "11-20"}
SUBJECT_COLS = [
    "participant", "session", "session_date_iso", "language", "consent", "pregnant", "born", "gender",
    "education", "ses", "socialcontact", "region", "country", "smoker", "conditions", "any_ri", "ri",
    "covid", "non_covid", "period_covid", "period_ri", "symptoms", "smell_qual_6m", "taste_qual_6m",
    "smell_qual_today", "receive_info",
]


def load(path):
    d = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8")
    d = d.apply(lambda s: s.str.strip())
    assert d["id"].is_unique
    d["id"] = d["id"].astype(int)
    d = d.sort_values("id", kind="stable").reset_index(drop=True)
    # Consent: keep sessions whose own consent is "Yes", and follow-up sessions (consent not asked,
    # blank) of participants who consented in session 1. 805 "No" sessions and 11 follow-ups of
    # participants without a "Yes" are dropped entirely.
    first = d[d["session"] == "1"].set_index("user_id")["consent"]
    ok = (d["consent"] == "Yes") | ((d["consent"] == "") & (d["user_id"].map(first) == "Yes"))
    d = d[ok].copy()
    # Pseudonymous participant number: order of first appearance (by source row id). The source
    # user_id itself is dropped.
    order = {u: i + 1 for i, u in enumerate(pd.unique(d["user_id"]))}
    d["participant"] = d["user_id"].map(order)
    d["session_date_iso"] = pd.to_datetime(d["session_date"], format="%d.%m.%Y %H:%M").dt.strftime("%Y-%m-%d")
    d["socialcontact"] = d["socialcontact"].replace(SOCIALCONTACT_FIX)
    return d.drop(columns=PRIVATE_DROPPED)


def build(d):
    num = lambda s: pd.to_numeric(s.replace("", None))  # noqa: E731
    stim_rows, b1 = [], []
    for prefix, (modality, category) in SMELL_CATEGORIES.items():
        sub = d[d[f"{prefix}_item"] != ""]
        for item in sorted(sub[f"{prefix}_item"].unique()):
            stim_rows.append(dict(Stimulus=f"{prefix}:{item}", name=item, modality=modality,
                                  category=prefix, category_description=category, stimulus_type="household_item"))
        par = sub.get(f"{prefix}_parosmia")
        b1.append(pd.DataFrame({
            "Stimulus": prefix + ":" + sub[f"{prefix}_item"], "Subject": sub["id"].values,
            "intensity_0_100": num(sub[f"{prefix}_intensity"]).values,
            "quality_changed": (par.map({"Yes": True, "No": False}).values if par is not None else None),
        }))
    for col, (sid, item) in TASTE_ITEMS.items():
        stim_rows.append(dict(Stimulus=sid, name=item, modality="taste", category=sid.split(":")[0],
                              category_description=f"{sid.split(':')[0].split('_')[1]} taste",
                              stimulus_type="household_item"))
        sub = d[d[col] != ""]
        b1.append(pd.DataFrame({"Stimulus": sid, "Subject": sub["id"].values,
                                "intensity_0_100": num(sub[col]).values, "quality_changed": None}))
    b1 = pd.concat(b1, ignore_index=True)
    b1["quality_changed"] = b1["quality_changed"].astype("boolean")
    b1 = b1.dropna(subset=["intensity_0_100"])
    b1 = b1.sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")

    b2 = []
    for col, (q, lo, hi) in SELF_RATINGS.items():
        stim_rows.append(dict(Stimulus=col, name=q, modality=col.split("_")[1], category="self_rating",
                              category_description=f"slider 0 = {lo}, 100 = {hi}", stimulus_type="survey_question"))
        sub = d[d[col] != ""]
        b2.append(pd.DataFrame({"Stimulus": col, "Subject": sub["id"].values, "rating_0_100": num(sub[col]).values}))
    b2 = pd.concat(b2, ignore_index=True).sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")

    stimuli = pd.DataFrame(stim_rows)
    # Household items, tastants and survey questions: none is a single molecule, so stimuli.csv
    # has no CID column (a fully empty column is not allowed, STANDARDS §8) and no molecules.csv.
    stimuli = stimuli.sort_values("Stimulus", kind="stable").set_index("Stimulus")
    assert stimuli.index.is_unique

    subjects = d.rename(columns={"id": "Subject"}).set_index("Subject")[SUBJECT_COLS].sort_index()
    for c in ["born", "period_covid", "period_ri"]:
        subjects[c] = pd.to_numeric(subjects[c].replace("", None)).astype("Int64")
    subjects = subjects.loc[:, (subjects != "").any() & subjects.notna().any()]  # no fully empty columns
    return stimuli, subjects, b1, b2


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    d = load(raw["raw_data_edit.csv"])
    stimuli, subjects, b1, b2 = build(d)
    assert set(b1.index) | set(b2.index) <= set(stimuli.index)
    assert set(b1["Subject"]) | set(b2["Subject"]) <= set(subjects.index)
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b1, args.out, "behavior_1.csv")
    write_csv(b2, args.out, "behavior_2.csv")


if __name__ == "__main__":
    main()
